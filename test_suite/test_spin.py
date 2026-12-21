"""Spin completion, S^2 and the singlet-targeted solves.

S^2 is checked against PySCF's spin_square; the targeted solve against every exact eigenpair of the bag;
the spin-adapted allocation scores against their two-state formulas.
"""
import itertools
import os
from math import comb

import numpy as np
import pyci
import pytest
import scipy.sparse as sp
from pyscf import ao2mo, gto, scf, tools
from pyscf.fci import cistring, spin_op

import utils_sample_reallocation_optimized as sampler
from fcidump_orbene import fcidump_to_utilcsf
from main import ab_bitstrings_to_spinorb, compute_spin_expectation
from orbital_rotation_utils import pyci_spin_square
from utilcsf import (
    check_and_enrich_ucsf,
    obt_phys_spatial_to_spin,
    spin_complete_determinant_list,
    tbt_phys_spatial_to_spin,
)
from utils_sample_reallocation_optimized import adaptive_sample, make_pyci_diagonalizer, ReoptScorerArgs


# --- Spin completion


def _decimal(occ):
    """Same interleaved-bit-string encoding the UCSF determinants carry."""
    return int("".join(str(int(i)) for i in occ), 2)


def _sd(occ):
    occ = np.asarray(occ, dtype=int)
    return [[occ], [_decimal(occ)], np.array([1.0])]


def _occ(alpha, beta, norb):
    occ = np.zeros(2 * norb, dtype=int)
    occ[[2 * p for p in alpha]] = 1
    occ[[2 * p + 1 for p in beta]] = 1
    return occ


def _spatial(occ):
    return tuple(np.asarray(occ[0::2]) + np.asarray(occ[1::2]))


def _is_spin_complete(dets):
    """Every spatial occupation present carries all C(k, n_up) spin arrangements."""
    groups = {}
    for d in dets:
        d = np.asarray(d, dtype=int)
        groups.setdefault((_spatial(d), int(d[0::2].sum())), set()).add(tuple(d[0::2]))
    for (spatial, n_alpha), alphas in groups.items():
        k = spatial.count(1)
        n_up = n_alpha - spatial.count(2)
        if len(alphas) != comb(k, n_up):
            return False
    return True


@pytest.mark.parametrize("k", [0, 2, 4, 6, 8, 10])
def test_enrichment_is_the_full_spin_multiplet_of_the_occupation(k):
    """Output = every M_s-conserving arrangement of the open shells, nothing else."""
    norb = 12
    open_orbs = list(range(1, 1 + k))                     # orbital 0 doubly occupied
    alpha = [0] + open_orbs[: k // 2]
    beta = [0] + open_orbs[k // 2:]
    sd = _sd(_occ(alpha, beta, norb))
    out = check_and_enrich_ucsf(sd)

    assert out[0] is sd
    dets = [np.asarray(o[0][0], dtype=int) for o in out]
    decs = [o[1][0] for o in out]
    assert len(set(decs)) == len(decs) == comb(k, k // 2)
    assert decs == [_decimal(d) for d in dets]            # decimals match occupations
    for d in dets:
        assert _spatial(d) == _spatial(sd[0][0])          # same spatial occupation
        assert d[0::2].sum() == len(alpha)                # same M_s
    assert _is_spin_complete(dets)


def test_enrichment_is_closed():
    """Enriching any member of a multiplet reproduces the same multiplet."""
    sd = _sd(_occ(alpha=[0, 1, 3], beta=[0, 2, 4], norb=6))
    first = {o[1][0] for o in check_and_enrich_ucsf(sd)}
    for member in check_and_enrich_ucsf(sd):
        assert {o[1][0] for o in check_and_enrich_ucsf(member)} == first


@pytest.fixture(scope="module")
def h4(tmp_path_factory):
    mol = gto.M(atom="H 0 0 0; H 0 0 1.0; H 0 0 2.1; H 0 0 3.3",
                basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run()
    norb = mf.mo_coeff.shape[1]
    h1 = mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff
    h2 = ao2mo.kernel(mol, mf.mo_coeff)
    path = str(tmp_path_factory.mktemp("h4") / "h4_enrich")
    tools.fcidump.from_integrals(path, h1, h2, norb, mol.nelectron,
                                 nuc=mf.energy_nuc(), ms=0)
    Enuc, obt_s, tbt_s, _, nelec = fcidump_to_utilcsf(
        tools.fcidump.read(path), mo_energy_file=None, verbose=False, source="diag_h1")
    return dict(path=path, norb=norb, nelec=nelec, Enuc=Enuc,
                obt=obt_phys_spatial_to_spin(obt_s), tbt=tbt_phys_spatial_to_spin(tbt_s))


def _state(dets, amps):
    amps = np.asarray(amps, dtype=float)
    amps = amps / np.linalg.norm(amps)
    return [[np.asarray(d, dtype=int) for d in dets], [_decimal(d) for d in dets], amps]


def _h4_states(norb):
    """Two 'UCSF-like' states whose support is deliberately spin-INcomplete:
    each carries one member of several open-shell multiplets, so any
    spin completeness in the bag can only come from enrich_list_fn."""
    hf = _occ([0, 1], [0, 1], norb)
    s2 = _occ([0, 2], [0, 1], norb)             # seniority 2: partner (0,1)/(0,2) absent
    s4 = _occ([0, 1], [2, 3], norb)             # seniority 4: 5 of 6 arrangements absent
    s2b = _occ([1, 3], [1, 2], norb)
    return [(_state([hf, s2, s4], [0.9, 0.3, 0.2]), "state_a"),
            (_state([s2b, s4], [0.6, 0.4]), "state_b")]


def _run(h4, enrich_list_fn, n_rounds=3, shots=4000, seed=7):
    diag = make_pyci_diagonalizer(h4["path"], h4["nelec"])
    bags = []                                     # every bag the round loop diagonalized

    def recording_diag(all_sds, tol=1e-10):
        E0, vec = diag(all_sds, tol)
        bags.append(([sd[0][0] for sd in all_sds], np.asarray(vec)))
        return E0, vec

    args = ReoptScorerArgs(Enuc=h4["Enuc"], obt=h4["obt"], tbt=h4["tbt"],
                           fcidump_path=h4["path"], nelec=h4["nelec"],
                           diagonalize_fn=recording_diag, eigensolver_tol=1e-10)
    states = _h4_states(h4["norb"])
    sds, used, history, summary = adaptive_sample(
        tagged_states=states, total_shots=shots,
        wisdom={uid: 1.0 for _, uid in states},
        scorer=lambda snap, ctx: 1.0, rng=np.random.default_rng(seed),
        scorer_args=args, adaptation=1.0, n_rounds=n_rounds,
        enrich_list_fn=enrich_list_fn)
    return sds, summary, bags


def test_every_round_diagonalizes_a_spin_complete_bag(h4):
    sds, summary, bags = _run(h4, enrich_list_fn=spin_complete_determinant_list)
    assert len(bags) == len(summary) == 3
    na = nb = h4["nelec"] // 2
    for dets, vec in bags:
        assert _is_spin_complete(dets)
        # spin-complete bag => S^2-invariant subspace => spin-pure ground state
        ss, _ = compute_spin_expectation(dets, vec, h4["norb"], na, nb)
        S = (-1 + np.sqrt(1 + 4 * ss)) / 2
        assert abs(S - round(S)) < 1e-6, f"<S^2>={ss} is not a pure spin state"


def test_the_vectorized_list_completion_is_the_loop_over_check_and_enrich_ucsf():
    """utilcsf.spin_complete_determinant_list is the loop over check_and_enrich_ucsf with the first occurrence of each key
    kept: the same order, the inputs as the same objects, int32 partners. Random determinants of any seniority and M_s,
    with repeated inputs."""
    from utilcsf import spin_complete_determinant_list
    rng = np.random.default_rng(1)
    for _ in range(100):
        norb = int(rng.integers(2, 9))
        n_alpha, n_beta = int(rng.integers(0, norb + 1)), int(rng.integers(0, norb + 1))
        sds = []
        for _ in range(int(rng.integers(1, 25))):
            occ = np.zeros(2 * norb)
            occ[2 * rng.choice(norb, n_alpha, replace=False)] = 1
            occ[2 * rng.choice(norb, n_beta, replace=False) + 1] = 1
            sds.append(_sd(occ))
        sds += [sds[i] for i in rng.integers(0, len(sds), 3)]
        loop = {}
        for sd in sds:
            for partner in check_and_enrich_ucsf(sd):
                loop.setdefault(partner[1][0], partner)
        loop = list(loop.values())
        fast = spin_complete_determinant_list(sds)
        assert [x[1][0] for x in fast] == [x[1][0] for x in loop]
        for x, y in zip(fast, loop):
            assert np.array_equal(np.asarray(x[0][0]), np.asarray(y[0][0]))
            assert np.asarray(x[0][0]).dtype == np.asarray(y[0][0]).dtype
            assert (x is y) == any(x is s for s in sds)
    assert spin_complete_determinant_list([]) == []


# --- Spin-targeted solves


_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _bitstrings(norb, n_alpha, n_beta, min_open_shells=0):
    pairs = [(sum(1 << p for p in a), sum(1 << p for p in b))
             for a in itertools.combinations(range(norb), n_alpha) for b in itertools.combinations(range(norb), n_beta)]
    return [(a, b) for a, b in pairs if bin(a ^ b).count("1") >= min_open_shells]


def test_spin_squared_matches_pyscf_and_has_spin_eigenvalues():
    norb = 6
    dets = _bitstrings(norb, 3, 3)
    s2 = sampler.spin_squared_matrix([a for a, _ in dets], [b for _, b in dets], norb).toarray()
    assert np.allclose(s2, s2.T)
    assert np.allclose(sorted(set(np.round(np.linalg.eigvalsh(s2), 9))), [0, 2, 6, 12])
    occupations = [ab_bitstrings_to_spinorb(a, b, norb) for a, b in dets]
    for vector in np.random.default_rng(1).normal(size=(3, len(dets))):
        vector /= np.linalg.norm(vector)
        assert vector @ s2 @ vector == pytest.approx(compute_spin_expectation(occupations, vector, norb, 3, 3)[0], abs=1e-12)
    m_s_one = _bitstrings(norb, 4, 2)
    s2 = sampler.spin_squared_matrix([a for a, _ in m_s_one], [b for _, b in m_s_one], norb).toarray()
    assert np.allclose(sorted(set(np.round(np.linalg.eigvalsh(s2), 9))), [2, 6, 12])
    with pytest.raises(ValueError, match="not closed under S"):
        sampler.spin_squared_matrix([a for a, _ in dets[:5]], [b for _, b in dets[:5]], norb)


def _chain(tmp_path_factory, n, spacing):
    mol = gto.M(atom="; ".join(f"H 0 0 {spacing * i}" for i in range(n)), basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run()
    path = str(tmp_path_factory.mktemp(f"h{n}") / f"h{n}_{spacing}")
    tools.fcidump.from_integrals(path, mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff, ao2mo.kernel(mol, mf.mo_coeff), n, n,
                                 nuc=mf.energy_nuc(), ms=0)
    return path


@pytest.mark.parametrize("n, spacing", [(4, 1.1), (6, 2.0)])      # 30 open-shell determinants (dense) and 380 (ARPACK)
def test_the_spin_targeted_solve_returns_the_bags_lowest_singlet(tmp_path_factory, n, spacing):
    import pyci

    path = _chain(tmp_path_factory, n, spacing)
    dets = _bitstrings(n, n // 2, n // 2, min_open_shells=2)       # no closed shell: the bag's lowest root is not a singlet
    occupations = [ab_bitstrings_to_spinorb(a, b, n) for a, b in dets]
    bag = [[[occ], [int("".join(map(str, occ)), 2)], np.array([1.0])] for occ in occupations]
    plain, _ = sampler.make_pyci_diagonalizer(path, n)(bag, tol=1e-12)
    energy, vector = sampler.make_pyci_diagonalizer(path, n, total_spin=0)(bag, tol=1e-12)

    ham = pyci.hamiltonian(path)
    wfn = pyci.fullci_wfn(ham.nbasis, n // 2, n // 2)
    for a, b in dets:
        wfn.add_det([a, b])
    op = pyci.sparse_op(ham, wfn)
    energies, vectors = np.linalg.eigh(np.column_stack([op.matvec(column) for column in np.eye(len(dets))]))
    spins = [compute_spin_expectation(occupations, vectors[:, k], n, n // 2, n // 2)[0] for k in range(len(dets))]
    lowest_singlet = min(e for e, s in zip(energies, spins) if abs(s) < 1e-8) + ham.ecore
    assert abs(spins[0]) > 1 and plain == pytest.approx(energies[0] + ham.ecore, abs=1e-10) and plain < lowest_singlet - 1e-3
    assert energy == pytest.approx(lowest_singlet, abs=1e-8)
    assert compute_spin_expectation(occupations, vector, n, n // 2, n // 2)[0] == pytest.approx(0, abs=1e-8)
    assert np.linalg.norm(vector) == pytest.approx(1)


def test_the_singlet_penalty_is_the_baselines_and_does_not_change_the_energy(tmp_path_factory, monkeypatch):
    """On a bag closed under S^2 the lowest singlet does not depend on lambda; SQuAD and the baselines' soft penalty share one lambda (2026-12-17)."""
    import standard_sqd

    assert sampler.SPIN_PENALTY_HA == standard_sqd.DEFAULT_SOFT_SINGLET_PENALTY
    n = 6
    path = _chain(tmp_path_factory, n, 2.0)                           # 380 open-shell determinants: the ARPACK path
    dets = _bitstrings(n, n // 2, n // 2, min_open_shells=2)
    bag = [[[occ], [int("".join(map(str, occ)), 2)], np.array([1.0])] for occ in (ab_bitstrings_to_spinorb(a, b, n) for a, b in dets)]
    energies = []
    for penalty in (sampler.SPIN_PENALTY_HA, 1.0):
        monkeypatch.setattr(sampler, "SPIN_PENALTY_HA", penalty)
        energies.append(sampler.make_pyci_diagonalizer(path, n, total_spin=0)(bag, tol=1e-12)[0])
    assert energies[0] == pytest.approx(energies[1], abs=1e-9)


def test_a_beaten_penalty_raises_and_the_round_loop_does_not_swallow_it(tmp_path_factory, monkeypatch):
    path = _chain(tmp_path_factory, 4, 1.1)
    dets = _bitstrings(4, 2, 2, min_open_shells=2)                     # lowest root not a singlet
    bag = [[[occ], [int("".join(map(str, occ)), 2)], np.array([1.0])] for occ in (ab_bitstrings_to_spinorb(a, b, 4) for a, b in dets)]
    monkeypatch.setattr(sampler, "SPIN_PENALTY_HA", 1e-4)
    with pytest.raises(sampler.SpinTargetingError, match="raise SPIN_PENALTY_HA"):
        sampler.make_pyci_diagonalizer(path, 4, total_spin=0)(bag, tol=1e-12)
    with pytest.raises(sampler.SpinTargetingError, match="not closed"):
        sampler.make_pyci_diagonalizer(path, 4, total_spin=0)(bag[:3], tol=1e-12)

    def failing_diagonalizer(all_sds, tol=1e-8):
        raise sampler.SpinTargetingError("no singlet")

    args = sampler.ReoptScorerArgs(Enuc=0.0, obt=np.zeros(1), tbt=np.zeros(1), fcidump_path=path, nelec=4,
                                   diagonalize_fn=failing_diagonalizer)
    with pytest.raises(sampler.SpinTargetingError):
        sampler.adaptive_sample(tagged_states=[(state, f"s{i}") for i, state in enumerate(bag)], total_shots=300,
                                wisdom={f"s{i}": 1.0 for i in range(len(bag))}, scorer=sampler.make_uniform_scorer(),
                                rng=np.random.default_rng(0), scorer_args=args, n_rounds=2)


def test_the_warm_started_chain_finds_the_lowest_of_near_degenerate_singlets():
    """N2 (10e,10o) at 1.10 A, a spin-complete bag grown from 30 to 1,000 drawn determinants: with the random part of
    the ARPACK start at weight 1e-2 the warm chain stopped 0.687 mHa above the lowest singlet (review 2026-10-15)."""
    from utilcsf import check_and_enrich_ucsf

    path = os.path.join(_ROOT, "hamiltonians", "N2_at_different_stretch_distances", "10o",
                        "minimal_example_no_cheating_orbenes_ensure_local_HF_stability", "n2_1_10_ccpvdz_10o10e_FCIDUMP")
    strings = [sum(1 << p for p in c) for c in itertools.combinations(range(10), 5)]
    pairs = [(a, b) for a in strings for b in strings]
    excitation = np.array([bin(a >> 5).count("1") + bin(b >> 5).count("1") for a, b in pairs])
    weights = np.exp(-excitation) / np.exp(-excitation).sum()
    order = np.random.default_rng(1).choice(len(pairs), size=len(pairs), replace=False, p=weights)
    bag, seen = [], set()
    chain = sampler.make_pyci_diagonalizer(path, 10, total_spin=0)
    for k in (30, 100, 300, 1000):
        for a, b in (pairs[i] for i in order[:k]):
            occ = ab_bitstrings_to_spinorb(a, b, 10)
            for partner in check_and_enrich_ucsf([[occ], [int("".join(map(str, occ)), 2)], np.array([1.0])]):
                if partner[1][0] not in seen:
                    seen.add(partner[1][0])
                    bag.append(partner)
        warm, _ = chain(list(bag), tol=1e-8)
        cold, _ = sampler.make_pyci_diagonalizer(path, 10, total_spin=0)(list(bag), tol=1e-12)
        assert warm == pytest.approx(cold, abs=1e-6), len(bag)


def _symmetry_blocks(op, s2, floor=1e-12):
    """Connected components of H's couplings above ``floor`` (and of S^2's): the symmetry blocks of symmetry-adapted orbitals."""
    from scipy import sparse
    from scipy.sparse.csgraph import connected_components
    pattern = sparse.csr_matrix(((np.abs(np.asarray(op.data())) > floor).astype(np.int8), np.array(op.indices(), copy=True),
                                 np.array(op.indptr(), copy=True)), shape=op.shape)
    pattern.eliminate_zeros()
    return connected_components(pattern + (sparse.csr_matrix(s2) != 0).astype(np.int8), directed=False)


@pytest.fixture(scope="module")
def n2_10o_full_ci():
    import pyci
    path = os.path.join(_ROOT, "hamiltonians", "N2_at_different_stretch_distances", "10o",
                        "minimal_examples_no_cheating_orbenes", "n2_1_10_ccpvdz_10o10e_FCIDUMP")
    if not os.path.exists(path):
        pytest.skip("N2 10o FCIDUMP not present")
    ham = pyci.hamiltonian(path)
    wfn = pyci.fullci_wfn(ham.nbasis, 5, 5)
    wfn.add_all_dets()
    op = pyci.sparse_op(ham, wfn)
    dets = wfn.to_det_array()
    s2 = sampler.spin_squared_matrix(dets[:, 0, 0], dets[:, 1, 0], wfn.nbasis)
    return dict(ham=ham, wfn=wfn, op=op, s2=s2, labels=_symmetry_blocks(op, s2)[1])


@pytest.mark.long
def test_a_warm_start_in_another_symmetry_block_still_gives_the_lowest_singlet(n2_10o_full_ci):
    """N2 (10e,10o) at 1.10 A keeps 4 exact symmetry blocks. A warm start with no weight in the ground state's block must
    still give the lowest singlet (a Krylov solve never leaves the blocks its start touches)."""
    d = n2_10o_full_ci
    assert _symmetry_blocks(d["op"], d["s2"])[0] == 4
    cold_energy, cold = sampler.singlet_ground_state(d["op"], d["wfn"], d["ham"].ecore, tol=1e-10)
    other = np.flatnonzero(d["labels"] != d["labels"][np.argmax(np.abs(cold))])
    trap = np.zeros(len(d["wfn"]))
    trap[other] = np.random.default_rng(3).standard_normal(len(other))
    warm_energy, _ = sampler.singlet_ground_state(d["op"], d["wfn"], d["ham"].ecore, tol=1e-10, c0=trap)
    assert warm_energy == pytest.approx(cold_energy, abs=1e-8)


# --- Spin-adapted allocation scores


def _decimal_spin_adapted_allocation_scorers(occ):
    return int("".join(str(int(x)) for x in occ), 2)


@pytest.fixture(scope="module")
def h6(tmp_path_factory):
    import pyci

    z = np.concatenate([[0.0], np.cumsum([1.9, 2.0, 1.85, 2.05, 1.95])])     # unequal: no symmetry zeros by accident
    mol = gto.M(atom="; ".join(f"H 0 0 {x}" for x in z), basis="sto-3g", unit="angstrom", verbose=0)
    mf = scf.RHF(mol).run()
    n = mol.nao
    path = str(tmp_path_factory.mktemp("h6") / "h6_chain")
    tools.fcidump.from_integrals(path, mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff, ao2mo.kernel(mol, mf.mo_coeff), n, n,
                                 nuc=mf.energy_nuc(), ms=0)
    occs = []
    for a in itertools.combinations(range(n), n // 2):
        for b in itertools.combinations(range(n), n // 2):
            occ = np.zeros(2 * n, dtype=int)
            occ[[2 * i for i in a]] = 1
            occ[[2 * i + 1 for i in b]] = 1
            occs.append(occ)
    occs = np.array(occs)
    ham = pyci.hamiltonian(path)
    wfn = pyci.fullci_wfn(ham.nbasis, n // 2, n // 2)
    for occ in occs:
        wfn.add_det(list(sampler._spinorb_to_ab(occ)))
    op = pyci.sparse_op(ham, wfn, symmetric=False)
    phase = sampler.pyci_to_interleaved_phase(occs)
    H = phase[:, None] * sp.csr_matrix((op.data(), op.indices(), op.indptr()), shape=op.shape).toarray() * phase[None, :]
    H += ham.ecore * np.eye(len(occs))
    ab = [sampler._spinorb_to_ab(occ) for occ in occs]
    S2 = sampler.spin_squared_matrix([a for a, _ in ab], [b for _, b in ab], n).toarray()
    S2 = phase[:, None] * S2 * phase[None, :]
    Enuc, obt_s, tbt_s, _, _ = fcidump_to_utilcsf(tools.fcidump.read(path), mo_energy_file=None, verbose=False,
                                                  source="diag_h1")
    obt, tbt = obt_phys_spatial_to_spin(obt_s), tbt_phys_spatial_to_spin(tbt_s)
    groups = sampler.spatial_configuration_groups(occs)
    seniority = [int(np.count_nonzero(occs[g[0]][0::2] != occs[g[0]][1::2])) for g in groups]
    # a spin-complete bag with no closed shell: the all-open configuration plus random seniority-4 and -2 ones (seed 0)
    rng = np.random.default_rng(0)
    picked = ([k for k, s in enumerate(seniority) if s == 6] + [k for k, s in enumerate(seniority) if s == 4 and rng.random() < 0.25]
              + [k for k, s in enumerate(seniority) if s == 2 and rng.random() < 0.1])
    bag_rows = np.concatenate([groups[k] for k in picked])
    return dict(path=path, n=n, occs=occs, dec=np.array([_decimal_spin_adapted_allocation_scorers(o) for o in occs]), H=H, S2=S2, Enuc=Enuc, obt=obt,
                tbt=tbt, h2=ao2mo.restore(1, ao2mo.kernel(mol, mf.mo_coeff), n), groups=groups, seniority=seniority,
                picked=picked, bag_rows=bag_rows)


def _bag(sys_, rows):
    return [[[sys_["occs"][i]], [int(sys_["dec"][i])], np.array([1.0])] for i in rows]


def _lowest_singlet(sys_, rows):
    H, S2 = sys_["H"][np.ix_(rows, rows)], sys_["S2"][np.ix_(rows, rows)]
    vec = np.linalg.eigh(H + S2)[1][:, 0]
    assert abs(vec @ S2 @ vec) < 1e-8
    return float(vec @ H @ vec), vec


def _state_spin_adapted_allocation_scorers(sys_, rows, amplitudes=None):
    amplitudes = np.ones(len(rows)) if amplitudes is None else np.asarray(amplitudes, dtype=float)
    amplitudes = amplitudes / np.linalg.norm(amplitudes)
    return [[sys_["occs"][i] for i in rows], [int(sys_["dec"][i]) for i in rows], amplitudes]


def _snapshot(uid, state):
    probs = np.asarray(state[2]) ** 2
    return sampler.StateSnapshot(uid=uid, state=state, seen_indices=set(), unseen_probs={}, samples_drawn=0, prior_weight=1.0,
                                 probabilities=probs, det_arrays=state[0], det_decimals=list(state[1]))


@pytest.fixture(scope="module")
def targeted(h6):
    bag = _bag(h6, h6["bag_rows"])
    E0, vec = sampler.make_pyci_diagonalizer(h6["path"], h6["n"], total_spin=0)(bag, tol=1e-12)
    ctx = sampler.GlobalContext(all_discovered_sds=bag, all_discovered_decimals={sd[1][0] for sd in bag}, round_number=1,
                                total_rounds=3, ground_state_energy=E0, ground_state_vector=vec, extra={})
    args = sampler.ReoptScorerArgs(Enuc=h6["Enuc"], obt=h6["obt"], tbt=h6["tbt"], fcidump_path=h6["path"], nelec=h6["n"],
                                   diagonalize_fn=lambda *a, **k: None, explicit_access_to_qsense_amplitudes=False)
    psi = sampler.pyci_to_interleaved_phase(h6["occs"][h6["bag_rows"]]) * vec     # psi_0 in the interleaved convention
    return dict(bag=bag, E0=E0, vec=vec, psi=psi, ctx=ctx, args=args)


def _independent_D(h6, targeted, rows):
    r = h6["H"][np.ix_(rows, h6["bag_rows"])] @ targeted["psi"]
    v2 = float(r @ r)
    gap = float(r @ h6["H"][np.ix_(rows, rows)] @ r) / v2 - targeted["E0"] if v2 > 0 else np.inf
    return r, v2, gap, (0.5 * (np.sqrt(gap * gap + 4 * v2) - gap) if v2 >= sampler.COUPLING2_FLOOR else 0.0)


def test_two_open_shells_split_by_twice_the_exchange_integral(h6):
    k = next(k for k, s in enumerate(h6["seniority"]) if s == 2)
    rows = h6["groups"][k]
    occ = h6["occs"][rows[0]]
    i, j = np.nonzero(occ[0::2] != occ[1::2])[0]
    K = h6["h2"][i, j, j, i]
    [(_, block)] = sampler.configuration_hamiltonian_blocks([h6["occs"][r] for r in rows], h6["path"], h6["n"])
    h_dd = block[0, 0]
    assert block[1, 1] == pytest.approx(h_dd) and abs(block[0, 1]) == pytest.approx(K, abs=1e-12)
    values, vectors = np.linalg.eigh(block)
    s2 = h6["S2"][np.ix_(rows, rows)]
    spins = [vectors[:, m] @ s2 @ vectors[:, m] for m in range(2)]
    assert values == pytest.approx([h_dd - K, h_dd + K]) and spins == pytest.approx([2.0, 0.0], abs=1e-12)   # triplet low


def test_en_config_scores_are_the_formula_never_negative_and_bounded_by_the_exact_drop(h6, targeted):
    out = [k for k in range(len(h6["groups"])) if k not in h6["picked"]]
    states = {f"P{k}": _state_spin_adapted_allocation_scorers(h6, h6["groups"][k]) for k in out}
    ctx = targeted["ctx"]
    ctx.extra = {"active_states": states}                               # the batched path, as adaptive_sample provides it
    batched = sampler.make_en_config_scorer(targeted["args"])
    single = sampler.make_en_config_scorer(targeted["args"])
    artifacts = genuine = 0
    for k in out:
        rows = h6["groups"][k]
        score = batched(_snapshot(f"P{k}", states[f"P{k}"]), ctx)
        r, v2, gap, expected = _independent_D(h6, targeted, rows)
        assert score == pytest.approx(expected, abs=1e-10) and score >= 0
        exact_drop = targeted["E0"] - _lowest_singlet(h6, np.concatenate([h6["bag_rows"], rows]))[0]
        assert score <= exact_drop + 1e-9
        if v2 >= sampler.COUPLING2_FLOOR:
            below = np.diag(h6["H"])[rows] < targeted["E0"]
            artifacts += int(gap >= 0 and below.any())
            genuine += int(gap < 0)
    ctx.extra = {}
    for k in out[:20]:                                                  # the one-state path gives the same scores
        assert single(_snapshot(f"P{k}", states[f"P{k}"]), ctx) == pytest.approx(
            batched.diagnostics[out.index(k)]["score"], abs=1e-12)
    assert artifacts > 0 and genuine > 0                                # the test covers both kinds of negative denominator


# --- S^2 of sparse states


@pytest.mark.parametrize('nelec', [(2,2),(3,1),(1,0)])
def test_sparse_spin_matches_pyscf(nelec):
    wfn=pyci.fullci_wfn(4,*nelec)
    wfn.add_all_dets()
    rng=np.random.default_rng(19)
    coeffs=rng.normal(size=len(wfn))
    coeffs[::3]=0  # an incomplete sampled subspace
    coeffs/=np.linalg.norm(coeffs)
    ci=np.zeros(tuple(cistring.num_strings(4,n) for n in nelec))
    for det,c in zip(wfn.to_det_array(),coeffs):
        ci[cistring.str2addr(4,nelec[0],int(det[0,0])),cistring.str2addr(4,nelec[1],int(det[1,0]))]=c
    assert pyci_spin_square(wfn,coeffs)==pytest.approx(spin_op.spin_square(ci,4,nelec)[0],abs=1e-12)
