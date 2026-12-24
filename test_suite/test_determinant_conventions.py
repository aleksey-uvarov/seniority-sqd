"""Conventions that cross modules: the PyCI/interleaved sign gauge (ledger R-2), determinant keys
(R-17, R-35), ffsim bitstring order (R-39), the PyCI operator, PySCF's CI layout and orbital energies.

A wrong convention does not raise; it shows up as a noise floor or a wrong energy, so each is pinned here.
"""
import itertools
import os

import numpy as np
import pyci
import pytest
from pyscf import ao2mo, gto, scf, tools

import main as m
import standard_sqd
import utilcsf as u
import utils_sample_reallocation_optimized as sampler
from fcidump_orbene import fcidump_to_utilcsf, get_orbital_energies
from sqdlab import subspace_states as kernel
from utilcsf import Helm_between_SDs, obt_phys_spatial_to_spin, tbt_phys_spatial_to_spin
from utils_sample_reallocation_optimized import (
    _spinorb_to_ab,
    DIV_GUARD,
    GlobalContext,
    InterleavedDeterminantVector,
    make_en_scorer,
    make_pyci_diagonalizer,
    pyci_to_interleaved_phase,
    ReoptScorerArgs,
    StateSnapshot,
)


# --- PyCI to interleaved sign gauge (R-2)


_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


BENCH_H4 = os.path.join(_ROOT, "benchmark_parallelizations", "bench_h4.fcidump")


@pytest.fixture(scope="module")
def h4():
    if not os.path.exists(BENCH_H4):
        pytest.skip("H4 benchmark FCIDUMP not present")
    import pyci
    import main as M
    _, Enuc, obt, tbt, _, nelec, obt_spatial = M.load_molecular_data(BENCH_H4, orbene_source="diag_h1")
    ham = pyci.hamiltonian(BENCH_H4)
    wfn = pyci.fullci_wfn(ham.nbasis, nelec // 2, nelec - nelec // 2)
    wfn.add_all_dets()
    energies, vectors = pyci.sparse_op(ham, wfn).solve(n=1, tol=1e-12)
    dets = wfn.to_det_array()
    occupations = np.array([M.ab_bitstrings_to_spinorb(int(a[0]), int(b[0]), ham.nbasis) for a, b in dets], dtype=float)
    return dict(Enuc=Enuc, obt=obt, tbt=tbt, E0=float(energies[0]), psi=vectors[0], occupations=occupations)


def _energy(h4, coefficients):
    from utilcsf import Helm_between_SDs
    occ = h4["occupations"]
    H = np.array([[Helm_between_SDs(h4["Enuc"], h4["obt"], h4["tbt"], a, b, lrdm=False) for b in occ] for a in occ])
    return float(coefficients @ H @ coefficients)


def test_the_converted_vector_gives_pycis_energy_and_the_raw_one_does_not(h4):
    phases = sampler.pyci_to_interleaved_phase(h4["occupations"])
    assert (phases < 0).any() and (phases > 0).any()           # both phases occur, so the check is sensitive
    psi = InterleavedDeterminantVector.from_pyci(h4["occupations"], h4["psi"])
    assert _energy(h4, psi.coefficients) == pytest.approx(h4["E0"], abs=1e-10)
    assert abs(_energy(h4, h4["psi"]) - h4["E0"]) > 1e-4


# --- Sign gauge in the EN scorer


@pytest.fixture(scope="module")
def h4_scorer_gauge(tmp_path_factory):
    """Full determinant list of an H4 chain plus both Hamiltonian matrices:
    Hh from Helm_between_SDs (interleaved phase) and Hp from pyci."""
    # Unequal spacings so symmetry does not zero out the couplings under test.
    mol = gto.M(atom="H 0 0 0; H 0 0 1.0; H 0 0 2.1; H 0 0 3.3",
                basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run()
    norb = mf.mo_coeff.shape[1]
    h1 = mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff
    h2 = ao2mo.kernel(mol, mf.mo_coeff)
    path = str(tmp_path_factory.mktemp("h4_scorer_gauge") / "h4_gauge")
    tools.fcidump.from_integrals(path, h1, h2, norb, mol.nelectron,
                                 nuc=mf.energy_nuc(), ms=0)

    Enuc, obt_s, tbt_s, _, nelec = fcidump_to_utilcsf(
        tools.fcidump.read(path), mo_energy_file=None, verbose=False, source="diag_h1")
    obt, tbt = obt_phys_spatial_to_spin(obt_s), tbt_phys_spatial_to_spin(tbt_s)
    na = nb = nelec // 2

    sds = []
    for a in itertools.combinations(range(norb), na):
        for b in itertools.combinations(range(norb), nb):
            occ = np.zeros(2 * norb)
            occ[[2 * i for i in a]] = 1.0
            occ[[2 * i + 1 for i in b]] = 1.0
            A, B = _spinorb_to_ab(occ)
            sds.append([[occ], [(A << norb) | B], np.array([1.0])])
    occm = np.array([sd[0][0] for sd in sds])
    n = len(sds)

    Hh = np.array([[Helm_between_SDs(Enuc, obt, tbt, occm[i], occm[j], lrdm=False)
                    for j in range(n)] for i in range(n)])

    ham = pyci.hamiltonian(path)
    wfn = pyci.fullci_wfn(ham.nbasis, na, nb)
    for sd in sds:
        wfn.add_det(list(_spinorb_to_ab(sd[0][0])))
    op = pyci.sparse_op(ham, wfn)
    # get_element only returns the stored triangle: query (max, min).
    Hp = np.array([[op.get_element(max(i, j), min(i, j)) for j in range(n)]
                   for i in range(n)])
    Hp[np.diag_indices_from(Hp)] += ham.ecore

    return dict(path=path, Enuc=Enuc, obt=obt, tbt=tbt, nelec=nelec,
                sds=sds, occm=occm, Hh=Hh, Hp=Hp)


def _bag(h4_scorer_gauge, n_bag=12):
    """Indices of the n_bag heaviest FCI determinants (the bag), and the rest."""
    _, v = np.linalg.eigh(h4_scorer_gauge["Hp"])
    order = np.argsort(-np.abs(v[:, 0]))
    return order[:n_bag], order[n_bag:]


def _diagonalize_bag(h4_scorer_gauge, bag_idx):
    bag = [h4_scorer_gauge["sds"][i] for i in bag_idx]
    E0, c = make_pyci_diagonalizer(h4_scorer_gauge["path"], h4_scorer_gauge["nelec"])(bag, tol=1e-12)
    return bag, E0, np.asarray(c)


def test_phase_relates_helm_and_pyci_hamiltonians(h4_scorer_gauge):
    D = pyci_to_interleaved_phase(h4_scorer_gauge["occm"])
    Hh, Hp = h4_scorer_gauge["Hh"], h4_scorer_gauge["Hp"]
    assert np.any(D < 0) and np.any(D > 0)       # the gauge is non-trivial here
    assert not np.allclose(Hh, Hp, atol=1e-8)    # the raw matrices really differ
    np.testing.assert_allclose(Hh, D[:, None] * Hp * D[None, :], atol=1e-10)


def test_phase_fixed_pyci_vector_is_a_helm_eigenvector(h4_scorer_gauge):
    bag_idx, _ = _bag(h4_scorer_gauge)
    _, E0, c = _diagonalize_bag(h4_scorer_gauge, bag_idx)
    Hh_bag = h4_scorer_gauge["Hh"][np.ix_(bag_idx, bag_idx)]
    Dc = pyci_to_interleaved_phase(h4_scorer_gauge["occm"][bag_idx]) * c
    assert np.abs(Hh_bag @ Dc - E0 * Dc).max() < 1e-8
    # ...and the raw pyci vector is not (this is the bug the phase fixes).
    assert np.abs(Hh_bag @ c - E0 * c).max() > 1e-4


def test_en_scorer_matches_pyci_only_reference(h4_scorer_gauge):
    bag_idx, cand_idx = _bag(h4_scorer_gauge)
    bag, E0, c = _diagonalize_bag(h4_scorer_gauge, bag_idx)
    sds = h4_scorer_gauge["sds"]
    probs = np.random.default_rng(1).random(len(sds))
    probs /= probs.sum()

    snap = StateSnapshot(
        uid="s", state=None,
        seen_indices={int(sds[i][1][0]) for i in bag_idx}, unseen_probs={},
        samples_drawn=0, prior_weight=1.0, probabilities=probs,
        det_arrays=[sd[0][0] for sd in sds],
        det_decimals=[int(sd[1][0]) for sd in sds],
    )
    ctx = GlobalContext(
        all_discovered_sds=bag,
        all_discovered_decimals={int(sd[1][0]) for sd in bag},
        round_number=1, total_rounds=2,
        ground_state_energy=E0, ground_state_vector=c,
    )
    args = ReoptScorerArgs(Enuc=h4_scorer_gauge["Enuc"], obt=h4_scorer_gauge["obt"], tbt=h4_scorer_gauge["tbt"], fcidump_path=h4_scorer_gauge["path"], nelec=h4_scorer_gauge["nelec"])
    score = make_en_scorer(args)(snap, ctx)

    # Reference built from pyci's own matrix and vector only (one convention,
    # no phase helper involved).  h_coupling is squared, so its overall sign
    # per candidate does not matter.
    Hp = h4_scorer_gauge["Hp"]
    V = Hp[np.ix_(cand_idx, bag_idx)] @ c
    denom = np.diag(Hp)[cand_idx] - E0
    keep = denom >= DIV_GUARD
    ref = np.sum(probs[cand_idx][keep] * V[keep] ** 2 / denom[keep])
    assert score == pytest.approx(ref, rel=1e-8)


# --- Determinant keys (R-17, R-35)


def _interleaved_int(sd):
    return int("".join(str(int(x)) for x in sd), 2)


def _all_ms0_dets(norb, nelec_each):
    """Every determinant with nelec_each alpha and nelec_each beta electrons, interleaved."""
    dets = []
    for alpha in itertools.combinations(range(norb), nelec_each):
        for beta in itertools.combinations(range(norb), nelec_each):
            sd = np.zeros(2 * norb)
            for p in alpha:
                sd[2 * p] = 1
            for p in beta:
                sd[2 * p + 1] = 1
            dets.append(sd)
    return dets


def test_key_handles_more_than_64_spin_orbitals():
    sd = np.zeros(80)
    sd[[0, 1, 78, 79]] = 1
    assert m._sd_to_decimal(sd) == _interleaved_int(sd)


def test_read_then_enrich_dedup_keeps_every_distinct_determinant(tmp_path):
    """The read-only block of main(): the read SDs plus their enrichment, deduplicated on sd[1][0]."""
    norb = 4
    dets = _all_ms0_dets(norb, 2)
    rng = np.random.default_rng(0)
    chosen = [dets[k] for k in rng.choice(len(dets), size=len(dets) // 2, replace=False)]
    path = tmp_path / "sds.txt"
    with open(path, "w") as f:
        for sd in chosen:
            np.savetxt(f, sd.reshape(1, -1), fmt="%.1f")

    read = m.read_sds_from_file(str(path))
    assert len(read) == len(chosen)

    union = list(read)                       # keys stamped by the reader
    for sd in read:
        union.extend(u.check_and_enrich_ucsf(sd))   # keys stamped by enrichment (or the reader, for the input)
    distinct = {tuple(int(x) for x in sd[0][0]) for sd in union}
    kept = {}
    for sd in union:
        kept.setdefault(sd[1][0], sd)

    assert len(kept) == len(distinct)        # no distinct determinant merged away, no duplicate kept
    assert {tuple(int(x) for x in sd[0][0]) for sd in kept.values()} == distinct


# --- PyCI operator built in steps


@pytest.fixture(scope="module")
def h6_path(tmp_path_factory: pytest.TempPathFactory) -> str:
    mol = gto.M(atom="; ".join(f"H 0 0 {1.4 * i}" for i in range(6)), basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run()
    path = str(tmp_path_factory.mktemp("h6") / "h6_1.4")
    tools.fcidump.from_integrals(path, mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff, ao2mo.kernel(mol, mf.mo_coeff), 6, 6,
                                 nuc=mf.energy_nuc(), ms=0)
    return path


def _arrays(op) -> tuple:
    return (op.shape, op.size, np.array(op.data(), copy=True), np.array(op.indices(), copy=True),
            np.array(op.indptr(), copy=True))


def _assert_same_operator(got, expected) -> None:
    for a, b in zip(_arrays(got), _arrays(expected)):
        assert (np.array_equal(a, b) if isinstance(a, np.ndarray) else a == b)


def test_built_at_once_or_extended_in_steps_it_is_pyci_sparse_op_bit_for_bit(h6_path: str) -> None:
    ham = pyci.hamiltonian(h6_path)
    full = pyci.fullci_wfn(ham.nbasis, 3, 3)
    full.add_all_dets()
    dets = full.to_det_array()[np.random.default_rng(0).permutation(len(full))]
    wfn = pyci.fullci_wfn(ham.nbasis, 3, 3)
    op = None
    for end in (1, 37, 150, len(dets)):
        for det in dets[len(wfn):end]:
            wfn.add_det(det)
        if op is None:
            op = sampler.new_pyci_operator_without_growth_copies(ham, wfn)
        else:
            sampler.extend_pyci_operator_without_growth_copies(op, ham, wfn)
        _assert_same_operator(op, pyci.sparse_op(ham, wfn))
        _assert_same_operator(sampler.new_pyci_operator_without_growth_copies(ham, wfn), pyci.sparse_op(ham, wfn))


# --- Orbital energies


@pytest.fixture(scope="module")
def tiny_dump(tmp_path_factory):
    """H4 chain / STO-3G FCIDUMP + an mf.mo_energy sidecar."""
    mol = gto.M(atom="H 0 0 0; H 0 0 1.0; H 0 0 2.0; H 0 0 3.0",
                basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run()
    norb = mf.mo_coeff.shape[1]
    h1 = mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff
    h2 = ao2mo.kernel(mol, mf.mo_coeff)
    tmpdir = tmp_path_factory.mktemp("tiny")
    path = str(tmpdir / "h4_test")
    tools.fcidump.from_integrals(path, h1, h2, norb, mol.nelectron,
                                 nuc=mf.energy_nuc(), ms=0)
    sidecar = path + "_mo_energy.npy"
    np.save(sidecar, mf.mo_energy)
    return {"path": path, "sidecar": sidecar, "norb": norb,
            "mo_energy": mf.mo_energy.copy()}


def test_path1_sidecar_roundtrip_exact(tiny_dump):
    dump = tools.fcidump.read(tiny_dump["path"])
    orbene = get_orbital_energies(dump, mo_energy_file=tiny_dump["sidecar"], verbose=False)
    assert orbene.shape == (tiny_dump["norb"],)
    assert np.allclose(orbene, tiny_dump["mo_energy"], atol=1e-12)


def test_auto_without_sidecar_raises_instead_of_falling_back(tiny_dump):
    dump = tools.fcidump.read(tiny_dump["path"])
    with pytest.raises(ValueError, match="diag_h1 explicitly"):
        get_orbital_energies(dump, verbose=False)


@pytest.mark.parametrize("source", ["en-csf", "uniform"])
def test_pair_pool_does_not_depend_on_orbital_energies(source):
    """EN-CSF and uniform angles build their (i,a) pool with the MP2 routine but never use its
    amplitudes as angles (en-csf: supplement_en_by_mp2 off; uniform: overwritten with pi/4), and
    the pool is unpruned at mp2_thrsh=0. So a recipe may declare orbene='diag_h1' there."""
    from utilcsf import prepare_grouped_ia_pair_amplitudes
    rng = np.random.default_rng(1)
    n = 6
    tbt = rng.normal(size=(2 * n,) * 4)
    pools = []
    # ordered, unordered, and every pair degenerate (the pi/4 placeholder branch)
    for orbene in (np.sort(rng.normal(size=n)), rng.normal(size=n), np.zeros(n)):
        ampld, pairs, _ = prepare_grouped_ia_pair_amplitudes(
            source, 1, 4, 0.0, None, tbt, orbene, None, 0.0, list(range(1, 5)))
        pools.append((ampld, pairs))
    expected = sorted(map(tuple, pools[0][1]))
    assert len(expected) == 15          # holes 0-4, particles 1-5, hole < particle
    for ampld, pairs in pools:
        assert sorted(map(tuple, pairs)) == expected
        if source == "uniform":
            assert pairs == pools[0][1] and np.allclose(ampld, np.pi / 4)


# --- ffsim bitstring order (R-39)


def test_ffsim_string_is_beta_then_alpha():
    import ffsim
    norb, nelec = 3, (2, 1)  # alpha in orbitals 0, 1; beta in orbital 0
    address = int(np.argmax(abs(ffsim.hartree_fock_state(norb, nelec))))
    (string,) = ffsim.addresses_to_strings([address], norb, nelec, bitstring_type=ffsim.BitstringType.STRING)
    assert string == "001011"
    assert standard_sqd.ffsim_string_to_alpha_beta(string, norb) == (0b011, 0b001)
    assert standard_sqd.revert_and_interleave(string) == "111000"  # a0 b0 a1 b1 a2 b2


def test_alpha_beta_split_matches_ffsim_for_every_address():
    import ffsim
    norb, nelec = 4, (3, 1)
    addresses = np.arange(ffsim.dim(norb, nelec))
    strings = ffsim.addresses_to_strings(addresses, norb, nelec, bitstring_type=ffsim.BitstringType.STRING)
    alpha, beta = ffsim.addresses_to_strings(addresses, norb, nelec, concatenate=False)
    split = [standard_sqd.ffsim_string_to_alpha_beta(s, norb) for s in strings]
    assert split == [(int(a), int(b)) for a, b in zip(alpha, beta)]
    assert all(bin(a).count("1") == 3 and bin(b).count("1") == 1 for a, b in split)


# --- PyCI determinants in PySCF's CI layout


ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


BENCH_H4_sqdlab_subspace_states = os.path.join(ROOT, 'benchmark_parallelizations', 'bench_h4.fcidump')


@pytest.fixture(scope='module')
def h4_sqdlab_subspace_states():
    if not os.path.exists(BENCH_H4_sqdlab_subspace_states):
        pytest.skip('H4 benchmark FCIDUMP not present')
    import pyci
    from pyscf import fci
    from pyscf.tools import fcidump
    ham = pyci.hamiltonian(BENCH_H4_sqdlab_subspace_states)
    wfn = pyci.fullci_wfn(ham.nbasis, 2, 2)
    wfn.add_all_dets()
    energies, vectors = pyci.sparse_op(ham, wfn).solve(n=1, tol=1e-12)
    dets = wfn.to_det_array()
    data = fcidump.read(BENCH_H4_sqdlab_subspace_states, verbose=False)
    energy, civec = fci.direct_spin1.FCI().kernel(data['H1'], data['H2'], 4, (2, 2), tol=1e-12)
    return dict(alpha=dets[:, 0, 0], beta=dets[:, 1, 0], pyci=vectors[0], E=float(energies[0]), pyscf=civec.ravel(),
                E_pyscf=float(energy) + data['ECORE'], hamiltonian=kernel.FullSpaceHamiltonian.from_fcidump(BENCH_H4_sqdlab_subspace_states, (2, 2)))


def test_pyci_determinants_go_into_pyscf_layout_without_a_sign_change(h4_sqdlab_subspace_states):
    addresses = kernel.string_addresses(h4_sqdlab_subspace_states['alpha'], h4_sqdlab_subspace_states['beta'], 4, (2, 2))
    mapped = kernel.embed(h4_sqdlab_subspace_states['pyci'], addresses, h4_sqdlab_subspace_states['hamiltonian'].size)
    assert h4_sqdlab_subspace_states['E'] == pytest.approx(h4_sqdlab_subspace_states['E_pyscf'], abs=1e-10)
    sign = np.sign(np.vdot(mapped, h4_sqdlab_subspace_states['pyscf']))                 # one global sign between the two solves
    assert np.abs(mapped * sign - h4_sqdlab_subspace_states['pyscf']).max() < 1e-8       # determinant by determinant
    assert h4_sqdlab_subspace_states['hamiltonian'].energy(mapped) == pytest.approx(h4_sqdlab_subspace_states['E'], abs=1e-10)
    assert kernel.fidelity(mapped, h4_sqdlab_subspace_states['pyscf']) == pytest.approx(1.0, abs=1e-12)
