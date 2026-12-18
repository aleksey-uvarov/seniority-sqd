"""Spin-targeted solves (--enforce_spin_symmetry, main.TOTAL_SPIN; the adaptive rounds' and the final one): S^2 over a spin-complete bag agrees
with pyscf's spin_square, and the diagonalizer returns the lowest singlet of the bag where its lowest root is not a singlet
(dense and ARPACK paths), checked against every exact eigenpair of the bag."""
import itertools
import os
import sys

import numpy as np
import pytest

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from pyscf import ao2mo, gto, scf, tools  # noqa: E402

import utils_sample_reallocation_optimized as sampler  # noqa: E402
from main import ab_bitstrings_to_spinorb, compute_spin_expectation  # noqa: E402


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


def test_only_singlets_are_implemented_and_the_flag_needs_spin_complete_sets(monkeypatch):
    import main

    def validate(*extra):
        main.validate_arguments(main.make_parser().parse_args(["x", "0", "9", "0", "9", "--enforce_spin_symmetry", *extra]))

    with pytest.raises(NotImplementedError, match="singlets only"):
        sampler.make_pyci_diagonalizer("unused", 4, total_spin=1)
    adaptive = ("--adaptive_sampling", "--adaptive_sampling_scorer", "en")
    with pytest.raises(ValueError, match="needs --enrich_samples"):
        validate()
    validate("--enrich_samples")                                       # no rounds: the final solve only
    validate("--sample_only", "--sample_output", "s.txt", *adaptive, "--enrich_between_rounds")    # no final solve here
    with pytest.raises(ValueError, match="needs --enrich_between_rounds"):
        validate("--enrich_samples", *adaptive)
    validate("--enrich_samples", "--enrich_between_rounds", *adaptive)
    validate("--enrich_samples", "--read_only", "--read_from", "s.txt", *adaptive)          # a read-only call runs no rounds
    with pytest.raises(ValueError, match="refused with en_bandit_block"):
        validate("--enrich_samples", "--enrich_between_rounds", "--adaptive_sampling", "--adaptive_sampling_scorer", "en_bandit_block")
    with pytest.raises(NotImplementedError, match="split_spins"):
        validate("--enrich_samples", "--split_spins")
    monkeypatch.setattr(main, "TOTAL_SPIN", 1)
    with pytest.raises(NotImplementedError, match="only singlets"):
        validate("--enrich_samples")


def test_round_file_names_carry_the_spin_targeting():
    from sqdlab.layout import parse_round_file
    stem = "round_history_mol_csf0-9_ucsf0-9_sen6_shots10000_uniform_adaptive_scoreren_expl0.0_adapt1.0_rounds3_tol1e-08_enrichrounds{}.csv"
    assert parse_round_file(stem.format("_spinS0"))["enforce_spin_symmetry"] is True
    assert parse_round_file(stem.format(""))["enforce_spin_symmetry"] is False


@pytest.mark.parametrize("adaptive", [True, False])
def test_main_runs_spin_targeted_solves_end_to_end(tmp_path, adaptive):
    import glob
    import re
    import subprocess

    import pandas as pd

    bench_h4 = os.path.join(_ROOT, "benchmark_parallelizations", "bench_h4.fcidump")
    if not os.path.exists(bench_h4):
        pytest.skip("H4 benchmark FCIDUMP not present")
    rounds = ["--adaptive_sampling", "--adaptive_sampling_scorer", "en", "--adaptive_n_rounds", "3", "--export_round_history",
              "--enrich_between_rounds"] if adaptive else []
    result = subprocess.run(
        [sys.executable, "main.py", bench_h4, "0", "3", "0", "3", "--max_seniority", "4", "--shots", "600", "--seed", "3",
         "--per_state_seeding", "--pair_amplitude_source", "mp2", "--orbene_source", "diag_h1", "--nparal", "1", *rounds,
         "--enrich_samples", "--enforce_spin_symmetry", "--cache_dir", str(tmp_path / "cache"), "--output_dir", str(tmp_path)],
        cwd=_ROOT, capture_output=True, text=True, timeout=300)
    assert result.returncode == 0, result.stderr[-3000:]
    [spin] = re.findall(r"\[SPIN\] <S\^2>=(\S+) .*\(enforced S=0\)", result.stderr)
    assert abs(float(spin)) < 1e-6
    if adaptive:
        assert "diag hiccup" not in result.stdout
        [summary_file] = glob.glob(str(tmp_path / "round_summary_*.csv"))
        assert "_enrichrounds_spinS0" in summary_file
        assert pd.read_csv(summary_file).E0.notna().all()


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


def test_the_rotation_re_solve_returns_the_lowest_singlet(tmp_path_factory):
    import pyci

    from orbital_rotation_utils import load_spatial_integrals_from_fcidump, rediag_in_rotated_frame

    path = _chain(tmp_path_factory, 6, 2.0)
    dets = _bitstrings(6, 3, 3, min_open_shells=2)
    ham = pyci.hamiltonian(path)
    wfn = pyci.fullci_wfn(ham.nbasis, 3, 3)
    for a, b in dets:
        wfn.add_det([a, b])
    singlet, _ = sampler.singlet_ground_state(pyci.sparse_op(ham, wfn), wfn, ham.ecore, tol=1e-12)
    Enuc, obt, tbt = load_spatial_integrals_from_fcidump(path)
    plain = rediag_in_rotated_frame(obt, tbt, Enuc, wfn, tol=1e-12)[0]
    enforced, coeffs, _, wfn_rot = rediag_in_rotated_frame(obt, tbt, Enuc, wfn, tol=1e-12, total_spin=0)
    occupations = [ab_bitstrings_to_spinorb(int(a), int(b), 6) for a, b in wfn_rot.to_det_array()[:, :, 0]]
    assert plain < singlet - 1e-3 and enforced == pytest.approx(singlet, abs=1e-8)
    assert compute_spin_expectation(occupations, coeffs, 6, 3, 3)[0] == pytest.approx(0, abs=1e-8)


def test_the_sweep_forwards_the_flag_for_every_method_and_checks_its_rules(monkeypatch):
    sys.path.insert(0, os.path.join(_ROOT, "experiments"))
    import parameter_sweep_naive_grid_search as sw
    from pathlib import Path

    bench_h4 = os.path.join(_ROOT, "benchmark_parallelizations", "bench_h4.fcidump")
    if not os.path.exists(bench_h4):
        pytest.skip("H4 benchmark FCIDUMP not present")
    ranges = {'csf_active_space': [(0, 3)], 'lowest_mo_ucsf': [0], 'highest_mo_ucsf': [3], 'max_seniority': [4], 'shots': [100],
              'mp2_ampld_thrsh': [1e-2], 'no_pairs': [False], 'enrich_samples': [True], 'enforce_spin_symmetry': [False, True],
              'avo': [False], 'pair_amplitude_source': ['mp2'], 'split_spins': [False], 'seed': [1], 'nparal': [1],
              'allocation_mode': [('uniform',)], 'adaptive_sampling': [False]}
    configs = sw.generate_parameter_grid(Path(bench_h4), ranges)
    assert sorted(bool(c.get('enforce_spin_symmetry')) for c in configs) == [False, True]
    commands = []

    class _Result:
        returncode = 0
        stdout = "Generated 1 CSFs\n1\n-1.0\n"
        stderr = ""

    monkeypatch.setattr(sw.subprocess, "run", lambda cmd, **kwargs: commands.append(cmd) or _Result())
    for config in configs:
        sw.run_single_experiment(dict(config))
    assert sorted("--enforce_spin_symmetry" in cmd for cmd in commands) == [False, True]
    enforced = next(c for c in configs if c.get('enforce_spin_symmetry'))
    assert sw.validate_config(enforced, 4, 4)
    assert not sw.validate_config(dict(enforced, enrich_samples=False), 4, 4)
    assert not sw.validate_config(dict(enforced, split_spins=True), 4, 4)
    assert not sw.validate_config(dict(enforced, adaptive_sampling=True, adaptive_sampling_scorer='en'), 4, 4)
    assert not sw.validate_config(dict(enforced, adaptive_sampling=True, enrich_between_rounds=True,
                                       adaptive_sampling_scorer='en_bandit_block'), 4, 4)


def test_the_warm_started_singlet_chain_matches_cold_solves(tmp_path_factory):
    """Growing a spin-complete bag through one diagonalizer warm-starts ARPACK from the previous singlet; a start of
    another spatial symmetry has no overlap with the new ground state, so without the start perturbation the chain
    converged to an excited singlet (H8 at 1.6 A: 0.196 Ha above, review 2026-10-15)."""
    from utilcsf import check_and_enrich_ucsf

    path = _chain(tmp_path_factory, 8, 1.6)
    strings = [sum(1 << p for p in c) for c in itertools.combinations(range(8), 4)]
    pairs = [(a, b) for a in strings for b in strings]
    np.random.default_rng(0).shuffle(pairs)
    bag, seen = [], set()
    chain = sampler.make_pyci_diagonalizer(path, 8, total_spin=0)
    for k in (60, 200, 600, 1500):
        for a, b in pairs[:k]:
            occ = ab_bitstrings_to_spinorb(a, b, 8)
            for partner in check_and_enrich_ucsf([[occ], [int("".join(map(str, occ)), 2)], np.array([1.0])]):
                if partner[1][0] not in seen:
                    seen.add(partner[1][0])
                    bag.append(partner)
        warm, _ = chain(list(bag), tol=1e-10)
        cold, _ = sampler.make_pyci_diagonalizer(path, 8, total_spin=0)(list(bag), tol=1e-10)
        assert warm == pytest.approx(cold, abs=1e-7), len(bag)
    assert len(bag) > sampler.DENSE_SPIN_SOLVE_MAX_DETS


def test_the_rotation_with_singlet_re_solves_keeps_its_variational_guarantee(tmp_path_factory, tmp_path):
    import pyci

    from orbital_rotation_utils import load_spatial_integrals_from_fcidump, run_rotation_and_report

    path = _chain(tmp_path_factory, 6, 2.5)
    dets = _bitstrings(6, 3, 3, min_open_shells=4)                     # lowest root not a singlet; rotation moves it
    ham = pyci.hamiltonian(path)
    wfn = pyci.fullci_wfn(ham.nbasis, 3, 3)
    for a, b in dets:
        wfn.add_det([a, b])
    energy, coeffs = sampler.ground_state(pyci.sparse_op(ham, wfn), wfn, ham.ecore, tol=1e-12, total_spin=0)
    Enuc, obt, tbt = load_spatial_integrals_from_fcidump(path)
    result = run_rotation_and_report(obt, tbt, Enuc, wfn, coeffs, energy, gradient_method="fd", max_macro=3,
                                     output_dir=str(tmp_path), filename_tag="t", eigensolver_tol=1e-12, total_spin=0)
    assert result["E_final"] < energy - 1e-4 and abs(result["S2_after"]) < 1e-8


def test_from_samples_cells_conflicting_with_the_flag_are_found():
    sys.path.insert(0, os.path.join(_ROOT, "experiments"))
    import parameter_sweep_naive_grid_search as sw

    sample = dict(enforce_spin_symmetry=True, adaptive_sampling=True, adaptive_sampling_scorer="en", read_from="s.txt")
    assert sw.enforce_spin_symmetry_conflict(dict(sample, enrich_samples=True)) is None          # no rounds re-run
    assert "enrich_samples" in sw.enforce_spin_symmetry_conflict(dict(sample, enrich_samples=False))
    assert "split_spins" in sw.enforce_spin_symmetry_conflict(dict(sample, enrich_samples=True, split_spins=True))
    assert sw.enforce_spin_symmetry_conflict(dict(sample, enforce_spin_symmetry=False, enrich_samples=False)) is None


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


@pytest.mark.parametrize("coupling", [1e-9, 3e-8, 1e-7])
def test_weak_couplings_between_symmetry_blocks_do_not_trap_a_warm_start(n2_10o_full_ci, coupling):
    """The same Hamiltonian with spin-symmetric couplings of ``coupling`` Ha added between its symmetry blocks, below and above
    the 1e-8 solve tolerance (ARPACK's tolerance is relative, ~tol x 30 Ha here). Started from the lowest singlet of a block
    that is not the ground state's, the solve must return the lowest singlet."""
    from scipy import sparse
    from scipy.sparse.linalg import eigsh
    d = n2_10o_full_ci
    wfn, s2, labels = d["wfn"], d["s2"], d["labels"]
    lower = sparse.csr_matrix((d["op"].data(), d["op"].indices(), d["op"].indptr()), shape=d["op"].shape)
    full = (lower + sparse.tril(lower, k=-1).T).tocsr()

    def singlet_projection(k):
        v = np.zeros(len(wfn))
        v[k] = 1.0
        for spin in range(1, 6):
            v = (s2 @ v - spin * (spin + 1) * v) / (-spin * (spin + 1))
        return v / np.linalg.norm(v)

    rng = np.random.default_rng(5)
    pairs = [(i, j) for i, j in zip(rng.integers(0, len(wfn), 400), rng.integers(0, len(wfn), 400)) if labels[i] != labels[j]][:100]
    noise = sparse.csr_matrix(full.shape)
    for i, j in pairs:      # eps (|a><b| + |b><a|) between singlet projections commutes with S^2
        a, b = sparse.csr_matrix(singlet_projection(i)), sparse.csr_matrix(singlet_projection(j))
        noise = noise + coupling * (a.T @ b + b.T @ a)
    noisy = (full + noise).tocsr()

    class Operator:      # PyCI's operator interface over a fully stored matrix
        symmetric, shape = False, noisy.shape
        def data(self): return noisy.data.copy()
        def indices(self): return noisy.indices.copy()
        def indptr(self): return noisy.indptr.copy()
        def matvec(self, x): return noisy @ x

    penalized = (noisy + sampler.SPIN_PENALTY_HA * s2).tocsr()
    exact = float(eigsh(penalized, k=1, which="SA", tol=1e-12)[0][0]) + d["ham"].ecore
    ground_block = labels[np.argmax(np.abs(sampler.singlet_ground_state(d["op"], wfn, d["ham"].ecore, tol=1e-10)[1]))]
    other = np.flatnonzero(labels == (ground_block + 1) % 4)
    trap = np.zeros(len(wfn))
    trap[other] = eigsh(penalized[other][:, other], k=1, which="SA", tol=1e-10)[1][:, 0]
    energy, _ = sampler.singlet_ground_state(Operator(), wfn, d["ham"].ecore, tol=1e-8, c0=trap)
    assert energy == pytest.approx(exact, abs=1e-7)
