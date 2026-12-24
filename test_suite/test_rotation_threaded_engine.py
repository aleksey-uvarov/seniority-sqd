"""main.py --rotation_engine threaded (rotation_threaded_ci.py) against PyCI: the same couplings, matrix elements, RDMs, <S^2>
and lowest singlet over one determinant set, and the same rotation cycle by cycle.

Exact quantities (RDMs, dense solves) agree to rounding. ARPACK solves agree to the eigensolver tolerance; an unconverged
rotation carries that noise forward, so the cycles are compared at test_rotation_resume.py's bounds (1e-8 Ha, U 1e-5)."""
import glob
import os
import subprocess
import sys

import numpy as np
import pyci
import pytest

pytest.importorskip("numba")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import rotation_threaded_ci as threaded
from orbital_rotation_utils import (extract_rdms_from_pyci, load_spatial_integrals_from_fcidump, micro_casscf, new_threaded_ci,
                                    pyci_spin_square, rediag_in_rotated_frame, rotate_spatial_integrals)
from rotation_stderr_format import parse_rotation_info_from_stderr
from utils_sample_reallocation_optimized import DENSE_SPIN_SOLVE_MAX_DETS, SpinTargetingError

N2 = os.path.join(ROOT, "hamiltonians", "N2_at_different_stretch_distances", "10o", "minimal_examples",
                  "n2_1_50_ccpvdz_10o10e_FCIDUMP")
ENV = {**os.environ, "OMP_NUM_THREADS": "4", "OPENBLAS_NUM_THREADS": "4", "MKL_NUM_THREADS": "4", "NUMBA_NUM_THREADS": "4"}


def closed_set(n_patterns, seed=3, nbasis=10, n=5):
    """The reference and ``n_patterns`` random (doubly occupied, open) patterns with every M_s = 0 spin assignment of the
    open orbitals: a scattered set closed under S^2, in a shuffled order."""
    from itertools import combinations
    rng = np.random.default_rng(seed)
    dets = {((1 << n) - 1, (1 << n) - 1)}
    for _ in range(n_patterns):
        pairs = int(rng.integers(0, 3))
        orbitals = rng.permutation(8)[:n + pairs]          # among the 8 lowest, so that patterns couple
        closed, opened = orbitals[:n - pairs], [int(o) for o in orbitals[n - pairs:]]
        core = sum(1 << int(o) for o in closed)
        for up in combinations(opened, pairs):
            dets.add((core | sum(1 << o for o in up), core | sum(1 << o for o in opened if o not in up)))
    dets = sorted(dets)
    wfn = pyci.fullci_wfn(nbasis, n, n)
    for i in rng.permutation(len(dets)):
        wfn.add_det(np.array([[dets[i][0]], [dets[i][1]]], dtype=np.uint64))
    return wfn


@pytest.fixture(scope="module")
def integrals():
    return load_spatial_integrals_from_fcidump(N2)


@pytest.fixture(scope="module", params=["dense", "arpack"])
def wfn(request):
    wfn = closed_set({"dense": 30, "arpack": 500}[request.param])
    assert (len(wfn) < DENSE_SPIN_SOLVE_MAX_DETS) == (request.param == "dense")
    return wfn


def rotated(integrals, seed=1):
    Enuc, obt, tbt = integrals
    U = np.linalg.qr(np.random.default_rng(seed).standard_normal(obt.shape))[0]
    return Enuc, *rotate_spatial_integrals(U, obt, tbt)


def test_operator_rdms_and_spin_equal_pycis_in_rotated_orbitals(integrals, wfn):
    Enuc, obt, tbt = rotated(integrals)
    two_mo = np.ascontiguousarray(2.0 * tbt.transpose(0, 1, 3, 2))
    op = pyci.sparse_op(pyci.hamiltonian(Enuc, np.ascontiguousarray(obt), two_mo), wfn)
    engine = threaded.ThreadedCI(wfn, 0)
    p, n = engine.pattern, len(wfn)
    h, A = threaded.spin_orbital_operator(obt, two_mo)
    vals = np.empty(p.nnz)
    threaded.values_compact(p.keys, p.indptr, p.indices, *threaded.compact_tables(h, A, wfn.nbasis), wfn.nbasis, vals)
    x, y = np.random.default_rng(2).standard_normal(n), np.empty(n)      # not a singlet: <S^2> and RDMs of any vector
    threaded.sigma_stored(p.indptr, p.indices, vals, threaded.diagonal(p.keys, h, A), p.blocks(),
                          np.full((threaded.N_BLOCKS, n), np.nan), x, y)          # stale scratch must not matter
    np.testing.assert_allclose(y, op.matvec(x), rtol=0, atol=1e-11)
    x /= np.linalg.norm(x)
    for ours, reference in zip(engine.rdms_interleaved(x), extract_rdms_from_pyci(wfn, x)):
        np.testing.assert_allclose(ours, reference, rtol=0, atol=1e-13)
    assert engine.spin_square(x) == pytest.approx(pyci_spin_square(wfn, x), abs=1e-12)


def test_the_pattern_is_pycis_lower_triangle_and_the_blocks_cover_every_row(integrals, wfn):
    Enuc, obt, tbt = integrals
    p = threaded.ThreadedCI(wfn, 0).pattern
    op = pyci.sparse_op(pyci.hamiltonian(N2), wfn)
    assert p.nnz == op.size - len(wfn)                  # PyCI stores the diagonal with its triangle
    assert all(np.all(p.indices[p.indptr[i]:p.indptr[i + 1]] < i) for i in range(len(wfn)))
    bounds = p.blocks()
    assert bounds[0] == 0 and bounds[-1] == len(wfn) and np.all(np.diff(bounds) >= 0) and len(bounds) == threaded.N_BLOCKS + 1


def test_results_do_not_depend_on_the_thread_count(integrals, wfn):
    import numba
    Enuc, obt, tbt = integrals
    before, results = numba.get_num_threads(), []
    engine = threaded.ThreadedCI(wfn, 0)
    try:
        for threads in (1, min(3, before)):
            numba.set_num_threads(threads)
            e, c = engine.solve(obt, 2.0 * tbt.transpose(0, 1, 3, 2), Enuc, 1e-8)
            engine._vector = None                       # RDMs again at this thread count
            results.append((np.array(e), c, *engine.rdms_interleaved(c)))
    finally:
        numba.set_num_threads(before)
    for one, several in zip(*results):
        np.testing.assert_array_equal(one, several)


def test_the_solve_finds_pycis_singlet(integrals, wfn):
    Enuc, obt, tbt = rotated(integrals)
    e_ref, c_ref, _, wfn_ref = rediag_in_rotated_frame(obt, tbt, Enuc, wfn, tol=1e-10, total_spin=0)
    e, c, _, same = rediag_in_rotated_frame(obt, tbt, Enuc, wfn, tol=1e-10, total_spin=0, threaded_ci=new_threaded_ci(wfn, 0))
    assert same is wfn and e == pytest.approx(e_ref, abs=1e-10)
    where = {d.tobytes(): i for i, d in enumerate(wfn_ref.to_det_array())}
    order = [where[d.tobytes()] for d in wfn.to_det_array()]              # PyCI's copy lists the determinants in another order
    assert abs(c @ c_ref[order]) == pytest.approx(1.0, abs=1e-9)


def test_the_rotation_agrees_cycle_by_cycle(integrals, wfn):
    Enuc, obt, tbt = integrals
    e0, c0, _, wfn0 = rediag_in_rotated_frame(obt, tbt, Enuc, wfn, tol=1e-8, total_spin=0)
    run = dict(gradient_method="analytical", max_macro=5, eigensolver_tol=1e-8, total_spin=0, verbose=False)
    reference = micro_casscf(obt, tbt, Enuc, wfn0, c0, **run)
    ours = micro_casscf(obt, tbt, Enuc, wfn0, c0, threaded_ci=new_threaded_ci(wfn0, 0), **run)
    assert reference["E_final"] < e0 - 1e-4 and ours["n_macro"] == reference["n_macro"]
    np.testing.assert_allclose(ours["energy_history"], reference["energy_history"], rtol=0, atol=1e-8)
    np.testing.assert_allclose(ours["orbital_rotation"], reference["orbital_rotation"], rtol=0, atol=1e-5)


def test_without_a_spin_target_it_finds_pycis_lowest_root_on_a_set_not_closed_under_spin(integrals, wfn):
    Enuc, obt, tbt = rotated(integrals)
    part = pyci.fullci_wfn(wfn.nbasis, wfn.nocc_up, wfn.nocc_dn)
    for det in wfn.to_det_array()[::2]:
        part.add_det(det)
    with pytest.raises(SpinTargetingError, match="not closed"):
        new_threaded_ci(part, 0)
    engine = new_threaded_ci(part, None)
    e_ref, c_ref, _, wfn_ref = rediag_in_rotated_frame(obt, tbt, Enuc, part, tol=1e-10)
    e, c, _, _ = rediag_in_rotated_frame(obt, tbt, Enuc, part, tol=1e-10, threaded_ci=engine)
    assert e == pytest.approx(e_ref, abs=1e-9)
    assert engine.spin_square(c) == pytest.approx(pyci_spin_square(part, c), abs=1e-10)


@pytest.mark.long
def test_the_jobs_thread_count_is_used_when_numbas_is_not_set():
    code = "import rotation_threaded_ci as t, numba; t.use_the_jobs_thread_count(); print(numba.get_num_threads())"
    base = {k: v for k, v in os.environ.items() if not k.endswith("_NUM_THREADS")}
    for given, threads in ((dict(OMP_NUM_THREADS="2"), 2), (dict(OMP_NUM_THREADS="2", PYCI_NUM_THREADS="3"), 3),
                           (dict(OMP_NUM_THREADS="2", NUMBA_NUM_THREADS="4"), 4)):
        out = subprocess.run([sys.executable, "-c", code], cwd=ROOT, env={**base, **given}, capture_output=True, text=True)
        assert out.stdout.split() == [str(threads)], out.stderr[-1000:]


def test_refusals():
    wfn = pyci.fullci_wfn(4, 2, 2)
    wfn.add_det(np.array([[0b0011], [0b0101]], dtype=np.uint64))          # an open-shell determinant without its spin partner
    with pytest.raises(SpinTargetingError, match="not closed"):
        new_threaded_ci(wfn, 0)
    with pytest.raises(NotImplementedError, match="singlets only"):
        new_threaded_ci(wfn, 2)
    with pytest.raises(SpinTargetingError, match="no singlet"):
        new_threaded_ci(pyci.fullci_wfn(4, 2, 1), 0)
    with pytest.raises(ValueError, match="nbasis"):
        threaded.keys_from_det_array(np.zeros((1, 2, 1), dtype=np.uint64), 32)


def _main(*args, check=True):
    result = subprocess.run([sys.executable, "main.py", N2, "0", "9", "0", "9", "--max_seniority", "4", "--seed", "5",
                             "--no_pairs", "--orbene_source", "diag_h1", "--nparal", "1", *map(str, args)],
                            cwd=ROOT, env=ENV, capture_output=True, text=True, timeout=600)
    if check:
        assert result.returncode == 0, result.stderr[-3000:]
    return result


@pytest.mark.long
def test_main_runs_it_and_each_engine_resumes_the_others_checkpoint(tmp_path):
    samples = tmp_path / "sampled_sds_n2.txt"
    _main("--shots", 300, "--sample_only", "--sample_output", samples)

    def rotate(name, engine, cycles, *extra):
        out = tmp_path / name
        out.mkdir()
        result = _main("--read_only", "--read_from", samples, "--enrich_samples", "--enforce_spin_symmetry", "--eigensolver_tol",
                       "1e-8", "--rotate_orbitals", "--rotation_gradient_method", "analytical", "--rotation_max_macro", cycles,
                       "--export_subspace_ground_states", "--rotation_output_dir", out, "--output_dir", out,
                       "--rotation_checkpoint", out / "checkpoint.npz", *(("--rotation_engine", engine) if engine else ()), *extra)
        [state] = glob.glob(str(out / "final_state_*.npz"))
        return result, np.load(out / "checkpoint.npz"), np.load(state), out / "checkpoint.npz"

    pyci_run = rotate("pyci", "pyci", 6)
    threaded_run = rotate("threaded", None, 6)                 # the default
    pyci_first, threaded_first = rotate("pyci_first", "pyci", 3), rotate("threaded_first", "threaded", 3)
    resumed = [rotate("resumed_threaded", "threaded", 6, "--rotation_resume_from", pyci_first[3]),
               rotate("resumed_pyci", "pyci", 6, "--rotation_resume_from", threaded_first[3])]
    for _, checkpoint, state, _ in (threaded_run, *resumed):
        np.testing.assert_allclose(checkpoint["energy_history"], pyci_run[1]["energy_history"], rtol=0, atol=1e-8)
        np.testing.assert_allclose(checkpoint["orbital_rotation"], pyci_run[1]["orbital_rotation"], rtol=0, atol=1e-5)
        # same determinant order in the file whichever engine wrote it
        overlap = state["coefficients_after_rotation"] @ pyci_run[2]["coefficients_after_rotation"]
        assert abs(overlap) == pytest.approx(1.0, abs=1e-6)
    assert parse_rotation_info_from_stderr(threaded_run[0].stderr)["engine"] == "threaded"
    assert str(threaded_run[2]["rotation_engine"]) == "threaded"
    assert parse_rotation_info_from_stderr(pyci_run[0].stderr)["engine"] == str(pyci_run[2]["rotation_engine"]) == "pyci"
    assert threaded_run[0].stdout == pyci_run[0].stdout


def test_rdm_scratch_is_capped_and_its_block_count_does_not_change_the_rdms(integrals, wfn, monkeypatch):
    assert threaded.rdm_block_count(32) == threaded.N_BLOCKS
    for nbasis in range(1, 32):
        nso = 2 * nbasis
        assert 1 <= threaded.rdm_block_count(nso) and threaded.rdm_block_count(nso) * 8 * nso**4 <= threaded.RDM_SCRATCH_BYTES
    pattern = threaded.ThreadedCI(wfn, 0).pattern
    c = np.random.default_rng(3).normal(size=len(wfn))
    full = threaded.rdms(pattern, c)
    monkeypatch.setattr(threaded, "RDM_SCRATCH_BYTES", 3 * 8 * pattern.nso**4)
    assert threaded.rdm_block_count(pattern.nso) == 3
    for a, b in zip(full, threaded.rdms(pattern, c)):
        np.testing.assert_allclose(a, b, rtol=0, atol=1e-12 * (c @ c))


@pytest.mark.parametrize("given, seen", [({"PYCI_NUM_THREADS": "3", "OMP_NUM_THREADS": "5"}, "3"),
                                         ({"OMP_NUM_THREADS": "5"}, "5"),
                                         ({"PYCI_NUM_THREADS": "3", "NUMBA_NUM_THREADS": "2"}, "2")])
def test_joblib_workers_keep_the_jobs_thread_count(given, seen):
    env = {k: v for k, v in os.environ.items() if not k.endswith("_NUM_THREADS")}
    code = ("import os; from joblib import Parallel, delayed; from numba_threads import pass_the_jobs_threads_to_numba as p; "
            "p(); print(Parallel(n_jobs=2, backend='loky')(delayed(os.getenv)('NUMBA_NUM_THREADS') for _ in range(2)))")
    out = subprocess.run([sys.executable, "-c", code], cwd=ROOT, env={**env, **given}, capture_output=True, text=True)
    assert out.stdout.strip() == str([seen, seen]), out.stderr


@pytest.mark.parametrize("reason", ["No module named 'numba'", "Numba needs NumPy 2.4 or less"])
def test_a_numba_that_does_not_import_is_refused_before_any_solve(monkeypatch, reason):
    import orbital_rotation_utils

    def refuse(name):
        raise ImportError(reason)
    monkeypatch.setattr(orbital_rotation_utils.importlib, "import_module", refuse)
    with pytest.raises(ValueError, match=f"{reason}.*--rotation_engine pyci"):
        orbital_rotation_utils.require_the_rotation_engine("threaded")
    orbital_rotation_utils.require_the_rotation_engine("pyci")


def test_the_driver_forwards_the_engine_outside_the_resume_key(tmp_path):
    sys.path.insert(0, os.path.join(ROOT, "experiments"))
    import parameter_sweep_naive_grid_search as sweep
    base = dict(input_molecule=N2, lowest_mo_csf=0, highest_mo_csf=9, lowest_mo_ucsf=0, highest_mo_ucsf=9, max_seniority=2,
                shots=10, seed=1, ucsf_pair_excitation_order="fermi_level_distance", rotate_orbitals=True,
                rotation_gradient_method="analytical", rotation_max_macro=20, read_only=True)
    given = {**base, "rotation_engine": "threaded"}
    assert sweep.config_to_key(given) == sweep.config_to_key(base)
    command = sweep.main_command(given, str(tmp_path))[0]
    assert command[command.index("--rotation_engine") + 1] == "threaded"
    assert "--rotation_engine" not in sweep.main_command(base, str(tmp_path))[0]
