"""main.py --rotation_checkpoint / --rotation_resume_from (2026-12-20): a micro-CASSCF stopped after k cycles continues from its
cumulative rotation U and energy history to the same result as an uninterrupted run.

Why a resume reproduces the remaining cycles: a cycle depends only on (integrals, determinant set) -- its RDMs come from the
previous solve, L-BFGS starts from x = 0 and the solve has no warm start -- so solving in U.T h U over the same determinants
gives back cycle k's state. What differs is rounding (one rotation by U instead of k successive ones) and, on the ARPACK path,
the start vector (PyCI's add_dets_from_wfn reorders the determinants and the fixed random start follows that order):
- dense singlet solves (< DENSE_SPIN_SOLVE_MAX_DETS = 200 determinants): order-independent up to rounding, so the resumed history
  and U must equal the uninterrupted ones to 1e-10 Ha / 1e-9 (observed 1e-13 Ha / 4e-14);
- ARPACK (1,351 determinants): each solve is exact only to --eigensolver_tol, and an unconverged rotation carries that noise
  forward (bug ledger, the lambda = 0.2 replay: N2 10o max |dE| 5e-10 Ha, |dU| 3.5e-7 over 20 cycles). The resume check itself
  is second order in the residual (observed 1e-14 Ha); the continued cycles must agree within energy_tol = 1e-8 Ha, U within 1e-5.
"""
import glob
import json
import os
import subprocess
import sys

import numpy as np
import pyci
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from orbital_rotation_utils import (determinant_fingerprint, file_sha256, load_rotation_resume, load_spatial_integrals_from_fcidump,
                                    micro_casscf, resume_check_tolerance, write_rotation_checkpoint)
from rotation_stderr_format import parse_rotation_info_from_stderr

N2 = os.path.join(ROOT, "hamiltonians", "N2_at_different_stretch_distances", "10o", "minimal_examples",
                  "n2_1_50_ccpvdz_10o10e_FCIDUMP")
ENV = {**os.environ, "OMP_NUM_THREADS": "4", "OPENBLAS_NUM_THREADS": "4", "MKL_NUM_THREADS": "4"}
# (max seniority, shots): 46 samples -> 91 determinants after spin completion (dense singlet solve); 256 -> 1,351 (ARPACK)
REGIMES = {"dense": (2, 60), "arpack": (4, 300)}
TOLERANCES = {"dense": dict(energy=1e-10, rotation=1e-9), "arpack": dict(energy=1e-8, rotation=1e-5)}
FULL, FIRST, MAX_MACRO = 8, 3, 8


def _main(*args, check=True):
    result = subprocess.run([sys.executable, "main.py", *map(str, args)], cwd=ROOT, env=ENV, capture_output=True, text=True,
                            timeout=300)
    if check:
        assert result.returncode == 0, result.stderr[-3000:]
    return result


def _read_only(samples, max_seniority, out, *extra, check=True):
    """The post-processing call of the stopped [2Fe-2S] runs, on N2 10o: read-only, spin completion, singlet solves, analytical
    rotation, eigensolver_tol 1e-8."""
    os.makedirs(out, exist_ok=True)
    return _main(N2, 0, 9, 0, 9, "--max_seniority", max_seniority, "--seed", 5, "--no_pairs", "--orbene_source", "diag_h1",
                 "--nparal", 1, "--read_only", "--read_from", samples, "--enrich_samples", "--enforce_spin_symmetry",
                 "--eigensolver_tol", "1e-8", "--rotate_orbitals", "--rotation_gradient_method", "analytical",
                 "--export_subspace_ground_states", "--rotation_output_dir", out, "--output_dir", out, *extra, check=check)


def _final_state(out):
    [path] = glob.glob(os.path.join(out, "final_state_*.npz"))
    return np.load(path)


@pytest.fixture(scope="module", params=sorted(REGIMES))
def runs(request, tmp_path_factory):
    """One sample file; the uninterrupted run without flags, the same with a checkpoint, FIRST cycles with a checkpoint, and the
    resume from that checkpoint to MAX_MACRO (checkpointing on)."""
    regime = request.param
    max_seniority, shots = REGIMES[regime]
    tmp = tmp_path_factory.mktemp(f"resume_{regime}")
    samples = tmp / "sampled_sds_n2.txt"
    _main(N2, 0, 9, 0, 9, "--max_seniority", max_seniority, "--shots", shots, "--seed", 5, "--no_pairs", "--orbene_source",
          "diag_h1", "--nparal", 1, "--sample_only", "--sample_output", samples)
    plain = _read_only(samples, max_seniority, tmp / "plain", "--rotation_max_macro", FULL)
    full = _read_only(samples, max_seniority, tmp / "full", "--rotation_max_macro", FULL,
                      "--rotation_checkpoint", tmp / "full" / "checkpoint.npz")
    first = _read_only(samples, max_seniority, tmp / "first", "--rotation_max_macro", FIRST,
                       "--rotation_checkpoint", tmp / "first" / "checkpoint.npz")
    resumed = _read_only(samples, max_seniority, tmp / "resumed", "--rotation_max_macro", MAX_MACRO,
                         "--rotation_checkpoint", tmp / "resumed" / "checkpoint.npz",
                         "--rotation_resume_from", tmp / "first" / "checkpoint.npz")
    return dict(regime=regime, tmp=tmp, samples=samples, max_seniority=max_seniority, plain=plain, full=full, first=first,
                resumed=resumed)


@pytest.mark.long
def test_a_resumed_run_ends_where_the_uninterrupted_one_does(runs):
    tmp, tol = runs["tmp"], TOLERANCES[runs["regime"]]
    full, first, resumed = (np.load(tmp / name / "checkpoint.npz") for name in ("full", "first", "resumed"))
    assert not full["converged"] and not resumed["converged"]           # both ran all MAX_MACRO cycles: a real continuation
    assert len(full["energy_history"]) == len(resumed["energy_history"]) == FULL
    np.testing.assert_array_equal(resumed["energy_history"][:FIRST], first["energy_history"])     # the stored cycles, verbatim
    np.testing.assert_allclose(resumed["energy_history"], full["energy_history"], rtol=0, atol=tol["energy"])
    np.testing.assert_allclose(resumed["orbital_rotation"], full["orbital_rotation"], rtol=0, atol=tol["rotation"])
    for key in ("determinant_fingerprint", "fcidump_sha256", "gradient_method"):
        assert str(resumed[key]) == str(full[key]) == str(first[key])
    assert str(full["fcidump_sha256"]) == file_sha256(N2) and str(full["gradient_method"]) == "analytical"

    # the record: n_macro and the energy count every cycle; the resume line names the file and its sha256
    info = parse_rotation_info_from_stderr(runs["resumed"].stderr)
    assert info["n_macro"] == FULL and info["converged"] is False
    assert info["E_after"] == pytest.approx(float(full["energy_history"][-1]), abs=max(tol["energy"], 1e-10))
    assert info["resumed_from"] == str(tmp / "first" / "checkpoint.npz")
    assert info["resumed_from_sha256"] == file_sha256(tmp / "first" / "checkpoint.npz") and info["cycles_before_resume"] == FIRST
    assert runs["resumed"].stderr.count("[micro-CASSCF] iter") == FULL - FIRST
    state = _final_state(tmp / "resumed")
    assert state["rotation_macro_iterations"] == FULL and state["rotation_cycles_before_resume"] == FIRST
    np.testing.assert_array_equal(state["rotation_energy_history"], resumed["energy_history"])
    np.testing.assert_array_equal(state["orbital_rotation"], resumed["orbital_rotation"])

    # the rotated FCIDUMP holds the final orbitals relative to the input FCIDUMP: U.T h U of the input integrals
    [path] = glob.glob(str(tmp / "resumed" / "rotated_FCIDUMP_*_mm8_*[!y]"))
    _, h_rotated, _ = load_spatial_integrals_from_fcidump(path)
    _, h, _ = load_spatial_integrals_from_fcidump(N2)
    U = resumed["orbital_rotation"]
    np.testing.assert_allclose(h_rotated, U.T @ h @ U, rtol=0, atol=1e-10)


@pytest.mark.long
def test_the_resume_check_reproduces_the_stored_energy_far_below_its_tolerance(runs):
    line = next(l for l in runs["resumed"].stderr.splitlines() if l.startswith("[ROTATION] resumed_from="))
    fields = dict(item.split("=", 1) for item in line.split()[1:])
    stored = float(np.load(runs["tmp"] / "first" / "checkpoint.npz")["energy_history"][-1])
    assert abs(float(fields["check_energy"]) - stored) < 1e-10 < float(fields["check_tolerance"])


@pytest.mark.long
def test_checkpointing_changes_nothing_and_no_flag_runs_carry_no_resume_record(runs):
    tmp = runs["tmp"]
    plain, full = _final_state(tmp / "plain"), _final_state(tmp / "full")
    assert plain.files == full.files and "rotation_resumed_from" not in plain.files
    for key in plain.files:
        if key != "fcidump":
            np.testing.assert_array_equal(plain[key], full[key])
    assert "resumed_from" not in parse_rotation_info_from_stderr(runs["plain"].stderr)
    assert runs["plain"].stdout == runs["full"].stdout
    assert not glob.glob(str(tmp / "plain" / "*.npz.tmp")) and not glob.glob(str(tmp / "full" / ".rotation_checkpoint_*"))


@pytest.mark.long
def test_a_resume_onto_another_determinant_set_is_refused(runs):
    tmp = runs["tmp"]
    lines = runs["samples"].read_text().splitlines(keepends=True)
    other = tmp / "sampled_sds_other.txt"
    other.write_text("".join(lines[:-1]))                  # one sampled determinant (and its spin partners) fewer
    refused = _read_only(other, runs["max_seniority"], tmp / "refused", "--rotation_max_macro", MAX_MACRO,
                         "--rotation_resume_from", tmp / "first" / "checkpoint.npz", check=False)
    assert refused.returncode != 0
    assert "another determinant set" in refused.stderr and "refusing to resume" in refused.stderr


# --- micro_casscf directly, on the dense run's determinants (rebuilt from its exported final state) -------------------------

@pytest.fixture(scope="module")
def dense_state(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("dense_state")
    samples = tmp / "s.txt"
    _main(N2, 0, 9, 0, 9, "--max_seniority", 2, "--shots", 60, "--seed", 5, "--no_pairs", "--orbene_source", "diag_h1",
          "--nparal", 1, "--sample_only", "--sample_output", samples)
    _read_only(samples, 2, tmp / "out", "--rotation_max_macro", 1)
    state = _final_state(tmp / "out")
    Enuc, obt, tbt = load_spatial_integrals_from_fcidump(N2)
    wfn = pyci.fullci_wfn(obt.shape[0], 5, 5)
    for a, b in zip(state["alpha_strings"], state["beta_strings"]):
        wfn.add_det(np.array([[a], [b]], dtype=np.uint64))
    return Enuc, obt, tbt, wfn, np.asarray(state["coefficients_before_rotation"])


def _casscf(dense_state, **kwargs):
    Enuc, obt, tbt, wfn, coeffs = dense_state
    return micro_casscf(obt, tbt, Enuc, wfn, coeffs, gradient_method="analytical", eigensolver_tol=1e-8, total_spin=0,
                        verbose=False, **kwargs)


def _resume_file(path, U, history, **extra):
    np.savez(path, orbital_rotation=U, energy_history=np.asarray(history), **extra)
    return load_rotation_resume(str(path))


def test_the_default_path_is_bitwise_unchanged_by_a_checkpoint(dense_state, tmp_path):
    plain = _casscf(dense_state, max_macro=3)
    checkpointed = _casscf(dense_state, max_macro=3, checkpoint_path=str(tmp_path / "c.npz"), fcidump_sha256="f" * 64)
    assert plain["resumed_from"] is None
    assert plain["energy_history"] == checkpointed["energy_history"] and plain["n_macro"] == 3
    np.testing.assert_array_equal(plain["orbital_rotation"], checkpointed["orbital_rotation"])
    stored = np.load(tmp_path / "c.npz")
    assert set(stored.files) == {"orbital_rotation", "energy_history", "determinant_fingerprint", "fcidump_sha256",
                                 "gradient_method", "converged"}
    assert stored["orbital_rotation"].dtype == stored["energy_history"].dtype == np.float64
    assert str(stored["determinant_fingerprint"]) == determinant_fingerprint(dense_state[3])
    assert [os.path.basename(p) for p in glob.glob(str(tmp_path / "*"))] == ["c.npz"]      # no temporary file left


def test_a_file_without_fingerprints_resumes_like_a_checkpoint(dense_state, tmp_path):
    """The stopped [2Fe-2S] runs left only U and the energies (rotation_resume_from_snapshot.py)."""
    full = _casscf(dense_state, max_macro=5)
    first = _casscf(dense_state, max_macro=2)
    resumed = _casscf(dense_state, max_macro=5, resume=_resume_file(tmp_path / "r.npz", first["orbital_rotation"],
                                                                    first["energy_history"]))
    np.testing.assert_allclose(resumed["energy_history"], full["energy_history"], rtol=0, atol=1e-10)
    np.testing.assert_allclose(resumed["orbital_rotation"], full["orbital_rotation"], rtol=0, atol=1e-9)
    assert resumed["n_macro"] == 5 and resumed["resumed_from"]["cycles_before"] == 2


def test_refusals_wrong_energy_wrong_fcidump_wrong_fingerprint_wrong_method(dense_state, tmp_path):
    first = _casscf(dense_state, max_macro=2)
    U, history = first["orbital_rotation"], first["energy_history"]
    # one cycle's energy instead of the last: the check is 2 * 1e-8 * |E - Enuc| ~ 1.3e-6 Ha, a cycle lowers it by >= 1e-5 here
    assert abs(history[1] - history[0]) > 10 * resume_check_tolerance(1e-8, history, dense_state[0])
    with pytest.raises(ValueError, match="resume check failed"):
        _casscf(dense_state, max_macro=4, resume=_resume_file(tmp_path / "e.npz", U, [history[0]]))
    with pytest.raises(ValueError, match="resume check failed"):            # U of the wrong cycle
        _casscf(dense_state, max_macro=4, resume=_resume_file(tmp_path / "u.npz", np.eye(U.shape[0]), history))
    with pytest.raises(ValueError, match="another FCIDUMP"):
        _casscf(dense_state, max_macro=4, fcidump_sha256="a" * 64,
                resume=_resume_file(tmp_path / "f.npz", U, history, fcidump_sha256="b" * 64))
    with pytest.raises(ValueError, match="another determinant set"):
        _casscf(dense_state, max_macro=4, resume=_resume_file(tmp_path / "d.npz", U, history, determinant_fingerprint="0" * 64))
    with pytest.raises(ValueError, match="gradient_method"):
        _casscf(dense_state, max_macro=4, resume=_resume_file(tmp_path / "g.npz", U, history, gradient_method="fd"))


def test_max_macro_is_the_total_cap(dense_state, tmp_path):
    first = _casscf(dense_state, max_macro=3)
    stored = _resume_file(tmp_path / "r.npz", first["orbital_rotation"], first["energy_history"])
    for cap in (2, 3):                                     # nothing left to run: the check solve only, not converged
        done = _casscf(dense_state, max_macro=cap, resume=stored)
        assert done["n_macro"] == 3 and done["converged"] is False and done["energy_history"] == first["energy_history"]
        np.testing.assert_array_equal(done["orbital_rotation"], first["orbital_rotation"])
    converged = _casscf(dense_state, max_macro=10, resume=_resume_file(tmp_path / "c.npz", first["orbital_rotation"],
                                                                     first["energy_history"], converged=True))
    assert converged["n_macro"] == 3 and converged["converged"] is True


def test_a_resume_may_keep_checkpointing_into_its_own_file(dense_state, tmp_path):
    path = str(tmp_path / "c.npz")
    full = _casscf(dense_state, max_macro=4)
    _casscf(dense_state, max_macro=2, checkpoint_path=path, fcidump_sha256="f" * 64)
    _casscf(dense_state, max_macro=4, checkpoint_path=path, fcidump_sha256="f" * 64, resume=load_rotation_resume(path))
    stored = np.load(path)
    assert len(stored["energy_history"]) == 4
    np.testing.assert_allclose(stored["energy_history"], full["energy_history"], rtol=0, atol=1e-10)


def test_the_flags_need_rotate_orbitals_and_usable_paths(tmp_path):
    from main import make_parser, validate_arguments

    def validate(*extra):
        validate_arguments(make_parser().parse_args([N2, "0", "9", "0", "9", "--shots", "10", *map(str, extra)]))

    existing = tmp_path / "r.npz"
    existing.write_bytes(b"")
    with pytest.raises(ValueError, match="--rotation_checkpoint needs --rotate_orbitals"):
        validate("--rotation_checkpoint", tmp_path / "c.npz")
    with pytest.raises(ValueError, match="--rotation_resume_from needs --rotate_orbitals"):
        validate("--rotation_resume_from", existing)
    with pytest.raises(ValueError, match="no such file"):
        validate("--rotate_orbitals", "--rotation_resume_from", tmp_path / "missing.npz")
    with pytest.raises(ValueError, match="missing or not writable"):
        validate("--rotate_orbitals", "--rotation_checkpoint", tmp_path / "no_dir" / "c.npz")
    validate("--rotate_orbitals", "--rotation_checkpoint", tmp_path / "c.npz", "--rotation_resume_from", existing)


def test_an_interrupted_write_keeps_the_previous_checkpoint(tmp_path, monkeypatch):
    path = tmp_path / "c.npz"
    common = dict(determinant_fingerprint="d", fcidump_sha256="f", gradient_method="fd", converged=False)
    write_rotation_checkpoint(str(path), orbital_rotation=np.eye(2), energy_history=[-1.0], **common)

    def killed(*args, **kwargs):
        raise KeyboardInterrupt

    monkeypatch.setattr(np, "savez", killed)
    with pytest.raises(KeyboardInterrupt):
        write_rotation_checkpoint(str(path), orbital_rotation=np.eye(2), energy_history=[-1.0, -2.0], **common)
    assert list(np.load(path)["energy_history"]) == [-1.0] and os.listdir(tmp_path) == ["c.npz"]


# --- the sweep driver and the snapshot helper ----------------------------------------------------------------------------

def test_the_driver_forwards_one_runs_files_outside_the_resume_key(tmp_path):
    sys.path.insert(0, os.path.join(ROOT, "experiments"))
    import parameter_sweep_naive_grid_search as sweep
    base = dict(input_molecule=N2, lowest_mo_csf=0, highest_mo_csf=9, lowest_mo_ucsf=0, highest_mo_ucsf=9, max_seniority=2,
                shots=10, seed=1, ucsf_pair_excitation_order="fermi_level_distance", rotate_orbitals=True,
                rotation_gradient_method="analytical", rotation_max_macro=20, read_only=True)
    assert sweep.with_one_runs_rotation_files([base], None, None, 1) == [base]
    [given] = sweep.with_one_runs_rotation_files([base], "c.npz", str(tmp_path / "r.npz"), 1)
    assert given["rotation_checkpoint"] == os.path.abspath("c.npz") and given["rotation_resume_from"] == str(tmp_path / "r.npz")
    assert sweep.config_to_key(given) == sweep.config_to_key(base)
    command, _ = sweep.main_command(given, str(tmp_path))
    assert command[command.index("--rotation_checkpoint") + 1] == os.path.abspath("c.npz")
    assert command[command.index("--rotation_resume_from") + 1] == str(tmp_path / "r.npz")
    assert "--rotation_checkpoint" not in sweep.main_command(base, str(tmp_path))[0]
    for configs, replicates in (([base, {**base, "seed": 2}], 1), ([base], 2), ([{**base, "rotate_orbitals": False}], 1)):
        with pytest.raises(SystemExit, match="one rotated run"):
            sweep.with_one_runs_rotation_files(configs, "c.npz", None, replicates)


def _helper():
    sys.path.insert(0, os.path.join(ROOT, "experiments", "fe2s2_22e16o_postprocessing_trillium_2026-12-18"))
    import rotation_resume_from_snapshot
    return rotation_resume_from_snapshot


def test_the_snapshot_helper_takes_full_precision_energies_and_never_writes_into_the_snapshot(tmp_path):
    helper = _helper()
    snapshot = tmp_path / "snapshot"
    snapshot.mkdir()
    U = np.linalg.qr(np.random.default_rng(0).standard_normal((4, 4)))[0]
    U *= np.sign(np.linalg.det(U))
    history = [-116.59274745088948, -116.59306347625554]
    np.save(snapshot / "U_replicate2_b100000.npy", U)
    (snapshot / "tri1_2.txt").write_text(
        f"  PID\n 2\nfixed_shots 100000\nreplicate_2\nProcess 2: main.py x --rotation_gradient_method analytical --rotation_max_macro 20\n"
        f"        Locals:\n            energy_history: {history!r}\n")
    (snapshot / "tri1_2.arrays.json").write_text(json.dumps({"U": {"shape": [4, 4], "strides": [32, 8],
                                                                  "values": U.ravel().tolist()}}))
    (snapshot / "table.md").write_text(
        "| replicate | b | node/pid | cycle running (`it`) | in | cycles done | cycle 0 | cycle 1 |\n|---|---|---|---|---|---|---|---|\n"
        "| 2 | 1e+05 | tri1/2 | 2 | RDMs | 2 | -116.59274745 | -116.59306348 |\n")
    payload = helper.resume_payload_from_snapshot(snapshot, 2, 100000)
    out = helper.write_resume_file(payload, tmp_path / "resume.npz", snapshot)
    stored = load_rotation_resume(str(out))
    assert stored["energy_history"] == history and stored["gradient_method"] == "analytical" and stored["converged"] is False
    assert stored["determinant_fingerprint"] is None and stored["fcidump_sha256"] is None
    np.testing.assert_array_equal(stored["orbital_rotation"], U)
    with pytest.raises(ValueError, match="inside the snapshot"):
        helper.write_resume_file(payload, snapshot / "resume.npz", snapshot)
    with pytest.raises(ValueError, match="exists"):
        helper.write_resume_file(payload, out, snapshot)
    (snapshot / "table.md").write_text((snapshot / "table.md").read_text().replace("-116.59306348", "-116.59306358"))
    with pytest.raises(ValueError, match="differ"):
        helper.resume_payload_from_snapshot(snapshot, 2, 100000)


@pytest.mark.skipif(not _helper().SNAPSHOT.is_dir(), reason="job 3152156's snapshot is kept in the main checkout only")
@pytest.mark.parametrize("replicate,b,cycles", [(1, 100000, 5), (1, 1000000, 4), (2, 100000, 5), (2, 1000000, 5),
                                                (3, 100000, 5), (3, 1000000, 5)])
@pytest.mark.long
def test_the_six_stopped_runs_give_resume_files(replicate, b, cycles, tmp_path):
    helper = _helper()
    out = helper.write_resume_file(helper.resume_payload_from_snapshot(helper.SNAPSHOT, replicate, b),
                                   tmp_path / "resume.npz", helper.SNAPSHOT)
    stored = load_rotation_resume(str(out))
    assert len(stored["energy_history"]) == cycles and stored["orbital_rotation"].shape == (16, 16)
