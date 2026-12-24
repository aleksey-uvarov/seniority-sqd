"""Acceptance test, end to end through main.py's CLI, of resuming the orbital rotation (--rotate_orbitals) from a checkpoint:
--rotation_checkpoint PATH (an .npz written after every finished macro cycle) and --rotation_resume_from PATH.

Written independently of the implementation, against the interface fixed on 2026-12-20:
  checkpoint keys: orbital_rotation (float64 (n, n), cumulative U relative to the input FCIDUMP's orbitals, micro_casscf's
  convention), energy_history (float64, every finished cycle since the original start), determinant_fingerprint,
  fcidump_sha256 (sha256 of the FCIDUMP bytes), gradient_method (str), converged (bool);
  resume: rotate the integrals once by U, re-solve on the same determinants (must reproduce energy_history[-1] within a
  tolerance from eigensolver_tol, else an error), refuse a fingerprint mismatch, then continue with --rotation_max_macro as
  the TOTAL cap; energy_history = old + new, n_macro the total, orbital_rotation = U_old @ U_new; the rotated FCIDUMP is
  relative to the input FCIDUMP; the run says it was resumed and from which file. Without the flags nothing changes.

The runs are the post-processing call (--read_only --read_from <sample> --enrich_samples --enforce_spin_symmetry
--rotate_orbitals --rotation_gradient_method analytical) on H2O 6o8e at 1.44 A with a seeded 30-determinant sample (100 after
spin completion). There six analytical cycles lower the energy by ~22 mHa and cycles 4-6 still move it by ~1e-6 Ha, more
than micro_casscf's 1e-8 Ha convergence test, so a 6-cycle run stops on its cap, not on convergence (checked in case A).

Tolerances (cases B, C, E). Resuming differs from the uninterrupted run only by floating-point rounding: the integrals are
rotated once by U = O_1 ... O_k instead of k times, which moves them by ~1e-16..1e-15 (measured: 9e-16 one-electron,
2e-16 two-electron); the remaining N - k optimize + re-solve cycles carry that to ~1e-14 Ha in the energies and ~1e-13 in
U and the final integrals (measured with an in-process emulation of the resume on this system and sample). The
eigensolver adds nothing here: 100 determinants are below DENSE_SPIN_SOLVE_MAX_DETS (200), so every spin-targeted solve
is a dense eigh, not ARPACK to eigensolver_tol (asserted below, since the justification depends on it). The bounds,
1e-10 Ha for energies and 1e-10 for U and the integrals, leave a margin of ~1000 over the measured rounding for an
implementation that contracts the integrals in another order or another BLAS thread count, and still sit an order of
magnitude below the 1e-9 eigensolver_tol a mismatched resume would be allowed by the energy check. The reference run's
history is read from its stderr lines, printed with 10 decimals, so comparisons against those add 5e-11 of print rounding.

Status at HEAD (before the feature): only case A and the fixtures (sample generation, the reference run's outputs) can
pass; every test marked FEATURE below fails until main.py accepts --rotation_checkpoint / --rotation_resume_from.

Run like the rest of the suite: python -m pytest -q test_suite/test_rotation_resume_acceptance.py
"""
import hashlib
import itertools
import os
import re
import shutil
import subprocess
import sys

import numpy as np
import pyscf.ao2mo
import pyscf.tools.fcidump
import pytest

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO_ROOT)

from rotation_stderr_format import parse_rotation_info_from_stderr  # noqa: E402
from utils_sample_reallocation_optimized import DENSE_SPIN_SOLVE_MAX_DETS  # noqa: E402

FCIDUMP = os.path.join(REPO_ROOT, "hamiltonians", "H2O_Symmetric_stretches", "h2o_1_44_ccpvdz_6o8e_FCIDUMP")
NORB, N_ALPHA = 6, 4
N_TOTAL, K_SPLIT = 6, 3                 # reference cap and the cap of the interrupted first leg
E_TOL = 1e-10                           # Ha, energies (see the module docstring)
PRINT_ROUNDING = 5e-11                  # stderr's [micro-CASSCF]/[ROTATION] energies carry 10 decimals
U_TOL = 1e-10                           # orbital rotation entries
INTEGRAL_TOL = 1e-10                    # Ha, rotated FCIDUMP integrals (written with 16 significant digits)
TAMPER = 1e-4                           # Ha added to energy_history[-1] in case D
CYCLE_LINE = re.compile(r"\[micro-CASSCF\] iter (\d+): E=([\-\d.]+)")
# a few threads: the suite runs on a shared login node, and every run of one comparison uses the same setting
ENV = dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2")


def write_sample(path, seed, n_dets=30):
    """HF plus seeded random (alpha, beta) determinants, one interleaved spin-orbital occupation per line (main.py's
    write_sampled_sds format, alpha on even positions)."""
    rng = np.random.default_rng(seed)
    alphas = list(itertools.combinations(range(NORB), N_ALPHA))
    dets = {(tuple(range(N_ALPHA)), tuple(range(N_ALPHA)))}
    while len(dets) < n_dets:
        dets.add((alphas[rng.integers(len(alphas))], alphas[rng.integers(len(alphas))]))
    with open(path, "w") as f:
        for occ_a, occ_b in sorted(dets):
            row = np.zeros(2 * NORB)
            row[0::2][list(occ_a)] = 1.0
            row[1::2][list(occ_b)] = 1.0
            np.savetxt(f, row.reshape(1, -1), fmt="%.1f")
    return path


class Run:
    def __init__(self, proc, out_dir, max_macro, sample):
        self.proc, self.out_dir, self.max_macro, self.sample = proc, out_dir, max_macro, sample
        self.returncode, self.stdout, self.stderr = proc.returncode, proc.stdout, proc.stderr

    def ok(self):
        assert self.returncode == 0, f"exit {self.returncode}\nstderr tail:\n{self.stderr[-3000:]}"
        return self

    @property
    def cycles(self):
        """(iter index, energy) of every [micro-CASSCF] cycle line this process printed."""
        return [(int(m.group(1)), float(m.group(2))) for m in CYCLE_LINE.finditer(self.stderr)]

    @property
    def rotation(self):
        return parse_rotation_info_from_stderr(self.stderr)

    @property
    def final_state(self):
        stem = os.path.splitext(os.path.basename(self.sample))[0].removeprefix("sampled_sds_")
        path = os.path.join(self.out_dir, f"final_state_{stem}_enrich_rotated_analytical_mm{self.max_macro}.npz")
        return dict(np.load(path, allow_pickle=False))

    @property
    def n_dets(self):
        return int(re.search(r"Number of determinants: (\d+)", self.stdout).group(1))


def run_main(out_dir, sample, max_macro, extra=()):
    os.makedirs(out_dir, exist_ok=True)
    cmd = [sys.executable, os.path.join(REPO_ROOT, "main.py"), FCIDUMP, "0", "5", "0", "5",
           "--read_only", "--read_from", str(sample), "--enrich_samples", "--enforce_spin_symmetry",
           "--rotate_orbitals", "--rotation_gradient_method", "analytical", "--rotation_max_macro", str(max_macro),
           "--rotation_output_dir", str(out_dir), "--export_subspace_ground_states", "--output_dir", str(out_dir),
           *map(str, extra)]
    proc = subprocess.run(cmd, cwd=REPO_ROOT, env=ENV, capture_output=True, text=True, timeout=300)
    if proc.returncode == 2 and "unrecognized arguments" in proc.stderr:
        pytest.fail(f"main.py does not accept the resume flags yet (feature absent): {proc.stderr.strip().splitlines()[-1]}")
    return Run(proc, str(out_dir), max_macro, str(sample))


def load_npz(path):
    with np.load(path, allow_pickle=False) as data:
        return {key: data[key] for key in data.files}


def chemist_integrals(fcidump_path):
    data = pyscf.tools.fcidump.read(fcidump_path, verbose=False)
    return data["ECORE"], np.asarray(data["H1"]), pyscf.ao2mo.restore(1, data["H2"], data["NORB"])


def input_rotated_by(U):
    """The input FCIDUMP's integrals in the orbitals phi'_j = sum_p U[p, j] phi_p (chemist notation)."""
    ecore, h1, h2 = chemist_integrals(FCIDUMP)
    return ecore, U.T @ h1 @ U, np.einsum("pqrs,pa,qb,rc,sd->abcd", h2, U, U, U, U, optimize=True)


def assert_integrals_close(path, expected, label):
    ecore, h1, h2 = chemist_integrals(path)
    e_ecore, e_h1, e_h2 = expected
    assert abs(ecore - e_ecore) < INTEGRAL_TOL, f"{label}: ECORE {ecore} vs {e_ecore}"
    assert np.max(np.abs(h1 - e_h1)) < INTEGRAL_TOL, f"{label}: H1 differs by {np.max(np.abs(h1 - e_h1)):.2e}"
    assert np.max(np.abs(h2 - e_h2)) < INTEGRAL_TOL, f"{label}: H2 differs by {np.max(np.abs(h2 - e_h2)):.2e}"


def mentions_resume(run, resume_path):
    """Loose: the interface fixes that the run says it was resumed and from which file, not the field name or wording."""
    text = run.stdout + run.stderr
    final_state = run.final_state
    text += " ".join(f"{key} {final_state[key]}" for key in final_state
                     if final_state[key].dtype.kind in "US" or "resum" in key.lower())
    return "resum" in text.lower() and os.path.basename(resume_path) in text


# ------------------------------------------------------------------ fixtures: one set of runs shared by the cases

pytestmark = pytest.mark.long      # the module's main.py runs take about a minute

@pytest.fixture(scope="module")
def work(tmp_path_factory):
    root = tmp_path_factory.mktemp("rotation_resume")
    return dict(root=root, sample_a=write_sample(root / "sampled_sds_h2o_a.txt", seed=1),
                sample_b=write_sample(root / "sampled_sds_h2o_b.txt", seed=2))


@pytest.fixture(scope="module")
def reference(work):
    """Case A's run: N_TOTAL cycles uninterrupted, without any of the new flags (runs at HEAD)."""
    return run_main(work["root"] / "A", work["sample_a"], N_TOTAL).ok()


@pytest.fixture(scope="module")
def first_leg(work):
    """FEATURE. K_SPLIT cycles, checkpointed. Returns a pristine copy of the checkpoint (case B overwrites its own copy)."""
    checkpoint = work["root"] / "B1" / "checkpoint.npz"
    run = run_main(work["root"] / "B1", work["sample_a"], K_SPLIT, ["--rotation_checkpoint", checkpoint]).ok()
    pristine = work["root"] / "B1" / "checkpoint_after_first_leg.npz"
    shutil.copy(checkpoint, pristine)
    return run, pristine, load_npz(pristine)


@pytest.fixture(scope="module")
def split(work, first_leg):
    """FEATURE. Case B's second leg: resumed from the first leg's checkpoint, checkpointing to that same file."""
    checkpoint = work["root"] / "B2" / "checkpoint.npz"
    os.makedirs(checkpoint.parent, exist_ok=True)
    shutil.copy(first_leg[1], checkpoint)
    run = run_main(work["root"] / "B2", work["sample_a"], N_TOTAL,
                   ["--rotation_resume_from", checkpoint, "--rotation_checkpoint", checkpoint]).ok()
    return run, checkpoint, load_npz(checkpoint)


@pytest.fixture(scope="module")
def bare_checkpoint(work, first_leg):
    """The form recovered from live processes by py-spy: orbital_rotation and energy_history only."""
    _run, _path, first = first_leg
    path = work["root"] / "C" / "bare_checkpoint.npz"
    os.makedirs(path.parent, exist_ok=True)
    np.savez(path, orbital_rotation=first["orbital_rotation"], energy_history=first["energy_history"])
    return path


# ------------------------------------------------------------------ A: the reference (verifiable at HEAD)

def test_A_reference_rotation_lowers_the_energy_and_stops_on_its_cap(reference):
    run = reference
    assert run.n_dets == 100 and run.n_dets < DENSE_SPIN_SOLVE_MAX_DETS, (
        "the tolerances assume every spin-targeted solve is a dense eigh (fewer than DENSE_SPIN_SOLVE_MAX_DETS determinants)")
    energies = [e for _, e in run.cycles]
    assert [i for i, _ in run.cycles] == list(range(N_TOTAL))
    info = run.rotation
    assert info["n_macro"] == N_TOTAL and info["converged"] is False
    assert info["E_after"] - info["E_before"] < -1e-2, f"rotation lowers the energy by only {info['dE']:.2e} Ha"
    steps = np.diff(energies)
    assert np.all(steps < 0), f"cycle energies are not strictly decreasing: {steps}"
    assert np.all(np.abs(steps[K_SPLIT - 1:]) > 1e-8), (
        f"the energy must still move after the split point (else resuming is not exercised): {steps}")
    final_state = run.final_state
    assert int(final_state["rotation_macro_iterations"]) == N_TOTAL
    assert abs(float(final_state["energy_after_rotation"]) - energies[-1]) <= PRINT_ROUNDING
    U = final_state["orbital_rotation"]
    assert np.allclose(U.T @ U, np.eye(NORB), atol=1e-12)
    # the rotated FCIDUMP is the input in the orbitals U (the convention the resume must keep)
    assert_integrals_close(info["rotated_fcidump"], input_rotated_by(U), "A")


# ------------------------------------------------------------------ FEATURE: checkpoint written, results unchanged

def test_checkpoint_flag_writes_the_fixed_keys_and_changes_no_result(work, reference, first_leg):
    """FEATURE. The first leg's checkpoint (K_SPLIT cycles) and its keys; adding --rotation_checkpoint to the reference's
    call leaves its results bit for bit."""
    run, _path, ck = first_leg
    assert set(ck) >= {"orbital_rotation", "energy_history", "determinant_fingerprint", "fcidump_sha256",
                       "gradient_method", "converged"}
    assert ck["orbital_rotation"].dtype == np.float64 and ck["orbital_rotation"].shape == (NORB, NORB)
    assert ck["energy_history"].dtype == np.float64 and ck["energy_history"].shape == (K_SPLIT,)
    assert str(ck["gradient_method"]) == "analytical" and bool(ck["converged"]) is False
    with open(FCIDUMP, "rb") as f:
        assert str(ck["fcidump_sha256"]) == hashlib.sha256(f.read()).hexdigest()
    assert re.fullmatch(r"[0-9a-f]{64}", str(ck["determinant_fingerprint"]))
    # the first K_SPLIT cycles are the reference's first K_SPLIT cycles; U and the energy are this leg's own outputs
    reference_energies = np.array([e for _, e in reference.cycles])
    assert np.max(np.abs(ck["energy_history"] - reference_energies[:K_SPLIT])) <= PRINT_ROUNDING
    assert np.max(np.abs(ck["orbital_rotation"] - run.final_state["orbital_rotation"])) <= U_TOL
    # results unchanged by the flag
    with_flag = run_main(work["root"] / "A_with_checkpoint", work["sample_a"], N_TOTAL,
                         ["--rotation_checkpoint", work["root"] / "A_with_checkpoint" / "ck.npz"]).ok()
    assert with_flag.cycles == reference.cycles
    for key in ("energy_after_rotation", "orbital_rotation", "coefficients_after_rotation", "rotation_macro_iterations"):
        assert np.array_equal(with_flag.final_state[key], reference.final_state[key]), key
    full = load_npz(work["root"] / "A_with_checkpoint" / "ck.npz")
    assert len(full["energy_history"]) == N_TOTAL
    assert float(full["energy_history"][-1]) == float(reference.final_state["energy_after_rotation"])


# ------------------------------------------------------------------ B: split K_SPLIT + resume to N_TOTAL == uninterrupted

def test_B_split_and_resumed_run_equals_the_uninterrupted_one(work, reference, first_leg, split):
    run, _path, ck = split
    ref_state, state = reference.final_state, run.final_state
    # only the remaining cycles run in the resumed process
    assert len(run.cycles) == N_TOTAL - K_SPLIT, f"resumed run printed {len(run.cycles)} cycle lines"
    resumed_energies = np.array([e for _, e in run.cycles])
    reference_energies = np.array([e for _, e in reference.cycles])
    assert np.max(np.abs(resumed_energies - reference_energies[K_SPLIT:])) <= E_TOL + 2 * PRINT_ROUNDING
    # n_macro is the total, in the stderr summary and in the exported state
    assert run.rotation["n_macro"] == N_TOTAL and run.rotation["converged"] is False
    assert int(state["rotation_macro_iterations"]) == N_TOTAL
    # final energy and U = U_old @ U_new, at full precision
    assert abs(float(state["energy_after_rotation"]) - float(ref_state["energy_after_rotation"])) <= E_TOL
    assert np.max(np.abs(state["orbital_rotation"] - ref_state["orbital_rotation"])) <= U_TOL
    # the rotated FCIDUMP is relative to the input FCIDUMP and equals the reference's
    assert_integrals_close(run.rotation["rotated_fcidump"], chemist_integrals(reference.rotation["rotated_fcidump"]), "B")
    assert_integrals_close(run.rotation["rotated_fcidump"], input_rotated_by(state["orbital_rotation"]), "B vs input")
    # loose (field name and wording not fixed by the interface): says it was resumed, and from which file
    assert mentions_resume(run, str(split[1])), "no 'resum...' marker naming the checkpoint in stdout/stderr/state"


# ------------------------------------------------------------------ F: after B the checkpoint holds the whole history

def test_F_checkpoint_after_resume_holds_the_concatenated_history(work, reference, first_leg, split):
    run, _path, ck = split
    assert ck["energy_history"].shape == (N_TOTAL,)
    reference_energies = np.array([e for _, e in reference.cycles])
    assert np.max(np.abs(ck["energy_history"] - reference_energies)) <= E_TOL + PRINT_ROUNDING
    assert abs(float(ck["energy_history"][-1]) - float(reference.final_state["energy_after_rotation"])) <= E_TOL
    assert np.max(np.abs(ck["orbital_rotation"] - reference.final_state["orbital_rotation"])) <= U_TOL
    assert str(ck["determinant_fingerprint"]) == str(first_leg[2]["determinant_fingerprint"])
    assert str(ck["fcidump_sha256"]) == str(first_leg[2]["fcidump_sha256"])
    assert bool(ck["converged"]) is False


# ------------------------------------------------------------------ C: a bare (py-spy) checkpoint resumes the same way

def test_C_bare_checkpoint_resumes_like_a_full_one(work, reference, split, bare_checkpoint):
    out = work["root"] / "C"
    run = run_main(out, work["sample_a"], N_TOTAL,
                   ["--rotation_resume_from", bare_checkpoint, "--rotation_checkpoint", out / "after.npz"]).ok()
    b_run, _path, b_ck = split
    assert run.cycles == b_run.cycles
    assert run.rotation["n_macro"] == N_TOTAL
    for key in ("energy_after_rotation", "orbital_rotation"):
        assert np.max(np.abs(run.final_state[key] - b_run.final_state[key])) <= (E_TOL if key.startswith("energy") else U_TOL)
        assert np.max(np.abs(run.final_state[key] - reference.final_state[key])) <= (E_TOL if key.startswith("energy") else U_TOL)
    after = load_npz(out / "after.npz")
    assert np.max(np.abs(after["energy_history"] - b_ck["energy_history"])) <= E_TOL
    assert_integrals_close(run.rotation["rotated_fcidump"], chemist_integrals(b_run.rotation["rotated_fcidump"]), "C vs B")


# ------------------------------------------------------------------ D: refusals

def assert_refused(run, label):
    assert run.returncode != 0, f"{label}: resumed instead of refusing\nstderr tail:\n{run.stderr[-2000:]}"
    assert not run.cycles, f"{label}: ran {len(run.cycles)} cycle(s) before refusing"
    assert not any(name.startswith("rotated_FCIDUMP") for name in os.listdir(run.out_dir)), f"{label}: wrote a rotated FCIDUMP"
    # loose: some message about the checkpoint/resume, not just a bare crash
    assert re.search(r"resum|checkpoint|fingerprint|mismatch", run.stderr, re.IGNORECASE), (
        f"{label}: no clear error\n{run.stderr[-2000:]}")


@pytest.fixture(scope="module")
def other_set_checkpoint(work):
    """FEATURE. A checkpoint of the other sample's determinant set."""
    path = work["root"] / "D_other" / "checkpoint.npz"
    run_main(work["root"] / "D_other", work["sample_b"], K_SPLIT, ["--rotation_checkpoint", path]).ok()
    return path


def test_D1_checkpoint_of_another_determinant_set_is_refused(work, first_leg, other_set_checkpoint):
    other = load_npz(other_set_checkpoint)
    assert str(other["determinant_fingerprint"]) != str(first_leg[2]["determinant_fingerprint"])
    run = run_main(work["root"] / "D1", work["sample_a"], N_TOTAL, ["--rotation_resume_from", other_set_checkpoint])
    assert_refused(run, "other determinant set (fingerprinted)")


def test_D2_bare_checkpoint_of_another_determinant_set_fails_the_energy_check(work, other_set_checkpoint):
    """Without fingerprints only the re-solve's energy can catch it (follows from the energy check, not a separate rule)."""
    other = load_npz(other_set_checkpoint)
    path = work["root"] / "D2" / "bare_other.npz"
    os.makedirs(path.parent, exist_ok=True)
    np.savez(path, orbital_rotation=other["orbital_rotation"], energy_history=other["energy_history"])
    run = run_main(work["root"] / "D2", work["sample_a"], N_TOTAL, ["--rotation_resume_from", path])
    assert_refused(run, "other determinant set (bare)")


@pytest.mark.parametrize("form", ["full", "bare"])
def test_D3_tampered_last_energy_is_refused(work, first_leg, form):
    ck = dict(first_leg[2]) if form == "full" else {k: first_leg[2][k] for k in ("orbital_rotation", "energy_history")}
    ck["energy_history"] = ck["energy_history"].copy()
    ck["energy_history"][-1] += TAMPER
    path = work["root"] / f"D3_{form}" / "tampered.npz"
    os.makedirs(path.parent, exist_ok=True)
    np.savez(path, **ck)
    run = run_main(work["root"] / f"D3_{form}", work["sample_a"], N_TOTAL, ["--rotation_resume_from", path])
    assert_refused(run, f"energy_history[-1] + {TAMPER} ({form})")


# ------------------------------------------------------------------ E: nothing left to do

@pytest.mark.parametrize("max_macro", [K_SPLIT, K_SPLIT - 1])
def test_E_resume_with_the_cap_reached_runs_no_cycle(work, first_leg, max_macro):
    _run, path, ck = first_leg
    out = work["root"] / f"E_mm{max_macro}"
    run = run_main(out, work["sample_a"], max_macro, ["--rotation_resume_from", path]).ok()
    assert not run.cycles, f"ran {len(run.cycles)} cycle(s) past a reached cap"
    U_old = ck["orbital_rotation"]
    state = run.final_state
    # n_macro the total so far (the history's length), U unchanged, energy the re-solve's == history[-1]
    assert run.rotation["n_macro"] == K_SPLIT and int(state["rotation_macro_iterations"]) == K_SPLIT
    assert np.max(np.abs(state["orbital_rotation"] - U_old)) <= U_TOL
    assert abs(float(state["energy_after_rotation"]) - float(ck["energy_history"][-1])) <= E_TOL
    assert_integrals_close(run.rotation["rotated_fcidump"], input_rotated_by(U_old), f"E mm{max_macro}")
