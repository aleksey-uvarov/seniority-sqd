"""main.py --resume_after_the_rounds_in_round_psi0_file on N2 (10e,10o): a run stopped by its stop file and resumed writes
every output of the uninterrupted run, bit for bit; a resume may change the admission scorer; other draws are refused."""
import glob
import os
import subprocess
import sys

import numpy as np
import pytest

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

N2_10O = os.path.join(_ROOT, "hamiltonians", "n2_1.2_ccpvdz_10o10e_FCIDUMP")
ADMISSION = ("--sector_admission_scorer", "support_residual_norm_not_squared", "--sector_admission_threshold", "1e-3")


def _untimed(column: str) -> bool:
    """A round summary column other than a rebuild's seconds or cache hit: equal in a rerun of the same work."""
    return not (column.startswith("rebuild_seconds") or column == "rebuild_cache")


def _command(out, cache, *extra):
    """A score-driven run with sector admission and exact PT, as the (22e,16o) run, sized to finish in seconds."""
    return [sys.executable, "main.py", N2_10O, "0", "9", "0", "9", "--mp2_ampld_thrsh", "0.0", "--max_seniority", "10",
            "--nparal", "1", "--orbene_source", "diag_h1", "--pair_amplitude_source", "en-csf", "--theta_ref_seniority", "0",
            "--eigensolver_tol", "1e-08", "--cache_dir", str(cache), "--seed", "7", "--export_allocation",
            "--export_round_history", "--export_subspace_ground_states", "--adaptive_sampling", "--per_state_seeding",
            "--enforce_spin_symmetry", "--en_csf_angle_cap_magnitude", "fifth_pi", "--ucsf_pair_excitation_order",
            "fermi_level_distance", "--exploration", "0.0", "--adaptation", "1.0", "--no_explicit_access_to_qsense_amplitudes",
            "--enrich_between_rounds", "--initial_sectors", "0", "--en_csf_angle_reference", "previous_round_psi0",
            "--rounds_policy", "until_energy_lowering_below_threshold", "--rounds_policy_energy_lowering_threshold", "1e-05",
            "--shots_per_round_policy", "fixed_shots_to_highest_scored_state", "--shots_per_round_policy_fixed_shots", "1000",
            "--adaptive_sampling_scorer", "en", "--residual_couplings_kept_across_rounds_gib", "0", "--sample_only",
            "--output_dir", str(out), "--sample_output", str(out / "sampled_sds.txt"), *extra]


def _run(out, cache, *extra) -> subprocess.CompletedProcess:
    return subprocess.run(_command(out, cache, *extra), cwd=_ROOT, capture_output=True, text=True, timeout=600)


def _round_psi0_file(out) -> str:
    [path] = glob.glob(str(out / "round_psi0_*.npz"))
    return path


def _outputs(out) -> dict:
    """Every file a run wrote, by name: the npz arrays as bytes, the text files as lines (untimed summary columns)."""
    outputs = {}
    for path in glob.glob(str(out / "*")):
        name = os.path.basename(path)
        if name.endswith(".npz"):
            saved = np.load(path)
            outputs[name] = {key: saved[key].tobytes() for key in saved.files}
            continue
        lines = open(path).read().splitlines()
        if name.startswith("round_summary"):
            kept = [i for i, column in enumerate(lines[0].split(",")) if _untimed(column)]
            lines = [[cell for i, cell in enumerate(line.split(",")) if i in kept] for line in lines]
        outputs[name] = lines
    return outputs


pytestmark = pytest.mark.skipif(not os.path.exists(N2_10O), reason="N2 (10e,10o) FCIDUMP not present")


@pytest.fixture(scope="module")
def uninterrupted(tmp_path_factory):
    out = tmp_path_factory.mktemp("uninterrupted")
    run = _run(out / "out", out / "cache", *ADMISSION)
    assert run.returncode == 0, run.stderr[-3000:]
    return out / "out"


def _stopped_after(tmp_path, round_number: int):
    """A run stopped by its stop file after ``round_number``, and its cache."""
    (tmp_path / "stop").write_text(f"{round_number}\n")
    run = _run(tmp_path / "stopped", tmp_path / "cache", *ADMISSION, "--file_that_stops_the_rounds", str(tmp_path / "stop"))
    assert run.returncode == 0, run.stderr[-3000:]
    return tmp_path / "stopped"


@pytest.mark.parametrize("round_number", [1, 3, 5])
def test_a_run_resumed_after_a_saved_round_writes_every_output_of_the_uninterrupted_run(uninterrupted, tmp_path, round_number):
    """Round 1: the next solve is ARPACK from the saved psi_0; round 3: admission rounds replayed; round 5: none admits."""
    stopped = _stopped_after(tmp_path, round_number)
    run = _run(tmp_path / "resumed", tmp_path / "cache", *ADMISSION,
               "--resume_after_the_rounds_in_round_psi0_file", _round_psi0_file(stopped))
    assert run.returncode == 0, run.stderr[-3000:]
    assert f"[RESUME] rounds 1-{round_number} replayed" in run.stderr
    assert run.stdout.count("(replayed)") == round_number
    expected, resumed = _outputs(uninterrupted), _outputs(tmp_path / "resumed")
    assert sorted(resumed) == sorted(expected)
    for name in expected:
        assert resumed[name] == expected[name], name


def test_a_resume_whose_stop_file_names_its_last_saved_round_writes_the_saved_run_again(tmp_path):
    """Only the last replayed round can end the run: a check of the replay alone, with no new solve."""
    stopped = _stopped_after(tmp_path, 3)
    run = _run(tmp_path / "resumed", tmp_path / "cache", *ADMISSION, "--file_that_stops_the_rounds", str(tmp_path / "stop"),
               "--resume_after_the_rounds_in_round_psi0_file", _round_psi0_file(stopped))
    assert run.returncode == 0, run.stderr[-3000:]
    assert all(line.endswith("(saved)") for line in run.stdout.splitlines() if "E0 =" in line)
    saved, resumed = _outputs(stopped), _outputs(tmp_path / "resumed")
    assert sorted(resumed) == sorted(saved)
    for name in saved:
        assert resumed[name] == saved[name], name


def test_a_resume_under_the_squared_admission_scorer_admits_the_same_sectors_and_rescores_the_saved_rounds(uninterrupted,
                                                                                                         tmp_path):
    """D_res > 1e-6 Ha^2 admits what sqrt(D_res) > 1e-3 Ha does: the same bag and psi_0, the history in the new scorer.
    An empty cache: the replayed rounds rebuild their admitted states."""
    stopped = _stopped_after(tmp_path, 3)
    run = _run(tmp_path / "resumed", tmp_path / "empty_cache", "--sector_admission_scorer", "support_residual_norm",
               "--sector_admission_threshold", "1e-06", "--resume_after_the_rounds_in_round_psi0_file", _round_psi0_file(stopped))
    assert run.returncode == 0, run.stderr[-3000:]
    expected, resumed = np.load(_round_psi0_file(uninterrupted)), np.load(_round_psi0_file(tmp_path / "resumed"))
    for key in ("energy", "alpha_strings", "beta_strings", "coefficients_round5", "first_drawn_round"):
        assert resumed[key].tobytes() == expected[key].tobytes(), key
    from rounds_of_a_saved_run import read_rows
    [history] = glob.glob(str(tmp_path / "resumed" / "round_history_*.csv"))
    scored = [row for row in read_rows(history) if row["admission_support_residual_norm"] is not None]
    assert {row["round"] for row in scored} >= {2, 3, 4}
    for row in scored:
        assert row["admission_score"] == pytest.approx(row["admission_support_residual_norm"], rel=1e-14)


def test_a_resume_with_other_draws_is_refused_at_the_first_replayed_round(tmp_path):
    stopped = _stopped_after(tmp_path, 2)
    command = _command(tmp_path / "resumed", tmp_path / "cache", *ADMISSION,
                       "--resume_after_the_rounds_in_round_psi0_file", _round_psi0_file(stopped))
    command[command.index("--seed") + 1] = "8"
    run = subprocess.run(command, cwd=_ROOT, capture_output=True, text=True, timeout=600)
    assert run.returncode != 0
    assert "round 1: the replayed bag" in run.stderr


def test_a_resume_needs_per_state_seeds_threshold_rounds_a_sampling_run_and_the_file(tmp_path):
    from main import make_parser, validate_arguments
    saved = tmp_path / "round_psi0_x.npz"
    saved.write_bytes(b"")
    base = _command(tmp_path / "out", tmp_path / "cache", *ADMISSION, "--resume_after_the_rounds_in_round_psi0_file", str(saved))[2:]
    validate_arguments(make_parser().parse_args(base))
    without_seeds = [a for a in base if a != "--per_state_seeding"]
    with pytest.raises(ValueError, match="replays draws"):
        validate_arguments(make_parser().parse_args(without_seeds))
    missing = base[:base.index(str(saved))] + [str(tmp_path / "absent.npz")]
    with pytest.raises(ValueError, match="no file"):
        validate_arguments(make_parser().parse_args(missing))


def test_the_companion_files_and_cells_are_read_as_main_wrote_them():
    from rounds_of_a_saved_run import cell_value, companion_file
    assert companion_file("/runs/round_psi0_n2_x.npz", "round_history") == "/runs/round_history_n2_x.csv"
    with pytest.raises(ValueError, match="not a round_psi0"):
        companion_file("/runs/sampled_sds_n2_x.txt", "round_history")
    assert [cell_value(c) for c in ("", "3", "1e-08", "-116.59", "6-8-10", "ucsf_1|ndets=2|lead_sen=2")] == \
        [None, 3, 1e-08, -116.59, "6-8-10", "ucsf_1|ndets=2|lead_sen=2"]


def test_an_uninterrupted_run_leaves_no_round_files_of_its_rounds_so_far(uninterrupted):
    """The run's own outputs hold every round, so the per-round copies (main.ROUNDS_SO_FAR) are removed at its end."""
    assert not glob.glob(str(uninterrupted / "rounds_so_far*"))


def _killed_after(tmp_path, at_least_rounds: int):
    """A run killed (SIGKILL, as at a wall-time limit) once its per-round files hold ``at_least_rounds`` rounds. It is
    stopped (SIGSTOP) as soon as they are seen, so it cannot start the next write; returns its rounds_so_far folder."""
    import signal
    import time
    from rounds_of_a_saved_run import read_rows
    out = tmp_path / "killed"
    process = subprocess.Popen(_command(out, tmp_path / "cache", *ADMISSION), cwd=_ROOT, stdout=subprocess.DEVNULL,
                               stderr=subprocess.DEVNULL)
    so_far = out / "rounds_so_far"
    try:
        deadline = time.time() + 600
        while time.time() < deadline:
            assert process.poll() is None, "the run ended before it could be killed"
            summaries = glob.glob(str(so_far / "round_summary_*.csv"))
            if summaries and len(read_rows(summaries[0])) >= at_least_rounds:
                process.send_signal(signal.SIGSTOP)
                break
            time.sleep(0.01)
        else:
            raise AssertionError("no round files appeared")
    finally:
        process.kill()
        process.wait()
    assert not glob.glob(str(out / "round_psi0_*.npz")), "a killed run has no outputs of its own"
    return so_far


@pytest.mark.parametrize("at_least_rounds", [2, 4])
def test_a_run_killed_mid_run_resumes_from_its_round_files_and_writes_every_output_of_the_uninterrupted_run(
        uninterrupted, tmp_path, at_least_rounds):
    so_far = _killed_after(tmp_path, at_least_rounds)
    saved = int(np.load(_round_psi0_file(so_far))["round"][-1])
    assert saved >= at_least_rounds
    run = _run(tmp_path / "resumed", tmp_path / "cache", *ADMISSION,
               "--resume_after_the_rounds_in_round_psi0_file", _round_psi0_file(so_far))
    assert run.returncode == 0, run.stderr[-3000:]
    assert f"[RESUME] rounds 1-{saved} replayed" in run.stderr
    expected, resumed = _outputs(uninterrupted), _outputs(tmp_path / "resumed")
    assert sorted(resumed) == sorted(expected)
    for name in expected:
        assert resumed[name] == expected[name], name


def test_the_round_files_after_a_round_are_the_files_a_run_stopped_after_that_round_writes(tmp_path):
    """rounds_so_far after round k holds what a run stopped by its stop file at round k writes, file for file, but for the
    last round's stop_reason: the stopped run ended there (stop_file), the killed one had not (empty)."""
    so_far = _killed_after(tmp_path, 3)
    saved = int(np.load(_round_psi0_file(so_far))["round"][-1])
    stopped = _stopped_after(tmp_path, saved)
    snapshot, final = _outputs(so_far), _outputs(stopped)
    assert set(snapshot) <= set(final)
    assert {name.split("_n2_")[0] for name in snapshot} == {"round_history", "round_summary", "scorer_diagnostics", "round_psi0"}
    for name in snapshot:
        if name.startswith("round_summary"):
            reason = snapshot[name][0].index("stop_reason")
            assert (snapshot[name][-1][reason], final[name][-1][reason]) == ("", "stop_file")
            snapshot[name][-1][reason] = final[name][-1][reason]
        assert snapshot[name] == final[name], name
