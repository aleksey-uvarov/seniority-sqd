"""Regression checks for the cluster launcher's completion and round monitoring."""
import importlib.util
from pathlib import Path
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "experiments" / "ref_scripts"
SPEC = importlib.util.spec_from_file_location("trillium_guard", SCRIPTS / "guard_rounds_against_wall_time_and_node_memory.py")
guard = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = guard
SPEC.loader.exec_module(guard)


def cell_at(tmp_path):
    stdout, stderr = tmp_path / "stdout", tmp_path / "stderr"
    stdout.touch()
    stderr.touch()
    return guard.Cell(tmp_path, 123, stdout, stderr, tmp_path / "stop")


def test_round_start_is_seen_before_admission_prints_anything(tmp_path):
    cell = cell_at(tmp_path)
    cell.stdout.write_text("\n  -- round 2 [started_epoch=1000.000000]\n")
    guard.read_new_lines(cell, "job1", 1060, resident_bytes=10 * 2**30)
    assert cell.round_in_progress == 2
    assert cell.round_started == 1000
    assert cell.peak_resident_bytes == 10 * 2**30
    with cell.stdout.open("a") as out:
        out.write("admission finished\n(1000 total)\nE0 = -116.00000000 Ha\n")
    guard.read_new_lines(cell, "job1", 8260, resident_bytes=12 * 2**30)
    assert cell.solved[-1][1:4] == (7260, 1000, 12 * 2**30)


def test_short_legacy_round_keeps_a_conservative_time_and_observed_memory(tmp_path):
    cell = cell_at(tmp_path)
    cell.stdout.write_text("-- round 1\n(1000 total)\nE0 = -116.00000000 Ha\n")
    guard.read_new_lines(cell, "job1", 1000, resident_bytes=10 * 2**30)
    assert cell.last_round_seconds() >= 60
    assert cell.solved[-1][3] == 10 * 2**30
    guard.apply_wall_time_rule(cell, 1000, deadline=1100, margin=0)
    assert cell.stop_file.is_file()


def test_rounds_observed_together_keep_their_distinct_start_times(tmp_path):
    cell = cell_at(tmp_path)
    cell.stdout.write_text("-- round 1 [started_epoch=900.000000]\n(252 total)\nE0 = -116.00000000 Ha\n"
                           "-- round 2 [started_epoch=930.000000]\n(1000 total)\nE0 = -116.10000000 Ha\n")
    guard.read_new_lines(cell, "job1", 950, resident_bytes=10 * 2**30)
    # Poll time is an upper bound on the end, conservatively overestimating earlier rounds.
    assert [row[1] for row in cell.solved] == [50, 20]
    assert all(row[3] == 10 * 2**30 for row in cell.solved)


@pytest.mark.parametrize("reason", ["energy_lowering_below_threshold", "stop_file"])
@pytest.mark.parametrize("exit_code", [0, 1])
def test_launcher_requires_successful_exports_before_marking_finished(tmp_path, reason, exit_code):
    cell = tmp_path / "cell"
    part = cell / "part_1"
    part.mkdir(parents=True)
    (part / "main.stdout").write_text(f"run ends after round 2: {reason}\n")
    (part / "exit_code").write_text(f"{exit_code}\n")
    if reason == "stop_file":
        (cell / "stopped_by_guard").write_text("memory after round 2\n")
    # Exercise the launcher's actual finalization block with one already completed child.
    script = (SCRIPTS / "run_fe2s2_22e16o_b_eps2_sweep_trillium.sh").read_text()
    finalization = script[script.rindex('for i in "${!PIDS[@]}"; do'):script.index('kill "$GUARD_PID"')]
    setup = 'set -uo pipefail\ntrue &\nPIDS=($!)\nCELLS=("$1")\nPARTS=("$2")\n'
    run = subprocess.run(["bash", "-c", setup + finalization, "test", str(cell), str(part)],
                         capture_output=True, text=True)
    assert run.returncode == 0, run.stderr
    assert (cell / "finished").exists() == (exit_code == 0)
    assert (cell / "crashed_parts").exists() == (exit_code != 0)
