"""UCJ-SQD of N2 (10e,14o) at 1e8 shots, run outside the record and stitched into it afterwards (owner, 2026-10-26).

The record: the split-spins-on UCJ-SQD experiment of studies/old_adhoc_and_neg/n2_14o_sector_growth.toml (run 2026-10-07, 5 replicates,
reps 1-3, 1e4-1e7), which studies/n2_14o_window0-13_end_to_end.toml reads as a `dir` entry. Neither the sweep driver (a changed command
archives the replicate folder and reruns it) nor the UCJ wrapper (it skips a geometry whose results CSV exists) can add a budget to it,
so each replicate's recorded command is rerun with only --shots and --output_dir changed (same FCIDUMP, seed, reps 1-3, solver
tolerance, split spins, no rotation, CCSD sidecars), into a scratch folder; stitch_ucj_1e8.py appends the rows to the record.

First, as a reproduction check (not stitched), replicate 1 at 1e7 at every geometry: the code changed once since 2026-10-07 (bug ledger
R-52, the split-spin solve takes the lowest of 8 roots), and the rows must match the record's.

python experiments/manuscript_datapoints_queue_2026-10-26/run_ucj_1e8_in_scratch.py <scratch folder>
"""
import json
import os
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RECORD = REPO / "experiments/N2_14o_sweep_sector_growth/n2_14o_sector_growth_1.10+1.50+2.50_HF_ucj_tol1e-08_splitspins_pprot-none"
THREAD_VARS = ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS',
               'PYCI_NUM_THREADS')      # as sqdlab.sweep runs every driver


def recorded_commands():
    """(geometry, replicate) -> the argv of the latest successful UCJ call of the record."""
    out = {}
    for line in (RECORD / "sweep_manifest.jsonl").read_text().splitlines():
        record = json.loads(line)
        if record.get("stage") == "ucj" and record.get("exit_code") == 0 and "group" in record:
            out[(record["group"], record["replicate"])] = record["argv"]
    return out


def changed(argv, shots, output):
    argv = list(argv)
    for flag, value in (("--shots", str(shots)), ("--output_dir", str(output))):
        argv[argv.index(flag) + 1] = value
    argv[0] = sys.executable
    return argv


def main(scratch):
    scratch = Path(scratch).resolve()
    logs = HERE / "logs" / "ucj"
    logs.mkdir(parents=True, exist_ok=True)
    commands = recorded_commands()
    assert sorted(commands) == [(g, r) for g in ("1.10", "1.50", "2.50") for r in range(1, 6)], sorted(commands)
    calls = [("reproduction_1e7", g, 1, changed(commands[(g, 1)], 10_000_000, scratch / "reproduction_1e7" / g / "replicate_1"))
             for g in ("1.10", "1.50", "2.50")]
    calls += [("shots_1e8", g, r, changed(commands[(g, r)], 100_000_000, scratch / "shots_1e8" / g / f"replicate_{r}"))
              for g in ("1.10", "1.50", "2.50") for r in range(1, 6)]
    commit = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO, text=True).strip()
    env = {**os.environ, **{k: "1" for k in THREAD_VARS}}
    for kind, geometry, replicate, argv in calls:
        output = Path(argv[argv.index("--output_dir") + 1])
        if any(output.glob("Results_*/standard_sqd_results_*.csv")):
            print(f"{kind} {geometry} replicate {replicate}: done already, skipped", flush=True)
            continue
        output.mkdir(parents=True, exist_ok=True)
        log = logs / f"{kind}_{geometry}_replicate_{replicate}.log"
        record = {"kind": kind, "geometry": geometry, "replicate": replicate, "argv": argv, "output": str(output), "git_commit": commit,
                  "start": datetime.now(timezone.utc).isoformat(), "log": str(log)}
        with log.open("w") as fh:
            code = subprocess.run(argv, cwd=REPO, env=env, stdout=fh, stderr=subprocess.STDOUT).returncode
        record.update(end=datetime.now(timezone.utc).isoformat(), exit_code=code)
        with (logs / "ucj_calls.jsonl").open("a") as fh:
            fh.write(json.dumps(record) + "\n")
        print(f"{kind} {geometry} replicate {replicate}: exit {code}", flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
