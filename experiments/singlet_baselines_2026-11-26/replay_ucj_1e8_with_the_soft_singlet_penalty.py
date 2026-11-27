"""N2 (10e,14o) UCJ-SQD at 1e8 shots under the soft singlet penalty, stitched into the penalized replay (owner, 2026-11-26).

    python experiments/singlet_baselines_2026-11-26/replay_ucj_1e8_with_the_soft_singlet_penalty.py run
    python experiments/singlet_baselines_2026-11-26/replay_ucj_1e8_with_the_soft_singlet_penalty.py stitch

The any-spin record's 1e8 rows were stitched in after its sweep (experiments/manuscript_datapoints_queue_2026-10-26/), so the replay of its
sweep manifest has none. run: each replayed command (the penalized folder's sweep_manifest.jsonl) with only --shots and --output_dir
changed, into ucj_1e8_outputs/, three at a time, one thread each (as the stitch of 2026-10-26). stitch: checks every call against the
any-spin record's 1e8 row of the same cell (same seed and determinants, so the same samples; <H> not below its energy; status success),
then appends the rows to the penalized folder's results CSVs (backup_before_stitch_1e8/ first) and writes stitched_1e8_2026-11-27.json there.
"""
import csv
import io
import json
import os
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
ANY_SPIN = REPO / "experiments/N2_14o_sweep_sector_growth/n2_14o_sector_growth_1.10+1.50+2.50_HF_ucj_tol1e-08_splitspins_pprot-none"
PENALIZED = ANY_SPIN.with_name(ANY_SPIN.name + "_softsingletpenalty0.2")
OUTPUTS = HERE / "ucj_1e8_outputs"
E8 = "100000000"
THREAD_VARS = ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS',
               'PYCI_NUM_THREADS')


def results_csv(folder: Path) -> Path:
    [path] = folder.glob("Results_*/standard_sqd_results_*.csv")
    return path


def rows(path: Path) -> list[dict]:
    return list(csv.DictReader(io.StringIO(path.read_text())))


def replayed_commands() -> dict[tuple[str, int], list[str]]:
    """(geometry, replicate) -> the argv of the penalized replay's successful UCJ call."""
    out = {}
    for line in (PENALIZED / "sweep_manifest.jsonl").read_text().splitlines():
        record = json.loads(line)
        if record.get("stage") == "ucj" and record.get("exit_code") == 0:
            folder = Path(record["argv"][record["argv"].index("--output_dir") + 1])
            out[(folder.parent.name, int(folder.name.removeprefix("replicate_")))] = record["argv"]
    return out


def run() -> None:
    commands = replayed_commands()
    assert sorted(commands) == [(g, r) for g in ("1.10", "1.50", "2.50") for r in range(1, 6)], sorted(commands)
    state = OUTPUTS / "code_state"
    state.mkdir(parents=True, exist_ok=True)
    for name, git in (("HEAD.txt", ["rev-parse", "HEAD"]), ("git_diff_HEAD.patch", ["diff", "HEAD"]), ("git_status.txt", ["status", "--porcelain"])):
        (state / name).write_text(subprocess.check_output(["git", *git], cwd=REPO, text=True))
    env = {**os.environ, **{k: "1" for k in THREAD_VARS}}

    def call(key: tuple[str, int]) -> None:
        argv = list(commands[key])
        output = OUTPUTS / key[0] / f"replicate_{key[1]}"
        for flag, value in (("--shots", E8), ("--output_dir", str(output))):
            argv[argv.index(flag) + 1] = value
        if any(output.glob("Results_*/standard_sqd_results_*.csv")):
            return
        output.mkdir(parents=True, exist_ok=True)
        record = {"geometry": key[0], "replicate": key[1], "argv": argv, "start": datetime.now(timezone.utc).isoformat()}
        with (output / "call.log").open("w") as log:
            record["exit_code"] = subprocess.run(argv, cwd=REPO, env=env, stdout=log, stderr=subprocess.STDOUT).returncode
        record["end"] = datetime.now(timezone.utc).isoformat()
        with (OUTPUTS / "calls.jsonl").open("a") as fh:
            fh.write(json.dumps(record) + "\n")
        print(f"{key[0]} replicate {key[1]}: exit {record['exit_code']}", flush=True)

    with ThreadPoolExecutor(3) as pool:
        list(pool.map(call, sorted(commands)))


def stitch() -> None:
    appended, ok = [], True
    for g in ("1.10", "1.50", "2.50"):
        for r in range(1, 6):
            new = rows(results_csv(OUTPUTS / g / f"replicate_{r}"))
            partner = {x["reps"]: x for x in rows(results_csv(ANY_SPIN / g / f"replicate_{r}")) if x["shots"] == E8}
            for x in new:
                p = partner[x["reps"]]
                good = (x["status"] == "success" and x["shots"] == E8 and x["seed"] == p["seed"] and x["SDs_final"] == p["SDs_final"]
                        and float(x["E"]) >= float(p["E"]) - 1e-9 and x["soft_singlet_penalty"] == "0.2")
                ok &= good and len(new) == 3
                print(f"  {g} replicate {r} reps {x['reps']}: {'ok' if good else 'FAILED'}  {x['SDs_final']} dets  "
                      f"E {float(x['E']):.6f} (any spin {float(p['E']):.6f})  <S^2> {x['S2']}  {float(x['execution_time']):.0f} s")
    if not ok:
        sys.exit("check failed: nothing stitched")
    calls = [json.loads(line) for line in (OUTPUTS / "calls.jsonl").read_text().splitlines()]
    for g in ("1.10", "1.50", "2.50"):
        for r in range(1, 6):
            target, source = results_csv(PENALIZED / g / f"replicate_{r}"), results_csv(OUTPUTS / g / f"replicate_{r}")
            old, new = target.read_text(), source.read_text()
            if any(x["shots"] == E8 for x in rows(target)):
                continue
            assert old.split("\n", 1)[0] == new.split("\n", 1)[0], f"{target}: header differs"
            backup = HERE / "backup_before_stitch_1e8" / target.relative_to(PENALIZED)
            backup.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(target, backup)
            target.write_text(old + ("" if old.endswith("\n") else "\n") + new.split("\n", 1)[1])
            assert target.read_text().startswith(old) and len(rows(target)) == len(rows(backup)) + len(rows(source))
            [c] = [c for c in calls if (c["geometry"], c["replicate"], c["exit_code"]) == (g, r, 0)]
            appended.append({"file": str(target.relative_to(REPO)), "rows_appended": len(rows(source)), "backup": str(backup.relative_to(REPO)), "call": c})
    (PENALIZED / "stitched_1e8_2026-11-27.json").write_text(json.dumps({
        "what": "UCJ-SQD at 1e8 shots under the soft singlet penalty 0.2, reps 1-3, every geometry and replicate, appended to this replay's "
                "results CSVs, as the any-spin record's 1e8 rows were (2026-10-26)",
        "how": "experiments/singlet_baselines_2026-11-26/replay_ucj_1e8_with_the_soft_singlet_penalty.py: each replayed command with only --shots "
               "and --output_dir changed; checked against the any-spin 1e8 row of the same cell (same seed and determinants, <H> not below it)",
        "code_state": str((OUTPUTS / "code_state").relative_to(REPO)), "stitched_at": datetime.now(timezone.utc).isoformat(),
        "appended": appended}, indent=2) + "\n")
    print(f"stitched {len(appended)} files")


if __name__ == "__main__":
    {"run": run, "stitch": stitch}[sys.argv[1]]()
