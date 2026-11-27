"""Rerun the UCJ-SQD baseline (split spins on, UCJ reps 3, shots 1e2-1e7, replicates 1-7) under the soft singlet penalty.

Every call is a stored pooled call (ucj_sqd_pooled_sweep_root_*/*/sweep_manifest.jsonl, the seeds of the A x B rows) with
--soft-singlet-penalty 0.2 written out, once as stored (U x U) and once with --pool-alpha-and-beta-strings false (A x B), into
this folder's sweep roots. One manifest line per call; the code state of the launch beside it."""
import json
import subprocess
import sys
import threading
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASELINES = HERE.parent
REPO = BASELINES.parent.parent
SOFT_SINGLET_PENALTY = "0.2"
WORKERS = 3
ARMS = {"pooled": "true", "a_times_b": "false"}      # arm -> --pool-alpha-and-beta-strings


def stored_pooled_calls() -> list[list[str]]:
    calls = {}
    for manifest in sorted(BASELINES.glob("ucj_sqd_pooled_sweep_root_*/*/sweep_manifest.jsonl")):
        for line in manifest.read_text().splitlines():
            record = json.loads(line)
            if "argv" in record:
                calls[tuple(record["argv"])] = record["argv"]
    return list(calls.values())


def rerun_argv(stored: list[str], arm: str) -> list[str]:
    argv = list(stored)
    argv[argv.index("--pool-alpha-and-beta-strings") + 1] = ARMS[arm]
    output = Path(argv[argv.index("--output_dir") + 1])
    argv[argv.index("--output_dir") + 1] = str(HERE / f"sweep_root_{arm}" / output.parent.name / output.name)
    return argv + ["--soft-singlet-penalty", SOFT_SINGLET_PENALTY]


def code_state(folder: Path) -> dict:
    folder.mkdir(parents=True)
    commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO, capture_output=True, text=True, check=True).stdout.strip()
    (folder / "git_diff_HEAD.patch").write_text(
        subprocess.run(["git", "diff", "HEAD"], cwd=REPO, capture_output=True, text=True, check=True).stdout)
    (folder / "git_status.txt").write_text(
        subprocess.run(["git", "status", "--porcelain"], cwd=REPO, capture_output=True, text=True, check=True).stdout)
    return {"git_commit": commit, "dirty": True, "code_state": folder.name}


def main() -> None:
    launch = datetime.now().strftime("%Y-%m-%dT%H-%M-%S")
    provenance = code_state(HERE / f"code_state_{launch}")
    calls = [(arm, rerun_argv(stored, arm)) for arm in ARMS for stored in stored_pooled_calls()]
    print(f"{len(calls)} calls, {WORKERS} at a time", flush=True)
    manifest, lock = HERE / "manifest.jsonl", threading.Lock()

    def run(arm: str, argv: list[str]) -> int:
        output = Path(argv[argv.index("--output_dir") + 1])
        output.mkdir(parents=True, exist_ok=True)
        start = datetime.now().isoformat()
        with open(output / "call.log", "w") as log:
            exit_code = subprocess.run(argv, cwd=REPO, stdout=log, stderr=subprocess.STDOUT).returncode
        record = {"arm": arm, "argv": argv, "start": start, "end": datetime.now().isoformat(), "exit_code": exit_code,
                  **provenance}
        with lock, open(manifest, "a") as handle:
            handle.write(json.dumps(record) + "\n")
        print(f"{arm} {output.parent.name}/{output.name} exit {exit_code}", flush=True)
        return exit_code

    with ThreadPoolExecutor(WORKERS) as pool:
        codes = list(pool.map(lambda call: run(*call), calls))
    print(f"done: {codes.count(0)} of {len(codes)} calls exited 0", flush=True)


if __name__ == "__main__":
    sys.exit(main())
