"""Replay stored UCJ-SQD experiments under the soft singlet penalty: every stored call, token for token, plus --soft-singlet-penalty,
into <stored experiment>_softsingletpenalty<lambda>/ with the same layout (sweep_manifest.jsonl, one log per call)."""
import json
import subprocess
import sys
import threading
import uuid
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
SOFT_SINGLET_PENALTY = "0.2"
WORKERS = 2
EXPERIMENTS = [
    "experiments/N2_sweep_important_reruns/n2_1.10+1.50+2.50_HF_ucj_tol1e-08_splitspins_pprot-none",
    "experiments/Fe2S2_sweep_end_to_end_2026-10-21/fe2s2_10o_end_to_end_fe2s2_reopt_ucj_ccsdreference-input_allownonconvergedccsd_tol1e-08_pprot-none",
    "experiments/N2_14o_sweep_sector_growth/n2_14o_sector_growth_1.10+1.50+2.50_HF_ucj_tol1e-08_splitspins_pprot-none",
    # without split spins: the penalty in the span of the sampled determinants
    "experiments/N2_14o_sweep_sector_growth/n2_14o_sector_growth_1.10+1.50+2.50_HF_ucj_tol1e-08_nosplitspins_pprot-none",
    *(str(p.relative_to(REPO)) for root in ("n2", "fe2s2")
      for p in sorted((REPO / "experiments/baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25"
                       / f"ucj_sqd_sampled_determinants_only_sweep_root_{root}").glob("*"))
      if p.is_dir() and not p.name.endswith(f"_softsingletpenalty{SOFT_SINGLET_PENALTY}")),       # the stored experiments, not the replays
]


def penalized(stored: Path) -> Path:
    return stored.with_name(f"{stored.name}_softsingletpenalty{SOFT_SINGLET_PENALTY}")


def stored_calls(stored: Path) -> list[dict]:
    calls = {}
    for line in (stored / "sweep_manifest.jsonl").read_text().splitlines():
        record = json.loads(line)
        if record.get("stage") == "ucj" and "argv" in record:
            calls.setdefault(tuple(record["argv"]), record)
    return list(calls.values())


def replayed(record: dict, stored: Path) -> dict:
    argv = [a.replace(str(stored), str(penalized(stored))) for a in record["argv"]] + ["--soft-singlet-penalty", SOFT_SINGLET_PENALTY]
    return {**record, "argv": argv, "output": record["output"].replace(str(stored), str(penalized(stored)))}


def main() -> None:
    commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO, capture_output=True, text=True, check=True).stdout.strip()
    jobs = []
    for experiment in EXPERIMENTS:
        stored = REPO / experiment
        penalized(stored).mkdir(exist_ok=False)
        jobs += [(penalized(stored), replayed(record, stored)) for record in stored_calls(stored)]
    print(f"{len(jobs)} calls, {WORKERS} at a time", flush=True)
    lock = threading.Lock()

    def run(root: Path, record: dict) -> int:
        log = root / f"ucj_{uuid.uuid4().hex}.log"
        start = datetime.now(timezone.utc).isoformat()
        with open(log, "w") as handle:
            exit_code = subprocess.run(record["argv"], cwd=REPO, stdout=handle, stderr=subprocess.STDOUT).returncode
        done = {**record, "log": str(log), "start": start, "end": datetime.now(timezone.utc).isoformat(), "exit_code": exit_code,
                "git_commit": commit, "dirty": True}
        with lock, open(root / "sweep_manifest.jsonl", "a") as handle:
            handle.write(json.dumps(done) + "\n")
        print(f"{root.name[-60:]} {Path(record['output']).parent.name}/{Path(record['output']).name} exit {exit_code}", flush=True)
        return exit_code

    with ThreadPoolExecutor(WORKERS) as pool:
        codes = list(pool.map(lambda job: run(*job), jobs))
    print(f"done: {codes.count(0)} of {len(codes)} calls exited 0", flush=True)


if __name__ == "__main__":
    sys.exit(main())
