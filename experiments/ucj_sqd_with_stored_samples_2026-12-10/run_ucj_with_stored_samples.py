"""UCJ-SQD baselines rerun with their sampled determinants stored (owner, 2026-12-10): replicates 1-5 of the 14o N2 (1.10, 1.50, 2.50 A),
the 10o N2 and the [2Fe-2S] (10e,10o) baselines. Every call is a stored call (its manifest's argv: same seed, shots, reps, solve) with
--samples-dir, so one draw per (molecule, shots, reps, seed) is written by the first arm that needs it and read by the others.
Output: <out_root>/<arm>/<molecule>/replicate_<k>/..., samples in <out_root>/samples/. A unit (molecule, replicate) runs its arms in turn;
units run --workers at a time. The first unit runs alone as a timed probe (--probe_unit_only stops after it).

PYTHONPATH=. .venv/bin/python experiments/ucj_sqd_with_stored_samples_2026-12-10/run_ucj_with_stored_samples.py --out_root run_1 [--dry_run]
"""
import argparse
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
EXPERIMENTS = REPO / "experiments"
B14 = EXPERIMENTS / "baselines_14o_2026-11-30"
SECTOR_GROWTH = EXPERIMENTS / "N2_14o_sweep_sector_growth"
B10 = EXPERIMENTS / "baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25"
SOFT = B10 / "ucj_sqd_soft_singlet_penalty_2026-11-26"
NOSPLIT_10O = B10 / "ucj_sqd_sampled_determinants_only_sweep_root_n2"
NOSPLIT_FE2S2 = B10 / "ucj_sqd_sampled_determinants_only_sweep_root_fe2s2"
# (arm, stored manifest), in the order a unit runs them. The three arms of the baseline tables, and at 14o the 1e8 calls
ARMS = [
    ("sampled_determinants_only_14o", SECTOR_GROWTH / "n2_14o_sector_growth_1.10+1.50+2.50_HF_ucj_tol1e-08_nosplitspins_pprot-none_softsingletpenalty0.2/sweep_manifest.jsonl"),
    ("pooled_14o", B14 / "ucj_sqd_pooled_alpha_and_beta_strings/runs_manifest.jsonl"),
    ("sampled_determinants_only_1e8_14o", B14 / "ucj_sqd_sampled_determinants_only_1e8/runs_manifest.jsonl"),
    ("pooled_1e8_14o", B14 / "ucj_sqd_pooled_alpha_and_beta_strings_1e8/runs_manifest.jsonl"),
    ("sampled_determinants_only_10o", next(NOSPLIT_10O.glob("*/sweep_manifest.jsonl"))),
    ("sampled_determinants_only_10o_fe2s2", next(NOSPLIT_FE2S2.glob("*/sweep_manifest.jsonl"))),
    ("a_times_b_10o", SOFT / "sweep_root_a_times_b/sweep_manifest.jsonl"),
    ("pooled_10o", SOFT / "sweep_root_pooled/sweep_manifest.jsonl"),
]
REPLICATES = 5
THREADS = "2"


def stored_calls(arm: str, manifest: Path) -> list[dict]:
    """The stored calls of one arm with replicate <= REPLICATES: their argv, molecule, replicate and the old output directory."""
    out = []
    for line in manifest.read_text().splitlines():
        row = json.loads(line)
        argv = row["argv"]
        old = Path(argv[argv.index("--output_dir") + 1])
        replicate = int(old.name.split("_")[1])
        if replicate > REPLICATES or row.get("exit_code", 0) != 0:
            continue
        molecule = Path(argv[2]).name.rsplit("_FCIDUMP", 1)[0]
        out.append(dict(arm=arm, molecule=molecule, replicate=replicate, argv=argv, old=str(old)))
    return out


def with_new_output(call: dict, root: Path) -> dict:
    argv = list(call["argv"])
    position = argv.index("--output_dir")
    new = root / call["arm"] / call["molecule"] / f"replicate_{call['replicate']}"
    argv[position + 1] = str(new)
    return {**call, "argv": [*argv, "--samples-dir", str(root / "samples")], "new": str(new)}


def units(root: Path) -> list[tuple[tuple[str, int], list[dict]]]:
    grouped: dict[tuple[str, int], list[dict]] = {}
    for arm, manifest in ARMS:
        for call in stored_calls(arm, manifest):
            grouped.setdefault((call["molecule"], call["replicate"]), []).append(with_new_output(call, root))
    return sorted(grouped.items(), key=lambda unit: (unit[0][1], unit[0][0]))


def run_unit(unit, root: Path) -> bool:
    (molecule, replicate), calls = unit
    env = {**os.environ, "PYTHONPATH": str(REPO), "PYTHONUNBUFFERED": "1",
           **{k: THREADS for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "PYCI_NUM_THREADS")}}
    ok = True
    for call in calls:
        Path(call["new"]).mkdir(parents=True, exist_ok=True)
        start, t0 = datetime.now(timezone.utc).isoformat(), time.time()
        with (root / "logs" / f"{call['arm']}__{molecule}__replicate_{replicate}.log").open("w") as fh:
            code = subprocess.run(call["argv"], cwd=REPO, env=env, stdout=fh, stderr=subprocess.STDOUT).returncode
        wall = time.time() - t0
        record = dict(arm=call["arm"], molecule=molecule, replicate=replicate, argv=call["argv"], old_output=call["old"], new_output=call["new"],
                      start=start, wall_seconds=wall, exit_code=code,
                      git_commit=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO, text=True).strip())
        with (root / "runs_manifest.jsonl").open("a") as fh:
            fh.write(json.dumps(record) + "\n")
        print(f"{datetime.now(timezone.utc):%H:%M:%S} {call['arm']} {molecule} replicate {replicate}: exit {code}, {wall / 60:.1f} min", flush=True)
        ok &= code == 0
    return ok


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out_root", required=True)
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--probe_unit_only", action="store_true")
    parser.add_argument("--dry_run", action="store_true")
    args = parser.parse_args()
    root = HERE / args.out_root
    todo = units(root)
    if args.dry_run:
        for (molecule, replicate), calls in todo:
            print(molecule, replicate, [call["arm"] for call in calls])
        print(len(todo), "units,", sum(len(calls) for _, calls in todo), "calls")
        return
    (root / "logs").mkdir(parents=True, exist_ok=True)
    (root / "samples").mkdir(exist_ok=True)
    finished = {(r["molecule"], r["replicate"], r["arm"]) for r in map(json.loads, (root / "runs_manifest.jsonl").read_text().splitlines())
                if r["exit_code"] == 0} if (root / "runs_manifest.jsonl").exists() else set()
    todo = [(key, [c for c in calls if (key[0], key[1], c["arm"]) not in finished]) for key, calls in todo]
    todo = [unit for unit in todo if unit[1]]
    if not run_unit(todo[0], root) or args.probe_unit_only:
        return
    with ThreadPoolExecutor(args.workers) as pool:
        results = list(pool.map(lambda unit: run_unit(unit, root), todo[1:]))
    print("all units ok" if all(results) else "some calls failed: see runs_manifest.jsonl", flush=True)


if __name__ == "__main__":
    main()
