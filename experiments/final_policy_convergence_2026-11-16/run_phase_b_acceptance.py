"""Phase B acceptance runs of the final policy convergence (ledger docs/unsolved/2026-11-16_final_policy_convergence.md, section 5;
design: PHASE_B_ACCEPTANCE_DESIGN.md next to this file).

Every call is a stored pi/5 command run again with the code of the main checkout as it is at launch (owner, 2026-11-17: the
rewiring happens on main), so that a rewired step can be compared with records made before it:
  residual_from_generated_determinants   the stored pi/5 headline (default pair order, every candidate rebuilt): admission and
                                         exact PT read H|psi_0> on the determinants generated from the bag
  states_built_at_admission              the Fermi-distance arm of 2026-11-17 (only admitted states rebuilt): a sector's state
                                         is built when the sector is admitted, with no pool. Its cache starts empty and it has
                                         no warm-up: nothing is built before the sampling run
The job plumbing is experiments/run_cheap_pair_excitation_orders.py of this checkout, imported, not copied; the arms are those of
run_iteration1_arms.py.

Usage: <venv python> run_phase_b_acceptance.py --step residual_from_generated_determinants [--families n2_10o fe2s2_10o]
           [--replicates 1 2 3] [--max-parallel 5] [--dry-run]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
import threading
import time
from pathlib import Path
from typing import List

HERE = Path(__file__).resolve().parent
CODE = HERE.parents[1]
sys.path.insert(0, str(CODE / "experiments"))
import run_cheap_pair_excitation_orders as runner  # noqa: E402

CAP = "fifth_pi"
ROUNDS = "3,5"
DONOR_FLAG = "--en-csf-angle-donor-source"
# step -> flags set on the stored headline's sampling command (None removes the flag), the pair order, and whether the run
# starts from the reference's UCSF cache with a warm-up (a pool of states) or from an empty one
STEPS = {
    "residual_from_generated_determinants": dict(pool=True),
    "states_built_at_admission": dict(set={DONOR_FLAG: "round_admitted_candidates"}, order="fermi_level_distance", pool=False),
}
# the files a run executes: hashed at launch and every minute while jobs run
RUN_PATH_CODE = ["main.py", "standard_sqd.py", "sqd.py", "utils_sample_reallocation_optimized.py", "orbital_rotation_utils.py",
                 "psi0_referenced_angles.py", "csf_span_screen.py", "csf_ucsf_cache.py", "select_ia_pairs_parallel.py",
                 "per_csf_thetas.py", "utilcsf.py", "en_csf_angle_options.py", "ucsf_pair_excitation_orders.py",
                 "experiments/parameter_sweep_naive_grid_search.py", "experiments/run_cheap_pair_excitation_orders.py"]


def order_flags(order, family: str) -> List[str]:
    if order is None:
        return []
    flags = ["--ucsf-pair-excitation-order", order]
    if order == "fermi_level_distance" and family.startswith("fe2s2"):
        flags.append("--fermi-level-distance-in-any-frame")      # an orbital-index distance in the CASSCF frame
    return flags


def jobs_for_step(step: str, family: str, replicates: List[int], data: Path) -> List[runner.Job]:
    spec, settings = runner.FAMILIES[family], STEPS[step]
    cache_dir = str(data / spec["cache"])
    order = order_flags(settings.get("order"), family)
    out = []
    for group, template in runner.templates(family, CAP).items():
        if group not in spec["groups"]:
            continue
        sample = runner.portable(template["sample"])
        for flag, value in settings.get("set", {}).items():
            sample = runner.set_flag(sample, flag, value)
        sample = runner.set_flag(sample, runner.CAP_FLAG, CAP)
        sample = runner.set_flag(sample, "--cache-dir", cache_dir)
        name = f"{step}::{family}::{group}"
        warm = [runner.PYTHON, runner.DRIVER]
        for flag in runner.WARMUP_FLAGS:
            if runner.flag_value(sample, flag) is not None:
                warm += [flag, runner.flag_value(sample, flag)]
        warm += ["--adaptive-sampling", "false", "--shots", str(min(spec["shots"])), "--enforce-spin-symmetry", "false",
                 "--per-state-seeding", "false", "--rotate-orbitals", "false", "--sample-only", "--cache-dir", cache_dir,
                 "--output-dir", str(data / "warmups" / family / group), "--seed", "42", "--match-seed", "--n-jobs", "1",
                 "--nparal", "1"] + order
        warm_name = f"warmup::{name}"
        if settings["pool"]:
            out.append(runner.Job(warm_name, ["/usr/bin/time", "-l"] + warm,
                                  data / "logs" / "warmups" / f"{family}__{group}.log", spec["memory_gb"]))
        for replicate in replicates:
            run_dir = data / "end_to_end" / family / group / f"replicate_{replicate}" / "en"
            seed = str(runner.replicate_seed(family, template, group, replicate))
            argv = runner.set_flag(sample, "--shots", ",".join(str(s) for s in spec["shots"]))
            argv = runner.set_flag(argv, "--adaptive-n-rounds", ROUNDS)
            argv = runner.set_flag(argv, "--output-dir", str(run_dir))
            argv = runner.set_flag(argv, "--seed", seed) + order
            stem = f"{family}__{group}__replicate_{replicate}"
            sample_name = f"sample::{name}::{replicate}"
            out.append(runner.Job(sample_name, ["/usr/bin/time", "-l"] + argv,
                                  data / "logs" / "end_to_end" / f"{stem}__sample.log", spec["memory_gb"],
                                  after=[warm_name] if settings["pool"] else []))
            pp = runner.portable(template["pp"])
            results = runner.flag_value(pp, "--jsonl-dir").split("/")[-1]
            for flag in ("--jsonl-dir", "--sds-dir", "--output-dir"):
                pp = runner.set_flag(pp, flag, str(run_dir / results))
            pp = runner.set_flag(pp, "--shots", ",".join(str(s) for s in spec["shots"]))
            pp = runner.set_flag(pp, "--seed", seed)
            out.append(runner.Job(f"pp::{name}::{replicate}", ["/usr/bin/time", "-l"] + pp,
                                  data / "logs" / "end_to_end" / f"{stem}__pp.log", spec["memory_gb"], after=[sample_name]))
    return out


def code_hash() -> str:
    digest = hashlib.sha256()
    for name in RUN_PATH_CODE:
        digest.update(name.encode() + (CODE / name).read_bytes())
    return digest.hexdigest()[:16]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--step", required=True, choices=list(STEPS))
    parser.add_argument("--families", nargs="+", default=["n2_10o", "fe2s2_10o"], choices=["n2_10o", "fe2s2_10o"])
    parser.add_argument("--replicates", nargs="+", type=int, default=[1, 2, 3])
    parser.add_argument("--max-parallel", type=int, default=5)
    parser.add_argument("--memory-reserve-gb", type=float, default=3.0)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    data = HERE / "phase_b_acceptance_runs" / args.step
    jobs = [job for family in args.families for job in jobs_for_step(args.step, family, args.replicates, data)]
    if args.dry_run:
        for job in jobs:
            if job.name.startswith("sample::") and job.name.endswith(f"::{args.replicates[0]}"):
                print(job.name, " ".join(job.argv[2:]))
        print(f"{len(jobs)} jobs: {sum(j.name.startswith('warmup::') for j in jobs)} warm-ups, "
              f"{sum(j.name.startswith('sample::') for j in jobs)} sampling, {sum(j.name.startswith('pp::') for j in jobs)} "
              f"post-processing; already done: {sum(runner.finished(j) for j in jobs)}")
        return

    # copy-on-write clones of the reference's UCSF caches (APFS: no extra disk until a file changes)
    for family in args.families if STEPS[args.step]["pool"] else []:
        cache = runner.FAMILIES[family]["cache"]
        if not (data / cache).is_dir():
            data.mkdir(parents=True, exist_ok=True)
            subprocess.run(["cp", "-Rc", str(runner.DATA.resolve() / cache), str(data / cache)], check=True)

    launch = data / "logs" / time.strftime("launch_%Y-%m-%dT%H-%M-%S")
    launch.mkdir(parents=True)
    git = lambda *a: subprocess.run(["git", "-C", str(CODE), *a], capture_output=True, text=True).stdout  # noqa: E731
    (launch / "code_commit.txt").write_text(git("rev-parse", "HEAD") + git("status", "--short", "--untracked-files=no"))
    (launch / "code_diff_at_launch.patch").write_text(git("diff", "HEAD"))
    (launch / "jobs_planned.json").write_text(json.dumps([dict(job=j.name, argv=j.argv) for j in jobs], indent=1))
    hashes = data / "logs" / "code_hashes.log"
    stop = threading.Event()

    def watch():
        last = None
        while True:
            current = code_hash()
            if current != last:
                with hashes.open("a") as handle:
                    handle.write(f"{time.strftime('%Y-%m-%dT%H:%M:%S')} {current} {'at launch' if last is None else 'CHANGED'}\n")
                last = current
            if stop.wait(60):
                break
    watcher = threading.Thread(target=watch, daemon=True)
    watcher.start()
    print(f"{len(jobs)} jobs ({sum(runner.finished(j) for j in jobs)} already done)", flush=True)
    failures = runner.run_jobs(jobs, args.max_parallel, args.memory_reserve_gb, data / "logs" / "jobs.jsonl")
    stop.set()
    watcher.join()
    with hashes.open("a") as handle:
        handle.write(f"{time.strftime('%Y-%m-%dT%H:%M:%S')} {code_hash()} at end\n")
    print(f"done; {failures} failed", flush=True)
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
