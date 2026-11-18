"""Iteration-1 arms of the final policy convergence (ledger docs/unsolved/2026-11-16_final_policy_convergence.md; design:
DECLARED_DESIGN.md next to this file).

Every call is the stored pi/5 headline sampling command (experiments/{N2,Fe2S2}_sweep_angle_cap_magnitudes_2026-11-11, groups
*_anglecap-fifth_pi) with the arm's flags changed, run with the code of the cheap-pair-excitation-orders checkout (owner, gate
G0: no new worktree). The job plumbing (templates from the stored sweep manifests, the memory-gated job loop, the done markers)
is that checkout's experiments/run_cheap_pair_excitation_orders.py, imported, not copied.

Usage: <venv python> run_iteration1_arms.py [--arms ...] [--families n2_10o fe2s2_10o] [--max-parallel 6] [--dry-run]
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
CODE = Path("/Users/rodrigo/Desktop/my_repos/seniority-sqd-cheap-pair-excitation-orders")
sys.path.insert(0, str(CODE / "experiments"))
import run_cheap_pair_excitation_orders as runner  # noqa: E402

DATA = HERE / "iteration1_runs"
CAP = "fifth_pi"
ROUNDS = "3,5"
DONOR_FLAG = "--en-csf-angle-donor-source"
ADMITTED_ONLY = {DONOR_FLAG: "round_admitted_candidates"}
# arm -> flags set on the reference's sampling command (None removes the flag), the pair order, the method folder, replicates
ARMS = {
    "reference_rerun": dict(replicates=[1]),
    "fixed_reference": dict(set={"--en-csf-angle-reference": "fixed_reference", DONOR_FLAG: None}),
    "admitted_only_rebuild": dict(set=ADMITTED_ONLY),
    "tractable__two_state_lowering_vs_own_csf": dict(set=ADMITTED_ONLY, order="two_state_lowering_vs_own_csf"),
    "tractable__fermi_level_distance": dict(set=ADMITTED_ONLY, order="fermi_level_distance"),
    "uniform_shots_over_active_states": dict(set={"--adaptive-sampling-scorer": "uniform_sectors",
                                                  "--explicit-access-to-qsense-amplitudes": None},
                                             method="uniform_sectors"),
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


def jobs_for_arm(arm: str, family: str, replicates: List[int]) -> List[runner.Job]:
    spec, settings = runner.FAMILIES[family], ARMS[arm]
    method = settings.get("method", "en")
    cache_dir = str(DATA / spec["cache"])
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
        name = f"{arm}::{family}::{group}"
        warm = [runner.PYTHON, runner.DRIVER]
        for flag in runner.WARMUP_FLAGS:
            if runner.flag_value(sample, flag) is not None:
                warm += [flag, runner.flag_value(sample, flag)]
        warm += ["--adaptive-sampling", "false", "--shots", str(min(spec["shots"])), "--enforce-spin-symmetry", "false",
                 "--per-state-seeding", "false", "--rotate-orbitals", "false", "--sample-only", "--cache-dir", cache_dir,
                 "--output-dir", str(DATA / "warmups" / arm / family / group), "--seed", "42", "--match-seed", "--n-jobs", "1",
                 "--nparal", "1"] + order
        warm_name = f"warmup::{name}"
        out.append(runner.Job(warm_name, ["/usr/bin/time", "-l"] + warm,
                              DATA / "logs" / "warmups" / f"{arm}__{family}__{group}.log", spec["memory_gb"]))
        for replicate in settings.get("replicates", replicates):
            run_dir = DATA / "end_to_end" / arm / family / group / f"replicate_{replicate}" / method
            seed = str(runner.replicate_seed(family, template, group, replicate))
            argv = runner.set_flag(sample, "--shots", ",".join(str(s) for s in spec["shots"]))
            argv = runner.set_flag(argv, "--adaptive-n-rounds", ROUNDS)
            argv = runner.set_flag(argv, "--output-dir", str(run_dir))
            argv = runner.set_flag(argv, "--seed", seed) + order
            stem = f"{arm}__{family}__{group}__replicate_{replicate}"
            sample_name = f"sample::{name}::{replicate}"
            out.append(runner.Job(sample_name, ["/usr/bin/time", "-l"] + argv,
                                  DATA / "logs" / "end_to_end" / f"{stem}__sample.log", spec["memory_gb"], after=[warm_name]))
            pp = runner.portable(template["pp"])
            results = runner.flag_value(pp, "--jsonl-dir").split("/")[-1]
            for flag in ("--jsonl-dir", "--sds-dir", "--output-dir"):
                pp = runner.set_flag(pp, flag, str(run_dir / results))
            pp = runner.set_flag(pp, "--shots", ",".join(str(s) for s in spec["shots"]))
            pp = runner.set_flag(pp, "--seed", seed)
            out.append(runner.Job(f"pp::{name}::{replicate}", ["/usr/bin/time", "-l"] + pp,
                                  DATA / "logs" / "end_to_end" / f"{stem}__pp.log", spec["memory_gb"], after=[sample_name]))
    return out


def code_hash() -> str:
    digest = hashlib.sha256()
    for name in RUN_PATH_CODE:
        digest.update(name.encode() + (CODE / name).read_bytes())
    return digest.hexdigest()[:16]


def flags_changed(argv: List[str], reference: List[str]) -> dict:
    """{flag: (reference value, this value)} for the flags that differ, paths and the seed aside (for the dry run)."""
    def pairs(a):
        out, k = {}, 2
        while k < len(a):
            value = a[k + 1] if k + 1 < len(a) and not a[k + 1].startswith("--") else True
            out[a[k]] = value
            k += 2 if value is not True else 1
        return out
    mine, theirs = pairs(argv), pairs(reference)
    skip = {"--output-dir", "--cache-dir", "--jsonl-dir", "--sds-dir", "--seed", "--molecule-input"}
    return {flag: (theirs.get(flag), mine.get(flag)) for flag in sorted(set(mine) | set(theirs))
            if mine.get(flag) != theirs.get(flag) and flag not in skip}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--arms", nargs="+", default=list(ARMS), choices=list(ARMS))
    parser.add_argument("--families", nargs="+", default=["n2_10o", "fe2s2_10o"], choices=["n2_10o", "fe2s2_10o"])
    parser.add_argument("--replicates", nargs="+", type=int, default=[1, 2, 3])
    parser.add_argument("--max-parallel", type=int, default=6)
    parser.add_argument("--memory-reserve-gb", type=float, default=3.0)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    jobs = [job for arm in args.arms for family in args.families for job in jobs_for_arm(arm, family, args.replicates)]
    if args.dry_run:
        for arm in args.arms:
            for family in args.families:
                group, template = next(iter(runner.templates(family, CAP).items()))
                sample = next(j for j in jobs if j.name.startswith(f"sample::{arm}::{family}::{group}::"))
                pp = next(j for j in jobs if j.name.startswith(f"pp::{arm}::{family}::{group}::"))
                print(f"{arm} | {family} {group} | sampling flags changed against the stored reference: "
                      f"{flags_changed(sample.argv[2:], template['sample'])} | post-processing: "
                      f"{flags_changed(pp.argv[2:], template['pp'])}")
        print(f"{len(jobs)} jobs: {sum(j.name.startswith('warmup::') for j in jobs)} warm-ups, "
              f"{sum(j.name.startswith('sample::') for j in jobs)} sampling, {sum(j.name.startswith('pp::') for j in jobs)} "
              f"post-processing; already done: {sum(runner.finished(j) for j in jobs)}")
        return

    # copy-on-write clones of the reference's UCSF caches (APFS: no extra disk until a file changes)
    for family in args.families:
        cache = runner.FAMILIES[family]["cache"]
        if not (DATA / cache).is_dir():
            DATA.mkdir(parents=True, exist_ok=True)
            subprocess.run(["cp", "-Rc", str(runner.DATA.resolve() / cache), str(DATA / cache)], check=True)

    launch = DATA / "logs" / time.strftime("launch_%Y-%m-%dT%H-%M-%S")
    launch.mkdir(parents=True)
    git = lambda *a: subprocess.run(["git", "-C", str(CODE), *a], capture_output=True, text=True).stdout  # noqa: E731
    (launch / "code_commit.txt").write_text(git("rev-parse", "HEAD") + git("status", "--short"))
    (launch / "code_diff_at_launch.patch").write_text(git("diff", "HEAD"))
    (launch / "jobs_planned.json").write_text(json.dumps([dict(job=j.name, argv=j.argv) for j in jobs], indent=1))
    hashes = DATA / "logs" / "code_hashes.log"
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
    failures = runner.run_jobs(jobs, args.max_parallel, args.memory_reserve_gb, DATA / "logs" / "jobs.jsonl")
    stop.set()
    watcher.join()
    with hashes.open("a") as handle:
        handle.write(f"{time.strftime('%Y-%m-%dT%H:%M:%S')} {code_hash()} at end\n")
    print(f"done; {failures} failed", flush=True)
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
