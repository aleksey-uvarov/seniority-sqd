"""Part 2 of the plateau study (README.md, declared before any run): the stored [2Fe-2S] (10e,10o) headline command of the final
study with a looser sector admission threshold. The two commands below are the study's own (its sweep manifest, replicate 4 of
the admission arm), with the threshold, the shots, the seed and the output and cache folders replaced; nothing else changes.

<venv python> run_looser_threshold.py [--thresholds 1e-07 1e-08] [--replicates 1 2 3] [--max-parallel 3] [--dry-run]
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
CODE = HERE.parents[2]
PYTHON = str(CODE / ".venv" / "bin" / "python")
DRIVER = str(CODE / "experiments" / "parameter_sweep_naive_grid_search.py")
FCIDUMP = str(CODE / "hamiltonians" / "Fe2S2" / "FFP" / "fe2s2_10e10o_casscf_FCIDUMP_20260805")
SEEDS = {1: 2689948329, 2: 645016387, 3: 3034352549}       # the final study's replicates 1-3 (seed_salt "fe2s2")
SHOTS = "100000,1000000,10000000"
SHARED = ["--csf-active-spaces", "[[0, 9]]", "--lowest-mo-ucsf", "0", "--highest-mo-ucsf", "9", "--max-seniority", "10",
          "--pair-amplitude-source", "en-csf", "--theta-ref-seniority", "10", "--supplement-en-by-mp2", "false", "--orbene-source", "diag_h1",
          "--mp2-ampld-thrsh", "0.0", "--avo", "false", "--shots", SHOTS]
AFTER = ["--enrich-samples", "true", "--split-spins", "false", "--rotate-orbitals", "true", "--rotation-gradient-method", "analytical",
         "--rotation-max-macro", "20"]


def commands(threshold: str, replicate: int):
    run = HERE / "threshold_runs" / f"threshold_{threshold}" / f"replicate_{replicate}" / "en"
    results = run / "Results_unknown_stretch"
    seed = str(SEEDS[replicate])
    sample = [PYTHON, DRIVER, "--molecule-input", FCIDUMP, "--adaptive-sampling", "true", "--adaptive-sampling-scorer", "en",
              "--export-round-history"] + SHARED[:-2] + ["--shots", SHOTS, "--adaptive-n-rounds", "5", "--exploration", "0.0",
              "--adaptation", "1.0", "--explicit-access-to-qsense-amplitudes", "false", "--enrich-between-rounds", "true",
              "--enforce-spin-symmetry", "true", "--gradual-sector-growth", "true", "--initial-sectors", "10", "--sector-step", "10",
              "--sector-admission-scorer", "support_residual_norm", "--sector-admission-threshold", threshold,
              "--en-csf-angle-reference", "previous_round_psi0", "--en-csf-angle-donor-source", "round_admitted_candidates",
              "--en-csf-angle-cap-magnitude", "fifth_pi", "--ucsf-pair-excitation-order", "fermi_level_distance",
              "--fermi-level-distance-in-any-frame", "--per-state-seeding", "true", "--flat-sampling-within-each-state", "false",
              "--eigensolver-tol", "1e-08"] + AFTER + ["--output-dir", str(run), "--cache-dir", str(HERE / "threshold_runs" / "ucsf_cache"),
              "--seed", seed, "--match-seed", "--export-allocation", "--n-jobs", "1", "--nparal", "1", "--sample-only",
              "--export-round-history", "--export-subspace-ground-states"]
    pp = [PYTHON, DRIVER, "--molecule-input", FCIDUMP] + SHARED + AFTER + ["--from-samples", "--jsonl-dir", str(results), "--sds-dir",
          str(results), "--output-dir", str(results), "--seed", seed, "--match-seed", "--n-jobs", "1", "--nparal", "1",
          "--export-subspace-ground-states"]
    return run, sample, pp


def run_one(threshold: str, replicate: int, logs: Path) -> dict:
    run, sample, pp = commands(threshold, replicate)
    out = dict(threshold=threshold, replicate=replicate)
    for stage, argv in (("sample", sample), ("pp", pp)):
        start = time.time()
        with open(logs / f"threshold_{threshold}__replicate_{replicate}__{stage}.log", "w") as log:
            code = subprocess.run(["/usr/bin/time", "-l"] + argv, stdout=log, stderr=subprocess.STDOUT, cwd=str(CODE)).returncode
        out[f"{stage}_exit"], out[f"{stage}_wall_s"] = code, round(time.time() - start, 1)
        if code:
            break
    with open(logs / "jobs.jsonl", "a") as handle:
        handle.write(json.dumps(out) + "\n")
    print(out, flush=True)
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--thresholds", nargs="+", default=["1e-07", "1e-08"])
    parser.add_argument("--replicates", nargs="+", type=int, default=[1, 2, 3])
    parser.add_argument("--max-parallel", type=int, default=3)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    jobs = [(t, r) for t in args.thresholds for r in args.replicates]
    if args.dry_run:
        for stage_argv in commands(*jobs[0])[1:]:
            print(" ".join(stage_argv))
        print(len(jobs), "jobs")
        return
    logs = HERE / "threshold_runs" / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    git = lambda *a: subprocess.run(["git", "-C", str(CODE), *a], capture_output=True, text=True).stdout  # noqa: E731
    (logs / "code_commit.txt").write_text(git("rev-parse", "HEAD") + git("status", "--short", "--untracked-files=no"))
    (logs / "commands.json").write_text(json.dumps([dict(threshold=t, replicate=r, sample=commands(t, r)[1], pp=commands(t, r)[2])
                                                    for t, r in jobs], indent=1))
    with ThreadPoolExecutor(args.max_parallel) as pool:
        results = list(pool.map(lambda job: run_one(*job, logs), jobs))
    failed = sum(1 for r in results if r.get("sample_exit") or r.get("pp_exit"))
    print(f"done; {failed} failed", flush=True)
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
