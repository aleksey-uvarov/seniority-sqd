#!/usr/bin/env python3
"""Step 3: Post-process sampled Slater determinants to compute eigenvalues.

Processes all replicate Results directories under RESULTS_DIR in parallel by
invoking parameter_sweep_naive_grid_search.py --from-samples for each one.
"""

from pathlib import Path
import sys
import subprocess
import concurrent.futures
import threading

# ── Configuration ────────────────────────────────────────────────────────────
MOLECULE_INPUT   = "/workspace/hamiltonians/Fe2S2/"
RESULTS_DIR      = Path("/workspace/experiments/FeS2/adaptive_sampling/")  # where to find Results_*_stretch directories

# Jobs handed to parameter_sweep_naive_grid_search.py per replicate.
# Each replicate runs in its own process, so keep this modest to avoid
# oversubscribing CPUs (total load = N_PARALLEL_REPLICATES × N_JOBS_PER_REPLICATE).
N_PARALLEL_REPLICATES = 5   # number of replicates to run simultaneously
N_JOBS_PER_REPLICATE  = 2   # joblib workers inside each replicate sweep

# Which sampler to pull SDs from.  None → process all scorers found.
SCORER_FILTER = None   # e.g. "product_space_en" or "en"

# split_spins / enrich_samples combinations to sweep over in step 3.
SPLIT_SPINS    = "true,false"
ENRICH_SAMPLES = "true"
# ─────────────────────────────────────────────────────────────────────────────

_print_lock = threading.Lock()


def log(msg: str) -> None:
    with _print_lock:
        print(msg, flush=True)


def find_results_directories(base_dir: Path) -> list:
    """
    Return all Results_*_stretch directories under base_dir.
    Handles both:
    - base_dir/replicate_N/Results_*_stretch/
    - base_dir/Results_*_stretch/
    """
    results_dirs = []
    for item in sorted(base_dir.iterdir()):
        if not item.is_dir():
            continue
        if item.name.startswith("replicate_"):
            for sub in sorted(item.iterdir()):
                if sub.is_dir() and sub.name.startswith("Results_"):
                    results_dirs.append(sub)
        elif item.name.startswith("Results_"):
            results_dirs.append(item)
    return results_dirs


def process_one(results_dir: Path) -> tuple:
    """Run step-3 for a single Results directory. Returns (results_dir, returncode, stdout, stderr)."""
    rel = results_dir.relative_to(RESULTS_DIR)
    log(f"▶ Starting  {rel}")

    cmd = [
        sys.executable,
        "/workspace/experiments/parameter_sweep_naive_grid_search.py",
        "--molecule-input", MOLECULE_INPUT,
        "--from-samples",
        "--jsonl-dir",   str(results_dir),
        "--sds-dir",     str(results_dir),
        "--output-dir",  str(results_dir),   # write JSONL back into the same folder
        "--split-spins",    SPLIT_SPINS,
        "--enrich-samples", ENRICH_SAMPLES,
        "--n-jobs", str(N_JOBS_PER_REPLICATE),
    ]
    if SCORER_FILTER:
        cmd += ["--scorer-filter", SCORER_FILTER]

    result = subprocess.run(cmd, capture_output=True, text=True)
    return results_dir, result.returncode, result.stdout, result.stderr


def main() -> int:
    all_dirs = find_results_directories(RESULTS_DIR)

    if not all_dirs:
        print(f"⚠️  No Results_* directories found under {RESULTS_DIR}")
        return 1

    print(f"Found {len(all_dirs)} results directories:\n")
    for d in all_dirs:
        print(f"  • {d.relative_to(RESULTS_DIR)}")
    print(f"\nRunning up to {N_PARALLEL_REPLICATES} replicates in parallel "
          f"({N_JOBS_PER_REPLICATE} workers each).")
    if SCORER_FILTER:
        print(f"Scorer filter: {SCORER_FILTER}")
    print("=" * 70 + "\n")

    n_ok = n_fail = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=N_PARALLEL_REPLICATES) as pool:
        futures = {pool.submit(process_one, d): d for d in all_dirs}
        for fut in concurrent.futures.as_completed(futures):
            results_dir, rc, stdout, stderr = fut.result()
            rel = results_dir.relative_to(RESULTS_DIR)
            if rc == 0:
                n_ok += 1
                log(f"✅ Done      {rel}\n{stdout}")
            else:
                n_fail += 1
                log(f"❌ Failed    {rel}\n{stdout}\nSTDERR:\n{stderr}")

    print("=" * 70)
    print(f"Finished: {n_ok} succeeded, {n_fail} failed.")
    print("=" * 70)
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
