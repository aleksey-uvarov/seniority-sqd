#!/usr/bin/env python3
"""Step 3: Post-process sampled Slater determinants to compute eigenvalues.

This script mirrors the Step 3 notebook cell and processes all results directories
(found under RESULTS_DIR) by invoking parameter_sweep_naive_grid_search.py with
--from-samples.
"""

from pathlib import Path
import sys
import subprocess


# Configuration (same as Step 2)
HAMILTONIAN_DIR = "/workspace/hamiltonians/N2_at_different_stretch_distances/10o/"
RESULTS_DIR = Path("/workspace/experiments/bond_breaking_results/10o/shots_constant_varying_avo/")
N_JOBS = 8


def find_results_directories(base_dir: Path, exclude_str: str):
    """
    Find all directories containing results to process.
    Handles two structures:
    - Replicate structure: base_dir/replicate_N/Results_X.XXA_stretch/
    - Direct structure: base_dir/Results_X.XXA_stretch/
    """
    results_dirs = []

    for item in base_dir.iterdir():
        if item.is_dir():
            # Check if this is a replicate directory
            if item.name.startswith("replicate_") and exclude_str not in item.name:
                # Look for Results_*_stretch directories inside
                for sub_item in item.iterdir():
                    if sub_item.is_dir() and sub_item.name.startswith("Results_"):
                        results_dirs.append(sub_item)
            # Check if this is a direct Results directory
            elif item.name.startswith("Results_") and exclude_str not in item.name:
                results_dirs.append(item)

    return sorted(results_dirs)


def main() -> int:
    # Find all result directories
    all_results_dirs = find_results_directories(RESULTS_DIR, exclude_str="_0")  # I already checked _0 replicates

    if not all_results_dirs:
        print(f"⚠️ No results directories found in {RESULTS_DIR}")
        print("Expected structure:")
        print(f"  - {RESULTS_DIR}/Results_X.XXA_stretch/  (single run)")
        print(f"  - {RESULTS_DIR}/replicate_N/Results_X.XXA_stretch/  (replicated runs)")
        return 1

    print(f"Found {len(all_results_dirs)} results directories to process:\n")
    for d in all_results_dirs:
        # Show relative path from RESULTS_DIR
        rel_path = d.relative_to(RESULTS_DIR)
        print(f"  • {rel_path}")

    print("\n" + "=" * 70)

    for results_dir in all_results_dirs:
        rel_path = results_dir.relative_to(RESULTS_DIR)
        print(f"\n📂 Processing: {rel_path}")
        print("-" * 50)

        # Step 3: Compute eigenvalues from sampled SDs
        cmd = [
            sys.executable,
            "/workspace/experiments/parameter_sweep_naive_grid_search.py",
            "--molecule-input",
            HAMILTONIAN_DIR,
            "--from-samples",
            "--jsonl-dir",
            str(results_dir),
            "--sds-dir",
            str(results_dir),
            "--output-dir",
            str(results_dir),
            "--n-jobs",
            str(N_JOBS),
        ]

        print(f"Command: {' '.join(cmd)}\n")

        result = subprocess.run(cmd, capture_output=True, text=True)
        print(result.stdout)
        if result.returncode != 0:
            print("❌ ERRORS:", result.stderr)
        else:
            print(f"✅ Eigenvalue computation complete for {rel_path}")

    print("\n" + "=" * 70)
    print("✅ All results directories processed!")
    print("=" * 70)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
