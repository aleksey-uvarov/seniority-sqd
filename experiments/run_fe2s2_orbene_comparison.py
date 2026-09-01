"""
Run a parameter sweep over all orbital-energy source paths for Fe2S2 (FFP),
and save results to /workspace/experiments/Fe2S2_orbene_comparison/<source>/.

Orbital-energy sources tested:
  sidecar    -- exact mycas.mo_energy from the .npy sidecar file
  diag_h1    -- eigenvalues of the one-body Hamiltonian H1
  broken     -- original (deprecated) HF reconstruction

(A former "recompute" source -- an FCI-based generalised-Fock proxy -- was
removed from main.py/fcidump_orbene.py: it paid the same "uses exact FCI"
cost as regenerating a real sidecar while measurably underperforming one;
see fcidump_orbene.py's module docstring.)

Shots: 1e4, 1e5, 1e6, 1e7
Allocation: uniform only
"""

import subprocess
import sys
from pathlib import Path

FCIDUMP     = "/workspace/hamiltonians/Fe2S2/FFP/fe2s2_10e10o_FCIDUMP"
ORBENE_NPY  = "/workspace/hamiltonians/Fe2S2/FFP/fe2s2_10e10o_mo_energy.npy"
OUTPUT_BASE = "/workspace/experiments/Fe2S2_orbene_comparison"
SWEEP_SCRIPT = "/workspace/experiments/parameter_sweep_naive_grid_search.py"

SHOTS       = "10000,100000,1000000,10000000"
CSF_SPACES  = "[[0,9]]"
N_JOBS      = 4   # parallel workers inside each sweep call
NPARAL      = 2   # threads per worker forwarded to main.py

# (orbene_source, needs_sidecar_path)
ORBENE_SOURCES = [
    ("sidecar",   True),
    ("diag_h1",   False),
    ("broken",    False),
]

def run_sweep(orbene_source: str, use_sidecar_path: bool):
    out_dir = f"{OUTPUT_BASE}/{orbene_source}"
    cmd = [
        sys.executable, SWEEP_SCRIPT,
        "--molecule-input", FCIDUMP,
        "--csf-active-spaces", CSF_SPACES,
        "--lowest-mo-ucsf",  "0",
        "--highest-mo-ucsf", "9",
        "--max-seniority",   "10",
        "--shots",           SHOTS,
        "--split-spins",     "false",
        "--enrich-samples",  "true",
        "--avo",             "false",
        "--mp2-ampld-thrsh", "0.0",
        "--n-jobs",          str(N_JOBS),
        "--nparal",          str(NPARAL),
        "--orbene-source",   orbene_source,
        "--output-dir",      out_dir,
    ]
    if use_sidecar_path:
        cmd += ["--orbene-input", ORBENE_NPY]

    print(f"\n{'='*70}")
    print(f"  orbene_source = {orbene_source}")
    print(f"  output        = {out_dir}")
    print(f"{'='*70}\n")
    print("Command:", " ".join(cmd), "\n")

    result = subprocess.run(cmd, cwd="/workspace")
    if result.returncode != 0:
        print(f"[WARNING] Sweep for '{orbene_source}' exited with code {result.returncode}")


if __name__ == "__main__":
    for source, needs_sidecar in ORBENE_SOURCES:
        run_sweep(source, needs_sidecar)
    print("\nAll orbene-source sweeps complete.")
