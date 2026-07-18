"""
Run generate_qsense_states.py for all Hamiltonians in a folder,
sweeping over a pre-defined set of parameters.

Usage examples:

  # Sweep a directory of FCIDUMP files with default parameters
  python experiments/generate_qsense_states_sweep.py \
      --molecule-input hamiltonians/N2_at_different_stretch_distances/

  # Single molecule with custom parameter ranges
  python experiments/generate_qsense_states_sweep.py \
      --molecule-input hamiltonians/N2_2A_10o10e_FCIDUMP.txt \
      --max-seniority 0,2,4 --shots 10000,100000

  # Parallel execution
  python experiments/generate_qsense_states_sweep.py \
      --molecule-input hamiltonians/N2_at_different_stretch_distances/ \
      --n-jobs 4
"""

import os
import sys
import argparse
import subprocess
import json
import time
from pathlib import Path
from itertools import product
from typing import Dict, List, Any, Union

import numpy as np
import pyscf.tools.fcidump
from tqdm import tqdm
from joblib import Parallel, delayed

# Reuse helpers from the parameter sweep script (lives in experiments/)
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "experiments"))
from parameter_sweep_naive_grid_search import (
    discover_molecule_paths,
    read_molecule_info,
    extract_stretch_distance,
    validate_config,
)


def generate_parameter_grid(molecule_paths: List[Path],
                            param_ranges: Dict[str, List[Any]]) -> List[Dict[str, Any]]:
    """Generate valid parameter combinations across all molecules."""
    all_configs = []

    for mol_path in molecule_paths:
        n_orbitals, n_electrons = read_molecule_info(mol_path)
        print(f"  {mol_path.name}  (norb={n_orbitals}, nelec={n_electrons})")

        # Use predefined CSF tuples
        csf_ranges = param_ranges["csf_ranges"]
        
        # Create non-CSF parameter ranges
        non_csf_ranges = {}
        for key, vals in param_ranges.items():
            if key == "csf_ranges":
                continue
            elif key == "highest_mo_ucsf" and vals == ["auto"]:
                non_csf_ranges[key] = [n_orbitals - 1]
            else:
                non_csf_ranges[key] = vals
        
        # Generate configurations for each CSF range combination
        for lowest_csf, highest_csf in csf_ranges:
            for values in product(*non_csf_ranges.values()):
                config = dict(zip(non_csf_ranges.keys(), values))
                config["lowest_mo_csf"] = lowest_csf
                config["highest_mo_csf"] = highest_csf
                config["input_molecule"] = str(mol_path.absolute())

                if validate_config(config, n_orbitals, n_electrons):
                    all_configs.append(config)

    return all_configs


def make_output_folder_name(config: Dict[str, Any],
                           qsense_output_dir: str,
                           template: str = None) -> str:
    """Build the output folder path for a single QSENSE generation run.

    If *template* is provided it is formatted with config placeholders;
    otherwise a sensible default name is constructed.
    """
    molecule_stem = Path(config["input_molecule"]).stem
    placeholders = {
        "molecule": molecule_stem,
        "csf_lo": config["lowest_mo_csf"],
        "csf_hi": config["highest_mo_csf"],
        "ucsf_lo": config["lowest_mo_ucsf"],
        "ucsf_hi": config["highest_mo_ucsf"],
        "seniority": config["max_seniority"],
        "method": config.get("coeffs_method", "mp2"),
        "seed": config.get("seed", "noseed"),
    }

    if template:
        folder_name = template.format(**placeholders)
    else:
        folder_name = (
            f"{molecule_stem}"
            f"_csf{config['lowest_mo_csf']}-{config['highest_mo_csf']}"
            f"_ucsf{config['lowest_mo_ucsf']}-{config['highest_mo_ucsf']}"
            f"_sen{config['max_seniority']}"
            f"_{config.get('coeffs_method', 'mp2')}"
        )
        if config.get("seed") is not None:
            folder_name += f"_seed{config['seed']}"

    return str(Path(qsense_output_dir) / folder_name)


def run_single_generation(config: Dict[str, Any], output_base_dir: str,
                          qsense_output_dir: str = "output",
                          qsense_output_template: str = None) -> Dict[str, Any]:
    """Run generate_qsense_states.py for a single configuration."""
    workspace_dir = Path(__file__).resolve().parent.parent  # repo root (used as subprocess cwd)
    script_path = Path(__file__).resolve().parent / "generate_qsense_states.py"  # now a sibling

    molecule_path = Path(config["input_molecule"]).resolve()

    # Build a deterministic output folder name
    output_folder = make_output_folder_name(config, qsense_output_dir, qsense_output_template)

    cmd = [
        "python3", str(script_path),
        str(molecule_path),
        str(config["lowest_mo_csf"]),
        str(config["highest_mo_csf"]),
        str(config["lowest_mo_ucsf"]),
        str(config["highest_mo_ucsf"]),
        "--mp2_ampld_thrsh", str(config.get("mp2_ampld_thrsh", 0.0)),
        "--max_seniority", str(config.get("max_seniority", 4)),
        "--coeffs_method", config.get("coeffs_method", "mp2"),
        "--output_folder", output_folder,
    ]

    if config.get("seed") is not None:
        cmd.extend(["--seed", str(config["seed"])])

    if config.get("nparal") is not None:
        cmd.extend(["--nparal", str(config["nparal"])])

    start_time = time.time()
    config_label = (
        f"{molecule_path.stem}"
        f"_csf{config['lowest_mo_csf']}-{config['highest_mo_csf']}"
        f"_ucsf{config['lowest_mo_ucsf']}-{config['highest_mo_ucsf']}"
        f"_sen{config['max_seniority']}"
        f"_{config.get('coeffs_method', 'mp2')}"
    )
    print(f"[START] {config_label}")
    print(f"  cmd: {' '.join(cmd)}")

    try:
        result = subprocess.run(cmd, capture_output=True, text=True, cwd=str(workspace_dir))
        elapsed = time.time() - start_time

        stdout = result.stdout
        stderr = result.stderr

        status = "success" if result.returncode == 0 else "failed"
        print(f"[{status.upper()}] {config_label}  ({elapsed:.1f}s)"
              + (f"  -> {output_folder}" if output_folder else ""))

        return {
            "config": config,
            "status": status,
            "returncode": result.returncode,
            "execution_time": elapsed,
            "output_folder": output_folder,
            "stdout": stdout[-2000:] if len(stdout) > 2000 else stdout,
            "stderr": stderr[-2000:] if len(stderr) > 2000 else stderr,
        }

    except Exception as e:
        elapsed = time.time() - start_time
        print(f"[ERROR] {config_label}  ({elapsed:.1f}s): {e}")
        return {
            "config": config,
            "status": "error",
            "error": str(e),
            "execution_time": elapsed,
        }


def parse_args():
    parser = argparse.ArgumentParser(
        description="Sweep generate_qsense_states.py over molecules and parameter ranges",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python experiments/generate_qsense_states_sweep.py \\
      --molecule-input hamiltonians/N2_at_different_stretch_distances/ \\
      --csf-ranges "(2,7);(0,9)" --max-seniority 0,2,4 --coeffs-method mp2 --n-jobs 4

  python experiments/generate_qsense_states_sweep.py \\
      --molecule-input hamiltonians/N2_2A_10o10e_FCIDUMP.txt \\
      --csf-ranges "(2,7)" --seed 42
        """,
    )

    # Input / output
    parser.add_argument("--molecule-input", type=str, required=True,
                        help="Path to FCIDUMP file or directory containing FCIDUMP files")
    parser.add_argument("--output-dir", type=str, default="experiments",
                        help="Directory for the sweep results JSONL (default: experiments)")
    parser.add_argument("--results-file", type=str, default=None,
                        help="JSONL filename (default: auto-generated with timestamp)")

    # Parameter ranges (comma-separated)
    parser.add_argument("--csf-ranges", type=str, required=True,
                        help="CSF ranges as tuples: '(2,7);(0,9)' for (lowest,highest) pairs")
    parser.add_argument("--lowest-mo-ucsf", type=str, default="0",
                        help="Comma-separated values (default: 0)")
    parser.add_argument("--highest-mo-ucsf", type=str, default="auto",
                        help="Comma-separated values or 'auto' = n_orbitals-1 (default: auto)")
    parser.add_argument("--max-seniority", type=str, default="0,2,4",
                        help="Comma-separated values (default: 0,2,4)")
    parser.add_argument("--mp2-ampld-thrsh", type=str, default="0.0",
                        help="Comma-separated values (default: 0.0)")
    parser.add_argument("--coeffs-method", type=str, default="mp2",
                        help="Comma-separated values: trivial, mp2, avo (default: mp2)")
    parser.add_argument("--seed", type=str, default="None",
                        help="Comma-separated int seeds, or 'None' for no seed (default: None)")
    parser.add_argument("--nparal", type=int, default=2,
                        help="Number of parallel processes inside each generate_qsense_states run (default: 2)")

    # Output naming
    parser.add_argument("--qsense-output-dir", type=str, default="output",
                        help="Base directory for QSENSE state output folders (default: output)")
    parser.add_argument("--qsense-output-template", type=str, default=None,
                        help="Naming template for output folders. Available placeholders: "
                             "{molecule}, {csf_lo}, {csf_hi}, {ucsf_lo}, {ucsf_hi}, "
                             "{seniority}, {method}, {seed}. "
                             "(default: {molecule}_csf{csf_lo}-{csf_hi}_sen{seniority}_{method})")

    # Execution
    parser.add_argument("--n-jobs", type=int, default=1,
                        help="Number of parallel sweep jobs (default: 1 = sequential)")
    parser.add_argument("--sequential", action="store_true",
                        help="Force sequential execution")

    return parser.parse_args()


def parse_int_list(s: str) -> List[int]:
    return [int(x.strip()) for x in s.split(",")]


def parse_float_list(s: str) -> List[float]:
    return [float(x.strip()) for x in s.split(",")]


def parse_seed_list(s: str) -> List:
    """Parse seed list: 'None' -> [None], '42,123' -> [42, 123]."""
    if s.strip().lower() == "none":
        return [None]
    return [int(x.strip()) for x in s.split(",")]


def parse_csf_ranges(s: str) -> List[tuple]:
    """Parse CSF ranges: '(2,7);(0,9)' -> [(2,7), (0,9)]."""
    if not s.strip():
        return []
    ranges = []
    for range_str in s.split(";"):
        range_str = range_str.strip()
        if range_str.startswith("(") and range_str.endswith(")"):
            # Parse (low,high) format
            inner = range_str[1:-1]
            low, high = [int(x.strip()) for x in inner.split(",")]
            ranges.append((low, high))
        else:
            # Parse low,high format without parentheses
            low, high = [int(x.strip()) for x in range_str.split(",")]
            ranges.append((low, high))
    return ranges


def build_param_ranges(args) -> Dict[str, List[Any]]:
    """Build parameter ranges dict from CLI arguments."""
    highest_ucsf = ["auto"] if args.highest_mo_ucsf.strip().lower() == "auto" else parse_int_list(args.highest_mo_ucsf)

    return {
        "csf_ranges": parse_csf_ranges(args.csf_ranges),
        "lowest_mo_ucsf": parse_int_list(args.lowest_mo_ucsf),
        "highest_mo_ucsf": highest_ucsf,
        "max_seniority": parse_int_list(args.max_seniority),
        "mp2_ampld_thrsh": parse_float_list(args.mp2_ampld_thrsh),
        "coeffs_method": [s.strip() for s in args.coeffs_method.split(",")],
        "seed": parse_seed_list(args.seed),
        "nparal": [args.nparal],
    }


if __name__ == "__main__":
    args = parse_args() if len(sys.argv) > 1 else None

    if args is None:
        # ── Fallback: hardcoded defaults for interactive use ──
        class _Args:
            molecule_input = "hamiltonians/N2_at_different_stretch_distances/10O/minimal_examples/"
            output_dir = "experiments"
            results_file = None
            csf_ranges = "(2,7);(0,9)"
            lowest_mo_ucsf = "0"
            highest_mo_ucsf = "9"
            max_seniority = "6"
            mp2_ampld_thrsh = "0.0"
            coeffs_method = "mp2"
            seed = "None"
            nparal = 1
            n_jobs = 4
            sequential = False
            qsense_output_dir = "output/qsense_states_for_N2_at_diff_stretch_distances/minimal_examples/"
            qsense_output_template = None
        args = _Args()

    print(f"\n{'='*60}")
    print("QSENSE State Generation Sweep")
    print(f"{'='*60}\n")

    # Discover molecules
    molecule_paths = discover_molecule_paths(args.molecule_input)
    if not molecule_paths:
        print("Error: No molecule files found!")
        sys.exit(1)
    print(f"Found {len(molecule_paths)} molecule(s)\n")

    # Build parameter grid
    param_ranges = build_param_ranges(args)
    print("Parameter ranges:")
    for k, v in param_ranges.items():
        print(f"  {k}: {v}")
    print()

    configs = generate_parameter_grid(molecule_paths, param_ranges)
    print(f"\nGenerated {len(configs)} valid configurations\n")

    if len(configs) == 0:
        print("Nothing to run — exiting.")
        sys.exit(0)

    # Prepare output
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    timestamp = time.strftime("%Y%m%d_%H%M%S")
    results_file = output_dir / (args.results_file or f"qsense_generation_sweep_{timestamp}.jsonl")

    # ── Run ──
    use_parallel = args.n_jobs > 1 and not args.sequential
    print(f"Running {len(configs)} configs "
          f"({'parallel, n_jobs=' + str(args.n_jobs) if use_parallel else 'sequential'})\n")

    qsense_output_dir = args.qsense_output_dir
    qsense_output_template = getattr(args, "qsense_output_template", None)

    def process_and_save(cfg):
        result = run_single_generation(cfg, args.output_dir,
                                       qsense_output_dir=qsense_output_dir,
                                       qsense_output_template=qsense_output_template)
        with open(results_file, "a") as f:
            f.write(json.dumps(result) + "\n")
        return result

    all_results = []

    if use_parallel:
        results = Parallel(n_jobs=args.n_jobs, backend="loky", verbose=10)(
            delayed(process_and_save)(cfg) for cfg in configs
        )
        all_results.extend(results)
    else:
        for cfg in tqdm(configs, desc="Generating QSENSE states"):
            result = process_and_save(cfg)
            all_results.append(result)

    # ── Summary ──
    successes = [r for r in all_results if r["status"] == "success"]
    failures  = [r for r in all_results if r["status"] == "failed"]
    errors    = [r for r in all_results if r["status"] == "error"]

    print(f"\n{'='*60}")
    print("Sweep Summary")
    print(f"{'='*60}")
    print(f"Total:     {len(all_results)}")
    print(f"Success:   {len(successes)}")
    print(f"Failed:    {len(failures)}")
    print(f"Errors:    {len(errors)}")
    print(f"Results:   {results_file}")

    if failures or errors:
        print(f"\nFailed / errored runs:")
        for r in failures + errors:
            cfg = r["config"]
            mol = Path(cfg["input_molecule"]).name
            err = r.get("stderr", r.get("error", ""))[:200]
            print(f"  {mol} csf=[{cfg['lowest_mo_csf']}-{cfg['highest_mo_csf']}] "
                  f"sen={cfg['max_seniority']}: {err}")

    # Save summary JSON alongside the JSONL
    summary_file = results_file.with_suffix(".summary.json")
    summary = {
        "timestamp": timestamp,
        "molecule_input": args.molecule_input,
        "param_ranges": {k: [str(v) for v in vals] for k, vals in param_ranges.items()},
        "total": len(all_results),
        "success": len(successes),
        "failed": len(failures),
        "errors": len(errors),
        "output_folders": [r["output_folder"] for r in successes if r.get("output_folder")],
    }
    with open(summary_file, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"Summary:   {summary_file}")
    print(f"{'='*60}\n")
