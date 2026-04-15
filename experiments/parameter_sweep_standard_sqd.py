import argparse
import subprocess
import sys
from tqdm import tqdm
from pathlib import Path
import time
import pandas as pd
from typing import List, Union
import re
import os
import numpy as np
from joblib import Parallel, delayed
import uuid

# Configure joblib to use /tmp/joblib and limit memory
os.environ['JOBLIB_TEMP_FOLDER'] = '/tmp/joblib'
os.environ['JOBLIB_MULTIPROCESSING_MAX_MEMORY'] = '5G'  # Max 5GB per worker


def discover_molecule_paths(molecule_input: Union[str, List[str]]) -> List[Path]:
    """
    Discover FCIDUMP files from various input formats.
    
    Args:
        molecule_input: Can be:
            - A single FCIDUMP file path (str)
            - A directory containing FCIDUMP files (str)
            - A list of FCIDUMP file paths (list)
    
    Returns:
        List of Path objects pointing to FCIDUMP files
    """
    molecule_paths = []
    
    # Handle list input
    if isinstance(molecule_input, list):
        for item in molecule_input:
            path = Path(item)
            if path.is_file() and 'FCIDUMP' in path.name:
                molecule_paths.append(path)
            else:
                print(f"Warning: {item} is not a valid FCIDUMP file")
        return molecule_paths
    
    # Handle single path input (string or Path)
    path = Path(molecule_input)
    
    # If it's a directory, find all FCIDUMP files
    if path.is_dir():
        molecule_paths = sorted(path.glob("*_FCIDUMP"))
        if not molecule_paths:
            raise ValueError(f"No FCIDUMP files found in directory: {path}")
    # If it's a file, use it directly
    elif path.is_file():
        if 'FCIDUMP' not in path.name:
            raise ValueError(f"File does not appear to be a FCIDUMP file: {path}")
        molecule_paths = [path]
    else:
        raise ValueError(f"Path does not exist: {path}")
    
    return molecule_paths


def extract_stretch_distance(fcidump_path: Path) -> str:
    """
    Extract stretch distance from FCIDUMP filename.
    
    Expected format: n2_1_20_ccpvdz_10o10e_FCIDUMP -> 1.20A
    
    Args:
        fcidump_path: Path to FCIDUMP file
        
    Returns:
        Stretch distance string (e.g., "1.20A")
    """
    filename = fcidump_path.stem  # Get filename without extension
    
    # Match pattern: n2_<int>_<frac>_...
    match = re.search(r'n2_(\d+)_(\d+)_', filename.lower())
    if match:
        integer_part = match.group(1)
        fractional_part = match.group(2)
        return f"{integer_part}.{fractional_part}A"
    
    # Fallback: return filename if pattern doesn't match
    return filename


def run_single_experiment(fcidump, ccsd_t1, ccsd_t2, shots, split_spins, reps, sample_only=False, sample_output_dir=None, seed=None):
    """Run a single experiment with given configuration.
    
    Args:
        fcidump: Path to FCIDUMP file
        ccsd_t1: Path to CCSD T1 file
        ccsd_t2: Path to CCSD T2 file
        shots: Number of shots
        split_spins: Whether to split spins
        reps: Number of repetitions
        sample_only: If True, only sample SDs without diagonalization
        sample_output_dir: Directory to save sampled SDs (if sample_only=True)
        seed: Optional RNG seed for reproducibility
    
    Returns:
        Dictionary with experiment results
    """
    # Use absolute path to workspace
    workspace_dir = Path("/workspace")

    # Convert relative paths to absolute for subprocess execution
    # This prevents FileNotFoundError when running from a subdirectory (like experiments/)
    try:
        abs_fcidump = str(Path(fcidump).resolve())
        abs_t1 = str(Path(ccsd_t1).resolve()) if ccsd_t1 else "None"
        abs_t2 = str(Path(ccsd_t2).resolve()) if ccsd_t2 else "None"
    except Exception as e:
        return {
            'status': 'error',
            'error': f"Path resolution failed: {str(e)}",
            'stderr': str(e),
            'execution_time': time.time() - start_time
        }

    cmd = [sys.executable, str(workspace_dir / "standard_sqd.py"),
           abs_fcidump,
           abs_t1,
           abs_t2,
           "--shots", str(shots),
           "--reps", str(reps)]

    if split_spins:
        cmd.append("--split_spins")

    if seed is not None:
        cmd.extend(["--seed", str(seed)])
    
    # Handle sample_only mode
    sample_file = None
    if sample_only and sample_output_dir:
        sample_output_dir = Path(sample_output_dir)
        sample_output_dir.mkdir(parents=True, exist_ok=True)
        
        # Generate unique filename for sampled SDs
        mol_name = Path(fcidump).stem
        unique_id = str(uuid.uuid4())[:8]
        sample_file = sample_output_dir / f"sampled_sds_{mol_name}_shots{shots}_reps{reps}_split{split_spins}_{unique_id}.txt"
        
        cmd.extend(["--sample_only", "--sample_output", str(sample_file)])

    start_time = time.time()

    try:
        # Run from the workspace directory where standard_sqd.py is located
        result = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            cwd=workspace_dir  # Set working directory
        )
        
        # Parse output based on mode
        if sample_only:
            # In sample_only mode, standard_sqd.py prints number of unique strings and exits
            output_dict = {
                'SDs_sampled': None,
                'sample_file': str(sample_file) if sample_file else None,
                'status': 'success' if result.returncode == 0 else 'failed',
                'returncode': result.returncode,
                'execution_time': time.time() - start_time,
                'stderr': result.stderr
            }
            
            # Try to parse the number of unique SDs sampled
            if result.returncode == 0:
                for line in result.stdout.splitlines():
                    if "Unique strings sampled:" in line:
                        try:
                            output_dict['SDs_sampled'] = int(line.split(":")[-1].strip())
                        except:
                            pass
            
            return output_dict
        else:
            # Regular mode - parse energy and SD counts
            output_dict = {
                'E': None,
                'SDs_final': None,
                'SDs_pre_split': None,
                'status': 'success' if result.returncode == 0 else 'failed',
                'returncode': result.returncode,
                'execution_time': time.time() - start_time,
                'stderr': result.stderr
            }
            
            if result.returncode == 0:
                lines = result.stdout.splitlines()
                try:
                    # Last line should be energy
                    output_dict['E'] = float(lines[-1])
                    
                    if split_spins:
                        # For split_spins: line -2 is total SDs, line -3 is unique single-spin SDs
                        output_dict['SDs_final'] = int(lines[-2])
                        output_dict['SDs_pre_split'] = int(lines[-3].split()[0])  # First number from "X Y" format
                    else:
                        # For non-split: line -2 is number of SDs
                        output_dict['SDs_final'] = int(lines[-2])
                except (ValueError, IndexError) as e:
                    output_dict['status'] = 'failed'
                    output_dict['stderr'] += f"\nParsing error: {str(e)}"
            
            return output_dict
            
    except Exception as e:
        return {
            'status': 'error',
            'error': str(e),
            'stderr': str(e),  # Use exception message as stderr for consistency
            'execution_time': time.time() - start_time
        }




if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Run parameter sweep for standard SQD across multiple FCIDUMP files"
    )
    parser.add_argument(
        "fcidump", 
        help="Path to FCIDUMP file, directory containing FCIDUMP files, or comma-separated list"
    )
    parser.add_argument("ccsd_t1", default=None, nargs='?', help="Path to the CCSD T1 file")
    parser.add_argument("ccsd_t2", default=None, nargs='?', help="Path to the CCSD T2 file")
    parser.add_argument("--output_dir", help="Directory to save results")
    parser.add_argument(
        "--shots", 
        default="1000,10000,100000,1000000,10000000",
        help="Comma-separated list of shot values (default: 1000,10000,100000,1000000,10000000)"
    )
    parser.add_argument(
        "--reps",
        default="1,2,3",
        help="Comma-separated list of reps values (default: 1,2,3)"
    )
    parser.add_argument(
        "--split-spins",
        default="true,false",
        help="Comma-separated list of split_spins values (default: true,false)"
    )
    parser.add_argument(
        "--sample-only",
        action="store_true",
        help="Only sample SDs without diagonalization (saves sampled SDs to files)"
    )
    parser.add_argument(
        "--n-jobs",
        type=int,
        default=1,
        help="Number of parallel jobs (default: 1, use -1 for all cores)"
    )
    parser.add_argument(
        "--sequential",
        action="store_true",
        help="Run sequentially instead of parallel (overrides --n-jobs)"
    )
    parser.add_argument(
        "--replicates",
        type=int,
        default=1,
        help="Number of replicates for each parameter combination (default: 1)"
    )
    args = parser.parse_args()

    # Parse parameter ranges
    param_ranges = {
        'shots': [int(x) for x in args.shots.split(',')],
        'split_spins': [x.lower() == 'true' for x in args.split_spins.split(',')],
        'reps': [int(x) for x in args.reps.split(',')]
    }
    
    # Determine parallelization mode
    if args.sequential:
        PARALLELIZATION = "sequential"
        N_JOBS = 1
    else:
        PARALLELIZATION = "joblib-loky"
        N_JOBS = args.n_jobs if args.n_jobs > 0 else -1

    n_replicates = args.replicates

    # Discover molecule files
    print("Discovering FCIDUMP files...")
    molecule_paths = discover_molecule_paths(args.fcidump)
    print(f"Found {len(molecule_paths)} FCIDUMP file(s):\n")
    for mol_path in molecule_paths:
        print(f"  • {mol_path.name}")
    print()

    # Create output directory
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    # Replicate loop
    for replicate_idx in range(1, n_replicates + 1):
        if n_replicates > 1:
            print(f"\n{'='*70}")
            print(f"REPLICATE {replicate_idx} / {n_replicates}")
            print(f"{'='*70}\n")

        # Use a replicate subdirectory when running multiple replicates
        replicate_output_dir = output_dir / f"replicate_{replicate_idx}" if n_replicates > 1 else output_dir
        replicate_output_dir.mkdir(parents=True, exist_ok=True)

        # Assign a shared RNG for seed generation within this replicate
        replicate_rng = np.random.default_rng() if n_replicates > 1 else None

        # Process each molecule
        for mol_path in molecule_paths:
            print(f"\n{'='*70}")
            print(f"Processing: {mol_path.name}")
            print(f"{'='*70}\n")

            # Extract stretch distance and create subdirectory
            stretch_distance = extract_stretch_distance(mol_path)
            results_subdir = replicate_output_dir / f"Results_{stretch_distance}_stretch"
            results_subdir.mkdir(parents=True, exist_ok=True)

            # Define output file for this molecule
            output_file = results_subdir / f"standard_sqd_results_{mol_path.stem}.csv"

            if output_file.exists():
                print(f"Output file {output_file.name} already exists. Skipping.")
                continue

            print(f"Stretch distance: {stretch_distance}")
            print(f"Results directory: {results_subdir}")
            print(f"Output file: {output_file.name}")
            print(f"Sample-only mode: {args.sample_only}\n")

            # Create sample output directory if needed
            sample_output_dir = results_subdir / "sampled_sds" if args.sample_only else None

            # Determine T1/T2 paths for this specific molecule
            # We use local variables to avoid modifying args which are shared across iterations
            t1_path = args.ccsd_t1
            t2_path = args.ccsd_t2

            base_stem = mol_path.stem.rsplit("_FCIDUMP", 1)[0]

            # Resolve T1 path
            if t1_path is None or Path(t1_path).is_dir():
                search_dir = Path(t1_path) if t1_path and Path(t1_path).is_dir() else mol_path.parent
                t1_candidate = search_dir / f"{base_stem}_t1.txt"
                if t1_path is None:
                    print(f"  • Guessed CCSD T1 file: {t1_candidate}")
                elif Path(t1_path).is_dir():
                    print(f"  • Found CCSD T1 file in directory: {t1_candidate}")
                t1_path = str(t1_candidate)

            # Resolve T2 path
            if t2_path is None or Path(t2_path).is_dir():
                search_dir = Path(t2_path) if t2_path and Path(t2_path).is_dir() else mol_path.parent
                t2_candidate = search_dir / f"{base_stem}_t2.npy"
                if t2_path is None:
                    print(f"  • Guessed CCSD T2 file: {t2_candidate}")
                elif Path(t2_path).is_dir():
                    print(f"  • Found CCSD T2 file in directory: {t2_candidate}")
                t2_path = str(t2_candidate)

            # Build list of all configurations
            configs = []
            for shots in param_ranges["shots"]:
                for reps in param_ranges["reps"]:
                    for split_spins in param_ranges["split_spins"]:
                        seed = int(replicate_rng.integers(0, 2**31)) if replicate_rng is not None else None
                        configs.append({
                            'fcidump': str(mol_path),
                            'ccsd_t1': t1_path,
                            'ccsd_t2': t2_path,
                            'shots': shots,
                            'reps': reps,
                            'split_spins': split_spins,
                            'seed': seed,
                            'sample_only': args.sample_only,
                            'sample_output_dir': sample_output_dir,
                            'molecule': mol_path.name,
                            'stretch_distance': stretch_distance
                        })
            if n_replicates > 1:
                print(
                    f"ℹ️  Replicates enabled — assigned fresh random seeds to "
                    f"{len(configs)} config(s) for replicate {replicate_idx}/{n_replicates} "
                    f"(seeds recorded in results)"
                )

            total_configs = len(configs)
            print(f"Running {total_configs} configurations with {PARALLELIZATION} (n_jobs={N_JOBS})...\n")

            # Run experiments with parallelization
            def run_and_package(config):
                """Run experiment and package result with metadata."""
                result = run_single_experiment(
                    config['fcidump'],
                    config['ccsd_t1'],
                    config['ccsd_t2'],
                    config['shots'],
                    config['split_spins'],
                    config['reps'],
                    sample_only=config['sample_only'],
                    sample_output_dir=config['sample_output_dir'],
                    seed=config.get('seed')
                )

                # Add configuration metadata to result
                result_with_meta = {
                    "molecule": config['molecule'],
                    "stretch_distance": config['stretch_distance'],
                    "shots": config['shots'],
                    "reps": config['reps'],
                    "split_spins": config['split_spins'],
                    "seed": config.get('seed'),
                    "replicate": replicate_idx,
                }

                # Capture error details for all modes
                result_with_meta.update({
                    "error": result.get("error"),
                    "stderr": result.get("stderr")
                })

                if args.sample_only:
                    result_with_meta.update({
                        "SDs_sampled": result.get("SDs_sampled"),
                        "sample_file": result.get("sample_file"),
                        "status": result.get("status"),
                        "execution_time": result.get("execution_time")
                    })
                else:
                    result_with_meta.update({
                        "E": result.get("E"),
                        "SDs_pre_split": result.get("SDs_pre_split"),
                        "SDs_final": result.get("SDs_final"),
                        "status": result.get("status"),
                        "execution_time": result.get("execution_time")
                    })

                return result_with_meta

            # Execute with parallelization
            if PARALLELIZATION == "joblib-loky" and N_JOBS != 1:
                results = Parallel(
                    n_jobs=N_JOBS,
                    backend='loky',
                    verbose=10,
                    max_nbytes='2G',
                    temp_folder='/tmp/joblib',
                    pre_dispatch='2*n_jobs'
                )(
                    delayed(run_and_package)(cfg) for cfg in configs
                )
            else:
                # Sequential execution with progress bar
                results = []
                for cfg in tqdm(configs, desc=f"{mol_path.stem}"):
                    results.append(run_and_package(cfg))

            # Convert results to DataFrame
            dfs = [pd.DataFrame(result, index=[0]) for result in results]

            # Combine and save results
            df_final = pd.concat(dfs, ignore_index=True)

            # Write with header only on first write
            if output_file.exists():
                df_final.to_csv(output_file, mode="a", header=False, index=False)
            else:
                df_final.to_csv(output_file, index=False)

            print(f"\n✅ Results saved to: {output_file}")
            print(f"   Total experiments: {len(df_final)}")
            print(f"   Successful: {(df_final['status'] == 'success').sum()}")
            print(f"   Failed: {(df_final['status'] == 'failed').sum()}")

    print(f"\n{'='*70}")
    print("✅ All molecules processed!")
    print(f"{'='*70}")
    print(f"\nResults saved in: {output_dir}")
    print(f"Total molecules processed: {len(molecule_paths)}")
