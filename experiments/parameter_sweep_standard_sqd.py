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

# Workspace root (parent of this script's own 'experiments' directory) needs
# to be on sys.path to import rotation_stderr_format, since Python only puts
# this script's own directory on sys.path[0] by default. rotation_stderr_format
# is a dependency-free (stdlib-only) sibling of orbital_rotation_utils.py --
# imported instead of that heavier module (which pulls in pyci/pyscf/scipy)
# since this orchestrator script only needs the stderr-parsing half.
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from numba_threads import pass_the_jobs_threads_to_numba  # noqa: E402
from rotation_stderr_format import parse_rotation_info_from_stderr  # noqa: E402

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


def run_single_experiment(fcidump, ccsd_t1, ccsd_t2, shots, split_spins, reps, sample_only=False, sample_output_dir=None, seed=None,
                          rotate_orbitals=False, rotation_gradient_method=None, rotation_max_macro=None, rotation_output_dir=None,
                          eigensolver_tol=None, ccsd_preparation=None, allow_nonconverged_ccsd=False,
                          pool_alpha_and_beta_strings=False, soft_singlet_penalty=None, samples_dir=None):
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
        rotate_orbitals: If True, forward --rotate_orbitals to standard_sqd.py
        rotation_gradient_method: Forwarded as --rotation_gradient_method (only used if rotate_orbitals)
        rotation_max_macro: Forwarded as --rotation_max_macro (only used if rotate_orbitals)
        rotation_output_dir: Forwarded as --rotation_output_dir (only used if rotate_orbitals)
        eigensolver_tol: Optional tolerance for initial and rotated solves
        pool_alpha_and_beta_strings: With split_spins, forward --pool_alpha_and_beta_strings (diagonalize in U x U, U the pooled
            alpha and beta strings, instead of A x B)
        soft_singlet_penalty: forward --soft_singlet_penalty as given ('none' or a lambda); None: not passed, standard_sqd.py's default
        samples_dir: Directory of stored draws, one file per (molecule, shots, reps, seed). A cell whose file exists reads it
            (--sample_input: no circuit, same determinants); otherwise the full run writes it (--sample_output). Always prefer
            reading: an ancestor run with the same seed and settings up to the draw (split_spins, pooling, penalty, rotation
            differ after it) has already paid for the circuit. Needs a seed

    Returns:
        Dictionary with experiment results
    """
    # Workspace root is the parent directory of 'experiments' (this script's own directory).
    script_dir = Path(__file__).resolve().parent
    workspace_dir = script_dir.parent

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
    if pool_alpha_and_beta_strings:
        if not split_spins:
            raise ValueError("pool_alpha_and_beta_strings needs split_spins")
        cmd.append("--pool_alpha_and_beta_strings")
    if soft_singlet_penalty is not None:
        cmd.extend(["--soft_singlet_penalty", str(soft_singlet_penalty)])

    if seed is not None:
        cmd.extend(["--seed", str(seed)])
    if eigensolver_tol is not None:
        cmd.extend(["--eigensolver_tol", str(eigensolver_tol)])
    if ccsd_preparation is not None:
        cmd.extend(["--ccsd_preparation", str(Path(ccsd_preparation).resolve())])
    if allow_nonconverged_ccsd:
        cmd.append("--allow_nonconverged_ccsd")

    if rotate_orbitals:
        cmd.append("--rotate_orbitals")
        if rotation_gradient_method is not None:
            cmd.extend(["--rotation_gradient_method", str(rotation_gradient_method)])
        if rotation_max_macro is not None:
            cmd.extend(["--rotation_max_macro", str(rotation_max_macro)])
        if rotation_output_dir is not None:
            # Resolve to absolute, same reasoning as abs_fcidump/abs_t1/abs_t2
            # above: the subprocess runs with cwd=workspace_dir, which differs
            # from this process's cwd whenever the sweep is invoked from a
            # subdirectory (e.g. experiments/) with a relative --output_dir.
            cmd.extend(["--rotation_output_dir", str(Path(rotation_output_dir).resolve())])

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

    sample_record = {}
    if samples_dir and not sample_only:
        if seed is None:
            raise ValueError("samples_dir needs a seed: a draw without one cannot be told from another")
        stored = Path(samples_dir) / f"sampled_sds_{Path(fcidump).stem}_shots{shots}_reps{reps}_seed{seed}.txt"
        stored.parent.mkdir(parents=True, exist_ok=True)
        read_it = stored.exists()
        cmd.extend(["--sample_input" if read_it else "--sample_output", str(stored.resolve())])
        sample_record = {'sample_file': str(stored), 'sample_source': 'read' if read_it else 'written'}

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
                **sample_record,
                'E': None,
                'SDs_final': None,
                'SDs_pre_split': None,
                'status': 'success' if result.returncode == 0 else 'failed',
                'returncode': result.returncode,
                'execution_time': time.time() - start_time,
                'stderr': result.stderr
            }
            
            # Attempt to parse trailing stdout lines regardless of returncode:
            # standard_sqd.py prints E/SDs_final *before* the --rotate_orbitals
            # post-processing block runs, so a crash in that later block (e.g.
            # the variational-guarantee assert) makes the process exit non-zero
            # without invalidating the already-printed, already-valid unrotated
            # result -- recover it here instead of discarding it. `status`
            # still reflects the real returncode either way.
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
                # the root's <S^2> and the lambda used (standard_sqd.py's [SPIN] line; None in runs before 2026-11-26)
                spin_line = re.search(r"^\[SPIN\] <S\^2>=(\S+)(?: soft_singlet_penalty=(\S+))?", result.stderr, flags=re.MULTILINE)
                output_dict['S2'] = float(spin_line.group(1)) if spin_line else None
                penalty = spin_line.group(2) if spin_line else None
                output_dict['soft_singlet_penalty'] = None if penalty in (None, "none") else float(penalty)
            except (ValueError, IndexError) as e:
                if result.returncode == 0:
                    # A clean exit with unparseable stdout is a genuine failure.
                    # (If returncode != 0, status is already 'failed' and stdout
                    # simply had nothing recoverable -- nothing more to flag.)
                    output_dict['status'] = 'failed'
                    output_dict['stderr'] += f"\nParsing error: {str(e)}"

            if rotate_orbitals:
                # Attempted unconditionally (not gated on status=='success'):
                # parse_rotation_info_from_stderr safely returns None if the
                # [ROTATION] line was never printed, so this costs nothing and
                # recovers it in the rare case the line was logged just before
                # an unrelated later failure.
                rotation_info = parse_rotation_info_from_stderr(result.stderr)
                if rotation_info is not None:
                    output_dict['E_before'] = rotation_info['E_before']
                    output_dict['E_after'] = rotation_info['E_after']
                    output_dict['S2_before'] = rotation_info['S2_before']
                    output_dict['S2_after'] = rotation_info['S2_after']
                    output_dict['dE'] = rotation_info['dE']
                    output_dict['rotation_n_macro'] = rotation_info['n_macro']
                    output_dict['rotation_converged'] = rotation_info['converged']
                    output_dict['rotated_fcidump'] = rotation_info['rotated_fcidump']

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
        default="1000,10000,100000,1000000",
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
    parser.add_argument(
        "--rotate-orbitals",
        default="false",
        help="Comma-separated true/false for rotate_orbitals (default: false). "
             "Pass 'true,false' to sweep both rotated and unrotated runs in the "
             "same grid. Forwarded as standard_sqd.py --rotate_orbitals. "
             "Incompatible with split_spins=true (those combinations are skipped)."
    )
    parser.add_argument(
        "--rotation-gradient-method",
        default="fd",
        help="Comma-separated gradient method(s) for the rotation optimizer: "
             "fd, analytical (default: fd). Only used when --rotate-orbitals "
             "includes true."
    )
    parser.add_argument(
        "--rotation-max-macro",
        default="1",
        help="Comma-separated max micro-CASSCF (rotate + re-diag) cycle count(s) "
             "(default: 1). Only used when --rotate-orbitals includes true."
    )
    parser.add_argument("--seed", type=int, help="Fixed seed (use one replicate per invocation)")
    parser.add_argument("--eigensolver-tol", type=float, default=None,
                        help="Tolerance for initial and rotated solves (one value per invocation)")
    parser.add_argument("--ccsd-reference", choices=("input", "hf"), default=None,
                        help="Prepare CCSD and translate the UCJ state into the original FCIDUMP basis")
    parser.add_argument("--ccsd-cache-dir", default="results/ucj_ccsd")
    parser.add_argument("--allow-nonconverged-ccsd", choices=("true", "false"), default="false")
    parser.add_argument("--pool-alpha-and-beta-strings", choices=("true", "false"), default="false",
                        help="true: forward standard_sqd.py --pool_alpha_and_beta_strings (U x U instead of A x B); needs "
                             "--split-spins true only. Each record writes the setting (records without the field ran A x B)")
    parser.add_argument("--soft-singlet-penalty", type=str, default=None,
                        help="Forwarded to every call as standard_sqd.py --soft_singlet_penalty: a lambda (Ha) or 'none' "
                             "(the lowest root of any spin); not given: standard_sqd.py's default. Each record writes the lambda "
                             "the run used (None: any spin, also in records without the field) and S2, <S^2> of the root")
    parser.add_argument("--samples-dir", default=None,
                        help="Directory of stored draws, one file per (molecule, shots, reps, seed), read when it exists and "
                             "written by the full run when it does not (standard_sqd.py --sample_input / --sample_output). Always "
                             "prefer reading a draw of an ancestor run with the same seed and settings up to the draw: it saves "
                             "the UCJ circuit. Needs --seed. Each record writes sample_file and sample_source (read or written)")
    args = parser.parse_args()
    if args.eigensolver_tol is not None and (not np.isfinite(args.eigensolver_tol) or args.eigensolver_tol <= 0):
        parser.error("--eigensolver-tol must be finite and positive")
    if args.seed is not None and args.replicates != 1:
        parser.error("--seed requires --replicates 1")
    if args.samples_dir and args.seed is None:
        parser.error("--samples-dir needs --seed: a draw without one cannot be told from another")
    if args.samples_dir and args.sample_only:
        parser.error("--samples-dir is for full runs; --sample-only already writes samples")
    pool_alpha_and_beta_strings = args.pool_alpha_and_beta_strings == "true"

    # Parse parameter ranges
    param_ranges = {
        'shots': [int(x) for x in args.shots.split(',')],
        'split_spins': [x.lower() == 'true' for x in args.split_spins.split(',')],
        'reps': [int(x) for x in args.reps.split(',')],
        'rotate_orbitals': [x.lower() == 'true' for x in args.rotate_orbitals.split(',')],
    }
    # standard_sqd.py's --sample_only path exits before ever reaching
    # --rotate_orbitals (it has nothing to rotate yet), so --rotate-orbitals
    # is a no-op there. Force it off rather than generating true/false configs
    # that would run byte-for-byte identical sampling twice.
    if args.sample_only:
        param_ranges['rotate_orbitals'] = [False]

    sweep_includes_rotation = True in param_ranges['rotate_orbitals']
    if pool_alpha_and_beta_strings and param_ranges['split_spins'] != [True]:
        parser.error("--pool-alpha-and-beta-strings true needs --split-spins true (only)")

    # rotation_gradient_method/rotation_max_macro are only meaningful (and only
    # swept) when rotate_orbitals includes True; otherwise every config uses the
    # placeholder [None] so no duplicate no-op variants are generated.
    if sweep_includes_rotation:
        rotation_gradient_methods = [s.strip() for s in args.rotation_gradient_method.split(',')]
        invalid_methods = sorted(set(rotation_gradient_methods) - {"fd", "analytical"})
        if invalid_methods:
            parser.error(
                f"--rotation-gradient-method: invalid value(s) {invalid_methods}; "
                "choices are fd, analytical"
            )
        rotation_max_macros = [int(x) for x in args.rotation_max_macro.split(',')]
        if any(m < 1 for m in rotation_max_macros):
            parser.error("--rotation-max-macro: all values must be >= 1")
    else:
        rotation_gradient_methods = [None]
        rotation_max_macros = [None]
    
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
    if not molecule_paths:
        parser.error("No FCIDUMP files found")
    print(f"Found {len(molecule_paths)} FCIDUMP file(s):\n")
    for mol_path in molecule_paths:
        print(f"  • {mol_path.name}")
    print()

    # Create output directory
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    # Replicate loop
    any_failures = False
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

            # Create rotated-FCIDUMP output directory if needed
            rotation_output_dir = None
            if sweep_includes_rotation:
                rotation_output_dir = results_subdir / "rotated_fcidumps"
                rotation_output_dir.mkdir(parents=True, exist_ok=True)

            # Determine T1/T2 paths for this specific molecule
            # We use local variables to avoid modifying args which are shared across iterations
            t1_path = args.ccsd_t1
            t2_path = args.ccsd_t2
            ccsd_preparation = None
            preparation_metadata = None
            if args.ccsd_reference is not None:
                if t1_path is not None or t2_path is not None:
                    parser.error("--ccsd-reference cannot be combined with explicit T1/T2 files")
                from sqdlab.prepare_ucj import prepare, load_preparation
                ccsd_preparation = prepare(mol_path, args.ccsd_cache_dir, args.ccsd_reference,
                                          allow_nonconverged=args.allow_nonconverged_ccsd == "true")
                preparation_metadata = load_preparation(ccsd_preparation, mol_path,
                    allow_nonconverged=args.allow_nonconverged_ccsd == "true")[3]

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
                        for rotate_orbitals in param_ranges["rotate_orbitals"]:
                            if rotate_orbitals and split_spins:
                                # standard_sqd.py raises NotImplementedError for this
                                # combination (mirrors main.py's --rotate_orbitals
                                # guard) -- skip rather than generate a guaranteed-
                                # failing run.
                                continue
                            grad_methods = rotation_gradient_methods if rotate_orbitals else [None]
                            max_macros = rotation_max_macros if rotate_orbitals else [None]
                            for rotation_gradient_method in grad_methods:
                                for rotation_max_macro in max_macros:
                                    seed = int(replicate_rng.integers(0, 2**31)) if replicate_rng is not None else args.seed
                                    configs.append({
                                        'fcidump': str(mol_path),
                                        'ccsd_t1': t1_path,
                                        'ccsd_t2': t2_path,
                                        'ccsd_preparation': ccsd_preparation,
                                        'ccsd_preparation_metadata': preparation_metadata,
                                        'shots': shots,
                                        'reps': reps,
                                        'split_spins': split_spins,
                                        'seed': seed,
                                        'eigensolver_tol': args.eigensolver_tol,
                                        'sample_only': args.sample_only,
                                        'sample_output_dir': sample_output_dir,
                                        'molecule': mol_path.name,
                                        'stretch_distance': stretch_distance,
                                        'rotate_orbitals': rotate_orbitals,
                                        'rotation_gradient_method': rotation_gradient_method,
                                        'rotation_max_macro': rotation_max_macro,
                                        'rotation_output_dir': rotation_output_dir,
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
                    seed=config.get('seed'),
                    eigensolver_tol=config.get('eigensolver_tol'),
                    ccsd_preparation=config.get('ccsd_preparation'),
                    allow_nonconverged_ccsd=args.allow_nonconverged_ccsd == "true",
                    pool_alpha_and_beta_strings=pool_alpha_and_beta_strings,
                    soft_singlet_penalty=args.soft_singlet_penalty,
                    samples_dir=args.samples_dir,
                    rotate_orbitals=config.get('rotate_orbitals', False),
                    rotation_gradient_method=config.get('rotation_gradient_method'),
                    rotation_max_macro=config.get('rotation_max_macro'),
                    rotation_output_dir=config.get('rotation_output_dir'),
                )

                # Add configuration metadata to result
                result_with_meta = {
                    "molecule": config['molecule'],
                    "stretch_distance": config['stretch_distance'],
                    "shots": config['shots'],
                    "reps": config['reps'],
                    "split_spins": config['split_spins'],
                    "pool_alpha_and_beta_strings": pool_alpha_and_beta_strings,
                    "soft_singlet_penalty": result.get("soft_singlet_penalty"),
                    "seed": config.get('seed'),
                    "eigensolver_tol": config.get('eigensolver_tol'),
                    "ccsd_preparation": str(config['ccsd_preparation']) if config['ccsd_preparation'] else None,
                    "ccsd_preparation_metadata": config.get('ccsd_preparation_metadata'),
                    "ccsd_reference": (config.get('ccsd_preparation_metadata') or {}).get('reference'),
                    "ccsd_converged": (config.get('ccsd_preparation_metadata') or {}).get('ccsd_converged'),
                    "replicate": replicate_idx,
                    "rotate_orbitals": config.get('rotate_orbitals', False),
                    "rotation_gradient_method": config.get('rotation_gradient_method'),
                    "rotation_max_macro": config.get('rotation_max_macro'),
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
                        "sample_file": result.get("sample_file"),
                        "sample_source": result.get("sample_source"),
                        "E": result.get("E"),
                        "SDs_pre_split": result.get("SDs_pre_split"),
                        "SDs_final": result.get("SDs_final"),
                        "S2": result.get("S2"),
                        "status": result.get("status"),
                        "execution_time": result.get("execution_time"),
                        "E_before": result.get("E_before"),
                        "E_after": result.get("E_after"),
                        "S2_before": result.get("S2_before"),
                        "S2_after": result.get("S2_after"),
                        "dE": result.get("dE"),
                        "rotation_n_macro": result.get("rotation_n_macro"),
                        "rotation_converged": result.get("rotation_converged"),
                        "rotated_fcidump": result.get("rotated_fcidump"),
                    })

                return result_with_meta

            # Execute with parallelization
            if PARALLELIZATION == "joblib-loky" and N_JOBS != 1:
                pass_the_jobs_threads_to_numba()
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
            any_failures |= bool((df_final["status"] != "success").any())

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

    sys.exit(1 if any_failures else 0)
