import os
import subprocess
from pathlib import Path
from typing import Dict, List, Any, Tuple
import numpy as np
from itertools import product
import pyscf.tools.fcidump
import re
import time
from joblib import Parallel, delayed
import json
from tqdm import tqdm
import uuid


def read_molecule_info(fcidump_path):
    """Read number of orbitals and electrons from FCIDUMP file."""
    data = pyscf.tools.fcidump.read(fcidump_path)
    n_orbitals = data['NORB']
    n_electrons = data['NELEC']
    return n_orbitals, n_electrons

def validate_config(config, n_orbitals, n_electrons):
    """Check if configuration respects molecular constraints."""
    # Basic range checks
    if not (0 <= config['lowest_mo_csf'] < config['highest_mo_csf'] < n_orbitals):
        return False
    if not (0 <= config['lowest_mo_ucsf'] < config['highest_mo_ucsf'] < n_orbitals):
        return False
    if config['lowest_mo_csf'] < config['lowest_mo_ucsf']:
        return False
    if config['highest_mo_csf'] > config['highest_mo_ucsf']:
        return False
    
    # Calculate max unpaired electrons in CSF active space
    n_active_orbitals = config['highest_mo_csf'] - config['lowest_mo_csf'] + 1
    n_electrons_before_active = config['lowest_mo_csf'] * 2
    n_active_electrons = min(n_electrons - n_electrons_before_active, n_active_orbitals * 2)
    max_unpaired = min(n_active_electrons, n_active_orbitals * 2 - n_active_electrons)
    
    if config['max_seniority'] > max_unpaired:
        return False
    
    return True


def generate_parameter_grid(molecule_path, param_ranges) -> List[Dict[str, Any]]:
    """Generate valid parameter combinations for a molecule."""
    n_orbitals, n_electrons = read_molecule_info(molecule_path)
    
    configs = []
    for values in product(*param_ranges.values()):
        config = dict(zip(param_ranges.keys(), values))
        config['input_molecule'] = molecule_path
        
        if validate_config(config, n_orbitals, n_electrons):
            configs.append(config)
    
    return configs


def run_single_experiment(config):
    """Run a single experiment with given configuration."""
    # Find the directory containing main.py
    workspace_dir = Path(".")
    
    # Convert relative molecule path to absolute
    molecule_path = Path(config['input_molecule']).absolute()

    unique_id_for_this_run = (f"{molecule_path.stem}_csf{config['lowest_mo_csf']}-{config['highest_mo_csf']}"
                              + f"_ucsf{config['lowest_mo_ucsf']}-{config['highest_mo_ucsf']}_sen{config['max_seniority']}"
                              + f"_shots{config['shots']}_avo{config.get('avo', False)}_split_spins{config.get('split_spins', False)}" + str(uuid.uuid4()))
    
    cmd = [
        'python3', 'main.py',
        str(molecule_path),  # Use absolute path for the molecule file
        str(config['lowest_mo_csf']),
        str(config['highest_mo_csf']),
        str(config['lowest_mo_ucsf']),
        str(config['highest_mo_ucsf']),
        '--mp2_ampld_thrsh', str(config.get('mp2_ampld_thrsh', 0.0)),
        '--shots', str(config.get('shots', 1000)),
        '--max_seniority', str(config.get('max_seniority', 4)),
    ]
    
    # Add optional flags
    if config.get('no_pairs'):
        cmd.append('--no_pairs')
    if config.get('split_spins'):
        cmd.append('--split_spins')
    if config.get('enrich_samples'):
        cmd.append('--enrich_samples')
    if config.get('avo'):
        cmd.append('--avo')
    if config.get('sample_only'):
        cmd.append('--sample_only')
        cmd.extend(['--sample_output', f'sampled_sds_{unique_id_for_this_run}.txt'])
    if config.get('read_only'):
        cmd.append('--read_only')
    if config.get('read_from'):
        cmd.extend(['--read_from', str(config['read_from'])])
    
    start_time = time.time()
    print(f"Running command: {' '.join(cmd)}\n")
    
    try:
        # Run from the workspace directory where main.py is located
        result = subprocess.run(
            cmd, 
            capture_output=True, 
            text=True,
            cwd=workspace_dir  # Set working directory
        )
        # Only parse energy if not in sample_only mode
        energy = None
        if result.returncode == 0 and not config.get('sample_only'):
            try:
                energy = float(result.stdout.splitlines()[-1])
            except (ValueError, IndexError):
                pass  # Energy couldn't be parsed
        
        # Parse num CSFs
        num_csfs = None
        if result.returncode == 0 and "Total # of CSF states:" in result.stdout:
            try:
                num_csfs = int(result.stdout.split("Total # of CSF states:")[-1].splitlines()[0].strip())
            except (ValueError, IndexError):
                pass
        
        # Parse SD info (always available, even in sample_only mode)
        full_info_sds = ""
        total_sds_pre = None
        if result.returncode == 0 and "===== unique SDs ======" in result.stdout:
            try:
                start_idx = result.stdout.find("===== unique SDs ======") + len("===== unique SDs ======")
                end_idx = result.stdout.find("="*20, start_idx)
                full_info_sds = result.stdout[start_idx:end_idx].strip()
                total_sds_pre = full_info_sds.split("Total")[-1].strip()
            except (ValueError, IndexError):
                pass
        
        # Parse split_spins info (only available if NOT sample_only and split_spins is True)
        unique_single_spin = "N/A"
        total_sds_post = "N/A"
        if (result.returncode == 0 and 
            config.get('split_spins') and 
            not config.get('sample_only') and
            "unique single-spin SDs" in result.stdout):
            try:
                start_idx = result.stdout.find("unique single-spin SDs") + len("unique single-spin SDs")
                end_idx = result.stdout.find("Total", start_idx)
                unique_single_spin = result.stdout[start_idx:end_idx].strip()
                
                start_idx2 = result.stdout.find("Total", result.stdout.find("unique single-spin SDs")) + len("Total")
                end_idx2 = result.stdout.find("*"*20, result.stdout.find("unique single-spin SDs"))
                total_sds_post = result.stdout[start_idx2:end_idx2].strip()
            except (ValueError, IndexError):
                pass
 
        return {
            'config': config,
            'status': 'success' if result.returncode == 0 else 'failed',
            'returncode': result.returncode,
            'calculated_ground_state_energy': energy,
            'execution_time': time.time() - start_time,
            "num CSFs": num_csfs,
            # 'stdout': result.stdout,
            "full info SDs": full_info_sds,
            "Total SDs (pre-split-spins)":  total_sds_pre,   
            "unique single-spin SDs": unique_single_spin,
            "Total SDs (post-split-spins)":  total_sds_post,
            'stderr': result.stderr,
            "associated SDs file": f'sampled_sds_{unique_id_for_this_run}.txt' if config.get('sample_only') else None

        }
    except Exception as e:
        return {
            'config': config, 
            'status': 'error', 
            'error': str(e),
            'execution_time': time.time() - start_time
        }

def format_error_output(result: Dict[str, Any]) -> Dict[str, Any]:
    """Format error output for readability."""
    if result['status'] == 'success':
        return result
    
    # Extract key information
    formatted = {
        'status': result['status'],
        'config_summary': {
            'molecule': Path(result['config']['input_molecule']).name,
            'CSF_range': f"[{result['config']['lowest_mo_csf']}-{result['config']['highest_mo_csf']}]",
            'UCSF_range': f"[{result['config']['lowest_mo_ucsf']}-{result['config']['highest_mo_ucsf']}]",
            'seniority': result['config']['max_seniority'],
            'shots': result['config']['shots'],
            'mp2_ampld_thrsh': result['config'].get('mp2_ampld_thrsh', 0.0),
            'options': {k: v for k, v in result['config'].items() 
                       if k in ['no_pairs', 'split_spins', 'enrich_samples', 'avo'] and v}
        }
    }
    
    # Add execution time if available
    if 'execution_time' in result:
        formatted['execution_time'] = f"{result['execution_time']:.2f}s"
    
    # Handle exception-based errors (from the except block)
    if 'error' in result:
        formatted['error'] = result['error']
    
    # Handle subprocess errors (stderr)
    if 'stderr' in result and result['stderr']:
        stderr = result['stderr'].strip()
        if stderr:
            # Try to extract the most relevant error information
            error_lines = stderr.split('\n')
            
            # Look for Python traceback
            traceback_start = None
            for i, line in enumerate(error_lines):
                if 'Traceback' in line:
                    traceback_start = i
                    break
            
            if traceback_start is not None:
                # Get the full traceback (limiting to last 15 lines for readability)
                traceback = '\n'.join(error_lines[traceback_start:])
                if len(error_lines[traceback_start:]) > 15:
                    traceback = '\n'.join(error_lines[-15:])
                formatted['error_traceback'] = traceback
                
                # Also extract just the final error message
                for line in reversed(error_lines):
                    if line.strip() and not line.startswith(' '):
                        formatted['error_message'] = line.strip()
                        break
            else:
                # No traceback, include the full stderr (limit length)
                if len(stderr) > 500:
                    formatted['stderr'] = stderr[:500] + "... (truncated)"
                else:
                    formatted['stderr'] = stderr
    
    # Include return code if available
    if 'returncode' in result and result['returncode'] != 0:
        formatted['returncode'] = result['returncode']
    
    # Extract useful info from stdout
    if 'stdout' in result and result['stdout']:
        
        pass
    
    return formatted


def analyze_results(results):
    """Analyze results and print summary statistics.
    
    Args:
        results: List of result dictionaries
    """
    successful = [r for r in results if r['status'] == 'success']
    failed = [r for r in results if r['status'] == 'failed']
    errors = [r for r in results if r['status'] == 'error']
    
    print(f"\n{'='*60}")
    print(f"Results Analysis:")
    print(f"{'='*60}")
    print(f"Total runs: {len(results)}")
    print(f"Successful: {len(successful)} ({100*len(successful)/len(results):.1f}%)")
    print(f"Failed: {len(failed)} ({100*len(failed)/len(results):.1f}%)")
    print(f"Errors: {len(errors)} ({100*len(errors)/len(results):.1f}%)")
    
    if successful:
        energies = [r['calculated_ground_state_energy'] for r in successful if r.get('calculated_ground_state_energy') is not None]
        if energies:
            print(f"\nEnergy statistics:")
            print(f"  Best (lowest) energy: {min(energies):.6f}")
            print(f"  Mean energy: {np.mean(energies):.6f}")
            print(f"  Std deviation: {np.std(energies):.6f}")
            
            # Find best configuration
            best_idx = energies.index(min(energies))
            best_config = successful[best_idx]['config']
            print(f"\nBest configuration:")
            print(f"  CSF range: [{best_config['lowest_mo_csf']}-{best_config['highest_mo_csf']}]")
            print(f"  UCSF range: [{best_config['lowest_mo_ucsf']}-{best_config['highest_mo_ucsf']}]")
            print(f"  Seniority: {best_config['max_seniority']}")
            print(f"  Shots: {best_config['shots']}")
    
    if failed or errors:
        print(f"\n{'='*60}")
        print(f"Common error messages:")
        print(f"{'='*60}")
        error_counts = {}
        for r in failed + errors:
            formatted = format_error_output(r)
            error_msg = formatted.get('error_message', formatted.get('error', formatted.get('stderr', 'Unknown error')))
            if error_msg:
                # Truncate long error messages
                error_key = error_msg[:100] if len(error_msg) > 100 else error_msg
                error_counts[error_key] = error_counts.get(error_key, 0) + 1
        
        for error_msg, count in sorted(error_counts.items(), key=lambda x: x[1], reverse=True)[:5]:
            print(f"\n[{count} occurrences] {error_msg}")
    
    print(f"{'='*60}\n")


def config_to_key(config):
    """Convert a config dict to a hashable key for comparison.
    
    Uses only the parameters that define uniqueness, not the molecule path.
    """
    key_params = ['lowest_mo_csf', 'highest_mo_csf', 'lowest_mo_ucsf', 'highest_mo_ucsf',
                  'max_seniority', 'shots', 'mp2_ampld_thrsh', 'no_pairs', 'split_spins', 
                  'enrich_samples', 'avo']
    return tuple(config.get(k, None) for k in key_params)


def load_completed_configs(results_file):
    """Load configurations that have already been run from the results file.
    
    Returns:
        set: Set of config keys that have been completed
    """
    completed = set()
    
    if not Path(results_file).exists():
        return completed
    
    print(f"Loading existing results from {results_file}...")
    
    with open(results_file, 'r') as f:
        for line_num, line in enumerate(f, 1):
            if line.strip():
                try:
                    result = json.loads(line)
                    config_key = config_to_key(result['config'])
                    completed.add(config_key)
                except json.JSONDecodeError as e:
                    print(f"Warning: Skipping malformed line {line_num}: {e}")
                except KeyError as e:
                    print(f"Warning: Skipping line {line_num} missing 'config': {e}")
    
    print(f"Found {len(completed)} already-completed configurations.")
    return completed


def filter_pending_configs(all_configs, completed_configs):
    """Filter out configs that have already been run.
    
    Args:
        all_configs: List of all config dicts
        completed_configs: Set of config keys that are done
        
    Returns:
        List of configs that still need to be run
    """
    pending = []
    for config in all_configs:
        if config_to_key(config) not in completed_configs:
            pending.append(config)
    return pending


def load_results(jsonl_file):
    """Load results from JSON Lines file.
    
    Args:
        jsonl_file: Path to .jsonl file with one JSON object per line
        
    Returns:
        List of result dictionaries
    """
    results = []
    with open(jsonl_file, 'r') as f:
        for line in f:
            if line.strip():  # Skip empty lines
                results.append(json.loads(line))
    return results

# ==========================  stuff for when we already have SDs ==========================

def matchmaker(jsonl_dir, text_dir):
    """
    Preconditions: 1) jsonl_dir contains JSONL files with execution data from runs with the sample_only flag enabled.
    Each line will have the conditions used to generate some sampled SDs, and the name of the file
    where those SDs were stored.
    2) text_dir contains all the sampled SD files referenced in the jsonl files.

    What this does: confirm that for each run in the jsonl files, the associated SD file exists in text_dir and is non empty

    returns: list of tuples (config_dict, sd_file_path) for each successful match
    Note: the paths will be Path objects, so we dont have to deal with the horrors of relative vs absolute paths
    """
    jsonl_dir_path = Path(jsonl_dir)
    text_dir_path = Path(text_dir)
    
    if not jsonl_dir_path.exists():
        raise FileNotFoundError(f"JSONL directory not found: {jsonl_dir_path}")
    if not text_dir_path.exists():
        raise FileNotFoundError(f"Text directory not found: {text_dir_path}")
    
    # Find all JSONL files in the directory
    jsonl_files = list(jsonl_dir_path.glob("*.jsonl"))
    
    if not jsonl_files:
        print(f"Warning: No .jsonl files found in {jsonl_dir_path}")
        return []
    
    couples = []
    matched_count = 0
    missing_count = 0
    empty_count = 0
    total_lines = 0
    
    print(f"\n{'='*60}")
    print(f"Matchmaking between JSONL files and SD files...")
    print(f"{'='*60}")
    print(f"JSONL directory: {jsonl_dir_path}")
    print(f"SD directory: {text_dir_path}")
    print(f"Found {len(jsonl_files)} JSONL file(s)")
    print()
    
    # Process each JSONL file
    for jsonl_file in jsonl_files:
        print(f"Processing: {jsonl_file.name}")
        
        with open(jsonl_file, 'r') as f:
            for line_num, line in enumerate(f, 1):
                if not line.strip():
                    continue
                
                total_lines += 1
                    
                try:
                    result = json.loads(line)
                    
                    # Check if this was a sample_only run
                    if not result.get('config', {}).get('sample_only'):
                        continue
                    
                    # Get the associated SD file name
                    sd_filename = result.get('associated SDs file')
                    if not sd_filename:
                        print(f"  Warning: {jsonl_file.name}:{line_num} has no 'associated SDs file' field")
                        continue
                    
                    # Construct full path to SD file
                    sd_file_path = text_dir_path / sd_filename
                    
                    # Check if file exists
                    if not sd_file_path.exists():
                        print(f"  Warning: SD file not found: {sd_filename}")
                        missing_count += 1
                        continue
                    
                    # Check if file is non-empty
                    if sd_file_path.stat().st_size == 0:
                        print(f"  Warning: SD file is empty: {sd_filename}")
                        empty_count += 1
                        continue
                    
                    # Successful match!
                    couples.append((result['config'], sd_file_path))
                    matched_count += 1
                    
                except json.JSONDecodeError as e:
                    print(f"  Warning: Skipping malformed JSON in {jsonl_file.name}:{line_num}: {e}")
                except Exception as e:
                    print(f"  Warning: Error processing {jsonl_file.name}:{line_num}: {e}")
    
    print(f"\n{'='*60}")
    print(f"Matchmaking Results:")
    print(f"{'='*60}")
    print(f"JSONL files processed: {len(jsonl_files)}")
    print(f"Total lines read: {total_lines}")
    print(f"Successful matches: {matched_count}")
    print(f"Missing SD files: {missing_count}")
    print(f"Empty SD files: {empty_count}")
    print(f"Total couples: {len(couples)}")
    print(f"{'='*60}\n")
    
    return couples


def couples_therapist(couples: List[Tuple]) -> List[Dict[str, Any]]:
    """
    Given a list of tuples (config_dict, sd_file_path), this function will generate a list of config_dicts
    (a la generate_parameter_grid) that can be used to run the full experiments.
    IMPOERTANT: we nned --read_only flag and --read_from <sd_file_path> to be added to each config_dict
    """
    full_configs = []
    
    print(f"\n{'='*60}")
    print(f"Couples Therapy: Converting sample configs to full run configs")
    print(f"{'='*60}")
    print(f"Processing {len(couples)} couples...")
    print()
    
    for config_dict, sd_file_path in couples:
        # Create a copy of the config
        full_config = config_dict.copy()
        
        # Remove sample_only flag
        full_config['sample_only'] = False
        
        # Remove the sample_output field if it exists
        if 'sample_output' in full_config:
            del full_config['sample_output']
        
        # Add read_only and read_from fields
        full_config['read_only'] = True
        full_config['read_from'] = str(sd_file_path)
        
        full_configs.append(full_config)
    
    print(f"Generated {len(full_configs)} full run configurations")
    print(f"{'='*60}\n")
    
    return full_configs

def generate_param_grid_from_samples(jsonl_dir: str, text_dir: str) -> List[Dict[str, Any]]:
    """
    Given a directory with JSONL files from sample_only runs, and a directory with the associated SD files,
    generate a list of full experiment configurations that can be run.
    """
    couples = matchmaker(jsonl_dir, text_dir)
    full_configs = couples_therapist(couples)
    return full_configs

def augment_param_grid(base_configs: List[Dict[str, Any]], extra_param_ranges: Dict[str, List[Any]], keys_to_override: List[str]) -> List[Dict[str, Any]]:
    """
    Given a base list of configurations and additional parameter ranges,
    generate an augmented list of configurations by combining each base config
    with all combinations of the extra parameters.
    """
    for config in base_configs:
        for key in keys_to_override:
            if key in config:
                del config[key]

    augmented_configs = []
    for base_config in base_configs:
        for values in product(*extra_param_ranges.values()): 
            extra_params = dict(zip(extra_param_ranges.keys(), values))
            new_config = base_config.copy()
            new_config.update(extra_params)
            augmented_configs.append(new_config)

    return augmented_configs

if __name__ == "__main__":

    molecule_path = "hamiltonians/N2_2A_10o10e_FCIDUMP"
    # Example usage
    n_orbitals, n_electrons = read_molecule_info(molecule_path)
    print(f"Number of orbitals: {n_orbitals}, Number of electrons: {n_electrons}")

    param_ranges = {
        'lowest_mo_csf': [2],
        'highest_mo_csf': [7],
        'lowest_mo_ucsf': [0],
        'highest_mo_ucsf': [n_orbitals - 1],
        'max_seniority': [2],
        'shots': [1000, 10_000, 100_000, 1_000_000, ],
        'no_pairs': [False],
        'split_spins': [True, False],
        'enrich_samples': [False, True],
        'avo': [False],
        "sample_only": [True]
    }
    
    # ============================================
    # OPTIMIZED PARALLELIZATION SETTINGS
    # ============================================
    # Benchmark winner: joblib with loky backend
    # Options:
    #   - n_jobs=8  : Best balance (6.11x speedup, 76.3% efficiency)
    #   - n_jobs=12 : Maximum speed (6.56x speedup, 54.6% efficiency)
    #   - n_jobs=4  : Most efficient (4.01x speedup, 100.4% efficiency)
    # Note: efficiency is defined as (speedup / n_jobs) * 100%
    # Speedup is defined as (time_sequential / time_parallel)

    PARALLELIZATION = "joblib-loky"  # Options: "joblib-loky", "sequential"
    N_JOBS = 8  # Recommended: best balance of speed and efficiency
    # N_JOBS = 12  # Uncomment for absolute maximum speed (7% faster, but 22% less efficient)

    for _ in range(1):

        # configs = generate_parameter_grid(molecule_path, param_ranges)
        SDs_dir = "/workspace/experiments/new_stretch_distance/sampled_sds_N2_2A"
        jsonl_dir = "/workspace/experiments/new_stretch_distance"
        configs = generate_param_grid_from_samples(jsonl_dir, SDs_dir)
        keys_that_dont_affect_how_we_sample_SD_but_affect_how_we_process_them = ['split_spins', 'enrich_samples']
        configs = augment_param_grid(configs, 
                                     {k: param_ranges[k] for k in keys_that_dont_affect_how_we_sample_SD_but_affect_how_we_process_them}, 
                                     keys_that_dont_affect_how_we_sample_SD_but_affect_how_we_process_them)

        print(f"Generated {len(configs)} valid configurations.")
        
        # Use JSON Lines format (.jsonl) for streaming results
        timestamp = time.strftime("%Y%m%d_%H%M%S")
        results_file = f"parameter_sweep_results_{timestamp}.jsonl"
        summary_file = f"parameter_sweep_summary_{timestamp}.json"
        
        # ============================================
        # CRASH RECOVERY: Check for existing results
        # ============================================
        completed_configs = load_completed_configs(results_file)
        
        if completed_configs:
            original_count = len(configs)
            configs = filter_pending_configs(configs, completed_configs)
            print(f"\n{'='*60}")
            print(f"🔄 RESUMING FROM PREVIOUS RUN")
            print(f"{'='*60}")
            print(f"Original configs: {original_count}")
            print(f"Already completed: {len(completed_configs)}")
            print(f"Remaining to run: {len(configs)}")
            print(f"{'='*60}\n")
            
            if len(configs) == 0:
                print("✅ All configurations already completed!")
                all_results = load_results(results_file)
                analyze_results(all_results)
                exit(0)
        else:
            print("Starting new parameter sweep...")
            with open(results_file, "w") as f:
                pass  # Create empty file
        
        all_results = []
        completed = 0
        failed = 0
        errors = 0
        
        print(f"\n{'='*60}")
        print(f"Running {len(configs)} configs with {PARALLELIZATION} (n_jobs={N_JOBS})")
        print(f"{'='*60}\n")
        
        # ============================================
        # OPTIMIZED PARALLEL EXECUTION with joblib
        # ============================================
        if PARALLELIZATION == "joblib-loky":
            # Use joblib with loky backend for best performance
            # verbose=10 provides progress updates
            
            def process_and_save(cfg):
                """Wrapper to run experiment and return result"""
                result = run_single_experiment(cfg)
                
                # Save immediately (thread-safe append)
                with open(results_file, "a") as f:
                    f.write(json.dumps(result) + "\n")
                
                return result
            
            # Run in parallel with joblib-loky
            results = Parallel(n_jobs=N_JOBS, backend='loky', verbose=10)(
                delayed(process_and_save)(cfg) for cfg in configs
            )
            
            # Process results
            for result in results:
                all_results.append(result)
                
                # Print formatted output
                formatted = format_error_output(result)
                print(json.dumps(formatted, indent=2))
                
                # Update counters
                if result['status'] == 'success':
                    completed += 1
                elif result['status'] == 'failed':
                    failed += 1
                else:
                    errors += 1
                
                # Print progress
                total_done = completed + failed + errors
                print(f"\nProgress: {total_done}/{len(configs)} - Success: {completed}, Failed: {failed}, Errors: {errors}\n")
        
        elif PARALLELIZATION == "sequential":
            # Sequential execution (for debugging)
            for config in tqdm(configs, desc="Running experiments"):
                result = run_single_experiment(config)
                all_results.append(result)
                
                with open(results_file, "a") as f:
                    f.write(json.dumps(result) + "\n")
                
                formatted = format_error_output(result)
                print(json.dumps(formatted, indent=2))
                
                if result['status'] == 'success':
                    completed += 1
                elif result['status'] == 'failed':
                    failed += 1
                else:
                    errors += 1
                
                total_done = completed + failed + errors
                print(f"\nProgress: {total_done}/{len(configs)} - Success: {completed}, Failed: {failed}, Errors: {errors}\n")
        
        # ============================================
        # ANALYZE RESULTS & SAVE SUMMARY
        # ============================================
        analyze_results(all_results)
        
        summary = {
            'total_configs': len(configs),
            'completed': completed,
            'failed': failed,
            'errors': errors,
            'parallelization': {
                'method': PARALLELIZATION,
                'n_jobs': N_JOBS
            },
            'results_file': results_file,
            'molecule': molecule_path
        }
        
        with open(summary_file, "w") as f:
            json.dump(summary, f, indent=2)
        
        print(f"\n{'='*60}")
        print(f"Sweep complete!")
        print(f"Results saved to: {results_file}")
        print(f"Summary saved to: {summary_file}")
        print(f"\nTo reload and analyze results later, use:")
        print(f"  results = load_results('{results_file}')")
        print(f"  analyze_results(results)")
        print(f"{'='*60}")
