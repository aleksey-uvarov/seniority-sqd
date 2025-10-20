"""
Parallelized Parameter Sweep for Quantum Chemistry Calculations
Implements Random Search and Latin Hypercube Sampling with constraint handling
"""

import numpy as np
import json
import time
import subprocess
from pathlib import Path
from typing import Dict, List, Any, Tuple
from multiprocessing import Pool, cpu_count
from scipy.stats import qmc
from tqdm import tqdm
import pyscf.tools.fcidump


# ============================================================================
# Configuration and Validation
# ============================================================================

def read_molecule_info(fcidump_path: str) -> Tuple[int, int]:
    """Read number of orbitals and electrons from FCIDUMP file."""
    data = pyscf.tools.fcidump.read(fcidump_path)
    return data['NORB'], data['NELEC']


def validate_config(config: Dict[str, Any], n_orbitals: int, n_electrons: int) -> bool:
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


# ============================================================================
# Random Search Implementation
# ============================================================================

def generate_random_configs(
    molecule_path: str,
    param_ranges: Dict[str, Any],
    n_samples: int,
    seed: int = 42,
    max_attempts_multiplier: int = 10
) -> List[Dict[str, Any]]:
    """
    Generate random parameter configurations with constraint validation.
    
    Args:
        molecule_path: Path to FCIDUMP file
        param_ranges: Dictionary defining parameter ranges
        n_samples: Number of valid samples to generate
        seed: Random seed for reproducibility
        max_attempts_multiplier: Maximum attempts = n_samples * this value
        
    Returns:
        List of valid configuration dictionaries
    """
    n_orbitals, n_electrons = read_molecule_info(molecule_path)
    np.random.seed(seed)
    
    configs = []
    attempts = 0
    max_attempts = n_samples * max_attempts_multiplier
    
    print(f"Generating {n_samples} random configurations...")
    pbar = tqdm(total=n_samples, desc="Random Search")
    
    while len(configs) < n_samples and attempts < max_attempts:
        config = {'input_molecule': molecule_path}
        
        # Sample each parameter
        for param, values in param_ranges.items():
            if isinstance(values, range):
                config[param] = np.random.choice(list(values))
            elif isinstance(values, list):
                config[param] = np.random.choice(values)
            else:
                raise ValueError(f"Unknown parameter type for {param}")
        
        # Validate and add if valid
        if validate_config(config, n_orbitals, n_electrons):
            configs.append(config)
            pbar.update(1)
        
        attempts += 1
    
    pbar.close()
    
    if len(configs) < n_samples:
        print(f"Warning: Only generated {len(configs)}/{n_samples} valid configs")
        print(f"Rejection rate: {(1 - len(configs)/attempts)*100:.1f}%")
    else:
        print(f"Successfully generated {n_samples} configs in {attempts} attempts")
        print(f"Rejection rate: {(1 - n_samples/attempts)*100:.1f}%")
    
    return configs


# ============================================================================
# Latin Hypercube Sampling Implementation
# ============================================================================

def generate_lhs_configs(
    molecule_path: str,
    param_ranges: Dict[str, Any],
    n_samples: int,
    seed: int = 42,
    max_attempts_multiplier: int = 5
) -> List[Dict[str, Any]]:
    """
    Generate configurations using Latin Hypercube Sampling.
    
    Uses transformation approach for continuous parameters and stratified
    sampling for categorical parameters.
    
    Args:
        molecule_path: Path to FCIDUMP file
        param_ranges: Dictionary defining parameter ranges
        n_samples: Number of valid samples to generate
        seed: Random seed for reproducibility
        max_attempts_multiplier: Oversample factor for rejection sampling
        
    Returns:
        List of valid configuration dictionaries
    """
    n_orbitals, n_electrons = read_molecule_info(molecule_path)
    
    # Separate parameters by type
    continuous_params = []
    continuous_ranges = []
    categorical_params = []
    categorical_options = []
    
    for param, values in param_ranges.items():
        if isinstance(values, range):
            continuous_params.append(param)
            continuous_ranges.append((values.start, values.stop - 1))
        elif isinstance(values, list):
            categorical_params.append(param)
            categorical_options.append(values)
    
    print(f"Generating {n_samples} LHS configurations...")
    print(f"Continuous params: {len(continuous_params)}, Categorical: {len(categorical_params)}")
    
    # Generate LHS samples for continuous parameters (oversample for rejection)
    n_generate = n_samples * max_attempts_multiplier
    
    if continuous_params:
        sampler = qmc.LatinHypercube(d=len(continuous_params), seed=seed)
        lhs_samples = sampler.random(n=n_generate)
        
        # Scale to parameter ranges and round to integers
        scaled_samples = np.zeros_like(lhs_samples)
        for i, (low, high) in enumerate(continuous_ranges):
            scaled_samples[:, i] = low + (high - low) * lhs_samples[:, i]
            scaled_samples[:, i] = np.round(scaled_samples[:, i])
    else:
        scaled_samples = np.zeros((n_generate, 0))
    
    # Generate stratified samples for categorical parameters
    np.random.seed(seed)
    categorical_samples = []
    for options in categorical_options:
        # Stratified sampling: ensure even coverage
        n_bins = len(options)
        samples_per_bin = n_generate // n_bins
        stratified = []
        for option in options:
            stratified.extend([option] * samples_per_bin)
        # Add remaining samples randomly
        remaining = n_generate - len(stratified)
        stratified.extend(np.random.choice(options, size=remaining, replace=True))
        np.random.shuffle(stratified)
        categorical_samples.append(stratified)
    
    # Build configurations
    configs = []
    pbar = tqdm(total=n_samples, desc="Latin Hypercube")
    
    for i in range(n_generate):
        if len(configs) >= n_samples:
            break
        
        config = {'input_molecule': molecule_path}
        
        # Add continuous parameters
        for j, param in enumerate(continuous_params):
            config[param] = int(scaled_samples[i, j])
        
        # Add categorical parameters
        for j, param in enumerate(categorical_params):
            config[param] = categorical_samples[j][i]
        
        # Validate and add if valid
        if validate_config(config, n_orbitals, n_electrons):
            configs.append(config)
            pbar.update(1)
    
    pbar.close()
    
    if len(configs) < n_samples:
        print(f"Warning: Only generated {len(configs)}/{n_samples} valid configs")
        print(f"Consider increasing max_attempts_multiplier")
    else:
        print(f"Successfully generated {n_samples} configs")
    
    return configs


# ============================================================================
# Experiment Execution
# ============================================================================

def run_single_experiment(config: Dict[str, Any]) -> Dict[str, Any]:
    """
    Run a single quantum chemistry calculation.
    
    Args:
        config: Configuration dictionary
        
    Returns:
        Result dictionary with status, energy, and timing
    """
    workspace_dir = Path("workspace")
    molecule_path = Path(config['input_molecule']).absolute()
    
    cmd = [
        'python3', 'main.py',
        str(molecule_path),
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
    
    start_time = time.time()
    
    try:
        result = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            cwd=workspace_dir,
            timeout=3600  # 1 hour timeout
        )
        
        # Parse energy from output
        energy = None
        if result.returncode == 0:
            try:
                energy = float(result.stdout.strip().split('\n')[-1])
            except (ValueError, IndexError):
                pass
        
        return {
            'config': config,
            'status': 'success' if result.returncode == 0 else 'failed',
            'energy': energy,
            'execution_time': time.time() - start_time,
            'returncode': result.returncode,
            'stdout': result.stdout[-500:] if len(result.stdout) > 500 else result.stdout,  # Last 500 chars
            'stderr': result.stderr[-500:] if len(result.stderr) > 500 else result.stderr,
        }
    except subprocess.TimeoutExpired:
        return {
            'config': config,
            'status': 'timeout',
            'energy': None,
            'execution_time': time.time() - start_time,
        }
    except Exception as e:
        return {
            'config': config,
            'status': 'error',
            'energy': None,
            'error': str(e),
            'execution_time': time.time() - start_time,
        }


def run_parallel_experiments(
    configs: List[Dict[str, Any]],
    n_workers: int = None,
    output_file: str = "results.json"
) -> List[Dict[str, Any]]:
    """
    Run experiments in parallel using multiprocessing.
    
    Args:
        configs: List of configurations to run
        n_workers: Number of parallel workers (default: cpu_count - 1)
        output_file: JSON file to save results
        
    Returns:
        List of result dictionaries
    """
    if n_workers is None:
        n_workers = max(1, cpu_count() - 1)
    
    print(f"\nRunning {len(configs)} experiments on {n_workers} workers...")
    print(f"Results will be saved to: {output_file}")
    
    start_time = time.time()
    
    # Run experiments in parallel
    with Pool(n_workers) as pool:
        results = list(tqdm(
            pool.imap(run_single_experiment, configs),
            total=len(configs),
            desc="Running experiments"
        ))
    
    total_time = time.time() - start_time
    
    # Save results
    output_data = {
        'configs': configs,
        'results': results,
        'metadata': {
            'n_experiments': len(configs),
            'n_workers': n_workers,
            'total_time': total_time,
            'avg_time_per_experiment': total_time / len(configs),
            'timestamp': time.strftime('%Y-%m-%d %H:%M:%S')
        }
    }
    
    with open(output_file, 'w') as f:
        json.dump(output_data, f, indent=2)
    
    # Print summary
    n_success = sum(1 for r in results if r['status'] == 'success')
    n_failed = sum(1 for r in results if r['status'] == 'failed')
    n_timeout = sum(1 for r in results if r['status'] == 'timeout')
    n_error = sum(1 for r in results if r['status'] == 'error')
    
    print(f"\n{'='*60}")
    print(f"Experiment Summary")
    print(f"{'='*60}")
    print(f"Total experiments:  {len(configs)}")
    print(f"Successful:         {n_success} ({n_success/len(configs)*100:.1f}%)")
    print(f"Failed:             {n_failed} ({n_failed/len(configs)*100:.1f}%)")
    print(f"Timeout:            {n_timeout} ({n_timeout/len(configs)*100:.1f}%)")
    print(f"Error:              {n_error} ({n_error/len(configs)*100:.1f}%)")
    print(f"Total time:         {total_time:.1f}s ({total_time/60:.1f}m)")
    print(f"Avg time/exp:       {total_time/len(configs):.1f}s")
    print(f"Results saved to:   {output_file}")
    
    # Find best result
    successful_results = [r for r in results if r['status'] == 'success' and r['energy'] is not None]
    if successful_results:
        best_result = min(successful_results, key=lambda x: x['energy'])
        print(f"\nBest energy found:  {best_result['energy']:.6f}")
        print(f"Best config:")
        for key, value in best_result['config'].items():
            if key != 'input_molecule':
                print(f"  {key}: {value}")
    
    print(f"{'='*60}\n")
    
    return results


# ============================================================================
# Analysis Functions
# ============================================================================

def analyze_results(results_file: str):
    """Load and analyze results from a completed parameter sweep."""
    with open(results_file, 'r') as f:
        data = json.load(f)
    
    results = data['results']
    successful = [r for r in results if r['status'] == 'success' and r['energy'] is not None]
    
    if not successful:
        print("No successful results to analyze")
        return
    
    energies = [r['energy'] for r in successful]
    times = [r['execution_time'] for r in successful]
    
    print(f"\n{'='*60}")
    print(f"Results Analysis")
    print(f"{'='*60}")
    print(f"Energy statistics:")
    print(f"  Best (lowest):  {min(energies):.6f}")
    print(f"  Worst (highest):{max(energies):.6f}")
    print(f"  Mean:           {np.mean(energies):.6f}")
    print(f"  Std dev:        {np.std(energies):.6f}")
    print(f"\nTiming statistics:")
    print(f"  Min time:       {min(times):.1f}s")
    print(f"  Max time:       {max(times):.1f}s")
    print(f"  Mean time:      {np.mean(times):.1f}s")
    print(f"{'='*60}\n")
    
    # Find top 10 configurations
    sorted_results = sorted(successful, key=lambda x: x['energy'])
    print("Top 10 configurations:")
    for i, r in enumerate(sorted_results[:10], 1):
        print(f"\n{i}. Energy: {r['energy']:.6f} (time: {r['execution_time']:.1f}s)")
        for key, value in r['config'].items():
            if key != 'input_molecule':
                print(f"   {key}: {value}")


# ============================================================================
# Main Execution
# ============================================================================

if __name__ == "__main__":
    # Configuration
    molecule_path = "workspace/hamiltonians/n2_1.2_ccpvdz_10o10e_FCIDUMP"
    n_orbitals, n_electrons = read_molecule_info(molecule_path)
    
    print(f"Molecule: {molecule_path}")
    print(f"Orbitals: {n_orbitals}, Electrons: {n_electrons}")
    
    # Define parameter space
    param_ranges = {
        'lowest_mo_csf': range(0, n_electrons//2),
        'highest_mo_csf': range(n_electrons//2, n_orbitals),
        'lowest_mo_ucsf': [0],
        'highest_mo_ucsf': [n_orbitals - 1],
        'max_seniority': range(0, n_electrons - 2, 2),
        'shots': [100, 1000, 10000, 100000, 1000000],
        'no_pairs': [False, True],
        'split_spins': [True, False],
        'enrich_samples': [False, True],
    }
    
    # Choose sampling method
    method = "lhs"  # "random" or "lhs"
    n_samples = 100
    n_workers = cpu_count() - 1  # Leave one CPU free
    
    print(f"\nSampling method: {method.upper()}")
    print(f"Target samples: {n_samples}")
    print(f"Parallel workers: {n_workers}")
    print()
    
    # Generate configurations
    if method == "random":
        configs = generate_random_configs(
            molecule_path=molecule_path,
            param_ranges=param_ranges,
            n_samples=n_samples,
            seed=42
        )
        output_file = f"results_random_{n_samples}.json"
    elif method == "lhs":
        configs = generate_lhs_configs(
            molecule_path=molecule_path,
            param_ranges=param_ranges,
            n_samples=n_samples,
            seed=42
        )
        output_file = f"results_lhs_{n_samples}.json"
    else:
        raise ValueError(f"Unknown method: {method}")
    
    # Run experiments in parallel
    results = run_parallel_experiments(
        configs=configs,
        n_workers=n_workers,
        output_file=output_file
    )
    
    # Analyze results
    analyze_results(output_file)