import os
import subprocess
import json
import itertools
from pathlib import Path
from typing import Dict, List, Any
import numpy as np
from itertools import product
import time
import pyscf.tools.fcidump

def read_molecule_info(fcidump_path):
    """Read number of orbitals and electrons from FCIDUMP file."""
    data = pyscf.tools.fcidump.read(fcidump_path)
    n_orbitals = data['NORB']
    n_electrons = data['NELEC']
    return n_orbitals, n_electrons

n_orbitals, n_electrons = read_molecule_info("workspace/hamiltonians/n2_1.2_ccpvdz_10o10e_FCIDUMP")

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


def generate_parameter_grid(molecule_path, param_ranges):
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
    # Assuming main.py is in workspace/ directory based on the path structure
    workspace_dir = Path("workspace")
    
    # Convert relative molecule path to absolute
    molecule_path = Path(config['input_molecule']).absolute()
    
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
    
    start_time = time.time()
    
    try:
        # Run from the workspace directory where main.py is located
        result = subprocess.run(
            cmd, 
            capture_output=True, 
            text=True,
            cwd=workspace_dir  # Set working directory
        )
        return {
            'config': config,
            'status': 'success' if result.returncode == 0 else 'failed',
            'stdout': result.stdout,
            'stderr': result.stderr,
            'returncode': result.returncode,
            'calculated_ground_state_energy': float(result.stdout.splitlines()[-1]) if result.returncode == 0 else None,
            'execution_time': time.time() - start_time

        }
    except Exception as e:
        return {'config': config, 'status': 'error', 'error': str(e)}

def format_error_output(result):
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
            'options': {k: v for k, v in result['config'].items() 
                       if k in ['no_pairs', 'split_spins', 'enrich_samples', 'avo'] and v}
        }
    }
    
    if 'stderr' in result and result['stderr']:
        # Extract the actual error message
        error_lines = result['stderr'].split('\n')
        for i, line in enumerate(error_lines):
            if 'Traceback' in line:
                # Get the actual error (usually last 2 lines)
                error_msg = '\n'.join(error_lines[-2:]).strip()
                formatted['error'] = error_msg
                break
        else:
            # No traceback found, look for other error patterns
            formatted['error'] = result['stderr'].strip()
    
    if 'stdout' in result and result['stdout']:
        # Extract useful info from stdout
        stdout_lines = result['stdout'].split('\n')
        info = {}
        for line in stdout_lines:
            if 'Qty of UCSFs' in line:
                info['n_UCSFs'] = int(line.split()[-1])
            elif 'Total # of CSF states' in line:
                info['n_CSFs'] = int(line.split()[-1])
        if info:
            formatted['computed_info'] = info
    
    return formatted


if __name__ == "__main__":
    # Example usage
    n_orbitals, n_electrons = read_molecule_info("workspace/hamiltonians/n2_1.2_ccpvdz_10o10e_FCIDUMP")
    print(f"Number of orbitals: {n_orbitals}, Number of electrons: {n_electrons}")

    param_ranges = {
            'lowest_mo_csf': range(0, n_electrons//2),
            'highest_mo_csf': range(n_electrons//2, n_orbitals),
            'lowest_mo_ucsf': [0],
            'highest_mo_ucsf': [n_orbitals - 1],
            'max_seniority': range(2, n_electrons - 2, 2),
            'shots': [100, 1000, 10000, 100000, 1000000],
            'no_pairs': [False, True],
            'split_spins': [True, False],
            'enrich_samples': [False, True],
        }

    configs = generate_parameter_grid("workspace/hamiltonians/n2_1.2_ccpvdz_10o10e_FCIDUMP", param_ranges)
    print(f"Generated {len(configs)} valid configurations.")
    all_results = []
    # run in parallel 
    import concurrent.futures
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as executor:
        future_to_cfg = {executor.submit(run_single_experiment, cfg): cfg for cfg in configs}
        for future in concurrent.futures.as_completed(future_to_cfg):
            cfg = future_to_cfg[future]
            try:
                result = future.result()
                all_results.append(result)
                print(json.dumps(format_error_output(result), indent=2))
            except Exception as e:
                print(f"Error processing configuration {cfg}: {e}")
    # Save all results to a JSON file
    with open("parameter_sweep_results.json", "w") as f:
        json.dump(all_results, f, indent=2)