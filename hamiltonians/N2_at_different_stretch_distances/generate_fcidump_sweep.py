"""
Systematic FCIDump Generator for Molecular Stretch Distance Studies

Usage:
    # Use configuration defaults:
    python generate_fcidump_sweep.py
    
    # Override with command-line arguments:
    python generate_fcidump_sweep.py --molecule N2 --distances 0.8,1.0,1.2 --basis cc-pvdz
    
    # See all options:
    python generate_fcidump_sweep.py --help
"""

import os
import sys
import subprocess
import argparse
from itertools import product
from pathlib import Path
import numpy as np


# ============================================================================
# CONFIGURATION - Edit these parameters for your sweep
# ============================================================================

MOLECULE = "N2"                     # Diatomic molecule (e.g., 'N2', 'H2', 'O2')
DISTANCES = [2] #np.linspace(0.8, 3.0, 10)  # Stretch distances in Angstroms
BASIS_SETS = ["cc-pvdz", "cc-pv5z"]  # Basis sets to use
ACTIVE_SPACES = [(10, 10)]  # (ncas, nelecas) pairs
SPIN = 0                            # Spin multiplicity (2S)
AXIS = 'z'                          # Molecular axis ('x', 'y', or 'z')
OUTPUT_DIR = "/workspace/hamiltonians/N2_at_different_stretch_distances/"         # Output directory
RUN_CASCI = False                   # Whether to run CASCI calculation

# ============================================================================


def generate_geometry(molecule: str, distance: float, axis: str = 'z') -> str:
    """Generate molecular geometry string for a diatomic molecule."""
    atom1 = molecule[0]
    atom2 = molecule[1] if len(molecule) > 1 and molecule[1].isupper() else molecule[0]
    
    if axis.lower() == 'z':
        return f"{atom1} 0 0 0; {atom2} 0 0 {distance}"
    elif axis.lower() == 'y':
        return f"{atom1} 0 0 0; {atom2} 0 {distance} 0"
    elif axis.lower() == 'x':
        return f"{atom1} 0 0 0; {atom2} {distance} 0 0"
    else:
        raise ValueError(f"Invalid axis: {axis}")


def generate_filename(molecule: str, distance: float, basis: str, 
                     ncas: int, nelecas: int) -> str:
    """Generate standardized filename: molecule_distance_basis_ncas-nelecas"""
    basis_clean = basis.lower().replace('-', '').replace('*', 's')
    dist_str = f"{distance:.2f}".replace('.', '_')
    molecule_lower = molecule.lower()
    return f"{molecule_lower}_{dist_str}_{basis_clean}_{ncas}o{nelecas}e"


def check_fcidump_exists(output_name: str) -> bool:
    """Check if FCIDump files (FCIDUMP and .npy) already exist."""
    fcidump_path = Path(f"{output_name}_FCIDUMP")
    npy_path = Path(f"{output_name}_t2.npy")
    # Both files should exist for a complete set
    return fcidump_path.exists() and npy_path.exists()


def run_fcidump_generation(geometry: str, spin: int, ncas: int, 
                          nelecas: int, basis: str, output_name: str,
                          run_casci: bool = False, skip_existing: bool = True) -> tuple[bool, str]:
    """Run the FCIDump generation script for a single configuration.
    
    Returns:
        Tuple of (success: bool, status: str) where status is 'success', 'skipped', or 'failed'
    """
    # Check if file exists
    if skip_existing and check_fcidump_exists(output_name):
        print(f"⊙ Skipped (exists): {output_name}")
        return True, 'skipped'
    
    # Compute relative path to make_fcidump_and_ccsd.py
    script_dir = Path(__file__).parent
    fcidump_script = script_dir / ".." / ".." / "make_fcidump_and_ccsd.py"
    fcidump_script = fcidump_script.resolve()
    
    cmd = [
        "python3", str(fcidump_script),
        geometry, str(spin), str(ncas), str(nelecas), output_name,
        "--basis", basis
    ]
    
    if run_casci:
        cmd.append("--run_casci")
    
    try:
        print(f"\nRunning: {' '.join(cmd)}")
        result = subprocess.run(cmd, capture_output=True, text=True)
        
        if result.returncode == 0:
            print(f"✓ Success: {output_name}")
            return True, 'success'
        else:
            print(f"✗ Failed: {output_name}")
            print(f"Error: {result.stderr}")
            return False, 'failed'
    except Exception as e:
        print(f"✗ Exception: {output_name}: {str(e)}")
        return False, 'failed'


def parse_args():
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description='Generate FCIDump files for molecular stretch distance studies',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Use default configuration from script
  python generate_fcidump_sweep.py
  
  # Override specific parameters
  python generate_fcidump_sweep.py --molecule H2 --distances 0.5,0.7,0.9,1.1
  
  # Full custom sweep
  python generate_fcidump_sweep.py --molecule N2 --distances 1.0,1.5,2.0 \\
      --basis cc-pvdz,cc-pvtz --active-spaces 10,10,8,8 --output-dir ./my_results \\
      --overwrite
        """
    )
    
    parser.add_argument('--molecule', type=str, default=None,
                       help='Diatomic molecule (e.g., N2, H2, O2). Default from config.')
    parser.add_argument('--distances', type=str, default=None,
                       help='Distances: comma-separated "0.8,1.0,1.2" or linspace "0.8:3.0:10". Default from config.')
    parser.add_argument('--basis', type=str, default=None,
                       help='Comma-separated basis sets (e.g., "cc-pvdz,cc-pvtz"). Default from config.')
    parser.add_argument('--active-spaces', type=str, default=None,
                       help='Comma-separated active space specs as ncas,nelecas pairs (e.g., "10,10,8,8"). Default from config.')
    parser.add_argument('--spin', type=int, default=None,
                       help='Spin multiplicity (2S). Default from config.')
    parser.add_argument('--axis', type=str, choices=['x', 'y', 'z'], default=None,
                       help='Molecular axis. Default from config.')
    parser.add_argument('--output-dir', type=str, default=None,
                       help='Output directory. Default from config.')
    parser.add_argument('--run-casci', action='store_true', default=False,
                       help='Run CASCI calculation (default: False)')
    parser.add_argument('--overwrite', action='store_true', default=False,
                       help='Overwrite existing files (default: skip existing)')
    
    return parser.parse_args()


def parse_distances(distances_str: str):
    """Parse distance string to numpy array.
    
    Supports two formats:
    - Comma-separated: "0.8,1.0,1.2,1.5"
    - Linspace notation: "start:end:num" e.g., "0.8:3.0:10"
    """
    if ':' in distances_str:
        # Linspace format: start:end:num
        parts = distances_str.split(':')
        if len(parts) != 3:
            raise ValueError(f"Linspace format must be 'start:end:num', got: {distances_str}")
        start, end, num = float(parts[0]), float(parts[1]), int(parts[2])
        return np.linspace(start, end, num)
    else:
        # Comma-separated format
        try:
            return np.array([float(x.strip()) for x in distances_str.split(',')])
        except:
            raise ValueError(f"Invalid distances format: {distances_str}")


def parse_basis_sets(basis_str: str):
    """Parse basis set string to list."""
    return [x.strip() for x in basis_str.split(',')]


def parse_active_spaces(active_str: str):
    """Parse active space string to list of tuples."""
    try:
        values = [int(x.strip()) for x in active_str.split(',')]
        if len(values) % 2 != 0:
            raise ValueError("Active spaces must be pairs of integers")
        return [(values[i], values[i+1]) for i in range(0, len(values), 2)]
    except Exception as e:
        raise ValueError(f"Invalid active spaces format: {active_str}. Error: {e}")


def main():
    """Execute the parameter sweep."""
    args = parse_args()
    
    # Use command-line args if provided, otherwise use defaults from config
    molecule = args.molecule if args.molecule else MOLECULE
    distances = parse_distances(args.distances) if args.distances else DISTANCES
    basis_sets = parse_basis_sets(args.basis) if args.basis else BASIS_SETS
    active_spaces = parse_active_spaces(args.active_spaces) if args.active_spaces else ACTIVE_SPACES
    spin = args.spin if args.spin is not None else SPIN
    axis = args.axis if args.axis else AXIS
    output_dir = args.output_dir if args.output_dir else OUTPUT_DIR
    run_casci = args.run_casci or RUN_CASCI
    skip_existing = not args.overwrite
    
    # Create output directory
    Path(output_dir).mkdir(parents=True, exist_ok=True)
    
    # Calculate total runs
    total_runs = len(distances) * len(basis_sets) * len(active_spaces)
    current_run = 0
    successful = 0
    failed = 0
    skipped = 0
    
    print(f"Starting sweep with {total_runs} configurations")
    print(f"Molecule: {molecule}")
    print(f"Distances: {distances}")
    print(f"Basis sets: {basis_sets}")
    print(f"Active spaces: {active_spaces}")
    print(f"Output directory: {output_dir}")
    print(f"Skip existing: {skip_existing}")
    print("=" * 80)
    
    for distance, basis, (ncas, nelecas) in product(distances, basis_sets, active_spaces):
        current_run += 1
        print(f"\n[{current_run}/{total_runs}] Processing:")
        print(f"  Distance: {distance:.2f} Å, Basis: {basis}, Active space: {ncas}o/{nelecas}e")
        
        # Generate geometry and filename
        geometry = generate_geometry(molecule, distance, axis)
        filename = generate_filename(molecule, distance, basis, ncas, nelecas)
        output_path = os.path.join(output_dir, filename)
        
        # Run calculation
        success, status = run_fcidump_generation(
            geometry, spin, ncas, nelecas, basis, output_path, run_casci, skip_existing
        )
        
        if status == 'success':
            successful += 1
        elif status == 'skipped':
            skipped += 1
        else:
            failed += 1
    
    # Print summary
    print("\n" + "=" * 80)
    print("SUMMARY")
    print("=" * 80)
    print(f"Total: {total_runs}")
    print(f"Successful: {successful} ({100*successful/total_runs:.1f}%)")
    print(f"Skipped: {skipped} ({100*skipped/total_runs:.1f}%)")
    print(f"Failed: {failed} ({100*failed/total_runs:.1f}%)")
    
    return 0 if failed == 0 else 1


if __name__ == "__main__":
    sys.exit(main())

