"""
Systematic FCIDump Generator for Molecular Stretch Distance Studies

Edit the parameters in the CONFIGURATION section below and run:
    python generate_fcidump_sweep.py
"""

import os
import subprocess
from itertools import product
from pathlib import Path
import numpy as np


# ============================================================================
# CONFIGURATION - Edit these parameters for your sweep
# ============================================================================

MOLECULE = "N2"                     # Diatomic molecule (e.g., 'N2', 'H2', 'O2')
DISTANCES = np.linspace(0.8, 3.0, 10)  # Stretch distances in Angstroms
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


def run_fcidump_generation(geometry: str, spin: int, ncas: int, 
                          nelecas: int, basis: str, output_name: str,
                          run_casci: bool = False) -> bool:
    """Run the FCIDump generation script for a single configuration."""
    # Compute relative path to make_fcidump_and_ccsd.py
    script_dir = Path(__file__).parent
    fcidump_script = script_dir / ".." / ".." / "make_fcidump_and_ccsd.py"
    fcidump_script = fcidump_script.resolve()
    
    cmd = [
        "python", "make_fcidump_and_ccsd.py",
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
            return True
        else:
            print(f"✗ Failed: {output_name}")
            print(f"Error: {result.stderr}")
            return False
    except Exception as e:
        print(f"✗ Exception: {output_name}: {str(e)}")
        return False


def main():
    """Execute the parameter sweep."""
    # Create output directory
    Path(OUTPUT_DIR).mkdir(parents=True, exist_ok=True)
    
    # Calculate total runs
    total_runs = len(DISTANCES) * len(BASIS_SETS) * len(ACTIVE_SPACES)
    current_run = 0
    successful = 0
    failed = 0
    
    print(f"Starting sweep with {total_runs} configurations")
    print(f"Molecule: {MOLECULE}")
    print(f"Distances: {DISTANCES}")
    print(f"Basis sets: {BASIS_SETS}")
    print(f"Active spaces: {ACTIVE_SPACES}")
    print(f"Output directory: {OUTPUT_DIR}")
    print("=" * 80)
    
    for distance, basis, (ncas, nelecas) in product(DISTANCES, BASIS_SETS, ACTIVE_SPACES):
        current_run += 1
        print(f"\n[{current_run}/{total_runs}] Processing:")
        print(f"  Distance: {distance:.2f} Å, Basis: {basis}, Active space: {ncas}o/{nelecas}e")
        
        # Generate geometry and filename
        geometry = generate_geometry(MOLECULE, distance, AXIS)
        filename = generate_filename(MOLECULE, distance, basis, ncas, nelecas)
        output_path = os.path.join(OUTPUT_DIR, filename)
        
        # Run calculation
        success = run_fcidump_generation(
            geometry, SPIN, ncas, nelecas, basis, output_path, RUN_CASCI
        )
        
        if success:
            successful += 1
        else:
            failed += 1
    
    # Print summary
    print("\n" + "=" * 80)
    print("SUMMARY")
    print("=" * 80)
    print(f"Total: {total_runs}")
    print(f"Successful: {successful} ({100*successful/total_runs:.1f}%)")
    print(f"Failed: {failed} ({100*failed/total_runs:.1f}%)")


if __name__ == "__main__":
    main()

