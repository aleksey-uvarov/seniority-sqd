"""
Systematic FCIDump Generator for Molecular Stretch Distance Studies

Each configuration produces three artifacts, keyed off <output_name>:
    <output_name>_FCIDUMP                  -- the active-space Hamiltonian
    <output_name>_t2.npy                   -- CCSD doubles amplitudes
    <output_name>_FCIDUMP_mo_energy.npy    -- ACTIVE-window mycas.mo_energy,
                                              the orbital-energy sidecar the MP2
                                              pipeline loads (Path 1, exact).
The sidecar is written by make_fcidump_and_ccsd.py at generation time; this
script treats a set lacking it as incomplete and reports any run that fails to
produce it. make_fcidump_and_ccsd.py also writes, for every run:
    <output_name>_scf_provenance.json      -- SCF convergence/stability/repair record
    <output_name>_dm0.npy                  -- converged density (for --chain-dm0)
and this script saves the child's stdout+stderr to <output_name>_run.log.

Usage:
    # Use configuration defaults (N2):
    python generate_fcidump_sweep.py

    # N2 bond-length scan, every argument given explicitly:
    python generate_fcidump_sweep.py \
        --molecule N2 \
        --distances 0.8,1.0,1.2 \
        --basis cc-pvdz \
        --active-spaces 10,10 \
        --spin 0 \
        --axis z \
        --angle 104.5 \
        --output-dir /workspace/hamiltonians/N2_at_different_stretch_distances/ \
        --run-casci \
        --overwrite

    # H2O symmetric O-H stretch (H-O-H set by --angle), every argument explicit:
    python generate_fcidump_sweep.py \
        --molecule H2O \
        --distances 0.8:1.8:11 \
        --basis cc-pvdz \
        --active-spaces 6,8 \
        --spin 0 \
        --axis z \
        --angle 104.5 \
        --output-dir /workspace/hamiltonians/H2O_at_different_stretch_distances/ \
        --run-casci \
        --overwrite

    # CO2 symmetric C-O stretch (linear O=C=O), every argument explicit:
    python generate_fcidump_sweep.py \
        --molecule CO2 \
        --distances 1.0,1.16,1.4,1.8 \
        --basis cc-pvdz \
        --active-spaces 12,16 \
        --spin 0 \
        --axis z \
        --angle 104.5 \
        --output-dir /workspace/hamiltonians/CO2_at_different_stretch_distances/ \
        --run-casci \
        --overwrite

Argument reference:
    --molecule        Molecule tag: N2 (or any diatomic), H2O, CO2.
    --distances       Comma list "0.8,1.0,1.2" or linspace "start:end:num"
                      ("0.8:1.8:11"); the stretched bond length in Angstrom.
    --basis           Comma-separated basis sets, e.g. "cc-pvdz,cc-pvtz".
    --active-spaces   Comma-separated ncas,nelecas pairs, e.g. "10,10" or
                      "10,10,8,8"; omit to use the per-molecule full-valence default.
    --spin            Spin multiplicity 2S (0 = singlet).
    --axis            Molecular axis: x, y, or z.
    --angle           H-O-H angle in degrees; H2O only (ignored for N2/CO2).
    --output-dir      Output directory; omit to derive from the molecule name.
    --run-casci       Flag: also solve and print the CASCI reference energy.
    --overwrite       Flag: regenerate even if a complete set already exists.
    --no-cheating     Flag: forward --no_cheating (hard-blocks --run-casci).
    --stabilize       Flag: repair internally unstable (saddle-point) RHF
                      references until internally stable. Changes the FCIDUMP,
                      sidecar and amplitudes wherever RHF was unstable, so use
                      one setting for a whole sweep.
    --no-stability-probe  Flag: skip the (results-neutral) probe that reports
                      how much energy an unrepaired instability leaves behind.
    --chain-dm0       Flag: seed each geometry's SCF from the previous
                      geometry's density (--dm0_from), in --distances order,
                      keeping the curve on one SCF branch. Chains per
                      (basis, active space).
    --allow-uhf       Flag: forward --allow_uhf (no FCIDUMP is written for a
                      UHF reference -- see make_fcidump_and_ccsd.py).

    # See all options:
    python generate_fcidump_sweep.py --help
"""

import os
import sys
import math
import subprocess
import argparse
from itertools import product
from pathlib import Path
import numpy as np


# ============================================================================
# CONFIGURATION - Edit these parameters for your sweep
# ============================================================================

MOLECULE = "N2"                     # 'N2' (or any diatomic), 'H2O', 'CO2'
DISTANCES = [2] #np.linspace(0.8, 3.0, 10)  # Stretch distances in Angstroms
BASIS_SETS = ["cc-pvdz", "cc-pv5z"]  # Basis sets to use
ACTIVE_SPACES = None  # (ncas, nelecas) pairs; None -> per-molecule default below
SPIN = 0                            # Spin multiplicity (2S)
AXIS = 'z'                          # Molecular axis ('x', 'y', or 'z')
ANGLE = 104.5                       # H-O-H angle (deg), H2O symmetric stretch only
OUTPUT_DIR = None  # None -> /workspace/hamiltonians/<MOLECULE>_at_different_stretch_distances/
RUN_CASCI = False                   # Whether to run CASCI calculation
NO_CHEATING = False                 # Forward --no_cheating (forbids CASCI solve)
STABILIZE = False                   # Forward --stabilize (repair internal instability)

# Full-valence active spaces used when neither --active-spaces nor ACTIVE_SPACES
# is given. Tuples are (ncas, nelecas), matching the rest of the script.
#   N2 : 10o/10e (the existing default for this pipeline)
#   H2O: 6o/8e   full valence (O 1s frozen)
#   CO2: 12o/16e full valence (C 1s + 2x O 1s frozen)
DEFAULT_ACTIVE_SPACES = {
    "N2":  [(10, 10)],
    "H2O": [(6, 8)],
    "CO2": [(12, 16)],
}

# ============================================================================


def _diatomic_geometry(molecule: str, distance: float, axis: str) -> str:
    """Bond-length-scanned geometry for a diatomic (N2, H2, O2, CO, ...)."""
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


def _h2o_geometry(distance: float, angle: float) -> str:
    """Symmetric O-H stretch at a fixed H-O-H angle.

    `distance` is the O-H bond length (A); `angle` the H-O-H angle (deg).
    O at the origin, C2v axis along +z, molecule in the xz-plane, so both
    O-H bond lengths equal `distance` exactly.
    """
    half = math.radians(angle) / 2.0
    x = distance * math.sin(half)
    z = distance * math.cos(half)
    return f"O 0 0 0; H {x:.10f} 0 {z:.10f}; H {-x:.10f} 0 {z:.10f}"


def _co2_geometry(distance: float, axis: str) -> str:
    """Linear symmetric C-O stretch (O=C=O). `distance` is the C-O bond length (A);
    C at the origin, both O at +/- distance along the chosen axis."""
    if axis.lower() == 'z':
        return f"C 0 0 0; O 0 0 {distance}; O 0 0 {-distance}"
    elif axis.lower() == 'y':
        return f"C 0 0 0; O 0 {distance} 0; O 0 {-distance} 0"
    elif axis.lower() == 'x':
        return f"C 0 0 0; O {distance} 0 0; O {-distance} 0 0"
    else:
        raise ValueError(f"Invalid axis: {axis}")


def generate_geometry(molecule: str, distance: float, axis: str = 'z',
                      angle: float = 104.5) -> str:
    """Build the geometry string for the scanned stretch coordinate.

    The meaning of `distance` (Angstrom) depends on the molecule:
      - N2 / any diatomic : the bond length.
      - H2O               : the symmetric O-H bond length (H-O-H fixed at `angle`).
      - CO2               : the symmetric C-O bond length (linear O=C=O).
    """
    key = molecule.upper()
    if key == 'H2O':
        return _h2o_geometry(distance, angle)
    if key == 'CO2':
        return _co2_geometry(distance, axis)
    return _diatomic_geometry(molecule, distance, axis)


def generate_filename(molecule: str, distance: float, basis: str, 
                     ncas: int, nelecas: int) -> str:
    """Generate standardized filename: molecule_distance_basis_ncas-nelecas"""
    basis_clean = basis.lower().replace('-', '').replace('*', 's')
    dist_str = f"{distance:.2f}".replace('.', '_')
    molecule_lower = molecule.lower()
    return f"{molecule_lower}_{dist_str}_{basis_clean}_{ncas}o{nelecas}e"


def sidecar_path(output_name: str) -> Path:
    """Path to the orbital-energy sidecar consumed by the MP2 pipeline.

    The downstream loader (main.load_molecular_data -> fcidump_orbene) resolves
    orbital energies from '<FCIDUMP path>_mo_energy.npy'. Since the FCIDUMP is
    written to '<output_name>_FCIDUMP', the sidecar must be:
        <output_name>_FCIDUMP_mo_energy.npy
    holding the ACTIVE-window mycas.mo_energy (shape (ncas,)).
    """
    return Path(f"{output_name}_FCIDUMP_mo_energy.npy")


def check_fcidump_exists(output_name: str) -> bool:
    """Check if a COMPLETE FCIDump set already exists.

    A complete set now includes the orbital-energy sidecar; without it the MP2
    pipeline silently falls back to a recomputed proxy (off by ~0.4 Ha for
    strongly-correlated active spaces). A set missing the sidecar is treated as
    incomplete so it gets regenerated.
    """
    fcidump_path = Path(f"{output_name}_FCIDUMP")
    npy_path = Path(f"{output_name}_t2.npy")
    # All three files should exist for a complete set
    return fcidump_path.exists() and npy_path.exists() and sidecar_path(output_name).exists()


def run_fcidump_generation(geometry: str, spin: int, ncas: int, 
                          nelecas: int, basis: str, output_name: str,
                          run_casci: bool = False, skip_existing: bool = True,
                          no_cheating: bool = False, stabilize: bool = False,
                          stability_probe: bool = True, allow_uhf: bool = False,
                          dm0_from: str | None = None) -> tuple[bool, str]:
    """Run the FCIDump generation script for a single configuration.

    The flags after skip_existing are forwarded verbatim to
    make_fcidump_and_ccsd.py (see its --help). The child's stdout+stderr is
    written to <output_name>_run.log either way.
    
    Returns:
        Tuple of (success: bool, status: str) where status is 'success', 'skipped', or 'failed'
    """
    # Check if file exists
    if skip_existing and check_fcidump_exists(output_name):
        print(f"⊙ Skipped (exists): {output_name}")
        return True, 'skipped'
    
    # Compute relative path to make_fcidump_and_ccsd.py
    script_dir = Path(__file__).parent
    fcidump_script = script_dir / ".." / "make_fcidump_and_ccsd.py"
    fcidump_script = fcidump_script.resolve()
    
    cmd = [
        sys.executable, str(fcidump_script),
        "--mol", geometry,
        "--spin", str(spin),
        "--ncas", str(ncas),
        "--nelecas", str(nelecas),
        "--outname", output_name,
        "--basis", basis,
    ]
    
    if run_casci:
        cmd.append("--run_casci")
    if no_cheating:
        cmd.append("--no_cheating")
    if stabilize:
        cmd.append("--stabilize")
    if not stability_probe:
        cmd.append("--no_stability_probe")
    if allow_uhf:
        cmd.append("--allow_uhf")
    if dm0_from:
        cmd += ["--dm0_from", dm0_from]
    
    try:
        print(f"\nRunning: {' '.join(cmd)}")
        result = subprocess.run(cmd, capture_output=True, text=True)
        Path(f"{output_name}_run.log").write_text(result.stdout + result.stderr)
        
        if result.returncode == 0:
            if not sidecar_path(output_name).exists():
                print(f"⚠ WARNING: {output_name}_FCIDUMP was written but the "
                      f"orbital-energy sidecar is MISSING:")
                print(f"           {sidecar_path(output_name)}")
                print("           The MP2 pipeline will fall back to a recomputed "
                      "proxy (inexact). Update make_fcidump_and_ccsd.py to save "
                      "mycas.mo_energy[ncore:ncore+ncas] (see project notes).")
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
    parser.add_argument('--angle', type=float, default=None,
                       help='H-O-H angle (degrees) for the H2O symmetric stretch. '
                            'Ignored for N2/CO2. Default from config (104.5).')
    parser.add_argument('--output-dir', type=str, default=None,
                       help='Output directory. Default from config.')
    parser.add_argument('--run-casci', action='store_true', default=False,
                       help='Run CASCI calculation (default: False)')
    parser.add_argument('--overwrite', action='store_true', default=False,
                       help='Overwrite existing files (default: skip existing)')
    parser.add_argument('--no-cheating', action='store_true', default=False,
                       help='Forward --no_cheating: forbid any FCI-level solve '
                            '(incompatible with --run-casci).')
    parser.add_argument('--stabilize', action='store_true', default=False,
                       help='Forward --stabilize: repair internally unstable RHF '
                            'references until internally stable.')
    parser.add_argument('--no-stability-probe', action='store_true', default=False,
                       help='Forward --no_stability_probe.')
    parser.add_argument('--chain-dm0', action='store_true', default=False,
                       help="Seed each geometry's SCF from the previous geometry's "
                            "<output>_dm0.npy (per basis/active space, in "
                            "--distances order).")
    parser.add_argument('--allow-uhf', action='store_true', default=False,
                       help='Forward --allow_uhf.')
    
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
    spin = args.spin if args.spin is not None else SPIN
    axis = args.axis if args.axis else AXIS
    angle = args.angle if args.angle is not None else ANGLE
    run_casci = args.run_casci or RUN_CASCI
    no_cheating = args.no_cheating or NO_CHEATING
    stabilize = args.stabilize or STABILIZE
    skip_existing = not args.overwrite
    if no_cheating and run_casci:
        raise ValueError("--no-cheating forbids --run-casci (CASCI.kernel() is an "
                         "exact FCI-level solve of the active space).")

    # Active spaces: CLI > config override (ACTIVE_SPACES) > per-molecule default
    if args.active_spaces:
        active_spaces = parse_active_spaces(args.active_spaces)
    elif ACTIVE_SPACES is not None:
        active_spaces = ACTIVE_SPACES
    else:
        active_spaces = DEFAULT_ACTIVE_SPACES.get(molecule.upper())
        if active_spaces is None:
            raise ValueError(
                f"No default active space for molecule '{molecule}'. Pass "
                "--active-spaces ncas,nelecas explicitly.")

    # Output dir: CLI > config override (OUTPUT_DIR) > per-molecule default
    if args.output_dir:
        output_dir = args.output_dir
    elif OUTPUT_DIR is not None:
        output_dir = OUTPUT_DIR
    else:
        output_dir = f"/workspace/hamiltonians/{molecule}_at_different_stretch_distances/"
    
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
    if molecule.upper() == 'H2O':
        print(f"H-O-H angle: {angle} deg (symmetric O-H stretch)")
    print(f"Basis sets: {basis_sets}")
    print(f"Active spaces: {active_spaces}")
    print(f"Output directory: {output_dir}")
    print(f"Skip existing: {skip_existing}")
    print(f"No cheating: {no_cheating}  Stabilize: {stabilize}  "
          f"Chain dm0: {args.chain_dm0}")
    print("=" * 80)
    
    # Previous geometry's density per (basis, active space), for --chain-dm0.
    # product() varies distance slowest, so each chain is walked in order.
    prev_dm0 = {}
    for distance, basis, (ncas, nelecas) in product(distances, basis_sets, active_spaces):
        current_run += 1
        print(f"\n[{current_run}/{total_runs}] Processing:")
        print(f"  Distance: {distance:.2f} Å, Basis: {basis}, Active space: {ncas}o/{nelecas}e")
        
        # Generate geometry and filename
        geometry = generate_geometry(molecule, distance, axis, angle)
        filename = generate_filename(molecule, distance, basis, ncas, nelecas)
        output_path = os.path.join(output_dir, filename)
        
        # Run calculation
        chain_key = (basis, ncas, nelecas)
        dm0_from = prev_dm0.get(chain_key) if args.chain_dm0 else None
        success, status = run_fcidump_generation(
            geometry, spin, ncas, nelecas, basis, output_path, run_casci, skip_existing,
            no_cheating=no_cheating, stabilize=stabilize,
            stability_probe=not args.no_stability_probe,
            allow_uhf=args.allow_uhf, dm0_from=dm0_from,
        )
        dm0_path = f"{output_path}_dm0.npy"
        if success and Path(dm0_path).exists():
            prev_dm0[chain_key] = dm0_path
        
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