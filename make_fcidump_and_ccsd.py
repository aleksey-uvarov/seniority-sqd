"""
Hamiltonian Generator for Quantum Chemistry Calculations

This script generates Hamiltonians and CCSD amplitudes for quantum computing applications.
It performs:
    1. Restricted Hartree-Fock (RHF) calculation
    2. Coupled Cluster Singles and Doubles (CCSD) with frozen orbitals
    3. Optional Complete Active Space Configuration Interaction (CASCI)
    4. FCIDUMP file generation for quantum algorithms
    5. An orbital-energy sidecar (<outname>_FCIDUMP_mo_energy.npy) holding the
       active-window orbital energies, consumed by the MP2 pair-amplitude
       stage downstream (loaded as the exact "Path 1" orbene).

The script uses an active space approach to reduce computational cost by freezing
core and high-energy virtual molecular orbitals.

Example usage:
    python make_fcidump_and_ccsd.py --mol "N 0 0 0; N 0 0 1.1" --spin 0 \
        --ncas 6 --nelecas 6 --outname n2_output --basis cc-pvdz
"""

import argparse
import numpy as np
import pyscf
import pyscf.cc
from pyscf import tools, mcscf


def parse_arguments():
    """
    Parse command-line arguments for Hamiltonian generation.
    
    Returns:
        argparse.Namespace: Parsed command-line arguments containing:
            - mol: Molecule geometry string (PySCF format)
            - spin: Spin multiplicity (2S)
            - ncas: Number of active space orbitals
            - nelecas: Number of active space electrons
            - outname: Output file prefix
            - basis: Basis set name (default: sto-6g)
            - run_casci: Flag to run CASCI calculation
    """
    parser = argparse.ArgumentParser(
        description="Generate FCIDUMP Hamiltonian and CCSD amplitudes for quantum chemistry",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument(
        "--mol",
        help="Molecule geometry in PySCF format (e.g., 'H 0 0 0; H 0 0 0.74')"
    )
    parser.add_argument(
        "--spin",
        type=int,
        help="Spin multiplicity (2S): 0 for singlet, 1 for doublet, etc."
    )
    parser.add_argument(
        "--ncas",
        type=int,
        help="Number of active space orbitals"
    )
    parser.add_argument(
        "--nelecas",
        type=int,
        help="Number of active space electrons"
    )
    parser.add_argument(
        "--outname",
        required=True,
        help="Output file prefix (will generate <outname>_FCIDUMP, <outname>_t1.txt, "
             "<outname>_t2.npy, <outname>_FCIDUMP_mo_energy.npy)"
    )
    parser.add_argument(
        "--basis",
        default="sto-6g",
        help="Basis set for calculation"
    )
    parser.add_argument(
        "--run_casci",
        action="store_true",
        help="Run CASCI calculation and print energy"
    )
    parser.add_argument("--fcidump_file", 
                        help="calculate tall the intial specifications from an existing fcidump file")
    return parser.parse_args()


def build_molecule(geometry, basis, spin):
    """
    Build a PySCF molecule object.
    
    Args:
        geometry (str): Molecule geometry in PySCF format
        basis (str): Basis set name
        spin (int): Spin multiplicity (2S)
    
    Returns:
        pyscf.gto.Mole: Constructed molecule object
    """
    mol = pyscf.gto.Mole()
    mol.build(atom=geometry, basis=basis, spin=spin)
    return mol


def run_rhf(mol):
    """
    Perform Restricted Hartree-Fock calculation.
    
    Args:
        mol (pyscf.gto.Mole): Molecule object
    
    Returns:
        pyscf.scf.RHF: Converged RHF object with molecular orbitals
    """
    return pyscf.scf.RHF(mol).run()


def get_frozen_orbitals(mol, ncas, nelecas):
    """
    Determine which orbitals to freeze in CCSD calculation.
    
    Freezes core orbitals (doubly occupied in RHF) and high-energy virtual
    orbitals, keeping only the active space orbitals unfrozen.
    
    Args:
        mol (pyscf.gto.Mole): Molecule object
        ncas (int): Number of active space orbitals
        nelecas (int): Number of active space electrons
    
    Returns:
        list: Indices of frozen molecular orbitals
    
    Example:
        For a molecule with 10 orbitals, 6 electrons, ncas=4, nelecas=4:
        - Frozen core: orbitals 0, 1 (fully occupied)
        - Active space: orbitals 2, 3, 4, 5
        - Frozen virtual: orbitals 6, 7, 8, 9
        Returns: [0, 1, 6, 7, 8, 9]
    """
    # Number of core orbitals to freeze (doubly occupied in active space)
    n_core_frozen = mol.nelec[0] - nelecas // 2
    
    # Create list of frozen orbital indices:
    # - Core orbitals: [0, 1, ..., n_core_frozen-1]
    # - Virtual orbitals: [n_core_frozen + ncas, ..., mol.nao-1]
    frozen_core = list(range(n_core_frozen))
    frozen_virtual = list(range(n_core_frozen + ncas, mol.nao))
    
    return frozen_core + frozen_virtual


def run_ccsd(scf_result, frozen_orbitals):
    """
    Perform Coupled Cluster Singles and Doubles calculation.
    
    Args:
        scf_result (pyscf.scf.RHF): Converged RHF object
        frozen_orbitals (list): Indices of orbitals to freeze
    
    Returns:
        tuple: (ccsd_object, t1_amplitudes, t2_amplitudes)
            - ccsd_object: Converged CCSD object
            - t1_amplitudes: T1 cluster amplitudes (singles)
            - t2_amplitudes: T2 cluster amplitudes (doubles)
    """
    ccsd = pyscf.cc.CCSD(scf_result, frozen=frozen_orbitals)
    ccsd.kernel()
    return ccsd, ccsd.t1, ccsd.t2


def setup_casci(scf_result, ncas, nelecas, spin=0):
    """
    Set up Complete Active Space Configuration Interaction calculation.

    Args:
        scf_result (pyscf.scf.RHF): Converged RHF object
        ncas (int): Number of active space orbitals
        nelecas (int): Number of active space electrons
        spin (int): 2S of the target state; pins the FCI solver to S(S+1) so the
            CASCI energy is the requested spin state, not whatever root happens
            to be lowest (low-/high-spin states cross at stretched geometries).

    Returns:
        pyscf.mcscf.CASCI: CASCI object (not yet converged)

    Note: this only constrains the CI solve performed by .kernel() (run_casci=True),
    affecting the printed reference energy and the canonicalized mo_energy sidecar.
    It has NO effect on the FCIDUMP integrals or the CCSD t2, which never use a CI
    solution. With run_casci=False it is a no-op.
    """
    cas = mcscf.CASCI(scf_result, ncas, nelecas)
    S = spin / 2.0
    cas.fix_spin_(ss=S * (S + 1.0))
    return cas


def get_active_orbital_energies(casci_obj, scf_result):
    """
    Active-window orbital energies matching the FCIDUMP that from_mcscf writes.

    from_mcscf dumps the active block [ncore, ncore+ncas) of casci_obj.mo_coeff.
    The orbital energies must use the SAME orbitals in the SAME order:
      - After CASCI.kernel() (run_casci=True), casci_obj.mo_energy is populated
        and consistent with the (canonicalized) casci_obj.mo_coeff that is dumped.
      - Without kernel (run_casci=False), the CAS object keeps the mean-field MOs
        untouched, so the matching energies are the RHF eigenvalues
        scf_result.mo_energy.

    Returns
    -------
    np.ndarray, shape (ncas,)
        Active-window orbital energies, index-consistent with the FCIDUMP.
        This is the sidecar the MP2 pipeline loads as Path 1 (exact orbene).
    """
    ncore = casci_obj.ncore
    ncas = casci_obj.ncas

    mo_e = getattr(casci_obj, "mo_energy", None)
    if mo_e is None:
        # CASCI not kernel'd: orbitals are the untouched RHF MOs.
        mo_e = scf_result.mo_energy
    mo_e = np.asarray(mo_e)

    orbene = mo_e[ncore:ncore + ncas].copy()
    if orbene.shape != (ncas,):
        raise ValueError(
            f"active orbital-energy slice has shape {orbene.shape}, expected "
            f"({ncas},). mo_energy length was {mo_e.shape}; check ncore/ncas."
        )
    return orbene


def save_results(casci_obj, scf_result, t1, t2, output_prefix):
    """
    Save FCIDUMP Hamiltonian, CCSD amplitudes, and the orbital-energy sidecar.
    
    Args:
        casci_obj (pyscf.mcscf.CASCI): CASCI object with active space info
        scf_result (pyscf.scf.RHF): Converged mean-field, source of orbital
            energies when CASCI has not been kernel'd
        t1 (np.ndarray): T1 CCSD amplitudes
        t2 (np.ndarray): T2 CCSD amplitudes
        output_prefix (str): Prefix for output filenames
    
    Output files:
        - <output_prefix>_FCIDUMP: Full CI dump with Hamiltonian integrals
        - <output_prefix>_t1.txt: T1 amplitudes in text format
        - <output_prefix>_t2.npy: T2 amplitudes in NumPy binary format
        - <output_prefix>_FCIDUMP_mo_energy.npy: active-window orbital energies
          (the MP2 pipeline auto-resolves '<FCIDUMP path>_mo_energy.npy')
    """
    pyscf.tools.fcidump.from_mcscf(casci_obj, output_prefix + "_FCIDUMP")
    np.savetxt(output_prefix + "_t1.txt", t1)
    np.save(output_prefix + "_t2", t2)

    # Orbital-energy sidecar. The name MUST be the FCIDUMP path plus
    # "_mo_energy.npy", since load_molecular_data -> fcidump_orbene resolves it
    # as f"{fcidump_path}_mo_energy.npy" (Path 1, the exact orbene the pipeline
    # was designed around). np.save appends the .npy extension.
    orbene = get_active_orbital_energies(casci_obj, scf_result)
    np.save(output_prefix + "_FCIDUMP_mo_energy", orbene)


if __name__ == "__main__":
    args = parse_arguments()
    assert not(args.fcidump_file and args.mol) # either we build eberything from scratch or we use the given fcidump file; never both
    
    if args.mol:
        # Build molecule
        mol = build_molecule(args.mol, args.basis, args.spin)

        # Perform RHF calculation
        print("Running RHF calculation...")
        scf_result = run_rhf(mol)
        print(f"RHF energy: {scf_result.e_tot:.8f} Ha")

        # Determine frozen orbitals for CCSD
        frozen_orbitals = get_frozen_orbitals(mol, args.ncas, args.nelecas)
        print(f"Frozen orbitals: {frozen_orbitals}")
    
    elif args.fcidump_file:
        scf_result = pyscf.tools.fcidump.to_scf(args.fcidump_file)
        scf_result.kernel()

        fd = pyscf.tools.fcidump.read(args.fcidump_file)
        norb_total  = fd['NORB']
        nelec_total = fd['NELEC']
        ms2         = fd.get('MS2', 0)
        nelec_alpha = (nelec_total + ms2) // 2   # number of alpha electrons

        # Default ncas/nelecas to the full FCIDUMP space if not supplied
        if args.ncas is None:
            args.ncas = norb_total
        if args.nelecas is None:
            args.nelecas = nelec_total

        n_core_frozen   = nelec_alpha - args.nelecas // 2
        frozen_core     = list(range(n_core_frozen))
        frozen_virtual  = list(range(n_core_frozen + args.ncas, norb_total))
        frozen_orbitals = frozen_core + frozen_virtual
        print(f"Frozen orbitals (from FCIDUMP): {frozen_orbitals}")
    
    # Run CCSD calculation
    print("Running CCSD calculation...")
    ccsd_result, t1, t2 = run_ccsd(scf_result, frozen_orbitals)
    print(f"CCSD energy: {ccsd_result.e_tot:.8f} Ha")
    print(f"CCSD correlation energy: {ccsd_result.e_corr:.8f} Ha")
    
    # Run optional CASCI calculation
    casci_result = setup_casci(scf_result, args.ncas, args.nelecas,
                               spin=(args.spin if args.spin is not None else 0))
    if args.run_casci:
        print("Running CASCI calculation...")
        casci_result.kernel()
        print(f"CASCI energy: {casci_result.e_tot:.8f} Ha")
    
    # Save results
    save_results(casci_result, scf_result, t1, t2, args.outname)
    print(f"\nResults saved:")
    print(f"  - {args.outname}_FCIDUMP (Hamiltonian)")
    print(f"  - {args.outname}_t1.txt (CCSD T1 amplitudes)")
    print(f"  - {args.outname}_t2.npy (CCSD T2 amplitudes)")
    print(f"  - {args.outname}_FCIDUMP_mo_energy.npy (active orbital energies)")