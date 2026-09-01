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
    6. --no_cheating: hard-blocks --run_casci so no invocation can produce an
       FCI-level (exact active-space diagonalization) energy.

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
            - no_cheating: Flag to hard-block any FCI-level solve
            - allow_uhf: Flag to fall back to UHF if RHF is externally unstable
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
    parser.add_argument(
        "--no_cheating",
        action="store_true",
        help="Refuse to ever run an FCI-level solve. CASCI.kernel() "
             "(triggered by --run_casci) performs an exact diagonalization "
             "of the active space; with --no_cheating, combining it with "
             "--run_casci is a hard error instead, so no code path in this "
             "invocation can produce an FCI-level energy."
    )
    parser.add_argument(
        "--allow_uhf",
        action="store_true",
        help="If the RHF stability check (run for every --mol build, see "
             "resolve_reference()) finds RHF externally unstable (a "
             "lower-energy broken-symmetry solution exists), converge a "
             "genuine UHF reference instead of proceeding with RHF anyway. "
             "CASCI/FCIDUMP writing is then skipped (pyscf's CASCI(uhf_mf) "
             "would silently collapse it to alpha-orbitals-only via "
             "to_rhf(), which is wrong for a genuinely spin-contaminated "
             "reference) -- only the CCSD amplitudes are saved, as UCCSD's "
             "alpha/beta-tuple t1/t2 (see _save_ccsd_amplitudes). Without "
             "this flag, an externally unstable RHF is used anyway (with a "
             "warning): this is the standard, if imperfect, single-reference "
             "approximation past the Coulson-Fischer point."
    )
    parser.add_argument("--fcidump_file",
                        help="calculate tall the intial specifications from an existing fcidump file")
    parser.add_argument(
        "--freeze_orbitals",
        action="store_true",
        help="Only valid with --fcidump_file. Skip the HF re-optimization "
             "(mf.kernel()) and instead treat the FCIDUMP's own orbital basis "
             "as fixed: mo_coeff = identity, aufbau occupation over the "
             "FCIDUMP's own orbital order, mo_energy = diagonal of the Fock "
             "built from that fixed density. Use this for FCIDUMPs whose "
             "orbitals were deliberately rotated away from canonical HF (e.g. "
             "a local-seniority rotation) -- mf.kernel() would silently "
             "re-converge to canonical HF and undo the rotation, since HF's "
             "stationary point depends only on the occupied subspace, not the "
             "specific basis chosen to represent it. With this flag, the "
             "output FCIDUMP and the '<outname>_FCIDUMP_mo_energy.npy' sidecar "
             "are NOT rewritten (the input FCIDUMP's own orbital-energy "
             "sidecar, if any, remains authoritative); only "
             "'<outname>_t1.txt' / '<outname>_t2.npy' are written, plus a "
             "'<outname>_ccsd_reference_fock_diag.npy' diagnostic you can "
             "compare against an existing orbene sidecar."
    )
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


def resolve_reference(mol, allow_uhf=False):
    """
    Run RHF (pyscf auto-dispatches to ROHF whenever mol.spin != 0) and check
    its stability. RHF/ROHF is used regardless of the result -- an unstable
    reference is a well-understood, standard approximation (e.g. RHF/RCCSD
    past the Coulson-Fischer point for a stretching bond), not an invalid
    calculation -- UNLESS allow_uhf=True and RHF is specifically externally
    unstable (a lower-energy broken-symmetry solution exists outside the
    RHF/ROHF space entirely), in which case a genuine UHF reference is
    converged instead, seeded from the broken-symmetry orbitals pyscf's own
    stability analysis found (a symmetric guess would just reconverge back
    to the unstable RHF point).

    Internal instability (a lower-energy solution exists WITHIN RHF's own
    space -- SCF likely landed on a saddle point) is reported but not
    auto-fixed by reconverging; if that matters, rerun with a different
    initial guess.

    ROHF's external-stability analysis raises NotImplementedError in pyscf
    as of this writing, so only the internal check runs for open-shell
    (mol.spin != 0) molecules.

    Args:
        mol (pyscf.gto.Mole): Built molecule.
        allow_uhf (bool): Switch to UHF if RHF is externally unstable.

    Returns:
        dict with 'reference' (mean-field class name, e.g. 'RHF', 'ROHF',
        'UHF') and 'mf' (the converged mean-field object).
    """
    mf = pyscf.scf.RHF(mol).run()

    if mf.istype('ROHF'):
        # external check isn't implemented for ROHF in this pyscf version
        stable_i, stable_e = mf.stability(internal=True, external=False, return_status=True)[2:]
        mo_ext = None
    else:
        mo_ext, stable_i, stable_e = mf.stability(internal=True, external=True, return_status=True)[1:]

    if not stable_i:
        print(f"WARNING: {type(mf).__name__} has an internal instability -- "
              f"a lower-energy solution exists within its own orbital space "
              f"(SCF likely converged to a saddle point, not the true "
              f"minimum). Proceeding anyway.")
    if stable_e is False:
        if allow_uhf:
            print(f"WARNING: {type(mf).__name__} is externally unstable -- "
                  f"switching to UHF.")
        else:
            print(f"WARNING: {type(mf).__name__} is externally unstable -- "
                  f"a lower-energy UHF (broken-symmetry) solution exists. "
                  f"Proceeding with {type(mf).__name__} anyway (pass "
                  f"--allow_uhf to use UHF instead).")

    if allow_uhf and stable_e is False:
        mf_uhf = pyscf.scf.UHF(mol)
        n_alpha, n_beta = mol.nelec
        occ_a = np.zeros(mol.nao); occ_a[:n_alpha] = 1
        occ_b = np.zeros(mol.nao); occ_b[:n_beta] = 1
        dm0 = mf_uhf.make_rdm1(mo_ext, (occ_a, occ_b))
        mf_uhf.kernel(dm0=dm0)
        print("WARNING: reference is UHF -- pyscf.cc.CCSD() will silently "
              "run UCCSD instead of RCCSD (t1/t2 come back as alpha/beta "
              "tuples, saved as *_t1_uccsd.npz / *_t2_uccsd.npz, see "
              "_save_ccsd_amplitudes). CASCI/FCIDUMP writing is skipped for "
              "a UHF reference: pyscf's CASCI(uhf_mf, ...) would silently "
              "collapse it via to_rhf() (alpha orbitals only, beta "
              "discarded), which is wrong for a genuinely spin-contaminated "
              "reference -- only the CCSD amplitudes are saved.")
        return {"reference": "UHF", "mf": mf_uhf}

    return {"reference": type(mf).__name__, "mf": mf}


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


def freeze_reference_from_fcidump(scf_result, norb, nelec_alpha):
    """
    Fix the mean-field reference to the FCIDUMP's own orbital basis, instead
    of calling mf.kernel().

    Running mf.kernel() on an FCIDUMP-derived mean-field re-diagonalizes the
    Fock matrix and converges to the canonical HF orbitals of that active
    space -- which silently undoes any orbital rotation baked into the
    FCIDUMP (e.g. a local-seniority rotation), since HF's stationary point
    depends only on the occupied *subspace*, not the specific basis chosen to
    represent it. This instead keeps the FCIDUMP's orbitals exactly as given
    (mo_coeff = identity) with aufbau occupation in the FCIDUMP's own orbital
    order, and derives mo_energy / e_tot from the (non-diagonal, in general)
    Fock built from that fixed density -- not from a fresh SCF convergence.

    Args:
        scf_result (pyscf.scf.RHF): mean-field object from
            pyscf.tools.fcidump.to_scf(), not yet kernel'd.
        norb (int): number of orbitals (NORB from the FCIDUMP).
        nelec_alpha (int): number of alpha electrons (closed-shell aufbau
            fills the first nelec_alpha orbitals, in FCIDUMP index order).

    Returns:
        pyscf.scf.RHF: the same object, mutated in place with mo_coeff,
        mo_occ, mo_energy, e_tot, and converged set.
    """
    mo_coeff = np.eye(norb)
    mo_occ = np.zeros(norb)
    mo_occ[:nelec_alpha] = 2.0

    dm = scf_result.make_rdm1(mo_coeff, mo_occ)
    fock = scf_result.get_fock(dm=dm)
    mo_energy = np.diag(fock).real

    scf_result.mo_coeff = mo_coeff
    scf_result.mo_occ = mo_occ
    scf_result.mo_energy = mo_energy
    scf_result.e_tot = scf_result.energy_tot(dm=dm)
    scf_result.converged = True
    return scf_result


def _save_ccsd_amplitudes(t1, t2, output_prefix):
    """
    Save CCSD amplitudes, handling both the restricted (single-array) shape
    and the unrestricted (alpha/beta-tuple) shape.

    pyscf.cc.CCSD() silently upgrades ANY non-RHF reference (ROHF, UHF) to
    UCCSD, whose t1/t2 are tuples -- t1 = (t1a, t1b), t2 = (t2aa, t2ab,
    t2bb) -- not the single arrays the restricted .txt/.npy format below
    assumes. np.savetxt on that tuple raises (it stacks into a 3D array);
    detect the shape and save the labeled components instead.

    Output files:
        Restricted (RHF reference): <output_prefix>_t1.txt, _t2.npy.
        Unrestricted (ROHF/UHF reference, UCCSD): <output_prefix>_t1_uccsd.npz
        (keys t1a, t1b) and <output_prefix>_t2_uccsd.npz (keys t2aa, t2ab,
        t2bb). Downstream consumers of the restricted format (the MP2
        pipeline's orbene sidecar, etc.) will NOT find these -- this
        pipeline's FCIDUMP/orbene sidecar is restricted-only, so an
        unrestricted run needs separate downstream handling regardless.

    Returns:
        list[str]: paths of the files written.
    """
    if isinstance(t1, tuple):
        t1a, t1b = t1
        t2aa, t2ab, t2bb = t2
        t1_path = output_prefix + "_t1_uccsd.npz"
        t2_path = output_prefix + "_t2_uccsd.npz"
        np.savez(t1_path, t1a=t1a, t1b=t1b)
        np.savez(t2_path, t2aa=t2aa, t2ab=t2ab, t2bb=t2bb)
        return [t1_path, t2_path]
    else:
        t1_path = output_prefix + "_t1.txt"
        t2_path = output_prefix + "_t2.npy"
        np.savetxt(t1_path, t1)
        np.save(output_prefix + "_t2", t2)
        return [t1_path, t2_path]


def save_ccsd_amplitudes_only(t1, t2, mo_energy, output_prefix):
    """
    Save just the CCSD amplitudes (and a diagnostic orbital-energy array) for
    the --freeze_orbitals path, without touching the FCIDUMP or the
    '<outname>_FCIDUMP_mo_energy.npy' sidecar that the rest of the pipeline
    already resolves as the authoritative orbene for a given FCIDUMP.

    Output files:
        - <output_prefix>_t1.txt / _t1_uccsd.npz: T1 amplitudes (see
          _save_ccsd_amplitudes for the restricted-vs-unrestricted split)
        - <output_prefix>_t2.npy / _t2_uccsd.npz: T2 amplitudes
        - <output_prefix>_ccsd_reference_fock_diag.npy: diagonal of the Fock
          matrix built from the frozen reference, for comparison against an
          existing orbene sidecar (NOT consumed by any downstream pipeline).

    Returns:
        list[str]: paths of the files written.
    """
    written = _save_ccsd_amplitudes(t1, t2, output_prefix)
    fock_diag_path = output_prefix + "_ccsd_reference_fock_diag.npy"
    np.save(output_prefix + "_ccsd_reference_fock_diag", mo_energy)
    return written + [fock_diag_path]


def run_ccsd(scf_result, frozen_orbitals, max_cycle=200, diis_space=10):
    """
    Perform Coupled Cluster Singles and Doubles calculation.

    Uses a larger iteration budget / DIIS space than pyscf's defaults
    (max_cycle=50, diis_space=6), since near-degenerate references (e.g.
    stretched bonds, or non-canonical reference orbitals from
    --freeze_orbitals) can converge slowly -- more cycles can only help or be
    neutral, it never makes a converging run worse.

    Deliberately does NOT fall back to damped/restarted retries: on a
    genuinely divergent case (verified on stretched N2 at 2.50 A, where even
    the canonical HF reference fails to converge within 200 cycles) damping
    was empirically found to converge to a *worse*, further-from-exact
    amplitude set (T1 norm ~25x larger) rather than fixing anything. If
    max_cycle isn't enough, that's a genuine single-reference-CCSD breakdown
    (strong static correlation) that iteration tweaks can't paper over --
    surface it instead of silently returning a misleading "fix".

    Note: pyscf.cc.CCSD() silently upgrades ANY non-RHF reference (ROHF,
    UHF) to UCCSD -- t1/t2 come back as tuples in that case, not single
    arrays. See _save_ccsd_amplitudes for how that's handled downstream.

    Args:
        scf_result (pyscf.scf.RHF): Mean-field reference (converged, or a
            fixed non-reoptimized reference from freeze_reference_from_fcidump)
        frozen_orbitals (list): Indices of orbitals to freeze
        max_cycle (int): CCSD amplitude-iteration budget (pyscf default: 50)
        diis_space (int): DIIS subspace size (pyscf default: 6)

    Returns:
        tuple: (ccsd_object, t1_amplitudes, t2_amplitudes)
            - ccsd_object: CCSD object (check .converged)
            - t1_amplitudes: T1 cluster amplitudes (singles); a tuple
              (t1a, t1b) instead of a single array if scf_result wasn't RHF
            - t2_amplitudes: T2 cluster amplitudes (doubles); likewise a
              tuple (t2aa, t2ab, t2bb) in the non-RHF case
    """
    ccsd = pyscf.cc.CCSD(scf_result, frozen=frozen_orbitals)
    ccsd.max_cycle = max_cycle
    ccsd.diis_space = diis_space
    ccsd.kernel()

    if not ccsd.converged:
        print(f"WARNING: CCSD did not converge in {max_cycle} cycles (likely "
              f"strong static correlation at this geometry/basis, not a fixable "
              f"iteration-budget issue -- see run_ccsd docstring). The returned "
              f"t1/t2 are the best available but are NOT a converged CCSD "
              f"solution; treat downstream results built from them with extra "
              f"caution.")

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
        t1: T1 CCSD amplitudes (single array for RHF; (t1a, t1b) tuple otherwise)
        t2: T2 CCSD amplitudes (single array for RHF; (t2aa, t2ab, t2bb) tuple otherwise)
        output_prefix (str): Prefix for output filenames

    Output files:
        - <output_prefix>_FCIDUMP: Full CI dump with Hamiltonian integrals
        - <output_prefix>_t1.txt / _t1_uccsd.npz: T1 amplitudes
        - <output_prefix>_t2.npy / _t2_uccsd.npz: T2 amplitudes
        - <output_prefix>_FCIDUMP_mo_energy.npy: active-window orbital energies
          (the MP2 pipeline auto-resolves '<FCIDUMP path>_mo_energy.npy')

    Returns:
        list[str]: paths of the files written.
    """
    fcidump_path = output_prefix + "_FCIDUMP"
    pyscf.tools.fcidump.from_mcscf(casci_obj, fcidump_path)
    written = _save_ccsd_amplitudes(t1, t2, output_prefix)

    # Orbital-energy sidecar. The name MUST be the FCIDUMP path plus
    # "_mo_energy.npy", since load_molecular_data -> fcidump_orbene resolves it
    # as f"{fcidump_path}_mo_energy.npy" (Path 1, the exact orbene the pipeline
    # was designed around). np.save appends the .npy extension.
    orbene = get_active_orbital_energies(casci_obj, scf_result)
    orbene_path = output_prefix + "_FCIDUMP_mo_energy.npy"
    np.save(output_prefix + "_FCIDUMP_mo_energy", orbene)
    return [fcidump_path] + written + [orbene_path]


if __name__ == "__main__":
    args = parse_arguments()
    assert not(args.fcidump_file and args.mol) # either we build eberything from scratch or we use the given fcidump file; never both
    assert not args.freeze_orbitals or args.fcidump_file, "--freeze_orbitals only makes sense with --fcidump_file"
    assert not (args.no_cheating and args.run_casci), (
        "--no_cheating forbids --run_casci: CASCI.kernel() performs an "
        "exact FCI-level diagonalization of the active space."
    )

    if args.mol:
        # Build molecule
        mol = build_molecule(args.mol, args.basis, args.spin)

        # Resolve the mean-field reference (RHF/ROHF, with a stability
        # check -- see resolve_reference()).
        print("Resolving mean-field reference (stability check)...")
        reference = resolve_reference(mol, allow_uhf=args.allow_uhf)
        scf_result = reference["mf"]
        print(f"Reference: {reference['reference']}")
        print(f"{reference['reference']} energy: {scf_result.e_tot:.8f} Ha")

        # Determine frozen orbitals for CCSD
        frozen_orbitals = get_frozen_orbitals(mol, args.ncas, args.nelecas)
        print(f"Frozen orbitals: {frozen_orbitals}")

    elif args.fcidump_file:
        scf_result = pyscf.tools.fcidump.to_scf(args.fcidump_file)

        fd = pyscf.tools.fcidump.read(args.fcidump_file)
        norb_total  = fd['NORB']
        nelec_total = fd['NELEC']
        ms2         = fd.get('MS2', 0)
        nelec_alpha = (nelec_total + ms2) // 2   # number of alpha electrons

        if args.freeze_orbitals:
            print("--freeze_orbitals set: skipping mf.kernel(), keeping the "
                  "FCIDUMP's own orbital basis fixed.")
            freeze_reference_from_fcidump(scf_result, norb_total, nelec_alpha)
            print(f"Reference energy (fixed basis, NOT variationally "
                  f"reconverged): {scf_result.e_tot:.8f} Ha")
        else:
            scf_result.kernel()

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

    is_uhf_reference = isinstance(scf_result, pyscf.scf.uhf.UHF)

    if args.freeze_orbitals:
        # The FCIDUMP and its orbital-energy sidecar are left untouched --
        # they already encode the (rotated) basis we just ran CCSD on top of.
        written = save_ccsd_amplitudes_only(t1, t2, scf_result.mo_energy, args.outname)
        print(f"\nResults saved:")
        for path in written:
            print(f"  - {path}")
        print(f"  (FCIDUMP and *_FCIDUMP_mo_energy.npy sidecar NOT rewritten -- "
              f"the input FCIDUMP's own basis/orbenes remain authoritative)")
    elif is_uhf_reference:
        # CASCI/FCIDUMP require ONE restricted spatial-orbital set; pyscf's
        # CASCI(uhf_mf, ...) would silently collapse it via to_rhf() (alpha
        # orbitals only, beta discarded) rather than raise -- see
        # resolve_reference's --allow_uhf warning. Skip it explicitly
        # instead of writing quietly-wrong integrals.
        written = _save_ccsd_amplitudes(t1, t2, args.outname)
        print(f"\nResults saved:")
        for path in written:
            print(f"  - {path}")
        print(f"  (FCIDUMP / *_FCIDUMP_mo_energy.npy sidecar NOT written -- "
              f"unrestricted (UHF) references aren't supported by this "
              f"pipeline's restricted-orbital FCIDUMP/CASCI writer)")
    else:
        # Run optional CASCI calculation
        casci_result = setup_casci(scf_result, args.ncas, args.nelecas,
                                   spin=(args.spin if args.spin is not None else 0))
        if args.run_casci:
            print("Running CASCI calculation...")
            casci_result.kernel()
            print(f"CASCI energy: {casci_result.e_tot:.8f} Ha")

        # Save results
        written = save_results(casci_result, scf_result, t1, t2, args.outname)
        print(f"\nResults saved:")
        for path in written:
            print(f"  - {path}")
