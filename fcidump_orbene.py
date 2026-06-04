"""
fcidump_orbene.py  (revised 2)
------------------------------
Orbital-energy extraction for FCIDUMP-based pipelines.

`orbene` is consumed in exactly one place downstream: the MP2 pair-amplitude
denominators  theta_jb = (jb|jb) / [2 (eps_j - eps_b)]  that become the
pair-rotation angles. So the only thing that matters is that eps_j - eps_b is
physically meaningful.

Three paths, in decreasing order of trustworthiness:

  Path 1 (PREFERRED, exact): load mycas.mo_energy / mf.mo_energy from a sidecar
          .npy saved at FCIDUMP-generation time. Zero cost, exactly the numbers
          the rest of the pipeline was designed around.

  Path 2 (fallback, PROXY): run FCI on the active integrals and return the
          diagonal of the generalized Fock built from the 1- and 2-RDM.
          IMPORTANT: this is a *proxy*. It is NOT equal to PySCF's
          mycas.mo_energy. Empirically, for [2Fe-2S] (10e,10o) it differs by
          ~0.4 Ha, because (a) PySCF's mo_energy comes from its own
          canonicalization Fock convention, and (b) the active orbitals here are
          non-canonical (generalized-Fock off-diagonal norm ~0.24 Ha), so the
          bare diagonal is basis-dependent. Use Path 2 only when the sidecar is
          missing, and prefer regenerating the sidecar.

  Path 3 (last resort): eigenvalues of H1. Approximate; meaning depends on
          whether H1 already carries the inactive mean field.
"""

import warnings
import numpy as np
import pyscf
from pyscf import fci as pyscf_fci


# ---------------------------------------------------------------------------
# Public interface
# ---------------------------------------------------------------------------

def get_orbital_energies(
    dump_data: dict,
    mo_energy_file: str = None,
    recompute: bool = False,
    nelec_recompute: int = None,
    spin_recompute: int = 0,
    canonicalize: bool = False,
    validate_against: np.ndarray = None,
    validate_atol: float = 1e-4,
    verbose: bool = True,
) -> np.ndarray:
    """
    Return orbital energies for an FCIDUMP using the most trustworthy path available.

    Parameters
    ----------
    dump_data : dict
        Output of pyscf.tools.fcidump.read(); needs keys H1, H2, NORB, NELEC, ECORE.
    mo_energy_file : str or None
        Sidecar .npy holding mo_energy (active window) saved at generation time (Path 1).
    recompute : bool
        If True and the sidecar is unavailable, run FCI and build F_gen (Path 2, proxy).
    nelec_recompute : int or None
        Electrons for the FCI solve; defaults to dump_data['NELEC'].
    spin_recompute : int
        2S for the FCI solve; 0 (singlet) for the [2Fe-2S] target.
    canonicalize : bool
        Path 2 only. If True, return eigenvalues of the symmetrized active Fock block
        (basis-independent). If False, return the bare diagonal.
    validate_against : np.ndarray or None
        Optional reference (e.g. mycas.mo_energy on the active window). Path 2 warns
        if it deviates by more than `validate_atol` -- expected to fire, since Path 2
        is a proxy.
    verbose : bool
        Print which path was used and any diagnostics.

    Returns
    -------
    orbene : np.ndarray, shape (NORB,)
    """
    if mo_energy_file is not None:
        try:
            return _load_sidecar(mo_energy_file, dump_data["NORB"], verbose)
        except (FileNotFoundError, ValueError) as e:
            warnings.warn(f"Sidecar '{mo_energy_file}' unusable: {e}. Trying next path.")

    if recompute:
        try:
            return _recompute_from_fci(
                dump_data,
                nelec=nelec_recompute,
                spin=spin_recompute,
                canonicalize=canonicalize,
                validate_against=validate_against,
                validate_atol=validate_atol,
                verbose=verbose,
            )
        except Exception as e:
            warnings.warn(f"FCI recomputation failed: {e}. Falling back to diag(H1).")

    return _diag_h1(dump_data, verbose)


def fcidump_to_utilcsf(
    dump_data: dict,
    mo_energy_file: str = None,
    recompute: bool = False,
    nelec_recompute: int = None,
    spin_recompute: int = 0,
    canonicalize: bool = False,
    validate_against: np.ndarray = None,
    verbose: bool = True,
):
    """
    Drop-in replacement for the original fcidump_to_utilcsf.
    Returns (Enuc, h1e_spatial, g_transformed, orbene, nelec).

    `fcidump_to_utilcsf(dump_data)` still works (new args are keyword/optional).
    g_transformed is the original chemist (pq|rs) -> physicist <pr|sq> with the 0.5
    factor, unchanged from the original; only the orbital-energy path is fixed.
    """
    g_raw = pyscf.ao2mo.restore(1, dump_data["H2"], dump_data["NORB"])
    g_transformed = 0.5 * g_raw.transpose(0, 2, 3, 1)

    orbene = get_orbital_energies(
        dump_data,
        mo_energy_file=mo_energy_file,
        recompute=recompute,
        nelec_recompute=nelec_recompute,
        spin_recompute=spin_recompute,
        canonicalize=canonicalize,
        validate_against=validate_against,
        verbose=verbose,
    )
    return dump_data["ECORE"], dump_data["H1"], g_transformed, orbene, dump_data["NELEC"]


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

def _load_sidecar(mo_energy_file: str, norb: int, verbose: bool) -> np.ndarray:
    """Path 1: load mycas.mo_energy / mf.mo_energy (active window) from disk."""
    orbene = np.load(mo_energy_file)
    if orbene.shape != (norb,):
        raise ValueError(
            f"sidecar shape {orbene.shape} != expected ({norb},). Save the ACTIVE "
            "window mycas.mo_energy[ncore:ncore+ncas], not the full mo_energy array."
        )
    if verbose:
        print(f"[orbene] Path 1: loaded sidecar '{mo_energy_file}'.")
    return orbene


def _generalized_fock(dm1, dm2, h1e, h2e):
    """
    Generalized Fock from the FCI RDMs:  F_pq = sum_r gamma_pr h_qr + sum_rst Gamma_prst (qr|st).
    dm1/dm2 from pyscf make_rdm12 (chemist) and h2e from ao2mo.restore(1,...) assumed.
    NOTE: this is NOT PySCF's canonicalization Fock; its diagonal is a proxy, not mo_energy.
    """
    F = np.einsum("pr,qr->pq", dm1, h1e, optimize=True)
    F += np.einsum("prst,qrst->pq", dm2, h2e, optimize=True)
    return F


def _recompute_from_fci(
    dump_data: dict,
    nelec: int = None,
    spin: int = 0,
    canonicalize: bool = False,
    validate_against: np.ndarray = None,
    validate_atol: float = 1e-4,
    verbose: bool = True,
) -> np.ndarray:
    """Path 2 (PROXY): FCI on the active integrals -> generalized-Fock diagonal/eigenvalues."""
    norb = dump_data["NORB"]
    if nelec is None:
        nelec = dump_data["NELEC"]
    h1e = dump_data["H1"]
    h2e = pyscf.ao2mo.restore(1, dump_data["H2"], norb)

    n_alpha = (nelec + spin) // 2
    n_beta = (nelec - spin) // 2

    if verbose:
        print(f"[orbene] Path 2 (proxy): FCI ({nelec}e, {norb}o, 2S={spin}) -> generalized Fock.")

    if spin == 0:
        solver = pyscf_fci.direct_spin0
        e, civec = solver.kernel(h1e, h2e, norb, nelec)
        dm1, dm2 = solver.make_rdm12(civec, norb, nelec)
    else:
        solver = pyscf_fci.direct_spin1
        e, civec = solver.kernel(h1e, h2e, norb, (n_alpha, n_beta))
        dm1, dm2 = solver.make_rdm12(civec, norb, (n_alpha, n_beta))

    F = _generalized_fock(dm1, dm2, h1e, h2e)
    off = np.linalg.norm(F - np.diag(np.diag(F)))

    if verbose:
        print(f"[orbene]   FCI E0(active) = {e:.8f} Ha;  F_gen off-diagonal norm = {off:.2e}")
        print("[orbene]   reminder: Path 2 is a proxy, not equal to mycas.mo_energy.")

    if canonicalize:
        orbene = np.linalg.eigvalsh(0.5 * (F + F.T))
        if verbose:
            print("[orbene]   canonicalize=True: eigenvalues of F_gen (rotated active basis).")
    else:
        if off > 1e-6 and verbose:
            print(f"[orbene]   WARNING: F_gen non-diagonal (||off||={off:.2e}); diag() is "
                  "basis-dependent. Consider canonicalize=True, or regenerate the sidecar.")
        orbene = np.diag(F)

    if validate_against is not None:
        ref = np.asarray(validate_against)
        if ref.shape == orbene.shape:
            dev = np.max(np.abs(np.sort(orbene) - np.sort(ref)))
            if dev > validate_atol:
                warnings.warn(
                    f"[orbene] Path 2 deviates from reference by {dev:.2e} "
                    f"(> {validate_atol:.0e}). Expected: Path 2 is a proxy, not mo_energy. "
                    "Use Path 1 (sidecar) for exact values."
                )
            elif verbose:
                print(f"[orbene]   validated against reference: max dev {dev:.2e}.")
        else:
            warnings.warn(
                f"[orbene] validate_against shape {ref.shape} != {orbene.shape}; skipped."
            )
    return orbene


def _diag_h1(dump_data: dict, verbose: bool) -> np.ndarray:
    """Path 3 (fallback): eigenvalues of H1 as approximate orbital energies."""
    eigvals = np.linalg.eigvalsh(dump_data["H1"])
    if verbose:
        print("[orbene] Path 3 (fallback): diagonalized H1. Approximate; meaning depends "
              "on whether H1 carries the inactive mean field.")
    return eigvals