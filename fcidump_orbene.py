"""
fcidump_orbene.py  (revised 2)
------------------------------
Orbital-energy extraction for FCIDUMP-based pipelines.

`orbene` is consumed in exactly one place downstream: the MP2 pair-amplitude
denominators  theta_jb = (jb|jb) / [2 (eps_j - eps_b)]  that become the
pair-rotation angles. So the only thing that matters is that eps_j - eps_b is
physically meaningful.

Two paths, in decreasing order of trustworthiness:

  Path 1 (PREFERRED, exact): load mycas.mo_energy / mf.mo_energy from a sidecar
          .npy saved at FCIDUMP-generation time. Zero cost, exactly the numbers
          the rest of the pipeline was designed around.

  Path 2 (last resort): eigenvalues of H1. Approximate; meaning depends on
          whether H1 already carries the inactive mean field.

REMOVED: a former Path 2 (fallback proxy) ran its own FCI on the active
integrals and returned the diagonal of the generalized Fock built from the
resulting 1-/2-RDM. Deliberately removed, not merely deprecated: it paid the
same "uses exact FCI" cost as regenerating a real sidecar from the true
CASSCF 1-RDM (Path 1), while measurably underperforming it -- empirically,
for [2Fe-2S] (10e,10o), its sign agreement with a genuine sidecar was ~87%
and its amplitude scale off by ~6-9x, versus ~97%/1.4x between two
independently-computed genuine sidecars (see
experiments/Fe2S2_pair_amplitude_investigation/). If a sidecar is missing,
regenerate it properly; there is no cheaper-but-still-FCI middle ground
worth keeping.
"""

import warnings
import numpy as np
import pyscf


# ---------------------------------------------------------------------------
# Public interface
# ---------------------------------------------------------------------------

def get_orbital_energies(
    dump_data: dict,
    mo_energy_file: str = None,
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

    return _diag_h1(dump_data, verbose)


def fcidump_to_utilcsf(
    dump_data: dict,
    mo_energy_file: str = None,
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


def _diag_h1(dump_data: dict, verbose: bool) -> np.ndarray:
    """Path 2 (fallback): eigenvalues of H1 as approximate orbital energies."""
    eigvals = np.linalg.eigvalsh(dump_data["H1"])
    if verbose:
        print("[orbene] Path 2 (fallback): diagonalized H1. Approximate; meaning depends "
              "on whether H1 carries the inactive mean field.")
    return eigvals
