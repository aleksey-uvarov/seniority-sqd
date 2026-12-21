"""Orbital-energy inputs for MP2 pair angles.

Production inputs must not use correlated CASSCF orbital energies. Naive-HF N2
uses its matching mean-field sidecar. Fe2S2 MP2 generation is deferred pending
an approved denominator prescription. The historical ROHF experiment was not
followed up and is deprioritized; no new ROHF source is implemented here.

``auto`` needs a sidecar and raises without one. The legacy ``diag_h1`` approximation returns H1
eigenvalues without rotating integrals; it is not canonical MP2, is never selected implicitly, and
warns (DeprecationWarning) when requested explicitly. Legacy rows that recorded it still load.

`orbene` is consumed in exactly one place downstream: the MP2 pair-amplitude
denominators  theta_jb = (jb|jb) / [2 (eps_j - eps_b)]  that become the
pair-rotation angles. The EN-CSF and uniform angle sources build their (i,a) pool
through the same function but never use these values as angles (test_determinant_conventions.py
checks that the pool does not depend on them), so ``diag_h1`` is harmless there.

REMOVED: a former "recompute" path (fallback proxy) ran its own FCI on the active
integrals and returned the diagonal of the generalized Fock built from the
resulting 1-/2-RDM. Deliberately removed, not merely deprecated: it paid the
same "uses exact FCI" cost as regenerating a real sidecar from the true
CASSCF 1-RDM, while measurably underperforming it -- empirically,
for [2Fe-2S] (10e,10o), its sign agreement with a genuine sidecar was ~87%
and its amplitude scale off by ~6-9x, versus ~97%/1.4x between two
independently-computed genuine sidecars (see
experiments/Fe2S2_pair_amplitude_investigation/). If a sidecar is missing,
regenerate it properly; there is no cheaper-but-still-FCI middle ground
worth keeping.
"""

from pathlib import Path
from typing import Optional
import warnings
import numpy as np
import pyscf


DIAG_H1_DEPRECATION = (
    "orbene_source='diag_h1' is deprecated: the eigenvalues of H1 are not physical orbital energies. "
    "It is harmless only where MP2 amplitudes are not consumed (pair_amplitude_source en-csf or uniform); "
    "never use it for mp2.")
AUTO_WITHOUT_SIDECAR = (
    "orbene_source='auto' found no orbital-energy sidecar. Declare orbene = sidecar with a file "
    "(--orbene-input), or diag_h1 explicitly where MP2 amplitudes are not consumed (en-csf, uniform).")


# ---------------------------------------------------------------------------
# Public interface
# ---------------------------------------------------------------------------

def get_orbital_energies(
    dump_data: dict,
    mo_energy_file: Optional[str] = None,
    verbose: bool = True,
    source: str = "auto",
) -> np.ndarray:
    """
    Return denominator energies from the declared source.

    Parameters
    ----------
    dump_data : dict
        Output of pyscf.tools.fcidump.read(); needs keys H1, H2, NORB, NELEC, ECORE.
    mo_energy_file : str or None
        Sidecar .npy holding mo_energy (active window) saved at generation time.
    verbose : bool
        Print which path was used and any diagnostics.
    source : str
        auto or sidecar (both need a sidecar and raise without one), or diag_h1, the deprecated
        H1-eigenvalue stand-in (DeprecationWarning; only for en-csf / uniform angles).

    Returns
    -------
    orbene : np.ndarray, shape (NORB,)
    """
    if source not in {"auto", "sidecar", "diag_h1"}:
        raise ValueError(f"Unknown orbital-energy source: {source}")
    if source == "diag_h1":
        # stacklevel 3: attribute it to the caller of fcidump_to_utilcsf (main.py), where the default
        # warning filter shows a DeprecationWarning; only an explicit request gets here.
        warnings.warn(DIAG_H1_DEPRECATION, DeprecationWarning, stacklevel=3)
        return _diag_h1(dump_data, verbose)
    if mo_energy_file is None:
        raise ValueError(AUTO_WITHOUT_SIDECAR if source == "auto"
                         else "sidecar orbital energies require an explicit, existing file")
    validate_sidecar_source(mo_energy_file)
    return _load_sidecar(mo_energy_file, dump_data["NORB"], verbose)


def fcidump_to_utilcsf(
    dump_data: dict,
    mo_energy_file: Optional[str] = None,
    verbose: bool = True,
    source: str = "auto",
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
        source=source,
    )
    return dump_data["ECORE"], dump_data["H1"], g_transformed, orbene, dump_data["NELEC"]


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

def _load_sidecar(mo_energy_file: str, norb: int, verbose: bool) -> np.ndarray:
    """Load a declared mean-field orbital-energy sidecar (active window)."""
    orbene = np.load(mo_energy_file)
    if not np.all(np.isfinite(orbene)):
        raise ValueError("orbital-energy sidecar contains non-finite values")
    if orbene.shape != (norb,):
        raise ValueError(
            f"sidecar shape {orbene.shape} != expected ({norb},). Save the ACTIVE "
            "window of the mean-field mo_energy array, not the full array."
        )
    if verbose:
        print(f"[orbene] loaded sidecar '{mo_energy_file}'.")
    return orbene


def _diag_h1(dump_data: dict, verbose: bool) -> np.ndarray:
    """Eigenvalues of H1 as approximate orbital energies (deprecated; see the module docstring)."""
    eigvals = np.linalg.eigvalsh(dump_data["H1"])
    if verbose:
        print("[orbene] diagonalized H1. Approximate; meaning depends "
              "on whether H1 carries the inactive mean field.")
    return eigvals


def validate_sidecar_source(path):
    """Reject known correlated-CASSCF energy files, including renamed symlinks.

    File names cannot certify arbitrary externally supplied data. Other sidecars
    remain the caller's responsibility; the declared Fe reruns avoid them entirely.
    """
    names = (Path(path).name.lower(), Path(path).resolve().name.lower())
    if any("casscf_mo_energy" in name and "rohf" not in name for name in names):
        raise ValueError(
            "Correlated CASSCF/FFP orbital energies require the correlated 1-RDM "
            "and are forbidden for MP2 production inputs. Use only an explicitly "
            "approved denominator source, such as a matching HF sidecar."
        )
