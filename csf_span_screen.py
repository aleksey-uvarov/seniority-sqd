"""The Q-SENSE epsilon_1 screen over the CSFs main.py builds: the ground state of H in their span, and the CSFs whose weight in it
exceeds a threshold (main.py --csf_span_weight_threshold).

Q-SENSE ("Quantum Seniority-based Subspace Expansion", arXiv preprint, Sec. III A) builds its initial CSFs from single and double excitations of HF, solves the eigenvalue problem in
their span and keeps the CSFs with |c_mu|^2 > epsilon_1. Here the span is every CSF main.py samples from (one spin coupling per open-shell
pattern, pairs in the lowest free orbitals). A CSF whose open-shell pattern has the wrong point-group symmetry has exactly zero weight in
that ground state, and so does every determinant of its pattern in the exact one, so a threshold just above zero drops only states that
cannot contribute (N2 (10e,14o), window 0-13, seniority <= 8: about 5,300 of 7,099;
hamiltonians/N2_at_different_stretch_distances/14o/gs_seniority_14o.ipynb, "Ranking states by the CSF-span ground state").

The CSFs sit on disjoint determinant sets (one open-shell pattern each), so they are orthonormal and the span Hamiltonian is C^T H C, with
H the PyCI sparse operator over the union of their determinants and C the CSF coefficients in PyCI's phase convention. The cost follows
that union (sum of 2^Omega-ish CSF sizes), not the FCI space.

The solve starts from the lowest-energy CSF, so it stays in that CSF's symmetry sector. Nothing guarantees that sector holds the span's
ground state (N2 2.50 A: the start CSF is open-shell), so a second solve from a random start, which reaches every sector, must not find a
lower energy (span_ground_state_in_start_sector). It needs no reference energy; it checks the span's ground state, not the exact one.

The weights do not depend on the threshold, so main.py keeps them in the CSF cache entry of the CSFs they belong to (screen_csfs'
cache_entry_dir): the span is solved once per CSF set (27-268 s per run on N2 (10e,14o), window 0-13), whatever the threshold.
"""
from __future__ import annotations

import os
import tempfile
from typing import Any, Optional, Sequence, Tuple

import numpy as np
import scipy.sparse as sparse
from scipy.sparse.linalg import eigsh

from csf_ucsf_cache import CacheEntryLock, lock_then_load
from utils_sample_reallocation_optimized import _spinorb_to_ab, pyci_to_interleaved_phase

# A random-start solve lower than the start-sector solve by more than this (Ha) means the start sector does not hold the span's ground
# state. Far above the solvers' disagreement (1e-14 Ha on N2 14o at tol 1e-10), far below a symmetry gap that matters.
SECTOR_CHECK_TOL_HA = 1e-6

# The span solve's eigsh tolerance. It names the cached weights file, so weights solved at another tolerance are never read.
SPAN_TOL = 1e-10


def csf_span_ground_state(list_CSF: Sequence[Any], fcidump_path: str, nelec: int,
                          tol: float = SPAN_TOL) -> Tuple[float, np.ndarray]:
    """Ground state of H in the span of ``list_CSF`` (utilcsf format: [occupation vectors, keys, coefficients], interleaved spin
    orbitals): ``(energy in Ha, weights |c_mu|^2 in list order)``."""
    import pyci

    ham = pyci.hamiltonian(fcidump_path)
    span = span_hamiltonian(list_CSF, ham, nelec)
    if span.shape[0] == 1:
        return float(span[0, 0]) + ham.ecore, np.ones(1)
    energy, vector = span_ground_state_in_start_sector(span, tol)
    return energy + ham.ecore, vector ** 2


def ucsf_diagonal_energies(list_UCSF: Sequence[Any], fcidump_path: str, nelec: int,
                           cache_entry_dir: Optional[str] = None) -> np.ndarray:
    """<U|H|U> of every state of ``list_UCSF`` (Ha, with the core energy), in list order. With ``cache_entry_dir`` (the UCSF
    cache entry holding ``list_UCSF``) they are read from it, or computed and saved there."""
    import pyci

    path = os.path.join(cache_entry_dir, "ucsf_diagonal_energies.npy") if cache_entry_dir else None
    energies = np.load(path) if path and os.path.isfile(path) else None
    if energies is not None and len(energies) != len(list_UCSF):
        raise ValueError(f"{path} holds {len(energies)} energies for {len(list_UCSF)} UCSFs: not the energies of this UCSF entry")
    if energies is None:
        ham = pyci.hamiltonian(fcidump_path)
        energies = np.array([float(span_hamiltonian([state], ham, nelec)[0, 0]) for state in list_UCSF]) + ham.ecore
        if path:
            _save_atomically(path, energies)
    return energies


def _save_atomically(path: str, array: np.ndarray) -> None:
    """np.save through a temporary file and a rename, so a concurrent run never reads a partial file."""
    fd, tmp = tempfile.mkstemp(prefix=".tmp_" + os.path.basename(path), suffix=".npy", dir=os.path.dirname(path))
    try:
        with os.fdopen(fd, "wb") as handle:
            np.save(handle, array)
        os.replace(tmp, path)
    except BaseException:
        os.unlink(tmp)
        raise


def span_hamiltonian(list_states: Sequence[Any], ham: Any, nelec: int) -> sparse.csr_matrix:
    """C^T H C over the states of ``list_states`` (utilcsf format, on disjoint determinant sets), without the core energy: H is
    the PyCI sparse operator over the union of their determinants and C their coefficients in PyCI's phase convention."""
    import pyci

    wfn = pyci.fullci_wfn(ham.nbasis, nelec // 2, nelec - nelec // 2)
    index, occupations = {}, []
    rows, columns, values = [], [], []
    for mu, (onvecs, _, coefficients) in enumerate(list_states):
        for onvec, coefficient in zip(onvecs, coefficients):
            key = _spinorb_to_ab(np.asarray(onvec))
            if key not in index:
                index[key] = len(index)
                wfn.add_det(list(key))
                occupations.append(np.asarray(onvec))
            rows.append(index[key]); columns.append(mu); values.append(coefficient)
    # CSF coefficients are in the interleaved phase (a0 b0 a1 b1 ...); PyCI's determinants are alpha string then beta string
    phase = pyci_to_interleaved_phase(np.array(occupations))
    basis = sparse.csc_matrix((np.array(values) * phase[rows], (rows, columns)), shape=(len(index), len(list_states)))
    op = pyci.sparse_op(ham, wfn)
    dets = sparse.csr_matrix((op.data(), op.indices(), op.indptr()), shape=op.shape)
    if op.symmetric:      # PyCI 0.6 stores the lower triangle of a symmetric operator; complete whichever one is missing
        lower, upper = sparse.tril(dets, k=-1), sparse.triu(dets, k=1)
        if upper.nnz == 0:
            dets = dets + lower.T
        elif lower.nnz == 0:
            dets = dets + upper.T
    return (basis.T @ dets @ basis).tocsr()


def span_ground_state_in_start_sector(span: sparse.spmatrix, tol: float = 1e-10) -> Tuple[float, np.ndarray]:
    """Lowest eigenpair of ``span`` from the lowest-diagonal basis vector, checked against a random-start solve.

    The deterministic start (eigsh's default is random) keeps the Lanczos space in that vector's symmetry sector, so the CSFs of other
    symmetries come out at (near) exact zero instead of at the eigensolver's noise. The random start has components in every sector, so it
    finds the lowest state of the whole span; a ValueError if it is lower by more than SECTOR_CHECK_TOL_HA."""
    start = np.zeros(span.shape[0])
    start[np.argmin(span.diagonal())] = 1.0
    energies, vectors = eigsh(span, k=1, which='SA', tol=tol, v0=start)
    lowest = eigsh(span, k=1, which='SA', tol=tol, v0=np.random.default_rng(0).standard_normal(span.shape[0]),
                   return_eigenvectors=False)[0]
    if lowest < energies[0] - SECTOR_CHECK_TOL_HA:
        raise ValueError(f"CSF-span screen: the solve from the lowest-energy CSF ({energies[0]:.10f} Ha, without the core energy) is "
                         f"{energies[0] - lowest:.3e} Ha above the span's ground state from a random start ({lowest:.10f}): that CSF's "
                         "symmetry sector does not hold the ground state, so the weights would screen the wrong sector")
    return float(energies[0]), vectors[:, 0]


def span_weights_path(cache_entry_dir: str) -> str:
    """The file of the CSF-span weights in a CSF cache entry (screen_csfs)."""
    return os.path.join(cache_entry_dir, f"csf_span_weights_tol{SPAN_TOL:g}.npy")


def span_weights_lock_key(cache_entry_dir: str) -> str:
    """The cache lock key of a CSF entry's span weights (csf_ucsf_cache.CacheEntryLock): the entry's key and the file's stem."""
    return f"{os.path.basename(os.path.normpath(cache_entry_dir))}__{os.path.splitext(os.path.basename(span_weights_path(cache_entry_dir)))[0]}"


def screen_csfs(list_CSF: Sequence[Any], list_SOMO_DMO: Sequence[Any], fcidump_path: str, nelec: int,
                threshold: float, cache_entry_dir: Optional[str] = None) -> Tuple[list, list, np.ndarray]:
    """The CSFs (and their SOMO/DMO lists) with weight > ``threshold`` in the span ground state, in their original order, and the
    weights of all of them. With ``cache_entry_dir`` (the CSF cache entry holding ``list_CSF``) the weights are read from it, or solved
    and saved there."""
    path = span_weights_path(cache_entry_dir) if cache_entry_dir else None
    weights = np.load(path) if path and os.path.isfile(path) else None
    weights_lock: Optional[CacheEntryLock] = None
    if path and cache_entry_dir and weights is None:
        # a miss: the weights' lock (held through the solve and the save), then the load again
        weights_lock, weights = lock_then_load(os.path.dirname(cache_entry_dir), span_weights_lock_key(cache_entry_dir),
                                               lambda: np.load(path) if os.path.isfile(path) else None)
    try:
        if weights is not None and len(weights) != len(list_CSF):
            raise ValueError(f"{path} holds {len(weights)} weights for {len(list_CSF)} CSFs: not the weights of this CSF entry")
        if weights is None:
            _, weights = csf_span_ground_state(list_CSF, fcidump_path, nelec, tol=SPAN_TOL)
            if path:
                _save_atomically(path, weights)
    finally:
        if weights_lock is not None:
            weights_lock.release()
    kept = np.flatnonzero(weights > threshold)
    return [list_CSF[i] for i in kept], [list_SOMO_DMO[i] for i in kept], weights
