"""Seniority weights of a low-bond-dimension DMRG ground state (block2): a singlet SU2 MPS expanded into PySCF's CI layout.

The procedure is that of ``notebooks/on_picking_a_good_reference_state_v2.ipynb``; :func:`describe` states it for the figure caption.
"""
from __future__ import annotations

import hashlib
import importlib.metadata
import itertools
import json
import shutil
import tempfile
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

from .layout import REPO_ROOT
from .references import _atomic_savez, _integrals
from .seniority import sector_weights

CI_CUTOFF = 1e-13                 # |c| below which determinants are pruned when the MPS is expanded (norm^2 stays 1 to ~1e-15)
SEED = 11                         # of the random initial MPS
MAX_SWEEPS = 30
ENERGY_TOL = 1e-8                 # Ha
NOISES = [1e-4] * 2 + [1e-5] * 2 + [1e-6] * 2 + [0.0]         # the last value repeats
DAVIDSON_THRESHOLDS = [1e-8] * 4 + [1e-10]
NORM_TOL = 1e-6                   # the expanded vector must be normalised to this


def _schedule(values: list[float]) -> str:
    """A per-sweep schedule as text: runs of equal values (``1e-04 x2, 1e-05 x2, 0 x1``), the last value repeating up to the sweep limit."""
    runs = [(value, len(list(group))) for value, group in itertools.groupby(values)]
    return ', '.join(f'{value:g} x{count}' for value, count in runs) + ' (the last value repeats)'


def describe(version: str | None = None) -> str:
    """How the DMRG weights are computed, read from this module's constants so the caption cannot drift; ``version``: block2's."""
    return (f'DMRG (BD: bond dimension): block2{f" {version}" if version else ""}, spin-adapted (SU2) singlet MPS, so BD counts spin multiplets. The orbitals '
            'are kept in the order of the FCIDUMP (no reordering, no orbital symmetry) and the MPO is built from its one- and two-electron integrals, the core '
            f'energy being added afterwards. Random initial MPS (seed {SEED}); BD is fixed for every sweep; at most {MAX_SWEEPS} sweeps, energy tolerance {ENERGY_TOL:g}; '
            f'noise {_schedule(NOISES)}; Davidson thresholds {_schedule(DAVIDSON_THRESHOLDS)}; one thread. The converged state is converted to M_S = 0 (SZ symmetry), '
            f'expanded into determinant coefficients with get_csf_coefficients (determinants pruned below |c| = {CI_CUTOFF:g}) and mapped into the CI layout of PySCF, '
            'so the weights are summed per seniority exactly as for FCI. The energy is variational (the truncated MPS), and the largest discarded weight of the last '
            'sweep is stored with it.')


def _padded(values: list[float], count: int) -> list[float]:
    """``values`` cut, or padded with its last value, to ``count`` entries."""
    return (list(values) + [values[-1]] * count)[:count]


def _to_civec(dets: np.ndarray, coefficients: np.ndarray, norb: int, nelec: tuple[int, int]) -> np.ndarray:
    """Determinants (0 empty, 1 alpha, 2 beta, 3 double, per site) to the dense (alpha string, beta string) CI vector."""
    from pyscf.fci import cistring
    civec = np.zeros((cistring.num_strings(norb, nelec[0]), cistring.num_strings(norb, nelec[1])))
    bit = 1 << np.arange(norb, dtype=np.uint64)
    for det, c in zip(np.asarray(dets), coefficients):
        alpha, beta = np.isin(det, (1, 3)), np.isin(det, (2, 3))
        if alpha.sum() == nelec[0] and beta.sum() == nelec[1]:
            civec[cistring.str2addr(norb, nelec[0], int(bit @ alpha.astype(np.uint64))),
                  cistring.str2addr(norb, nelec[1], int(bit @ beta.astype(np.uint64)))] = c
    return civec


def dmrg_civec(fcidump: str, nelec: tuple[int, int], bond_dim: int) -> tuple[np.ndarray, float, float]:
    """(CI vector, energy in Ha, largest discarded weight of the last sweep) of the singlet DMRG ground state at ``bond_dim``."""
    import block2
    from pyblock2.driver.core import DMRGDriver, SymmetryTypes

    if nelec[0] != nelec[1]:
        raise ValueError(f'{fcidump}: the DMRG seniority weights target a singlet; got nelec={nelec}')
    (norb, _, _), ecore, h1e, eri = _integrals(fcidump)
    scratch = tempfile.mkdtemp(prefix='block2_seniority_')
    try:
        driver = DMRGDriver(scratch=scratch, symm_type=SymmetryTypes.SU2, n_threads=1)
        driver.initialize_system(n_sites=norb, n_elec=sum(nelec), spin=0, orb_sym=None)
        mpo = driver.get_qc_mpo(h1e=h1e, g2e=eri, ecore=0.0, iprint=0)
        block2.Random.rand_seed(SEED)
        ket = driver.get_random_mps(tag='KET', bond_dim=bond_dim, nroots=1)
        driver.dmrg(mpo, ket, n_sweeps=MAX_SWEEPS, bond_dims=[bond_dim] * MAX_SWEEPS, noises=_padded(NOISES, MAX_SWEEPS),
                    thrds=_padded(DAVIDSON_THRESHOLDS, MAX_SWEEPS), tol=ENERGY_TOL, iprint=0)
        discarded = float(driver._dmrg.discarded_weights[-1])
        norm2 = float(np.real(driver.expectation(ket, driver.get_identity_mpo(), ket)))
        energy = float(np.real(driver.expectation(ket, mpo, ket))) / norm2 + ecore
        driver.mps_change_to_sz(ket, 'SZ0', sz=0)
        sz_driver = DMRGDriver(scratch=scratch, symm_type=SymmetryTypes.SZ, n_threads=1)
        sz_driver.initialize_system(n_sites=norb, n_elec=sum(nelec), spin=0, orb_sym=None)
        dets, coefficients = sz_driver.get_csf_coefficients(sz_driver.load_mps('SZ0'), cutoff=CI_CUTOFF, fci_conv=True, iprint=0)
        civec = _to_civec(dets, coefficients, norb, nelec)
    finally:
        shutil.rmtree(scratch, ignore_errors=True)
    norm = float(np.sum(civec ** 2))
    if abs(norm - 1) > NORM_TOL:
        raise RuntimeError(f'{fcidump}: the DMRG vector expanded at bond dimension {bond_dim} has norm^2 {norm}')
    return civec / np.sqrt(norm), energy, discarded


def dmrg_weights(fcidump: str, nelec: tuple[int, int], bond_dim: int, cache_dir: str | Path) -> pd.DataFrame:
    """Seniority weights, energy and discarded weight of the DMRG ground state, cached by FCIDUMP hash, bond dimension and block2 version."""
    blob = (REPO_ROOT / fcidump).read_bytes()
    version = importlib.metadata.version('block2')
    settings = (bond_dim, SEED, version, CI_CUTOFF, MAX_SWEEPS, ENERGY_TOL, NOISES, DAVIDSON_THRESHOLDS)
    key = hashlib.sha256(blob + repr(settings).encode()).hexdigest()[:16]
    cache = Path(cache_dir) / f'{key}.npz'
    try:
        with np.load(cache, allow_pickle=False) as data:
            return pd.DataFrame(json.loads(str(data['table'])))
    except (OSError, ValueError, KeyError, EOFError, zipfile.BadZipFile):
        pass
    civec, energy, discarded = dmrg_civec(fcidump, nelec, bond_dim)
    (norb, _, _), *_ = _integrals(fcidump)
    table = sector_weights(civec, norb, nelec).assign(energy=energy, discarded_weight=discarded, bond_dimension=bond_dim,
                                                       block2=version, fcidump_sha256=hashlib.sha256(blob).hexdigest())
    _atomic_savez(cache, table=np.array(json.dumps(table.to_dict('list'))))
    return table
