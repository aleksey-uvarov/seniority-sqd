"""Reference energies, frame identity and the frame-consistency check.

A frame is one set of integrals; the FCIDUMP files it lists must hold the same integrals
(``INTEGRAL_AGREEMENT``), and :class:`FrameResolver` maps any FCIDUMP to its frame by its
integrals, not its path. Every frame of a system is a unitary orbital rotation of the same
active-space Hamiltonian, so all frames must share the FCI ground-state energy. The benchmark
compares methods run in different frames (e.g. QSENSE in a seniority-rotated basis vs
UCJ in the canonical one); that comparison is only meaningful if this holds, so a
disagreement above ``FRAME_AGREEMENT_HA`` is an error, not a warning.

The energy is PyCI's exact sparse solve (the manuscript's reference method). Its
eigenvector is mapped into PySCF's CI layout to measure <S^2>; the PySCF energy of the
mapped vector must reproduce the eigenvalue, which also validates the mapping. Each FCIDUMP
is read once into a private snapshot, hashed, and solved from that snapshot, so the cached
energy always belongs to the hashed bytes.
"""
from __future__ import annotations

import hashlib
import json
import os
import tempfile
import time
import zipfile
from collections.abc import Mapping
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Literal

import numpy as np
import pandas as pd

from .config import Study, System
from .layout import REPO_ROOT, display_path, fci_cache_dir, repo_relative

# Files of one frame agree to ~1e-6 (Fe2S2 CASSCF dumps: 9.7e-7 in H1, 3.4e-6 in ECORE, from
# slightly different CASSCF convergence; FCI equal to 2e-10); distinct frames differ by >= 0.24.
INTEGRAL_AGREEMENT = 1e-5
FRAME_AGREEMENT_HA = 1e-8
MAPPING_AGREEMENT_HA = 1e-9
SPIN_TOL = 1e-6
PYCI_TOL = 1e-15
DEFAULT_SOLVER_TOL_HA = 1e-8       # main.py's eigensolver tolerance when a run records none (--eigensolver-tol)
SOLVER_TAG = f"pyci-exact/tol{PYCI_TOL:g}/v4"
# PyCI builds the whole sparse Hamiltonian: fine up to ~1e6 determinants, but (10e,14o) N2 (4,008,004) needed over 100 GB and was killed. Above this
# size the ground state comes from PySCF's matrix-free direct_spin1 (4,008,004 determinants: 25 s, 1 GB), which also returns the CI vector in PySCF's layout.
MATRIX_FREE_MIN_DETS = 1_000_000
PYSCF_TOL = 1e-12
MATRIX_FREE_TAG = f"pyscf-direct_spin1/tol{PYSCF_TOL:g}/v2"     # v2: convergence checked; a v1 cache could hold an unconverged energy
SOLVER_TAGS = (SOLVER_TAG, MATRIX_FREE_TAG)


class ReferenceEnergyError(RuntimeError):
    """Reference energy cannot be established (spin mismatch, frame disagreement, bad FCIDUMP)."""


@dataclass(frozen=True)
class FciResult:
    energy: float
    s2: float
    sha256: str
    cache_path: Path

    def civec(self) -> np.ndarray:
        """Ground-state CI vector in PySCF (alpha-string, beta-string) layout."""
        meta, civec = _read_cache(self.cache_path)
        if meta is None or meta["sha256"] != self.sha256 or meta["solver"] not in SOLVER_TAGS:
            raise ReferenceEnergyError(f"{self.cache_path} no longer holds this solve; recompute the reference")
        return civec


@dataclass(frozen=True)
class SystemReference:
    system: str
    energy: float
    source: Literal["fci", "external"]
    frames: Mapping[str, FciResult]    # empty for external references

    @property
    def spread(self) -> float:
        energies = [r.energy for r in self.frames.values()]
        return max(energies) - min(energies) if energies else 0.0


def _solve(path: Path, nelec: tuple[int, int], spin: int) -> tuple[float, float, np.ndarray, str]:
    """``(energy, <S^2>, CI vector in PySCF layout, solver tag)`` of the FCIDUMP's ground state."""
    from math import comb
    from pyscf import fci
    from pyscf.fci import cistring
    from pyscf.tools import fcidump
    try:
        data = fcidump.read(str(path), verbose=False)
        norb = int(data["NORB"])
        _ = data["H1"], data["H2"], data["ECORE"]
    except (KeyError, ValueError, IndexError) as exc:
        raise ReferenceEnergyError(f"{path}: unreadable or truncated FCIDUMP ({exc!r})") from exc
    if int(data["NELEC"]) != sum(nelec) or int(data.get("MS2", 0)) != nelec[0] - nelec[1]:
        raise ReferenceEnergyError(f"{path}: NELEC/MS2 = {data['NELEC']}/{data.get('MS2', 0)} "
                                   f"do not match the system's nelec={nelec}")
    if comb(norb, nelec[0]) * comb(norb, nelec[1]) > MATRIX_FREE_MIN_DETS:
        from pyscf import ao2mo
        solver = fci.direct_spin1.FCI()
        energy, civec = solver.kernel(np.asarray(data["H1"]), ao2mo.restore(1, data["H2"], norb), norb, nelec, tol=PYSCF_TOL, max_cycle=500)
        if not solver.converged:          # an unconverged Davidson energy lies above the ground state and would understate every error
            raise ReferenceEnergyError(f"{path}: PySCF direct CI did not converge to tol {PYSCF_TOL:g} in 500 cycles")
        energy, tag = float(energy) + data["ECORE"], MATRIX_FREE_TAG
    else:
        try:
            import pyci
        except ImportError as exc:
            raise ReferenceEnergyError("PyCI is required for reference energies (see env/README.md; "
                                       "`uv sync` uninstalls it on macOS)") from exc
        ham = pyci.hamiltonian(str(path))
        wfn = pyci.fullci_wfn(ham.nbasis, *nelec)
        wfn.add_all_dets()
        energies, vectors = pyci.sparse_op(ham, wfn).solve(n=1, tol=PYCI_TOL)
        energy, tag = float(energies[0]), SOLVER_TAG

        dets = wfn.to_det_array()                     # (ndet, 2, nword) alpha/beta bit strings
        if dets.shape[2] != 1:
            raise ReferenceEnergyError(f"{path}: more than 64 orbitals is not supported")
        civec = np.zeros((cistring.num_strings(norb, nelec[0]), cistring.num_strings(norb, nelec[1])))
        civec[cistring.strs2addr(norb, nelec[0], dets[:, 0, 0].astype(np.int64)),
              cistring.strs2addr(norb, nelec[1], dets[:, 1, 0].astype(np.int64))] = vectors[0]
        remapped = fci.direct_spin1.energy(data["H1"], data["H2"], civec, norb, nelec) + data["ECORE"]
        if abs(remapped - energy) > MAPPING_AGREEMENT_HA:
            raise ReferenceEnergyError(f"{path}: PySCF energy of the mapped PyCI vector ({remapped:.12f}) "
                                       f"differs from the eigenvalue ({energy:.12f}); determinant layout mismatch")
    s2, _ = fci.spin_op.spin_square(civec, norb, nelec)
    if abs(s2 - spin * (spin + 1)) > SPIN_TOL:
        raise ReferenceEnergyError(f"{path}: FCI ground state has <S^2>={s2:.6g} but the system declares "
                                   f"S={spin}; the declared spin is not the ground state's")
    return energy, float(s2), civec, tag


def _atomic_savez(target: Path, **arrays: np.ndarray) -> None:
    """Write-then-rename, fsync-ed; the temp file is created with mode 0o666 so the process
    umask gives it the permissions a plain ``open`` would (no process-wide umask change)."""
    target.parent.mkdir(parents=True, exist_ok=True)
    tmp = target.with_name(f".{target.name}.{os.getpid()}.{time.time_ns()}.tmp")
    fd = os.open(tmp, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o666)
    try:
        with os.fdopen(fd, "wb") as fh:
            np.savez(fh, **arrays)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp, target)
        dir_fd = os.open(target.parent, os.O_RDONLY)
        try:
            os.fsync(dir_fd)
        finally:
            os.close(dir_fd)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise


def _read_cache(path: Path) -> tuple[dict | None, np.ndarray | None]:
    """(meta, civec) of a cache file; (None, None) if it is missing, truncated or foreign."""
    try:
        with np.load(path, allow_pickle=False) as data:
            return json.loads(str(data["meta"])), data["civec"]
    except (OSError, EOFError, KeyError, ValueError, zipfile.BadZipFile):
        return None, None


def fci_reference(path: str | Path, nelec: tuple[int, int], spin: int, cache_dir: Path) -> FciResult:
    source = REPO_ROOT / path
    blob = source.read_bytes()
    sha = hashlib.sha256(blob).hexdigest()
    cache_path = cache_dir / f"{sha[:16]}_{nelec[0]}_{nelec[1]}_S{spin}.npz"
    meta, _ = _read_cache(cache_path)
    if meta is not None and meta.get("solver") in SOLVER_TAGS and meta.get("sha256") == sha:
        return FciResult(meta["energy"], meta["s2"], sha, cache_path)
    with tempfile.TemporaryDirectory() as scratch:
        snapshot = Path(scratch) / source.name
        snapshot.write_bytes(blob)
        energy, s2, civec, tag = _solve(snapshot, nelec, spin)
    meta = {"energy": energy, "s2": s2, "sha256": sha, "solver": tag, "fcidump": display_path(source)}
    _atomic_savez(cache_path, civec=civec, meta=np.array(json.dumps(meta)))
    return FciResult(energy, s2, sha, cache_path)


@lru_cache(maxsize=None)
def _integrals(path: str) -> tuple[tuple[int, int, int], float, np.ndarray, np.ndarray]:
    """((NORB, NELEC, MS2), ECORE, H1, H2 unpacked to 4 indices) of a repo-relative FCIDUMP."""
    from pyscf import ao2mo
    from pyscf.tools import fcidump

    try:
        data = fcidump.read(str(REPO_ROOT / path), verbose=False)
        norb = int(data["NORB"])
        header = (norb, int(data["NELEC"]), int(data.get("MS2", 0)))
        return header, float(data["ECORE"]), np.asarray(data["H1"]), ao2mo.restore(1, data["H2"], norb)
    except (KeyError, ValueError, IndexError) as exc:
        raise ReferenceEnergyError(f"{path}: unreadable or truncated FCIDUMP ({exc!r})") from exc


def integral_difference(a: str, b: str) -> float:
    """Largest absolute difference between two FCIDUMPs' integrals (inf if the spaces differ)."""
    (ha, ea, h1a, h2a), (hb, eb, h1b, h2b) = _integrals(a), _integrals(b)
    if ha != hb:
        return float("inf")
    return float(max(abs(ea - eb), np.abs(h1a - h1b).max(), np.abs(h2a - h2b).max()))


def check_frame_files(system: System) -> None:
    """Every file of a frame must hold the frame's integrals."""
    for frame, paths in system.frames.items():
        for path in paths[1:]:
            diff = integral_difference(paths[0], path)
            if diff > INTEGRAL_AGREEMENT:
                raise ReferenceEnergyError(f"system {system.name}, frame {frame}: {path} differs from {paths[0]} "
                                           f"by {diff:.2e} in its integrals; it is another frame")


def duplicate_frames(system: System) -> list[tuple[str, str]]:
    """Pairs of distinct frames holding the same integrals (they should be one frame)."""
    names = list(system.frames)
    return [(a, b) for i, a in enumerate(names) for b in names[i + 1:]
            if integral_difference(system.fcidump(a), system.fcidump(b)) <= INTEGRAL_AGREEMENT]


class FrameResolver:
    """(system, frame) of an FCIDUMP path: the frame listing it, else the frame whose
    integrals it holds; None for a missing file or one matching no frame."""

    def __init__(self, study: Study) -> None:
        self.study = study
        self.known: dict[str, tuple[str, str] | None] = dict(study.frame_index())

    def __call__(self, path: str) -> tuple[str, str] | None:
        path = repo_relative(path)
        if path not in self.known:
            self.known[path] = self._match(path)
        return self.known[path]

    def _match(self, path: str) -> tuple[str, str] | None:
        if not (REPO_ROOT / path).is_file():
            return None
        try:
            matches = [(system.name, frame) for system in self.study.systems.values() for frame in system.frames
                       if integral_difference(system.fcidump(frame), path) <= INTEGRAL_AGREEMENT]
        except ReferenceEnergyError:
            return None
        return matches[0] if len(matches) == 1 else None


def system_reference(system: System, cache_dir: Path) -> SystemReference:
    if system.reference_energy is not None:
        return SystemReference(system.name, float(system.reference_energy), "external", {})
    check_frame_files(system)
    frames = {frame: fci_reference(system.fcidump(frame), system.nelec, system.spin, cache_dir)
              for frame in system.frames}
    ref = SystemReference(system.name, next(iter(frames.values())).energy, "fci", frames)
    if ref.spread > FRAME_AGREEMENT_HA:
        listing = ", ".join(f"{f}={r.energy:.10f}" for f, r in frames.items())
        raise ReferenceEnergyError(f"system {system.name}: frames disagree by {ref.spread:.2e} Ha "
                                   f"({listing}); they are not the same Hamiltonian")
    return ref


def study_references(study: Study) -> dict[str, SystemReference]:
    cache_dir = fci_cache_dir(study.output_dir)
    return {name: system_reference(system, cache_dir) for name, system in study.systems.items()}


def attach_errors(runs: pd.DataFrame, refs: Mapping[str, SystemReference], energy: str = "after") -> pd.DataFrame:
    """Add ``E_ref``, signed ``dE_<x> = E_<x> - E_ref`` and ``err_<x> = |dE_<x>|`` (Ha), and
    ``dE`` and ``err``: the signed deviation and the error of the reported energy, the ``_after`` one where a
    post-sampling rotation ran (``pp_rot != "none"``), else the ``_before`` one. Errors are clamped at ``err_floor``, the run's eigensolver
    tolerance (``tol``; main.py's default 1e-8 Ha where none is recorded): below it the digits are solver noise. With ``energy="before"`` every run reports its
    ``_before`` energy: the unrotated energy that each rotated run records. Every analysis reads them.

    A variational energy below the reference (``dE < 0``) signals a Hamiltonian or frame
    mis-assignment; :func:`variational_violations` lists them.
    """
    if energy not in ("after", "before"):
        raise ValueError(f"energy must be 'after' or 'before', not {energy!r}")
    out = runs.copy()
    out["energy_reported"] = energy
    out["E_ref"] = out["system"].map({name: ref.energy for name, ref in refs.items()})
    missing = out.loc[out["E_ref"].isna(), "system"].unique()
    if len(missing):
        raise ReferenceEnergyError(f"no reference energy for system(s) {sorted(missing)}")
    # significant figures: an energy is known to the eigensolver tolerance, so an error below it is the tolerance (the floor), not a number
    out["err_floor"] = pd.to_numeric(out["tol"]).fillna(DEFAULT_SOLVER_TOL_HA) if "tol" in out else DEFAULT_SOLVER_TOL_HA
    for col in ("E_before", "E_after"):
        if col in out:
            suffix = col.removeprefix("E_")
            out[f"dE_{suffix}"] = out[col] - out["E_ref"]
            out[f"err_{suffix}"] = out[f"dE_{suffix}"].abs().clip(lower=out["err_floor"])
    if {"pp_rot", "dE_before", "dE_after"} <= set(out):
        out["dE"] = out["dE_before"].where((out["pp_rot"] == "none") | (energy == "before"), out["dE_after"])
        out["err"] = out["dE"].abs().clip(lower=out["err_floor"])
    return out


def variational_violations(runs: pd.DataFrame, tol: float = 1e-9) -> pd.DataFrame:
    """Rows whose energy lies below the reference by more than ``tol`` Ha."""
    cols = [c for c in ("dE_before", "dE_after") if c in runs]
    return runs[(runs[cols] < -tol).any(axis=1)] if cols else runs.iloc[0:0]
