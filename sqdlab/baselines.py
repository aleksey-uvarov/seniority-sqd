"""Cached HCI convergence curves using the existing PyCI benchmark implementation."""
from __future__ import annotations

import fcntl
import hashlib
import json
import os
import tempfile
from collections.abc import Mapping
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from .config import Study
from .layout import REPO_ROOT

HCI_COLUMNS = ['system', 'frame', 'seed', 'eps', 'dim', 'E', 'err']
CACHE_VERSION = 3


def seed_thresholds(settings: Mapping[str, Any], seed: str) -> list[float]:
    """The selection thresholds of ``seed``: ``[benchmark.hci] eps`` is one list for every seed, or a table of one list per seed (owner,
    2026-10-27: the Fe2S2 dense grid, whose thresholds are chosen per seed); empty for a seed the table leaves out."""
    eps = settings['eps']
    return list(eps.get(seed, [])) if isinstance(eps, Mapping) else list(eps)


def run_options(system: Any, settings: Mapping[str, Any], seed: str) -> dict[str, Any]:
    """The keyword arguments of one HCI run (experiments.fe2s2_hci_seed_comparison.run_pyci_hci) of ``system`` from ``seed``."""
    options = {'seed': seed, 'tol': settings.get('tol', 1e-9)}
    if system.af_blocks:
        options.update(fe1_orbs=system.af_blocks[0], fe2_orbs=system.af_blocks[1])
    return options


def cached_curve(path: Path, system: Any, settings: Mapping[str, Any], seed: str, cache: Path, *, singlet: bool = False) -> pd.DataFrame:
    """The HCI curve of one FCIDUMP and seed over every threshold, computed once per identity of the calculation; ``singlet``: with
    the singlet enforced at every iteration (experiments.fe2s2_hci_seed_comparison.grow_pyci_hci_singlet; its own identity, the
    other curves' keys unchanged)."""
    from experiments.fe2s2_hci_seed_comparison import grow_pyci_hci_singlet, run_pyci_hci
    identity = {'sha256': hashlib.sha256(path.read_bytes()).hexdigest(), 'nelec': system.nelec, 'eps': seed_thresholds(settings, seed), 'seed': seed,
                'blocks': system.af_blocks, 'tol': settings.get('tol', 1e-9), 'version': CACHE_VERSION, **({'spin': 'singlet'} if singlet else {})}
    target = cache / f'{hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()}.csv'
    with target.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if target.exists():
            return pd.read_csv(target)
        kwargs = run_options(system, settings, seed)
        parts = []
        for threshold in identity['eps']:
            part = (grow_pyci_hci_singlet(str(path), system.nelec, threshold, **kwargs)[0] if singlet else
                    run_pyci_hci(str(path), system.nelec, threshold, **kwargs)).rename(columns={'num_dets': 'num_sds'})
            part['eps'] = threshold
            part['iteration'] = range(len(part))
            parts.append(part)
        curve = pd.concat(parts, ignore_index=True)
        handle, temporary = tempfile.mkstemp(dir=cache, prefix='hci-', suffix='.tmp')
        try:
            with os.fdopen(handle, 'w') as stream:
                curve.to_csv(stream, index=False)
                stream.flush()
                os.fsync(stream.fileno())
            os.replace(temporary, target)
        finally:
            Path(temporary).unlink(missing_ok=True)
        return curve


def hci_state(path: Path, system: Any, settings: Mapping[str, Any], seed: str, eps: float) -> dict[str, Any]:
    """The converged state of one HCI run (cached_curve's calculation at one threshold, rerun keeping the state): its determinants as
    alpha and beta strings (PyCI's order), coefficients, energy and dimension."""
    from experiments.fe2s2_hci_seed_comparison import grow_pyci_hci
    trajectory, wfn, vector = grow_pyci_hci(str(path), system.nelec, eps, **run_options(system, settings, seed))
    dets = wfn.to_det_array()              # (n, 2, 1) uint64 (norb <= 64)
    return dict(alpha=dets[:, 0, 0], beta=dets[:, 1, 0], coefficients=np.asarray(vector), energy=float(trajectory.energy.iloc[-1]),
                dim=len(wfn))


def hci(study: Study, settings: Mapping[str, Any] | None, refs: Mapping[str, Any], output: str | Path, *, singlet: bool = False) -> pd.DataFrame:
    """The last point of every HCI curve (one per system, frame, seed and threshold) of the declared grid; the trajectories
    go to ``csv/hci_trajectories.csv``. ``singlet``: the same grid with the singlet enforced (cached_curve), its trajectories in
    ``csv/hci_singlet_trajectories.csv``."""
    trajectory_path = Path(output) / 'csv' / ('hci_singlet_trajectories.csv' if singlet else 'hci_trajectories.csv')
    trajectory_path.unlink(missing_ok=True)
    if not settings:
        return pd.DataFrame(columns=HCI_COLUMNS)
    seeds = settings.get('seeds', ['hf', 'af'])
    cache = Path(output) / 'cache' / 'hci'
    cache.mkdir(parents=True, exist_ok=True)
    curves, trajectories = [], []
    for name, system in study.systems.items():
        for frame in settings['frames']:
            if frame not in system.frames:
                continue
            path = REPO_ROOT / system.fcidump(frame)
            for seed in seeds:
                if seed not in ('hf', 'af'):
                    raise ValueError(f'Unknown HCI seed: {seed}')
                if seed == 'af' and (frame not in settings.get('af_valid_frames', []) or system.af_blocks is None):
                    continue
                if not seed_thresholds(settings, seed):
                    continue
                curve = cached_curve(path, system, settings, seed, cache, singlet=singlet).rename(columns={'num_sds': 'dim', 'energy': 'E'})
                curve = curve.assign(system=name, frame=frame, seed=seed)
                curve['err'] = (curve.E - refs[name].energy).abs()
                trajectories.append(curve)
                curves.append(curve.sort_values('iteration').groupby('eps', sort=False).tail(1))
    if trajectories:
        pd.concat(trajectories, ignore_index=True).to_csv(trajectory_path, index=False)
    return pd.concat(curves, ignore_index=True) if curves else pd.DataFrame(columns=HCI_COLUMNS)
