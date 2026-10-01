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

import pandas as pd

from .config import Study
from .layout import REPO_ROOT

HCI_COLUMNS = ['system', 'frame', 'seed', 'eps', 'dim', 'E', 'err']
CACHE_VERSION = 3


def cached_curve(path: Path, system: Any, settings: Mapping[str, Any], seed: str, cache: Path) -> pd.DataFrame:
    """The HCI curve of one FCIDUMP and seed over every threshold, computed once per identity of the calculation."""
    from experiments.fe2s2_hci_seed_comparison import run_pyci_hci
    blocks = system.af_blocks
    identity = {'sha256': hashlib.sha256(path.read_bytes()).hexdigest(), 'nelec': system.nelec, 'eps': settings['eps'], 'seed': seed,
                'blocks': blocks, 'tol': settings.get('tol', 1e-9), 'version': CACHE_VERSION}
    target = cache / f'{hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()}.csv'
    with target.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if target.exists():
            return pd.read_csv(target)
        kwargs = {'seed': seed, 'tol': identity['tol']}
        if blocks:
            kwargs.update(fe1_orbs=blocks[0], fe2_orbs=blocks[1])
        parts = []
        for threshold in settings['eps']:
            part = run_pyci_hci(str(path), system.nelec, threshold, **kwargs).rename(columns={'num_dets': 'num_sds'})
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


def hci(study: Study, settings: Mapping[str, Any] | None, refs: Mapping[str, Any], output: str | Path) -> pd.DataFrame:
    """The last point of every HCI curve (one per system, frame, seed and threshold) of the declared grid; the trajectories
    go to ``csv/hci_trajectories.csv``."""
    trajectory_path = Path(output) / 'csv' / 'hci_trajectories.csv'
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
                curve = cached_curve(path, system, settings, seed, cache).rename(columns={'num_sds': 'dim', 'energy': 'E'})
                curve = curve.assign(system=name, frame=frame, seed=seed)
                curve['err'] = (curve.E - refs[name].energy).abs()
                trajectories.append(curve)
                curves.append(curve.sort_values('iteration').groupby('eps', sort=False).tail(1))
    if trajectories:
        pd.concat(trajectories, ignore_index=True).to_csv(trajectory_path, index=False)
    return pd.concat(curves, ignore_index=True) if curves else pd.DataFrame(columns=HCI_COLUMNS)
