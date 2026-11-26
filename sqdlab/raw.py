"""The raw table of every experiment, ``raw/<experiment name>.csv``: the loader's rows before any filtering, with errors where attached.

An experiment with no rows yet has no file.
"""
from __future__ import annotations
from pathlib import Path
import pandas as pd


def write(runs: pd.DataFrame, samples: pd.DataFrame, ucj: pd.DataFrame, output_dir: str | Path) -> list[str]:
    """Write one CSV per experiment under ``<output_dir>/raw``; returns the experiment names written."""
    raw = Path(output_dir) / 'raw'
    raw.mkdir(parents=True, exist_ok=True)
    made = []
    qsense = pd.concat([runs, samples], ignore_index=True) if len(samples) else runs
    for name, group in (qsense.groupby('condition', sort=False) if len(qsense) else []):
        group.to_csv(raw / f'{name}.csv', index=False)
        made.append(name)
    for name, group in (ucj.groupby('source', sort=False) if len(ucj) else []):
        group.to_csv(raw / f'{name}.csv', index=False)
        made.append(name)
    return made
