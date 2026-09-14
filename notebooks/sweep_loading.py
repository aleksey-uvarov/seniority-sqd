"""Shared loaders/aggregators for the Fe2S2 post-diagonalization-rotation notebooks.

These four helpers were copy-pasted across the `*_pp_rot` / comparison notebooks
(`_safe_gmean` in 12 of them, `_geom_sem_bars` in 10, `_load_rotation_sweep` in 6).
The bodies here are lifted verbatim from
`notebooks/fe2s2_CASSCF_ROHF_orbenes_pp_rot.ipynb` so anything importing them
reproduces that notebook's numbers exactly.

Only `fe2s2_CASSCF_EN_orbenes_pp_rot.ipynb` imports this module today. The other
notebooks still carry their own inline copies deliberately: they are frozen
provenance for finished analyses, and rewiring them risks moving published
figures for no analytical gain. Point new notebooks here.
"""

import json

import numpy as np
import pandas as pd
from scipy.stats import gmean as _scipy_gmean

from experiments.analyze_param_sweep_results import (
    read_jsonl_into_df, find_result_jsonl_files,
)

__all__ = ["load_rotation_sweep", "senset_label", "safe_gmean", "geom_sem_bars"]


def load_rotation_sweep(base_dir):
    """Like read_jsonl_into_df, but also pulls rotation_info.E_after (main.py's
    post-rotation energy) -- read_jsonl_into_df doesn't flatten it since it's a
    sibling of 'config' in each JSONL record, not part of it."""
    dfs = []
    for f in find_result_jsonl_files(base_dir):
        d = read_jsonl_into_df(f)
        with open(f) as fh:
            d["rotation_info"] = [json.loads(line).get("rotation_info") for line in fh if line.strip()]
        d["_jsonl_path"] = str(f)
        dfs.append(d)
    return pd.concat(dfs, ignore_index=True)


def senset_label(seniorities):
    '''"full (0-10)" for the untruncated all_sectors branch, else e.g. "8-10".'''
    if isinstance(seniorities, (list, tuple)) and len(seniorities) > 0:
        return "-".join(str(int(s)) for s in sorted(seniorities))
    return "full (0-10)"


def safe_gmean(s):
    v = s[s > 0].values
    return float(_scipy_gmean(v)) if len(v) else np.nan


def geom_sem_bars(s):
    '''Asymmetric geometric-SEM error bars: (lower_bar, upper_bar) around the geometric mean.'''
    v = s[s > 0].values
    if len(v) < 2:
        return 0.0, 0.0
    log_v = np.log(v)
    sem_log = log_v.std(ddof=1) / np.sqrt(len(log_v))
    gm = np.exp(log_v.mean())
    return gm - np.exp(log_v.mean() - sem_log), np.exp(log_v.mean() + sem_log) - gm
