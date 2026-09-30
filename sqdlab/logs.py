"""Orbital-rotation optimization logs of the declared frames, for the rotation table.

A frame FCIDUMP written by the seniority-commutator rotation (``..._rotated_FCIDUMP``) has a sibling
``..._result.json`` written by the optimizer for its last attempt. Chains of attempts (chained L-BFGS-B invocations)
leave one such file per attempt; only the last is kept next to the frame, so chain totals are not recoverable.
"""
from __future__ import annotations
import json
import numpy as np
import pandas as pd
from .config import Study
from .layout import REPO_ROOT

COLUMNS = ['system', 'frame', 'reference', 'bond_dim', 'multiply_bond_dim', 'cost_function', 'iterations', 'function_evaluations',
           'F_before', 'F_after', 'F_change_percent', 'converged', 'hours']


def rotation_logs(study: Study) -> pd.DataFrame:
    rows = []
    for system in study.systems.values():
        for frame, paths in system.frames.items():
            for path in paths:
                if not path.endswith('_rotated_FCIDUMP'):
                    continue
                result = REPO_ROOT / (path.removesuffix('_rotated_FCIDUMP') + '_result.json')
                if not result.exists():
                    continue
                r = json.loads(result.read_text())
                before, after = r.get('cost_before'), r.get('cost_after')
                rows.append({'system': system.name, 'frame': frame, 'reference': r.get('reference'), 'bond_dim': r.get('bond_dim'),
                             'multiply_bond_dim': r.get('multiply_bond_dim'), 'cost_function': r.get('cost_function'),
                             'iterations': r.get('nit'), 'function_evaluations': r.get('nfev'), 'F_before': before, 'F_after': after,
                             'F_change_percent': 100 * (after - before) / before if before and after is not None else np.nan, 'converged': r.get('converged'),
                             'hours': r['elapsed'] / 3600 if r.get('elapsed') is not None else np.nan})
    return pd.DataFrame(rows, columns=COLUMNS)
