"""The dimension at which every QSENSE, UCJ-SQD and HCI curve reaches chemical accuracy, interpolated log-log, never extrapolated.

Writes ``csv/dimension_at_accuracy.csv``; :func:`compare` also gives the QSENSE error at each HCI dimension."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from .benchmark import ucj_curve_name, ucj_role
from .config import Study
from .analysis import separating_knobs
from .plots import knobs_text, level_label, scorer_style
from .store import read
from .extension_points import ReportInputs, analysis_step


def positive(curve: pd.DataFrame) -> pd.DataFrame:
    """The points of a curve with a finite positive dimension and error."""
    return curve[(curve['dim'] > 0) & (curve.err > 0) & np.isfinite(curve['dim']) & np.isfinite(curve.err)]


def interpolate_error(curve: pd.DataFrame, dimension: float) -> float:
    """The error at ``dimension``, log-log interpolated; NaN outside the observed dimension range."""
    # Equal dimensions from distinct shot budgets retain the mean log error.
    good = positive(curve).assign(log_error=lambda c: np.log(c.err)).groupby('dim').log_error.mean().sort_index()
    if good.empty or dimension < good.index.min() or dimension > good.index.max():
        return np.nan
    return float(np.exp(np.interp(np.log(dimension), np.log(good.index), good.values)))


def accuracy_dimension(curve: pd.DataFrame, threshold: float) -> dict[str, float | str]:
    """The dimension at which a curve first reaches ``threshold`` (Ha): interpolated between bracketing points, or an upper bound."""
    good = positive(curve).sort_values('dim')
    below = good[good.err <= threshold]
    if below.empty:
        return dict(dimension=np.nan, status='not reached', lower=np.nan, upper=np.nan)
    upper = below.iloc[0]
    preceding = good[(good['dim'] < upper['dim']) & (good.err > threshold)]
    if preceding.empty:
        return dict(dimension=float(upper['dim']), status='upper bound at smallest observed dimension', lower=np.nan, upper=float(upper['dim']))
    lower = preceding.iloc[-1]
    fraction = (np.log(threshold) - np.log(lower.err)) / (np.log(upper.err) - np.log(lower.err))
    estimate = np.exp(np.log(lower['dim']) + fraction * (np.log(upper['dim']) - np.log(lower['dim'])))
    return dict(dimension=float(estimate), status='log-log interpolated first crossing', lower=float(lower['dim']), upper=float(upper['dim']))


LABELLED = ('system', 'scorer', 'rounds', 'angles', 'pp_rot')     # a QSENSE curve label states these (and its system is the table row's)


def distinguishing(curves: pd.DataFrame) -> list[str]:
    """The knobs, constant along each curve, that separate curves sharing a label (e.g. the sector-growth arms)."""
    return [c for c in separating_knobs(curves, list(LABELLED)) if curves.groupby('curve_id')[c].nunique(dropna=False).max() == 1]


def _qsense_label(first: pd.Series, extra: list[str]) -> str:
    """A QSENSE curve's label from its first point: scorer, rounds, angles, rotation and the ``extra`` knobs that tell it apart."""
    rounds = f", {level_label(first.rounds)} rounds" if pd.notna(first.rounds) else ''
    return f"{scorer_style(first.scorer)[0]}{rounds}, {first.angles}, {first.pp_rot}{knobs_text(first, extra, title=str)}"


def _ucj_label(first: pd.Series) -> str:
    """A UCJ-SQD curve's label from its first point: reps, pooled strings when pooled, and rotation."""
    pooled = ', strings pooled' if bool(first.get('pool_alpha_and_beta_strings', False)) else ''
    return f"UCJ reps={int(first.reps)}{pooled}, {first.pp_rot}"


def compare(study: Study, output: str | Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """(the dimension at chemical accuracy of every QSENSE, UCJ-SQD and HCI curve; each QSENSE curve against each HCI point at equal dimension)."""
    output = Path(output)
    q, u, h = read(output, 'cells'), ucj_role(read(output, 'ucj_variants'), 'declared_frame'), read(output, 'hci')
    hc = read(output, 'hci_trajectories')         # store.read: during the report and in a finished one
    hc = hc if len(hc) else h
    if len(u):
        u.insert(0, 'curve_id', ['ucj_' + ucj_curve_name(row) for _, row in u.iterrows()])     # pooled (U x U) and A x B: two curves
    curves = []
    extra = distinguishing(q) if len(q) else []
    for method, frame in [('QSENSE', q), ('UCJ', u)]:
        for cid, g in (frame.groupby('curve_id', sort=False) if len(frame) else []):
            first = g.iloc[0]
            label = _qsense_label(first, extra) if method == 'QSENSE' else _ucj_label(first)
            curves.append((dict(method=method, curve_id=cid, label=label, system=first.system, frame=first.frame),
                           g.rename(columns={'mean_dim': 'dim', 'geom_mean': 'err'})))
    for key, g in (hc.groupby(['system', 'frame', 'seed', 'eps'], sort=False) if len(hc) else []):
        identity = dict(zip(['system', 'frame', 'seed', 'eps'], key))
        curves.append((dict(method='HCI', curve_id=f'hci_{key[2]}_eps-{key[3]:g}', label=f'HCI {key[2].upper()}, eps={key[3]:g}', **identity), g))
    thresholds, matched = [], []
    for identity, curve in curves:
        thresholds.append({**identity, **accuracy_dimension(curve, study.chem_acc_ha)})
        if identity['method'] != 'QSENSE' or h.empty:
            continue
        for _, baseline in h[(h.system == identity['system']) & (h.frame == identity['frame'])].iterrows():
            error = interpolate_error(curve, baseline['dim'])
            matched.append({**identity, 'hci_seed': baseline.seed, 'hci_eps': baseline.eps, 'dimension': baseline['dim'],
                            'qsense_error_interpolated': error, 'hci_error': baseline.err,
                            'error_ratio_hci_over_qsense': baseline.err / error if error > 0 else np.nan})
    return pd.DataFrame(thresholds), pd.DataFrame(matched)


def run(study: Study, output: str | Path) -> pd.DataFrame:
    """Write csv/dimension_at_accuracy.csv, which the tables read, and return it."""
    threshold_table, _ = compare(study, output)
    threshold_table.to_csv(Path(output) / 'csv' / 'dimension_at_accuracy.csv', index=False)
    return threshold_table


@analysis_step(position=100)
def step_of_a_report(inputs: ReportInputs) -> None:
    """The dimension each method needs for an accuracy."""
    run(inputs.study, inputs.output)
