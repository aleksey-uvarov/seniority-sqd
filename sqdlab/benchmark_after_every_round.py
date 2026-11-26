"""The benchmark figure with a QSENSE point after every round (owner, 2026-11-25: "generate another cleaner benchmark plot with just the
largest and smallest value of b, only the most insightful value of epsilon2 ... I also think I want to draw a datapoint after each round";
"point per round, no epsilon1 (just use the smallest epsilon) and also only show PT scorer").

A study declares each such figure in ``[[rounds_decided_during_the_run.benchmark_after_every_round]]`` (off unless declared): ``name``,
``title``, ``design``, ``held`` (one level, declared or extension, for every factor of the design but its b) and ``b_levels`` (the b levels
drawn, a curve each):

    name = "highest_scored_exact_pt_admission_1e_2_ha"
    design = "highest_scored_state_gets_b"
    held = { allocation_scorer = "en_noamp", energy_lowering_threshold = 1e-12, admission_threshold = 0.0001 }
    b_levels = [100, 100000]

Per run of the setting (one per system, seed and b, from both run tables of the grid) and round, from the report's round tables
(csv/round_metrics.csv, round_runs.csv, round_run_links.csv): the error of the round's solve, |E0 - E_ref| before the orbital rotation (which
runs once, at the end of a run), floored at the run's eigensolver tolerance as every error of the report (sqdlab.references.attach_errors);
the diagonalized dimension after the round (its cumulative unique determinants) and the shots so far. Per system, b and round, over the
seeds: the figure mean of the error with its one-SD bar and the arithmetic means of the dimension and the shots with their SDs, a seed
whose run has ended keeping the values of its last round (the smallest epsilon_1 gives the longest runs; a larger epsilon_1 stops the same
run earlier). The end of each curve after the orbital rotation comes from the run tables. Nothing is written: the figures compute these from
the csv files of the report (sqdlab.figures), so a figures-only redraw draws them.
"""
from __future__ import annotations

from collections.abc import Mapping
from typing import Any

import numpy as np
import pandas as pd

from .references import DEFAULT_SOLVER_TOL_HA
from .stats import figure_error_mean

ROUND_COLUMNS = ['system', 'seed', 'b', 'run', 'round', 'error_before_rotation', 'dimension', 'shots_so_far']
MEAN_COLUMNS = ['system', 'b', 'round', 'seeds', 'running', 'error_mean', 'error_low', 'error_high', 'dimension', 'dimension_sd',
                'shots_so_far', 'shots_so_far_sd']


def blocks(study: Any) -> list[Mapping[str, Any]]:
    """The declared figures (``[[rounds_decided_during_the_run.benchmark_after_every_round]]``), none when absent."""
    return list(study.sections.get('rounds_decided_during_the_run', {}).get('benchmark_after_every_round', []))


def held_levels(block: Mapping[str, Any], study: Any) -> dict[str, Any]:
    """The block's held levels by what they are: ``scorer``, ``epsilon_1_ha`` and ``epsilon_2_ha2`` (None where its design does not vary
    it), as the every-setting table names them."""
    from .rounds_decided_during_the_run import EPSILON_1, factors
    declared = factors(study)
    by_column = {declared[name]['column']: level for name, level in block['held'].items()}
    return {'scorer': by_column.get('scorer'), 'epsilon_1_ha': by_column.get(EPSILON_1), 'epsilon_2_ha2': by_column.get('sector_admission_threshold')}


def selected_runs(runs: pd.DataFrame, block: Mapping[str, Any], study: Any) -> pd.DataFrame:
    """The runs of the block (``runs``: both run tables of the grid): its design's runs with every held factor at its level and b at one of
    ``b_levels``, with the run's b in column ``b``."""
    from .rounds_decided_during_the_run import designs, is_level, shots_factor
    design = next(d for d in designs(study) if d['name'] == block['design'])
    b = shots_factor(design, study)
    rows = runs[runs['design'] == block['design']] if len(runs) else runs
    for factor, level in block['held'].items():
        rows = rows[is_level(rows[factor], level)]
    rows = rows[np.logical_or.reduce([is_level(rows[b], level) for level in block['b_levels']])] if len(rows) else rows
    return rows.assign(b=pd.to_numeric(rows[b]).astype(float))


def round_values(chosen: pd.DataFrame, links: pd.DataFrame, round_runs: pd.DataFrame, metrics: pd.DataFrame) -> pd.DataFrame:
    """Per run of ``chosen`` (:func:`selected_runs`) and round of its round table: ROUND_COLUMNS. A run without a round history is an error."""
    runs = chosen.merge(links[['jsonl', 'line', 'run']], on=['jsonl', 'line'], how='left', validate='one_to_one')
    if runs['run'].isna().any():
        raise ValueError(f'{int(runs["run"].isna().sum())} runs without a round history (csv/round_run_links.csv)')
    runs = runs.merge(round_runs[['run', 'E_ref', 'tol']], on='run', how='left', validate='one_to_one')
    rounds = metrics[metrics['run'].isin(runs['run'])][['run', 'round', 'E0', 'cumulative_unique_dets', 'shots_cumulative']]
    rounds = rounds.merge(runs[['run', 'system', 'seed', 'b', 'E_ref', 'tol']], on='run', how='left', validate='many_to_one')
    floor = pd.to_numeric(rounds['tol']).fillna(DEFAULT_SOLVER_TOL_HA)
    rounds = rounds.assign(error_before_rotation=(rounds['E0'] - rounds['E_ref']).abs().clip(lower=floor),
                           dimension=rounds['cumulative_unique_dets'].astype(float), shots_so_far=rounds['shots_cumulative'].astype(float))
    return rounds[ROUND_COLUMNS].sort_values(['system', 'b', 'seed', 'round'], ignore_index=True)


def round_means(values: pd.DataFrame) -> pd.DataFrame:
    """Per system, b and round 1..R (R: the last round of any of its seeds), over every seed: MEAN_COLUMNS, a seed whose run has ended
    keeping its last round's values; ``running``: the seeds whose runs reached the round."""
    rows = []
    for (system, b), g in values.groupby(['system', 'b'], sort=False):
        last = g.groupby('run')['round'].max()
        table = g.set_index(['run', 'round'])
        for number in range(1, int(last.max()) + 1):
            at = table.loc[[(run, min(number, int(end))) for run, end in last.items()]]
            error = figure_error_mean(at['error_before_rotation'].to_numpy(float))
            rows.append({'system': system, 'b': b, 'round': number, 'seeds': len(last), 'running': int((last >= number).sum()),
                         'error_mean': error['error_mean'], 'error_low': error['error_low'], 'error_high': error['error_high'],
                         'dimension': float(at['dimension'].mean()), 'dimension_sd': float(at['dimension'].std(ddof=1)),
                         'shots_so_far': float(at['shots_so_far'].mean()), 'shots_so_far_sd': float(at['shots_so_far'].std(ddof=1))})
    return pd.DataFrame(rows, columns=MEAN_COLUMNS)


def end_points(chosen: pd.DataFrame) -> pd.DataFrame:
    """Per system and b, from the run tables over the seeds: the figure mean of the error after the orbital rotation (``error_after``, with
    its one-SD bar) and before it (``error_before``), the means of the dimension and the shots used, and the rounds each seed ran (``rounds``,
    sorted)."""
    rows = []
    for (system, b), g in chosen.groupby(['system', 'b'], sort=False):
        after, before = figure_error_mean(g['err_after'].to_numpy(float)), figure_error_mean(g['err_before'].to_numpy(float))
        rows.append({'system': system, 'b': b, 'seeds': g['seed'].nunique(), 'error_after': after['error_mean'], 'error_after_low': after['error_low'],
                     'error_after_high': after['error_high'], 'error_before': before['error_mean'], 'dimension': float(g['dim'].mean()),
                     'dimension_sd': float(g['dim'].std(ddof=1)), 'shots_used': float(g['shots_used'].mean()),
                     'shots_used_sd': float(g['shots_used'].std(ddof=1)), 'rounds': sorted(int(r) for r in g['rounds_used'])})
    return pd.DataFrame(rows)


def end_checks(means: pd.DataFrame, ends: pd.DataFrame, every_setting: pd.DataFrame | None = None,
               setting: Mapping[str, float] | None = None) -> pd.DataFrame:
    """Per system and b: the relative differences between the last round's point of the curve and the run tables' end of the runs (error
    before rotation, dimension, shots), and, with the every-setting table (csv/factorial_every_setting.csv) and the block's ``setting`` (its
    ``scorer``, ``epsilon_1_ha`` and ``epsilon_2_ha2``), between the after-rotation end and that table's error after rotation."""
    last = means.sort_values('round').groupby(['system', 'b'], sort=False).tail(1)
    rows = []
    for _, end in ends.iterrows():
        point = last[(last.system.astype(str) == str(end.system)) & np.isclose(last.b, end.b)].iloc[0]
        row = {'system': end.system, 'b': end.b, 'last_round': int(point['round']),
               'error_before_rotation': abs(point.error_mean / end.error_before - 1), 'dimension': abs(point.dimension / end.dimension - 1),
               'shots': abs(point.shots_so_far / end.shots_used - 1)}
        if every_setting is not None and setting is not None and len(every_setting):
            table = every_setting[(every_setting.system.astype(str) == str(end.system)) & np.isclose(every_setting.b.astype(float), end.b)
                                  & (every_setting.scorer == setting['scorer']) & np.isclose(every_setting.epsilon_1_ha.astype(float), setting['epsilon_1_ha'])
                                  & np.isclose(every_setting.epsilon_2_ha2.astype(float), setting['epsilon_2_ha2'])]
            row['error_after_rotation'] = abs(end.error_after / float(table.error_after_rotation.iloc[0]) - 1) if len(table) == 1 else np.nan
        rows.append(row)
    return pd.DataFrame(rows)
