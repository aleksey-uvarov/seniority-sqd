"""The benchmark figure with a QSENSE point after every round: what it draws, per run, round and setting, from the report's tables.
Nothing is written: the figures compute these from the report's csv files, so a figures-only redraw draws them."""
from __future__ import annotations

from collections.abc import Mapping
from typing import Any

import numpy as np
import pandas as pd

from .analysis import is_level
from .config import Study
from .references import DEFAULT_SOLVER_TOL_HA
from .rounds_decided_during_the_run import EPSILON_1, designs, factors, shots_factor
from .stats import figure_error_mean

ROUND_COLUMNS = ['system', 'seed', 'b', 'run', 'round', 'error_before_rotation', 'dimension', 'shots_so_far']
MEAN_COLUMNS = ['system', 'b', 'round', 'seeds', 'running', 'error_mean', 'error_low', 'error_high', 'dimension', 'dimension_sd',
                'shots_so_far', 'shots_so_far_sd']


def blocks(study: Study) -> list[Mapping[str, Any]]:
    """The declared figures, none when absent: ``name``, ``title``, ``design``, ``held`` (a level per factor but b) and ``b_levels``."""
    return list(study.sections.get('rounds_decided_during_the_run', {}).get('benchmark_after_every_round', []))


def policy_blocks(study: Study) -> list[Mapping[str, Any]]:
    """The declared policy figures after every round, none when absent: ``name``, ``title``, ``arms`` (label, design, held: a level per
    factor of the design) and ``benchmark_curves``. A caption variant drops the arms marked ``left_out_when_fixed_conditions_in_caption``;
    a kept arm's ``note`` joins the block's notes."""
    blocks = []
    for block in study.sections.get('rounds_decided_during_the_run', {}).get('policies_after_every_round', []):
        arms = [arm for arm in block['arms']
                if not (study.fixed_conditions_in_caption and arm.get('left_out_when_fixed_conditions_in_caption', False))]
        notes = [*block.get('notes', ()), *(arm['note'] for arm in arms if 'note' in arm)]
        blocks.append({**block, 'arms': arms, **({'notes': notes} if notes else {})})
    return blocks


def arm_runs(runs: pd.DataFrame, arm: Mapping[str, Any], study: Study, data: pd.DataFrame | None = None) -> pd.DataFrame:
    """The runs of one arm: a grid design at the held level of every factor (``runs``: both run tables), or any declared experiment (or a list of them) at
    the given run-column values (``experiment`` and ``knobs``, read from ``data``, every run of the study): the ablation arms to come."""
    if 'experiment' in arm:
        named = [arm['experiment']] if isinstance(arm['experiment'], str) else arm['experiment']      # one experiment, or several joined (an arm's runs in two folders)
        rows = data[data['condition'].isin([study.experiment(n).name for n in named])] if data is not None and len(data) else pd.DataFrame()
        for column, value in arm.get('knobs', {}).items() if len(rows) else ():      # an experiment without runs here: an empty arm, skipped
            rows = rows[is_level(rows[column], value) if isinstance(value, (int, float)) and not isinstance(value, bool) else rows[column] == value]
        return rows
    rows = runs[runs['design'] == arm['design']] if len(runs) else runs
    for factor, level in arm['held'].items():
        rows = rows[is_level(rows[factor], level)]
    return rows


def held_levels(block: Mapping[str, Any], study: Study) -> dict[str, Any]:
    """The block's held ``scorer``, ``epsilon_1_ha`` and ``epsilon_2_ha2`` as the every-setting table names them; None where not varied."""
    declared = factors(study)
    by_column = {declared[name]['column']: level for name, level in block['held'].items()}
    return {'scorer': by_column.get('scorer'), 'epsilon_1_ha': by_column.get(EPSILON_1),
            'epsilon_2_ha2': by_column.get('sector_admission_threshold')}


def selected_runs(runs: pd.DataFrame, block: Mapping[str, Any], study: Study) -> pd.DataFrame:
    """The block's runs, held factors at their levels and b at one of ``b_levels``, b in column ``b``. ``runs``: both run tables."""
    design = next(d for d in designs(study) if d['name'] == block['design'])
    b = shots_factor(design, study)
    rows = runs[runs['design'] == block['design']] if len(runs) else runs
    for factor, level in block['held'].items():
        rows = rows[is_level(rows[factor], level)]
    rows = rows[np.logical_or.reduce([is_level(rows[b], level) for level in block['b_levels']])] if len(rows) else rows
    return rows.assign(b=pd.to_numeric(rows[b]).astype(float))


def round_values(chosen: pd.DataFrame, links: pd.DataFrame, round_runs: pd.DataFrame, metrics: pd.DataFrame) -> pd.DataFrame:
    """ROUND_COLUMNS per run of ``chosen`` and round; the error is |E0 - E_ref| before rotation (Ha), floored at the run's solver tolerance."""
    chosen = chosen.drop(columns=['E_ref', 'tol'], errors='ignore')      # an experiment arm's rows carry them; the round tables' win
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
    """MEAN_COLUMNS per system, b and round over every seed, an ended run keeping its last round; ``running``: the seeds still running."""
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


def fixed_budget_means(rows: pd.DataFrame, key: float) -> pd.DataFrame:
    """MEAN_COLUMNS of a run at a fixed total of shots (no rounds), per system: one point per shot budget N, numbered 1, 2, ... in the
    order of N, so it draws like a curve through rounds. ``shots`` selects requested budgets; when recorded, ``shots_used``
    supplies the plotted draw count without losing a budget whose actual count lies below the report's nominal minimum.
    The error is after the orbital rotation (the runs' own), as everywhere for these runs."""
    points = []
    for system, by_system in rows.groupby('system', sort=False):
        for number, (shots, g) in enumerate(sorted(by_system.groupby('shots'), key=lambda item: item[0]), start=1):
            error = figure_error_mean(g['err'].to_numpy(float))
            used = pd.to_numeric(g['shots_used'], errors='coerce').fillna(float(shots)) if 'shots_used' in g else pd.Series(float(shots), index=g.index)
            points.append({'system': system, 'b': key, 'round': number, 'seeds': g['seed'].nunique(), 'running': g['seed'].nunique(),
                           'error_mean': error['error_mean'], 'error_low': error['error_low'], 'error_high': error['error_high'],
                           'dimension': float(g['dim'].mean()), 'dimension_sd': float(g['dim'].std(ddof=1)),
                           'shots_so_far': float(used.mean()), 'shots_so_far_sd': float(used.std(ddof=1)) if len(used) > 1 else 0.0})
    return pd.DataFrame(points, columns=MEAN_COLUMNS)


def end_points(chosen: pd.DataFrame) -> pd.DataFrame:
    """Per system and b, over the seeds of the run tables: the errors after and before rotation, dimension, shots and each seed's rounds."""
    rows = []
    for (system, b), g in chosen.groupby(['system', 'b'], sort=False):
        after, before = figure_error_mean(g['err_after'].to_numpy(float)), figure_error_mean(g['err_before'].to_numpy(float))
        rows.append({'system': system, 'b': b, 'seeds': g['seed'].nunique(), 'error_after': after['error_mean'],
                     'error_after_low': after['error_low'],
                     'error_after_high': after['error_high'], 'error_before': before['error_mean'], 'dimension': float(g['dim'].mean()),
                     'dimension_sd': float(g['dim'].std(ddof=1)), 'shots_used': float(g['shots_used'].mean()),
                     'shots_used_sd': float(g['shots_used'].std(ddof=1)), 'rounds': sorted(int(r) for r in g['rounds_used'])})
    return pd.DataFrame(rows)


def end_checks(means: pd.DataFrame, ends: pd.DataFrame, every_setting: pd.DataFrame | None = None,
               setting: Mapping[str, float] | None = None) -> pd.DataFrame:
    """Per system and b, the relative differences between the curve's last point and the run tables' end of its runs.
    ``every_setting``, ``setting``: csv/factorial_every_setting.csv and the block's :func:`held_levels`, to check the after-rotation end."""
    last = means.sort_values('round').groupby(['system', 'b'], sort=False).tail(1)
    rows = []
    for _, end in ends.iterrows():
        point = last[(last.system.astype(str) == str(end.system)) & np.isclose(last.b, end.b)].iloc[0]
        row = {'system': end.system, 'b': end.b, 'last_round': int(point['round']),
               'error_before_rotation': abs(point.error_mean / end.error_before - 1), 'dimension': abs(point.dimension / end.dimension - 1),
               'shots': abs(point.shots_so_far / end.shots_used - 1)}
        if every_setting is not None and setting is not None and len(every_setting):
            table = every_setting[(every_setting.system.astype(str) == str(end.system)) & np.isclose(every_setting.b.astype(float), end.b)
                                  & (every_setting.scorer == setting['scorer'])
                                  & np.isclose(every_setting.epsilon_1_ha.astype(float), setting['epsilon_1_ha'])
                                  & np.isclose(every_setting.epsilon_2_ha2.astype(float), setting['epsilon_2_ha2'])]
            row['error_after_rotation'] = abs(end.error_after / float(table.error_after_rotation.iloc[0]) - 1) if len(table) == 1 else np.nan
        rows.append(row)
    return pd.DataFrame(rows)
