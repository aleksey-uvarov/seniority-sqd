"""The ablation of the method (owner, 2026-11-25): what adaptive sector admission and adaptive shot allocation each buy. One figure per
cost axis, a panel per system: the four arms (adaptive or fixed sectors, adaptive or uniform shots) and the flat-draw arm when declared.
"""
from __future__ import annotations
from pathlib import Path
from typing import NamedTuple
import pandas as pd
from matplotlib.axes import Axes
from . import plots
from .benchmark import role_curves
from .config import Study
from .store import read
from .figures_shared import (allocation_and_draw_notes, dimension_lines, emit, ERROR, error_bar_note, experiment_labels, Made, panels,
                             seniority_sets, short_scorer_notes, stacked, systems_of)
from .figures_benchmark import COST_AXES, system_rows
from .extension_points import figure_family
from . import rounds_decided_during_the_run as decided


class Arm(NamedTuple):
    """One arm of the ablation: its role in cells.csv, how it picks its sectors and its shots, and its legend text."""
    role: str
    sectors: str           # 'adaptive' or 'fixed'
    shots: str             # 'adaptive' or 'uniform'
    label: str             # ``{sectors}`` is the fixed set's text


ARMS: tuple[Arm, ...] = (
    Arm('headline', 'adaptive', 'adaptive', 'Adaptive sector admission; shot allocation scorer: PT'),
    Arm('uniform_shots_over_active_states', 'adaptive', 'uniform', 'Adaptive sector admission; uniform shot allocation over the admitted states'),
    Arm('fixed_sectors', 'fixed', 'adaptive', 'Fixed sectors {sectors}; shot allocation scorer: PT'),
    Arm('uniform', 'fixed', 'uniform', 'Fixed sectors {sectors}; uniform shot allocation (non-adaptive, no rounds)'),
    Arm('flat_draws_within_each_state', 'adaptive', 'adaptive',
        'Adaptive sector admission; shot allocation scorer: PT; flat draws within each state'))
FAMILY = 'ablations/ablation_of_the_method'


def arm_rows(cells: pd.DataFrame) -> dict[str, pd.DataFrame]:
    """Role -> its curve rows; the headline at the round counts the other adaptive arms share, when they share one."""
    rows = {arm.role: role_curves(cells, arm.role) for arm in ARMS}
    others = {int(r) for role in ('uniform_shots_over_active_states', 'fixed_sectors', 'flat_draws_within_each_state')
              for r in rows[role]['rounds'].dropna()}
    headline = rows['headline']
    if len(headline) and others and headline['rounds'].isin(others).any():
        rows['headline'] = headline[headline['rounds'].isin(others)]
    return {role: frame for role, frame in rows.items() if len(frame)}


def admission_note(rows: pd.DataFrame) -> str:
    """The box line of the adaptive arms' admission: every seniority allowed, the initial sectors and epsilon_2 (Ha) of their runs."""
    thresholds = sorted(pd.to_numeric(rows['sector_admission_threshold'], errors='coerce').dropna().unique()) if 'sector_admission_threshold' in rows else []
    initial = sorted(set(plots.level_label(v) for v in rows['initial_sectors'].dropna())) if 'initial_sectors' in rows else []
    parts = ['every seniority allowed']
    if initial:
        parts.append('from the sectors ' + ', '.join('{' + v.replace('-', ', ') + '}' for v in initial))
    if thresholds:
        parts.append('$\\epsilon_2 = ' + ', '.join(decided.square_root(t) for t in thresholds) + '$ Ha')
    return 'Adaptive sector admission: ' + ', '.join(parts)


def draw_arms(ax: Axes, rows: dict[str, pd.DataFrame], x: str, labels: dict[str, str], fixed_text: str | None) -> None:
    """Draw each arm's curve of one panel: a colour and marker per arm (``plots.HEADLINE_STYLES``), a line style per round count."""
    for arm in ARMS:
        frame = rows.get(arm.role)
        if frame is None or frame.empty:
            continue
        palette = plots.HEADLINE_STYLES[arm.role]
        several = frame['condition'].nunique() > 1
        for k, ((condition, senset, rounds), g) in enumerate(frame.groupby(['condition', 'senset', 'rounds'], dropna=False, sort=False)):
            color, marker = palette[k % len(palette)]
            sectors = plots.seniority_set_text([senset]) or fixed_text or ''
            base = arm.label.format(sectors=sectors) + (f' ({labels.get(condition, condition)})' if several else '')
            plots.curve(ax, g[x], g['error_mean'], **plots.uncertainty(g, x, 'error_mean'), label=plots.curve_label(base, g),
                        color=color, ls=plots.LINESTYLES[k % len(plots.LINESTYLES)], marker=marker)


@figure_family(position=15)
def ablation_of_the_method(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """Per cost axis, the headline against the arms that drop one of its two adaptive steps; none without a headline or such an arm."""
    if decided.is_a_study_of_these_runs(study):
        return []
    cells = read(output, 'cells')
    rows = arm_rows(cells)
    if 'headline' not in rows or len(rows) < 2:
        return []
    drawn = stacked(*rows.values())
    systems = systems_of(study, drawn)
    labels = experiment_labels(study)
    fixed = stacked(*(rows[r] for r in ('fixed_sectors', 'uniform') if r in rows))
    fixed_text = plots.seniority_set_text(seniority_sets(fixed)) if len(fixed) else None
    # the admission note reads the runs' knobs, which the curve rows leave out
    adaptive = cells[cells[[r for r in ('headline', 'uniform_shots_over_active_states', 'flat_draws_within_each_state') if r in rows]].astype(bool).any(axis=1)]
    rounds = sorted(int(r) for r in rows['headline']['rounds'].dropna().unique())
    arms_text = '; '.join(f'{arm.label.format(sectors=fixed_text or "")}' for arm in ARMS if arm.role in rows)
    made = []
    for x, axis, what, file_word in COST_AXES:
        fig, axes = panels(study, systems, panel=(4.6, 3.8))
        for j, system in enumerate(systems):
            ax = axes[0, j]
            draw_arms(ax, {role: system_rows(frame, system) for role, frame in rows.items()}, x, labels, fixed_text)
            if x == 'mean_dim':
                dimension_lines(ax, study, system, system_rows(fixed, system))
            plots.loglog(ax, axis, ERROR if j == 0 else '', chem=study.chem_acc_ha)
        plots.legend_below(fig, axes, columns=2, min_columns=2 if len(systems) > 1 else 1)
        description = (f'Ablation of the method against {what}: the headline (adaptive sector admission and adaptive shot allocation by '
                       'exact PT) beside the arms that drop one or both adaptive steps: sectors fixed to '
                       f'{fixed_text or "a set"} (every state of the set funded from round 1) instead of admitted during the run, and '
                       'shots uniform over the states (equal shots for every state of the set, no rounds; in the adaptive-admission arm, '
                       'equal shots each round over the states admitted so far) instead of allocated by exact PT'
                       + ('; and the headline with flat draws within each state (probability 1/n for each of the n determinants a state '
                          'lists instead of $|c|^2$)' if 'flat_draws_within_each_state' in rows else '')
                       + f'. Arms: {arms_text}. The headline at R = {", ".join(map(str, rounds))}, the round count of the other adaptive '
                       f'arms (the benchmark figures hold its other round counts). {error_bar_note()}')
        made.append(emit(fig, output, f'{FAMILY}_vs_{file_word}', description, drawn, plain_titles=True,
                         notes=(admission_note(adaptive), *short_scorer_notes(drawn),
                                *allocation_and_draw_notes(rows.get('uniform', drawn.iloc[0:0]), rows.get('flat_draws_within_each_state', drawn.iloc[0:0]),
                                                           rows.get('uniform_shots_over_active_states')))))
    return made
