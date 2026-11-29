"""Hyperparameter figures of the variable-rounds loop: how b, epsilon_1, epsilon_2, the allocation scorer and the score floor move the error
after the rotation (Ha), the dimension (SDs) and the shots (owner, 2026-11-27). Read from the grid's run tables; no run is needed."""
from __future__ import annotations
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib import colormaps
from matplotlib.axes import Axes
from matplotlib.cm import ScalarMappable
from matplotlib.colors import LogNorm
from . import benchmark_after_every_round, plots, stats
from . import rounds_decided_during_the_run as decided
from .config import Study
from .store import read
from .figures_benchmark_after_every_round import EPSILON_1_ROLE
from .references import DEFAULT_SOLVER_TOL_HA
from .figures_shared import (DIMENSION, dimension_lines, emit, ERROR, figure_hci, figure_means, hci_curves, hci_options, hilbert_space_dimension, Made, point_label,
                             systems_of)
from .extension_points import figure_family

FOLDER = 'hyperparameter_tuning'
SHOTS = 'Shots'
EPSILON_1, EPSILON_2, SCORER, FLOOR = 'energy_lowering_threshold', 'admission_threshold', 'scorer', 'score_floor'
HIGHEST, LOWEST = 'highest_scored_state_gets_b', 'lowest_scored_state_gets_b'
# a cost: the run table's column, its axis label, the word the captions use
COSTS: tuple[tuple[str, str, str], ...] = (('err_after', ERROR, 'error after the rotation (Ha)'), ('dim', DIMENSION, 'dimension (SDs)'),
                                           ('shots_used', SHOTS, 'shots'))
# exact PT is SQuAD's allocation (electric blue, a circle); the residual norm, not squared, is the other scorer the figures draw
CURVE_STYLES: dict[str, tuple[str, str]] = {'en_noamp': plots.HEADLINE_STYLES['headline'][0], 'residual_norm_not_squared_noamp': ('#8C564B', 'p')}
NAMES = {'en_noamp': 'Exact PT', 'residual_norm_not_squared_noamp': 'Residual norm, not squared'}
SLUGS = {'en_noamp': 'exact_pt', 'residual_norm_not_squared_noamp': 'residual_norm_not_squared'}      # file-name words of the scorers
FLOOR_LEVELS = ('low', 'middle', 'high')        # the score floor's levels, lowest first
SEEDS_NOTE = 'A point: the geometric mean over the seeds, with one-SD bars'
BAR_STYLE = dict(elinewidth=.9, capsize=2.5, capthick=.9, alpha=.65)      # one-SD bars of a stop: capped, visible (owner, 2026-11-28)
EPSILON_2_DRAWN = (1e-4, 1e-3, 1e-2)      # the stopping-point figures keep the decades of epsilon_2 (Ha); the half decades fall on them (owner, 2026-11-28)
BAND_ALPHA = .2      # the dense figures shade the one-SD range of the error instead of drawing a bar per stop (owner, 2026-11-28)
ERROR_BEFORE = 'Absolute energy error\nbefore rotation (Ha)'
DENSE_EPSILON_1 = tuple(10.0 ** (-k / 4) for k in range(4, 49))      # the stops of the dense figures: epsilon_1 from 1e-1 to 1e-12, four a decade


class Hyperparameter:
    """One hyperparameter of the highest-scored policy: its run column, the axis label and the caption's name."""

    def __init__(self, column: str, label: str, name: str) -> None:
        self.column, self.label, self.name = column, label, name

    def value(self, level: Any) -> float:
        """A level as the axis writes it: epsilon_2 is the square root of the runs' D_res threshold, Ha."""
        return float(np.sqrt(float(level))) if self.column == EPSILON_2 else float(level)


def hyperparameters(b_column: str) -> list[Hyperparameter]:
    """b, epsilon_1 and epsilon_2 of the highest-scored policy, in the order of the figures' columns."""
    return [Hyperparameter(b_column, '$b$ (shots)', 'b'), Hyperparameter(EPSILON_1, '$\\epsilon_1$ (Ha)', 'epsilon_1'),
            Hyperparameter(EPSILON_2, '$\\epsilon_2$ (Ha)', 'epsilon_2')]


def at_level(column: pd.Series, level: Any) -> pd.Series:
    """The rows whose ``column`` is at ``level`` (numbers to a relative tolerance, else equal)."""
    try:
        return pd.Series(np.isclose(pd.to_numeric(column, errors='coerce'), float(level), rtol=1e-6, atol=0.0), index=column.index)
    except (TypeError, ValueError):
        return column == level


def headline_setting(study: Study, b_column: str) -> dict[str, float] | None:
    """The headline's levels (b, epsilon_1, epsilon_2 as the runs record them) of the first benchmark-after-every-round block; None without one."""
    blocks = benchmark_after_every_round.blocks(study)
    if not blocks:
        return None
    held = benchmark_after_every_round.held_levels(blocks[0], study)
    if held['epsilon_1_ha'] is None or held['epsilon_2_ha2'] is None:
        return None
    return {b_column: float(blocks[0]['b_levels'][0]), EPSILON_1: float(held['epsilon_1_ha']), EPSILON_2: float(held['epsilon_2_ha2'])}


def setting_text(study: Study, held: Mapping[str, float], b_column: str) -> str:
    """The headline setting as a caption writes it."""
    return (f'$b = {decided.power_of_ten(held[b_column])}$, $\\epsilon_1 = {decided.power_of_ten(held[EPSILON_1])}$ Ha, '
            f'{decided.admission_text(study, held[EPSILON_2])}')


def others_held(runs: pd.DataFrame, hypers: Sequence[Hyperparameter], held: Mapping[str, float], vary: Hyperparameter | None) -> pd.DataFrame:
    """The runs with every hyperparameter but ``vary`` at its level of ``held``."""
    for hyper in hypers:
        if hyper is not vary:
            runs = runs[at_level(runs[hyper.column], held[hyper.column])]
    return runs


def style_axes(ax: Axes, xlabel: str, ylabel: str, column: str, study: Study, system: str) -> None:
    """Log axes with their labels, chemical accuracy on an error axis and the FCI dimension on a dimension axis."""
    plots.loglog(ax, xlabel, ylabel, chem=study.chem_acc_ha if column == 'err_after' else None)
    if column == 'dim':
        plots.reference_line(ax, hilbert_space_dimension(study, system), 'FCI dimension', vertical=False, color='black')


def one_at_a_time(study: Study, data: pd.DataFrame, output: Path, runs: pd.DataFrame, system: str, held: Mapping[str, float],
                  hypers: Sequence[Hyperparameter], scorers: Sequence[str]) -> Made | None:
    """One system's figure: a row per cost, a column per hyperparameter, a curve per scorer; the others held at the headline."""
    mine = runs[runs.system.astype(str) == system]
    fig, axes = plots.grid(len(COSTS), len(hypers), panel=(4.0, 3.3))
    used = []
    for j, hyper in enumerate(hypers):
        for i, (column, ylabel, _) in enumerate(COSTS):
            ax = axes[i, j]
            for scorer in scorers:
                rows = others_held(mine[mine[SCORER] == scorer], hypers, held, hyper)
                if rows.empty:
                    continue
                used.append(rows)
                means = figure_means(rows.assign(level=rows[hyper.column].map(hyper.value)), 'level', column)
                color, marker = CURVE_STYLES[scorer]
                plots.curve(ax, means['level'], means['error_mean'], ylow=means['error_low'], yhigh=means['error_high'], label=NAMES[scorer],
                            color=color, marker=marker)
            style_axes(ax, hyper.label if i == len(COSTS) - 1 else '', ylabel if j == 0 else '', column, study, system)
            ax.axvline(hyper.value(held[hyper.column]), color='0.8', lw=1.0, zorder=0)
    if not used:
        plt.close(fig)
        return None
    plots.legend_below(fig, axes, columns=len(scorers))
    title, text = plots.system_title(study, system), setting_text(study, held, hypers[0].column)
    axes[0, len(hypers) // 2].set_title(title, fontsize=plots.TITLE_SIZE)
    description = (f'{title}: the {", the ".join(c[2] for c in COSTS)} of the run against one hyperparameter at a time (a column each: $b$, '
                   f'$\\epsilon_1$, $\\epsilon_2$), the highest-scored policy, a curve per shot allocation scorer, the two other hyperparameters '
                   f'held at the headline ({text}; the grey vertical line marks the headline level). {SEEDS_NOTE}. {EPSILON_1_ROLE}; a run ends at '
                   'its own round, so its shots and dimension are outcomes of the setting.')
    chosen = pd.concat(used)[['jsonl', 'line']].drop_duplicates()
    return emit(fig, output, f'{FOLDER}/one_hyperparameter_at_a_time_{system.replace(".", "_")}', description, data.merge(chosen, on=['jsonl', 'line']),
                notes=(f'Held at the headline: {text}', 'Highest-scored state gets $b$ shots each round'), plain_titles=True)


def cell_means(rows: pd.DataFrame, keys: list[str], columns: Sequence[str]) -> pd.DataFrame:
    """Per setting (``keys``): the figure mean and the ends of the one-SD bar of each of ``columns`` (``<column>``, ``_low``, ``_high``)."""
    parts = []
    for key, group in rows.groupby(keys, sort=True):
        row = dict(zip(keys, key if isinstance(key, tuple) else (key,)))
        for column in columns:
            mean = stats.figure_error_mean(pd.to_numeric(group[column], errors='coerce').dropna())
            row.update({column: mean['error_mean'], f'{column}_low': mean['error_low'], f'{column}_high': mean['error_high']})
        parts.append(row)
    return pd.DataFrame(parts)


def dense_stops(runs: pd.DataFrame, links: pd.DataFrame, round_runs: pd.DataFrame, metrics: pd.DataFrame, scorer: str, b_column: str) -> pd.DataFrame:
    """The stops :data:`DENSE_EPSILON_1` gives each longest run (epsilon_1 = 1e-12) of ``scorer``, cut retroactively from its rounds: a run ends after the
    first round that lowers E_0 by less than epsilon_1 (this reproduces every stored stop). Per stop: the error before the rotation (Ha; the
    rotation ran at the stored stops only), the dimension and the shots so far, in the columns of the run table (``err_after`` holds the error
    before the rotation, so the figures share their code)."""
    longest = runs[(runs[SCORER] == scorer) & at_level(runs[EPSILON_1], 1e-12)].merge(links[['jsonl', 'line', 'run']], on=['jsonl', 'line'], how='inner')
    longest = longest.merge(round_runs[['run', 'E_ref', 'tol']], on='run', how='left')
    key = longest.set_index('run')
    stops = []
    for run, rounds in metrics[metrics['run'].isin(longest['run'])].sort_values(['run', 'round']).groupby('run'):
        energy = rounds['E0'].to_numpy(float)
        lowering = energy[:-1] - energy[1:]                                  # at rounds 2, 3, ...
        info = key.loc[run]
        floor = float(info['tol']) if pd.notna(info['tol']) else DEFAULT_SOLVER_TOL_HA
        error = np.maximum(np.abs(energy - float(info['E_ref'])), floor)
        for epsilon_1 in DENSE_EPSILON_1:
            below = np.flatnonzero(lowering < epsilon_1)
            at = int(below[0]) + 1 if len(below) else len(energy) - 1        # the index of the stop's round
            stops.append({'system': str(info['system']), b_column: info[b_column], EPSILON_2: info[EPSILON_2], 'seed': info['seed'], SCORER: scorer,
                          EPSILON_1: epsilon_1, 'err_after': error[at], 'dim': float(rounds['cumulative_unique_dets'].iloc[at]),
                          'shots_used': float(rounds['shots_cumulative'].iloc[at]), 'jsonl': info['jsonl'], 'line': info['line']})
    return pd.DataFrame(stops)


def stopping_points(study: Study, data: pd.DataFrame, output: Path, runs: pd.DataFrame, systems: Sequence[str], hypers: Sequence[Hyperparameter],
                    held: Mapping[str, float], scorer: str, column: str, hci: pd.DataFrame, dense: pd.DataFrame | None = None) -> Made | None:
    """The error after the rotation against the dimension (``dim``) or the shots (``shots_used``) for one scorer, a row per system and a panel per
    hyperparameter (b, epsilon_2): a curve per level of it, the other at the headline, through the stops epsilon_1 gives (a run ends after the
    first round that lowers E_0 by less than epsilon_1, so a larger epsilon_1 is an earlier stop of the same run; owner, 2026-11-28).
    ``dense``: the stops of :func:`dense_stops` (error before the rotation) instead of the stored runs' (after it)."""
    b, _, epsilon_2 = hypers
    rows = runs[(runs[SCORER] == scorer) & runs.system.astype(str).isin(systems)] if dense is None else dense[dense.system.isin(systems)]
    if rows.empty:
        return None
    fig, axes = plots.grid(len(systems), 2, panel=(5.2, 3.8))
    against_dimension = column == 'dim'
    ylabel = ERROR if dense is None else ERROR_BEFORE
    marker, cmap, used = CURVE_STYLES[scorer][1], colormaps['viridis_r'], []
    size = plots.MARKER_SIZE if dense is None else .75 * plots.MARKER_SIZE      # more points on a dense curve
    for i, system in enumerate(systems):
        mine = rows[rows.system.astype(str) == system]
        for j, (vary, hold) in enumerate(((b, epsilon_2), (epsilon_2, b))):
            ax = axes[i, j]
            own = mine[at_level(mine[hold.column], held[hold.column])]
            cells = cell_means(own.assign(system=system), [vary.column, EPSILON_1], ['err_after', column])
            cells = cells[cells.err_after > 0]
            if vary is epsilon_2:
                cells = cells[cells[vary.column].map(vary.value).apply(lambda v: any(np.isclose(v, d) for d in EPSILON_2_DRAWN))]
            if cells.empty:
                continue
            used.append(own)
            values = cells[vary.column].map(vary.value)
            norm = LogNorm(vmin=float(values.min()), vmax=float(values.max()))
            for level, curve in cells.groupby(vary.column):
                curve = curve.sort_values(EPSILON_1, ascending=False)      # the earliest stop (the largest epsilon_1) first
                ends = (curve[EPSILON_1].max(), curve[EPSILON_1].min())      # the levels the curve runs from and to, whatever its points keep
                curve = curve[~curve[[column, 'err_after']].duplicated()]      # two epsilon_1 levels that stop at the same rounds are one point
                color = cmap(norm(vary.value(level)))
                ax.plot(curve[column], curve['err_after'], color=color, marker=marker, markersize=size, markeredgecolor='black',
                        markeredgewidth=.4, lw=1.1, zorder=3)
                if dense is None:
                    plots.error_bars(ax, curve[column], curve['err_after'], ylow=curve['err_after_low'], yhigh=curve['err_after_high'],
                                     xlow=curve[f'{column}_low'], xhigh=curve[f'{column}_high'], color=color, style=BAR_STYLE)
                else:
                    ax.fill_between(curve[column], curve['err_after_low'], curve['err_after_high'], color=color, alpha=BAND_ALPHA, lw=0, zorder=2)
                if np.isclose(vary.value(level), vary.value(held[vary.column])):      # the headline's curve: where epsilon_1 starts and ends
                    for end, epsilon_1 in zip((curve.iloc[0], curve.iloc[-1]), ends):
                        point_label(ax, f'$\\epsilon_1 = {decided.power_of_ten(epsilon_1)}$', (end[column], end['err_after']), color)
            if against_dimension:
                hci_curves(ax, hci[hci.system.astype(str) == system] if len(hci) else hci, ls=':', **hci_options(study))
                dimension_lines(ax, study, system, pd.DataFrame())
            plots.loglog(ax, (DIMENSION if against_dimension else SHOTS) if i == len(systems) - 1 else '', ylabel if j == 0 else '', chem=study.chem_acc_ha)
            if j == 0:
                ax.set_title(plots.system_title(study, system), fontsize=plots.TITLE_SIZE, loc='right')
            bar = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), ax=ax, pad=.02)
            bar.set_label(vary.label, fontsize=plots.LEGEND_SIZE)
    if not used:
        plt.close(fig)
        return None
    plots.place_point_labels(fig)
    plots.legend_below(fig, axes, columns=2)
    where = 'dimension' if against_dimension else 'shots'
    text = setting_text(study, held, b.column)
    kind = 'after the rotation (the runs\' own stops)' if dense is None else ('before the rotation, every stop cut from the longest runs\' rounds: '
                                                                              'epsilon_1 from $10^{-1}$ to $10^{-12}$, four per decade')
    description = (f'{", ".join(plots.system_title(study, s) for s in systems)}: the error {kind} against the {where} of the run, shots '
                   f'allocated by {NAMES[scorer]}, the highest-scored policy; a row per system. Left: a curve per $b$ ($\\epsilon_2$ at the headline); '
                   f'right: a curve per $\\epsilon_2$ in the decades $10^{{-4}}$, $10^{{-3}}$, $10^{{-2}}$ Ha ($b$ at the headline); the headline is {text}. A curve joins the stops $\\epsilon_1$ gives, from '
                   '$\\epsilon_1 = 10^{-1}$ (the earliest) to $10^{-12}$ (the latest), a larger $\\epsilon_1$ stopping the same run after an earlier '
                   'round (two levels that stop at the same rounds are one point); the headline\'s curve names its two ends. '
                   + (f'{SEEDS_NOTE}, faint. ' if dense is None else 'A point: the geometric mean over the seeds; the shaded band: one SD of the error. ') + ('HCI and the FCI dimension are drawn. ' if against_dimension else '') + EPSILON_1_ROLE + '.')
    chosen = pd.concat(used)[['jsonl', 'line']].drop_duplicates()
    return emit(fig, output, f'{FOLDER}/stopping_points{"" if dense is None else "_dense"}_{SLUGS[scorer]}_vs_{where}', description, data.merge(chosen, on=['jsonl', 'line']),
                notes=(f'Shot allocation scorer: {NAMES[scorer]}', f'Headline: {text}', 'Highest-scored state gets $b$ shots each round'), plain_titles=True)


def score_floor(study: Study, data: pd.DataFrame, output: Path, runs: pd.DataFrame, systems: Sequence[str], scorers: Sequence[str]) -> Made | None:
    """The lowest-scored policy against its score floor: a row per system, a column per cost, a curve per scorer, b, epsilon_1 and epsilon_2
    at the policy's reference runs (b = 10, the smallest epsilon_1 it ran, epsilon_2 = 1e-3 Ha)."""
    rows = runs[(runs['design'] == LOWEST) & runs[SCORER].isin(scorers) & runs.system.astype(str).isin(systems)]
    if rows.empty:
        return None
    declared = decided.factors(study)
    lowest = next(d for d in decided.designs(study) if d['name'] == LOWEST)
    b_column = decided.shots_factor(lowest, study)
    b = float(declared[b_column]['reference'])
    epsilon_1, epsilon_2 = float(rows[EPSILON_1].min()), float(declared[EPSILON_2]['reference'])
    rows = rows[at_level(rows[b_column], b) & at_level(rows[EPSILON_1], epsilon_1) & at_level(rows[EPSILON_2], epsilon_2)]
    fig, axes = plots.grid(len(systems), len(COSTS), panel=(4.0, 3.3))
    for i, system in enumerate(systems):
        for j, (column, ylabel, _) in enumerate(COSTS):
            ax = axes[i, j]
            for scorer in scorers:
                own = rows[(rows.system.astype(str) == system) & (rows[SCORER] == scorer)]
                if own.empty:
                    continue
                means = figure_means(own.assign(position=own[FLOOR].map({level: k + 1 for k, level in enumerate(FLOOR_LEVELS)})), 'position', column)
                color, marker = CURVE_STYLES[scorer]
                plots.curve(ax, means['position'], means['error_mean'], ylow=means['error_low'], yhigh=means['error_high'], label=NAMES[scorer],
                            color=color, marker=marker)
            style_axes(ax, '', ylabel if j == 0 else '', column, study, system)
            ax.set_xscale('linear')
            ax.set_xlim(.6, len(FLOOR_LEVELS) + .4)
            ax.set_xticks(range(1, len(FLOOR_LEVELS) + 1), FLOOR_LEVELS)
            if i == len(systems) - 1:
                ax.set_xlabel('Score floor')
            if j == len(COSTS) // 2:
                ax.set_title(plots.system_title(study, system), fontsize=plots.TITLE_SIZE)
    plots.legend_below(fig, axes, columns=len(scorers))
    values = {scorer: declared[FLOOR]['values'][scorer] for scorer in scorers if scorer in declared[FLOOR]['values']}
    floors = '; '.join(f'{NAMES[s]}: ' + ', '.join(f'{level} {v:g}' for level, v in zip(FLOOR_LEVELS, levels)) + ' Ha' for s, levels in values.items())
    held = f'$b = {decided.power_of_ten(b)}$, $\\epsilon_1 = {decided.power_of_ten(epsilon_1)}$ Ha, {decided.admission_text(study, epsilon_2)}'
    description = (f'{", ".join(plots.system_title(study, s) for s in systems)}: the {", the ".join(c[2] for c in COSTS)} of the lowest-scored policy '
                   f'(the lowest-scored funded state gets $b$ shots, states under the floor none) against its score floor, a curve per shot allocation '
                   f'scorer ({held}; the floors, in the order low, middle, high: {floors}). {SEEDS_NOTE}. {EPSILON_1_ROLE}.')
    chosen = rows[['jsonl', 'line']].drop_duplicates()
    return emit(fig, output, f'{FOLDER}/lowest_scored_policy_score_floor', description, data.merge(chosen, on=['jsonl', 'line']),
                notes=(f'Held: {held}', 'Lowest-scored funded state gets $b$ shots each round'), plain_titles=True)


@figure_family(position=190)
def hyperparameter_tuning(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """How the hyperparameters of the variable-rounds loop move the error, the dimension and the shots: one at a time around the headline, every
    setting coloured by each hyperparameter, and the score floor of the lowest-scored policy; none outside a study of these runs."""
    if not decided.is_a_study_of_these_runs(study):
        return []
    runs = pd.concat([read(output, 'factorial_runs'), read(output, 'factorial_extension_runs')], ignore_index=True)
    if runs.empty or 'design' not in runs:
        return []
    design = next((d for d in decided.designs(study) if d['name'] == HIGHEST), None)
    if design is None:
        return []
    hypers = hyperparameters(decided.shots_factor(design, study))
    held = headline_setting(study, hypers[0].column)
    scorers = [s for s in CURVE_STYLES if s in set(runs[SCORER].dropna()) and s in (decided.allocation_scorers_drawn(study) or CURVE_STYLES)]
    highest = runs[runs['design'] == HIGHEST]
    systems = systems_of(study, highest)
    hci, made = figure_hci(output), []
    if held is not None:
        made += [figure for system in systems if (figure := one_at_a_time(study, data, output, highest, system, held, hypers, scorers))]
    if held is not None:
        links, round_runs, metrics = read(output, 'round_run_links'), read(output, 'round_runs'), read(output, 'round_metrics')
        dense = {scorer: dense_stops(highest, links, round_runs, metrics, scorer, hypers[0].column) for scorer in scorers} if len(metrics) else {}
        dense = {scorer: table for scorer, table in dense.items() if len(table)}      # a scorer without a run at epsilon_1 = 1e-12 has no dense stops
        for scorer in scorers:
            for column in ('dim', 'shots_used'):
                for table in (None, dense[scorer]) if scorer in dense else (None,):
                    if figure := stopping_points(study, data, output, highest, systems, hypers, held, scorer, column, hci, table):
                        made.append(figure)
    if figure := score_floor(study, data, output, runs, systems, scorers):
        made.append(figure)
    return made
