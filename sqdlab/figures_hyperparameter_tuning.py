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
from matplotlib.lines import Line2D
from matplotlib.transforms import blended_transform_factory
from matplotlib.ticker import LogFormatterSciNotation, LogLocator
from . import benchmark_after_every_round, plots, stats
from . import rounds_decided_during_the_run as decided
from .config import Study
from .store import read
from .figures_benchmark_after_every_round import EPSILON_1_ROLE
from .references import DEFAULT_SOLVER_TOL_HA
from .figures_shared import (DIMENSION, dimension_lines, drawn, emit, ERROR, figure_means, hilbert_space_dimension, Made, point_label,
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
NAMES = {'en_noamp': 'PT', 'residual_norm_not_squared_noamp': 'Residual norm'}
SLUGS = {'en_noamp': 'exact_pt', 'residual_norm_not_squared_noamp': 'residual_norm_not_squared'}      # file-name words of the scorers
FLOOR_LEVELS = ('low', 'middle', 'high')        # the score floor's levels, lowest first
SEEDS_NOTE = 'A point: the geometric mean over the seeds, with one-SD bars'
BAR_STYLE = dict(elinewidth=.9, capsize=2.5, capthick=.9, alpha=.65)      # one-SD bars of a stop: capped, visible (owner, 2026-11-28)
EPSILON_2_DRAWN = (1e-4, 1e-3, 1e-2)      # the stopping-point figures keep the decades of epsilon_2 (Ha); the half decades fall on them (owner, 2026-11-28)
BAND_ALPHA = .3      # the dense figures shade the one-SD range of the error instead of drawing a bar per stop (owner, 2026-11-28; .2 to .3 on 2026-12-10)
LEVEL_COLOURS, LEVEL_MARKERS = ('#1F51FF', '#E3170A', '#00A651', '#FF8C00'), ('o', '>', 'p', '<')      # a vivid colour and a marker per level of the hyperparameter drawn
ERROR_DECREASING = 'Error before rotation (Ha), decreasing $\\rightarrow$'
CAPTION_ERROR = 'Energy error (Ha)'      # the caption variants' stopping-point figures: one line, so the ticks can grow (owner, 2026-12-10)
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


def cell_means(rows: pd.DataFrame, keys: list[str], error_column: str, cost_columns: Sequence[str]) -> pd.DataFrame:
    """Per setting (``keys``): the error's figure mean and the arithmetic mean of each cost (shots, dimension; owner), each with the ends of
    its one-SD bar (``<column>``, ``_low``, ``_high``)."""
    parts = []
    for key, group in rows.groupby(keys, sort=True):
        row = dict(zip(keys, key if isinstance(key, tuple) else (key,)))
        mean = stats.figure_error_mean(pd.to_numeric(group[error_column], errors='coerce').dropna())
        row.update({error_column: mean['error_mean'], f'{error_column}_low': mean['error_low'], f'{error_column}_high': mean['error_high']})
        for column in cost_columns:
            values = pd.to_numeric(group[column], errors='coerce').dropna()
            centre, spread = float(values.mean()), float(values.std(ddof=1)) if len(values) > 1 else 0.0
            row.update({column: centre, f'{column}_low': centre - spread, f'{column}_high': centre + spread})
        parts.append(row)
    return pd.DataFrame(parts)


def dense_stops(runs: pd.DataFrame, links: pd.DataFrame, round_runs: pd.DataFrame, metrics: pd.DataFrame, scorer: str, b_column: str) -> pd.DataFrame:
    """The stops :data:`DENSE_EPSILON_1` gives each longest run (the smallest epsilon_1 the scorer ran at: 1e-12 at 10 orbitals, 1e-5 at 14; stops below it
    cannot be cut) of ``scorer``, cut retroactively from its rounds: a run ends after the
    first round that lowers E_0 by less than epsilon_1 (this reproduces every stored stop). Per stop: the error before the rotation (Ha; the
    rotation ran at the stored stops only), the dimension and the shots so far, in the columns of the run table (``err_after`` holds the error
    before the rotation, so the figures share their code)."""
    smallest = float(runs.loc[runs[SCORER] == scorer, EPSILON_1].min()) if (runs[SCORER] == scorer).any() else np.nan
    if not np.isfinite(smallest):
        return pd.DataFrame()
    stops_drawn = [epsilon_1 for epsilon_1 in DENSE_EPSILON_1 if epsilon_1 >= smallest * (1 - 1e-9)]
    longest = runs[(runs[SCORER] == scorer) & at_level(runs[EPSILON_1], smallest)].merge(links[['jsonl', 'line', 'run']], on=['jsonl', 'line'], how='inner')
    longest = longest.merge(round_runs[['run', 'E_ref', 'tol']], on='run', how='left')
    key = longest.set_index('run')
    stops = []
    for run, rounds in metrics[metrics['run'].isin(longest['run'])].sort_values(['run', 'round']).groupby('run'):
        energy = rounds['E0'].to_numpy(float)
        lowering = energy[:-1] - energy[1:]                                  # at rounds 2, 3, ...
        info = key.loc[run]
        floor = float(info['tol']) if pd.notna(info['tol']) else DEFAULT_SOLVER_TOL_HA
        error = np.maximum(np.abs(energy - float(info['E_ref'])), floor)
        for epsilon_1 in stops_drawn:
            below = np.flatnonzero(lowering < epsilon_1)
            at = int(below[0]) + 1 if len(below) else len(energy) - 1        # the index of the stop's round
            stops.append({'system': str(info['system']), b_column: info[b_column], EPSILON_2: info[EPSILON_2], 'seed': info['seed'], SCORER: scorer,
                          EPSILON_1: epsilon_1, 'err_after': error[at], 'dim': float(rounds['cumulative_unique_dets'].iloc[at]),
                          'shots_used': float(rounds['shots_cumulative'].iloc[at]), 'jsonl': info['jsonl'], 'line': info['line']})
    return pd.DataFrame(stops)


def epsilon_1_text(values: Sequence[float], decades_only: bool, full: str | None = None) -> str | None:
    """A stop's epsilon_1 label: the exponent of a decade alone (``-3``), the levels that stop at the same rounds as ``-1\u2026-2``; ``decades_only`` keeps
    the powers of ten (the dense figures have four levels a decade); ``full`` ('high' or 'low'): the largest or smallest level written in full."""
    kept = [v for v in values if not decades_only or np.isclose(np.log10(v), round(np.log10(v)))]
    if not kept:
        return None
    if full:
        return f'$\\epsilon_1 = {decided.power_of_ten(max(kept) if full == "high" else min(kept))}$'
    exponents = [f'{np.log10(v):.0f}' if np.isclose(np.log10(v), round(np.log10(v))) else decided.power_of_ten(v) for v in (max(kept), min(kept))]
    return f'${exponents[0]}$' if exponents[0] == exponents[1] else f'${exponents[0]}$\u2026${exponents[1]}$'


def stopping_points(study: Study, data: pd.DataFrame, output: Path, runs: pd.DataFrame, systems: Sequence[str], hypers: Sequence[Hyperparameter],
                    held: Mapping[str, float], scorers: Sequence[str], column: str,
                    dense: Mapping[str, pd.DataFrame] | None = None) -> Made | None:
    """The error after the rotation against the dimension (``dim``) or the shots (``shots_used``), a row per system and a panel per hyperparameter
    (b, epsilon_2): a curve per level of it, colour by level and a marker (and a line style) per scorer, the other hyperparameter at the headline, through
    the stops epsilon_1 gives (a run ends after the first round that lowers E_0 by less than epsilon_1, so a larger epsilon_1 is an earlier stop of the same
    run; owner, 2026-11-28). The headline's curve of the first scorer carries the epsilon_1 of every stop in the left panels and its two ends in the right.
    ``dense``: per scorer the stops of :func:`dense_stops` (error before the rotation) instead of the stored runs' (after it)."""
    b, _, epsilon_2 = hypers
    tables = {}
    for scorer in scorers:
        table = runs[(runs[SCORER] == scorer) & runs.system.astype(str).isin(systems)] if dense is None else dense.get(scorer)
        if table is not None and len(table):
            tables[scorer] = table[table.system.astype(str).isin(systems)]
    if not any(len(table) for table in tables.values()):
        return None
    fig, axes = plots.grid(len(systems), 2, panel=(5.2, 3.8))
    against_dimension = column == 'dim'
    caption = study.fixed_conditions_in_caption      # owner, 2026-12-10: "Energy error", no panel title, no epsilon_1 labels, larger ticks
    fig.caption_text_revision = caption
    ylabel = CAPTION_ERROR if caption else ERROR
    cmap, used = colormaps['viridis_r'], []
    size = plots.MARKER_SIZE if dense is None else .75 * plots.MARKER_SIZE      # more points on a dense curve
    for i, system in enumerate(systems):
        for j, (vary, hold) in enumerate(((b, epsilon_2), (epsilon_2, b))):
            ax = axes[i, j]
            cells = {}
            for scorer, table in tables.items():
                own = table[table.system.astype(str) == system]
                own = own[at_level(own[hold.column], held[hold.column])]
                found = cell_means(own.assign(system=system), [vary.column, EPSILON_1], 'err_after', [column]) if len(own) else own
                if len(found):
                    found = found[found.err_after > 0]
                    if vary is epsilon_2:
                        found = found[found[vary.column].map(vary.value).apply(lambda v: any(np.isclose(v, d) for d in EPSILON_2_DRAWN))]
                if len(found):
                    cells[scorer] = found
                    used.append(own)
            if not cells:
                continue
            values = pd.concat(cells.values())[vary.column].map(vary.value)
            norm = LogNorm(vmin=float(values.min()), vmax=float(values.max()))
            for k, (scorer, found) in enumerate(cells.items()):
                marker, line = CURVE_STYLES[scorer][1], '-' if k == 0 else '--'
                for level, curve in found.groupby(vary.column):
                    curve = curve.sort_values(EPSILON_1, ascending=False).copy()      # the earliest stop (the largest epsilon_1) first
                    curve['stop'] = curve.groupby([column, 'err_after'], sort=False).ngroup()      # two epsilon_1 levels that stop at the same rounds are one point
                    levels = curve.groupby('stop', sort=False)[EPSILON_1].apply(list)
                    curve = curve.drop_duplicates('stop')
                    color = cmap(norm(vary.value(level)))
                    ax.plot(curve[column], curve['err_after'], color=color, marker=marker, markersize=size, markeredgecolor='black',
                            markeredgewidth=.4, lw=1.1, ls=line, zorder=3)
                    if dense is None:
                        plots.error_bars(ax, curve[column], curve['err_after'], ylow=curve['err_after_low'], yhigh=curve['err_after_high'],
                                         xlow=curve[f'{column}_low'], xhigh=curve[f'{column}_high'], color=color, style=BAR_STYLE)
                    else:
                        ax.fill_between(curve[column], curve['err_after_low'], curve['err_after_high'], color=color, alpha=BAND_ALPHA, lw=0, zorder=2)
                    if not caption and k == 0 and np.isclose(vary.value(level), vary.value(held[vary.column])):      # the headline's curve: where epsilon_1 starts and ends
                        for place, (_, point) in enumerate(curve.iterrows()):
                            end = place in (0, len(curve) - 1)
                            text = epsilon_1_text(levels[point['stop']], dense is not None, ('high' if place == 0 else 'low') if end else None)
                            if text and (j == 0 or end):
                                point_label(ax, text, (point[column], point['err_after']), color)
            if against_dimension:
                dimension_lines(ax, study, system, pd.DataFrame())
            plots.loglog(ax, (DIMENSION if against_dimension else SHOTS) if i == len(systems) - 1 else '', ylabel if j == 0 else '', chem=study.chem_acc_ha)
            if j == 0 and not caption:
                ax.set_title(plots.system_title(study, system), fontsize=plots.TITLE_SIZE, loc='right')
            bar = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), ax=ax, pad=.02)
            bar.set_label(vary.label, fontsize=1.2 * plots.LEGEND_SIZE)
    if not used:
        plt.close(fig)
        return None
    for k, scorer in enumerate(tables if len(tables) > 1 else ()):      # one scorer: the figure's notes name it
        axes[0, 0].plot([], [], color='0.35', marker=CURVE_STYLES[scorer][1], ls='-' if k == 0 else '--', markeredgecolor='black', markeredgewidth=.4,
                        label=NAMES[scorer])
    plots.place_point_labels(fig)
    plots.legend_below(fig, axes, columns=len(tables) + 1)
    where = 'dimension' if against_dimension else 'shots'
    text = setting_text(study, held, b.column)
    kind = 'after the rotation (the runs\' own stops)' if dense is None else ('before the rotation, every stop cut from the longest runs\' rounds: '
                                                                              'epsilon_1 from $10^{-1}$ to $10^{-12}$, four per decade')
    names = ' and '.join(NAMES[s] for s in tables)
    labels = ('the curves carry no $\\epsilon_1$ labels' if caption else
              'every stop of the headline\'s curve is labelled in the left panels with the exponent of its $\\epsilon_1$ (Ha)' + (', the decades only' if dense is not None else '')
              + ' ($-1\u2026-2$: the levels that stop at the same rounds), its two ends in full, and the two ends alone in the right panels')
    description = (f'{", ".join(plots.system_title(study, s) for s in systems)}: the error {kind} against the {where} of the run, shots '
                   f'allocated by {names} (a marker each: {", ".join(f"{NAMES[s]} {chr(40)}{CURVE_STYLES[s][1]}{chr(41)}" for s in tables)}; the first solid, the next dashed), '
                   f'the highest-scored policy; a row per system. Left: a curve per $b$ ($\\epsilon_2$ at the headline); '
                   f'right: a curve per $\\epsilon_2$ in the decades $10^{{-4}}$, $10^{{-3}}$, $10^{{-2}}$ Ha ($b$ at the headline); the headline is {text}. A curve joins the stops $\\epsilon_1$ gives, from '
                   '$\\epsilon_1 = 10^{-1}$ (the earliest) to $10^{-12}$ (the latest), a larger $\\epsilon_1$ stopping the same run after an earlier '
                   f'round; {labels}. '
                   + (f'{SEEDS_NOTE}, faint. ' if dense is None else f'A point: the geometric mean of the error and the arithmetic mean of the {where} over the seeds; the shaded band: one SD of the error. ') + ('The FCI dimension is drawn. ' if against_dimension else '') + EPSILON_1_ROLE + '.')
    chosen = pd.concat(used)[['jsonl', 'line']].drop_duplicates()
    return emit(fig, output, f'{FOLDER}/stopping_points{"" if dense is None else "_dense"}{"_" + SLUGS[scorers[0]] if len(scorers) == 1 else ""}_vs_{where}', description, data.merge(chosen, on=['jsonl', 'line']),
                notes=(*((f'Shot allocation scorer: {NAMES[scorers[0]]}',) if len(tables) == 1 else ()), f'Headline: {text}', 'Highest-scored state gets $b$ shots each round'), plain_titles=True)


def level_label(hyper: Hyperparameter, level: Any) -> str:
    """A level in a legend: b in shots, epsilon_2 in Ha."""
    name = '\\epsilon_2' if hyper.column == EPSILON_2 else 'b'
    return f'${name} = {decided.power_of_ten(hyper.value(level))}$' + (' Ha' if hyper.column == EPSILON_2 else ' shots')


def labelled_at_one_and_three(axis: Any, low: float, high: float) -> None:
    """A log axis labelled at 1 and 3 per decade (at 1 only over more than three decades)."""
    axis.set_minor_locator(LogLocator(subs=(3,) if high < 1e3 * low else (), numticks=20))
    axis.set_minor_formatter(LogFormatterSciNotation(minor_thresholds=(20, 20)))


def error_axis(ax: Axes, x: bool = True) -> None:
    """A log error axis falling to the right; the y axis is labelled as the x axis is. ``x`` False: a twin axis, whose x axis is its parent's."""
    if x:
        ax.set_xscale('log')
        labelled_at_one_and_three(ax.xaxis, *sorted(ax.get_xlim()))
        if not ax.xaxis_inverted():
            ax.invert_xaxis()
    labelled_at_one_and_three(ax.yaxis, *ax.get_ylim())


def error_against_both_costs(study: Study, data: pd.DataFrame, output: Path, systems: Sequence[str], hypers: Sequence[Hyperparameter],
                             held: Mapping[str, float], scorer: str, dense: pd.DataFrame, vary: Hyperparameter) -> Made | None:
    """One panel per system: the shots (left axis, filled markers, solid lines) and the dimension (right axis, open markers, dashed lines) of the same
    stops against the error before the rotation (x, falling to the right), a colour and a marker per level of ``vary`` (b or epsilon_2), the other
    hyperparameter at the headline (owner's layout, 2026-11-29). epsilon_2 = 1e-4 Ha coincides with 1e-3 Ha: its markers are larger and drawn under 1e-3 Ha's."""
    b, _, epsilon_2 = hypers
    hold = epsilon_2 if vary is b else b
    rows = dense[dense.system.isin(systems)]
    if rows.empty:
        return None
    every_level = sorted(level for level in rows[vary.column].unique() if vary is not epsilon_2 or any(np.isclose(vary.value(level), d) for d in EPSILON_2_DRAWN))
    fig, axes = plots.grid(1, len(systems), panel=(5.8, 4.4))
    used, shots_axes = [], []
    for i, system in enumerate(systems):
        ax, ax2 = axes[0, i], axes[0, i].twinx()
        own = rows[(rows.system == system) & at_level(rows[hold.column], held[hold.column])]
        cells = cell_means(own, [vary.column, EPSILON_1], 'err_after', ['shots_used', 'dim'])
        cells = cells[(cells.err_after > 0) & cells[vary.column].isin(every_level)]
        if cells.empty:
            continue
        used.append(own)
        handles = []
        for k, level in enumerate(every_level):
            curve = cells[cells[vary.column] == level].sort_values(EPSILON_1, ascending=False)
            if curve.empty:
                continue
            ends = (curve[EPSILON_1].max(), curve[EPSILON_1].min())      # read before two levels that stop at the same rounds become one point
            curve = curve[~curve[['err_after', 'shots_used', 'dim']].duplicated()]
            color, marker = LEVEL_COLOURS[k], LEVEL_MARKERS[k]
            headline = bool(np.isclose(vary.value(level), vary.value(held[vary.column])))
            ring = vary is epsilon_2 and bool(np.isclose(vary.value(level), 1e-4))      # coincides with 1e-3 Ha: a larger ring under it
            shots = dict(color=color, marker=marker, markersize=plots.MARKER_SIZE + (3 if ring else 0), lw=1.1, markeredgecolor='black',
                         markeredgewidth=.35, zorder=2 if ring else 3)
            dimension = dict(color=color, marker=marker, markersize=plots.MARKER_SIZE + (3 if ring else 0), lw=1.1, linestyle='--', markerfacecolor='none',
                             markeredgecolor=color, markeredgewidth=1.0, zorder=2)
            ax.plot(curve['err_after'], curve['shots_used'], **shots)
            ax2.plot(curve['err_after'], curve['dim'], **dimension)
            handles.append(Line2D([], [], label=level_label(vary, level) + (' (headline)' if headline else ''), **shots))
            if headline:
                for end, epsilon_1 in zip((curve.iloc[0], curve.iloc[-1]), ends):
                    point_label(ax, f'$\\epsilon_1 = {decided.power_of_ten(epsilon_1)}$', (end['err_after'], end['shots_used']), color)
        if i == 0:
            shared_handles = handles
        ax.set(yscale='log', ylabel='Shots\n(solid, filled)' if i == 0 else '')      # the outer panels carry the axis labels
        ax2.set(yscale='log', ylabel=DIMENSION + '\n(dashed, open)' if i == len(systems) - 1 else '')
        error_axis(ax)
        error_axis(ax2, x=False)
        ax.set_xlabel(ERROR_DECREASING)
        plots.reference_line(ax, study.chem_acc_ha, plots.CHEMICAL_ACCURACY, vertical=True)
        fci = hilbert_space_dimension(study, system)
        plots.reference_line(ax2, fci, '', vertical=False, color='black')
        ax.annotate('FCI dimension', (.02, fci), xycoords=blended_transform_factory(ax.transAxes, ax2.transData), xytext=(0, 2), textcoords='offset points',
                    ha='left', va='bottom', fontsize=plots.REFERENCE_SIZE, color='black')      # the empty top left (the curves end at the top right); on ax: the names avoid it
        ax.set_title(plots.system_title(study, system), fontsize=plots.TITLE_SIZE, loc='right')
        shots_axes.append(ax)
    if not used:
        plt.close(fig)
        return None
    fig.legend(handles=shared_handles, loc='outside lower center', ncol=len(shared_handles), fontsize=plots.LEGEND_SIZE * .9, frameon=False)
    plots.place_point_labels(fig)
    text = setting_text(study, held, b.column)
    description = (f'{", ".join(plots.system_title(study, s) for s in systems)}: the shots (left axis, filled markers, solid lines) and the subspace dimension '
                   f'(right axis, open markers, dashed lines) of the same stops against the error before the rotation (x axis, decreasing to the right), shots '
                   f'allocated by {NAMES[scorer]}, the highest-scored policy; a panel per system, side by side. A colour and a marker per level of ${vary.name.replace("epsilon_2", chr(92) + "epsilon_2")}$'
                   f'{" in the decades $10^{-4}$, $10^{-3}$, $10^{-2}$ Ha" if vary is epsilon_2 else ""} ({hold.label.split(" (")[0]} at the headline: {text}). '
                   'The two y axes are independent, so where a shots curve crosses a dimension curve nothing is meant. A curve joins the stops $\\epsilon_1$ gives, from '
                   '$\\epsilon_1 = 10^{-1}$ (the earliest) to $10^{-12}$ (the latest); a line joins two stops and nothing was measured between them (the long first '
                   'segments are the first rounds); every curve ends at its longest run, so a curve that stops early (a small $b$) ran out of rounds, it has not converged; '
                   'a point averages seeds that may stop at different rounds; the headline level\'s curve names its two ends. '
                   + ('The larger markers: $\\epsilon_2 = 10^{-4}$ Ha, where one surrounds a marker of $10^{-3}$ Ha the two curves coincide. ' if vary is epsilon_2 else '')
                   + 'A point: the geometric mean over the seeds. ' + EPSILON_1_ROLE + '.')
    chosen = pd.concat(used)[['jsonl', 'line']].drop_duplicates()
    return emit(fig, output, f'{FOLDER}/error_against_shots_and_dimension_by_{vary.name}_{SLUGS[scorer]}', description, data.merge(chosen, on=['jsonl', 'line']),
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
    made = []
    if held is not None and drawn(study, 'one_hyperparameter_at_a_time'):
        made += [figure for system in systems if (figure := one_at_a_time(study, data, output, highest, system, held, hypers, scorers))]
    if held is not None:
        links, round_runs, metrics = read(output, 'round_run_links'), read(output, 'round_runs'), read(output, 'round_metrics')
        dense = {scorer: dense_stops(highest, links, round_runs, metrics, scorer, hypers[0].column) for scorer in scorers} if len(metrics) else {}
        dense = {scorer: table for scorer, table in dense.items() if len(table)}      # a scorer without a run at epsilon_1 = 1e-12 has no dense stops
        twin_axes = study.sections.get('benchmark', {}).get('figures', {}).get('hyperparameter_twin_axes', True)      # the twin-axes pair: opt out per study
        for scorer in scorers if twin_axes else []:
            for vary in (hypers[0], hypers[2]):
                if scorer in dense and (figure := error_against_both_costs(study, data, output, systems, hypers, held, scorer, dense[scorer], vary)):
                    made.append(figure)
        for scorer in scorers:
            for column in ('dim', 'shots_used'):
                for table in (None, dense) if dense else (None,):
                    if figure := stopping_points(study, data, output, highest, systems, hypers, held, [scorer], column, table):
                        made.append(figure)
    if drawn(study, 'lowest_scored_policy_score_floor') and (figure := score_floor(study, data, output, runs, systems, scorers)):
        made.append(figure)
    return made
