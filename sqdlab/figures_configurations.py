"""The configurations figures of runs decided during the run: a point per configuration or arm against shots and dimension, beside
HCI and the benchmark curves. Also the supporting measures and the surfaces of a grid.
"""
from __future__ import annotations
from collections.abc import Mapping
from pathlib import Path
from typing import Any, NamedTuple
import numpy as np
import pandas as pd
from matplotlib.axes import Axes
from matplotlib import colormaps
from matplotlib.cm import ScalarMappable
from matplotlib.colors import LogNorm
from matplotlib.ticker import MaxNLocator
from matplotlib.typing import ColorType
from . import benchmark_curves
from . import plots
from . import stats
from .analysis import shots_label
from .benchmark import role_curves
from .config import Study
from . import rounds_decided_during_the_run as decided
from .store import read
from .figures_shared import (colour_bar_label, DIMENSION, emit, ERROR, experiment_labels, figure_hci, hilbert_space_dimension, labels_of, Made,
                             nonpositive_marks, panels, ramp_color, SHOTS_OF_THE_RUN, slug, systems_of)
from .figures_rounds_decided_during_the_run import POLICY_RAMPS, RATIO_DENOMINATORS, _reference_curves, rows_at
from .figures_label_placement import keep_the_frame, label_where_it_leaves, LABEL_WITH_A_LEADER, place_labels_with_leaders, whole_space_text
from .extension_points import figure_family

# the two thresholds as the configurations figures label them (a grid study declares the same as factors)
EPSILON_1_FACTOR: dict[str, str] = {'column': decided.EPSILON_1, 'label': '$\\epsilon_1$', 'unit': 'Ha'}
EPSILON_2_FACTOR: dict[str, str] = {'column': 'sector_admission_threshold', 'label': '$\\epsilon_2$', 'unit': 'Ha$^2$', 'square_root_unit': 'Ha'}


class ConfigurationAxis(NamedTuple):
    """How the configurations figures draw one x axis of decided.FRONT_AXES."""
    reference_column: str                   # the stored headline's and HCI's x column
    label: str
    quantity: str                           # the x axis as the captions name it
    benchmark_column: str                   # the benchmark curves' x column
    benchmark_sd_column: str | None         # its SD column; None: a fixed budget, no spread
    benchmark_spread: str                   # the caption's words for a benchmark point's x value
    random_cr_leaves_the_frame: bool        # the frame keeps the other curves' range; random-CR is labelled where it leaves


CONFIGURATION_AXES: dict[str, ConfigurationAxis] = {
    'shots': ConfigurationAxis('shots', SHOTS_OF_THE_RUN, 'the total shots of the run', 'shots', None,
                               'its shot budget (fixed: no spread)', True),
    'dimension': ConfigurationAxis('mean_dim', DIMENSION, 'the diagonalized dimension', 'mean_dim', 'std_dim',
                                   'the arithmetic mean of the dimension with its SD', False)}


def configuration_figures(study: Study, output: Path, points: pd.DataFrame, *, legend: list[tuple[str, ColorType]], scorers: list[str],
                          description: str, notes: tuple[str, ...], replicates: tuple[str, ...], rows: pd.DataFrame,
                          markersize: float = 3.5, extension_label: str | None = None) -> list[Made]:
    """The configurations figures of ``points`` against the shots and the dimension: a panel per system and epsilon_2, a line per setting.

    ``points``: a row per configuration and system (b, epsilon_1, epsilon_2 in Ha^2, scorer, means, bars, line, color, extension).
    ``legend``: the colour entries (label, colour). ``markersize``: small for a grid of hundreds of points.
    ``description``: the caption, its ``{quantity}`` (the x axis) and ``{panels}`` filled in here.
    ``extension_label``: the legend entry of the hollow extension points."""
    reference, hci = role_curves(read(output, 'cells'), 'headline'), figure_hci(output)
    declared_curves = benchmark_curves.declared(study)
    every_curve = read(output, 'benchmark_curves') if declared_curves else pd.DataFrame()
    curves = every_curve[every_curve.baseline.isin(benchmark_curves.drawn(study))] if len(every_curve) else every_curve
    per_system = study.sections.get('rounds_decided_during_the_run', {}).get('configurations_figures') == 'one_figure_per_system'
    systems = systems_of(study, points)
    parts = [[s] for s in systems] if per_system and len(systems) > 1 else [systems]
    columns = sorted(points.epsilon_2.dropna().unique(), reverse=True) or [None]
    made = []
    for axis, (x, _) in decided.FRONT_AXES.items():
        view = CONFIGURATION_AXES[axis]
        for part in parts:
            fig, axes = plots.grid(len(part), len(columns), panel=(4.8, 4.8) if per_system else (4.8, 3.9), sharex='row', sharey='row')
            frames = {}         # the shots axis: each panel's range of everything but random-CR, and its system
            for i, system in enumerate(part):
                for j, level in enumerate(columns):
                    ax = axes[i, j]
                    mine = points[points.system.astype(str) == system]
                    mine = mine[decided.is_level(mine.epsilon_2, level)] if level is not None else mine
                    lines = _setting_lines(ax, mine, x, markersize)
                    if lines:
                        _epsilon_1_labels(ax, lines, x, per_system)
                    _reference_curves(ax, study, reference, hci, system, view.reference_column, label=i == j == 0)
                    if len(curves):
                        # random-CR last: on the shots axis the frame keeps the other curves' range, as random-CR runs far off
                        framed_out = curves.baseline.isin(benchmark_curves.RANDOM_CR)
                        benchmark_curves_drawn(ax, curves[~framed_out], system, axis)
                        if view.random_cr_leaves_the_frame and framed_out.any():
                            frames[ax] = ((ax.dataLim.x0, ax.dataLim.x1, ax.dataLim.y0, ax.dataLim.y1), system)
                        benchmark_curves_drawn(ax, curves[framed_out], system, axis)
                    plots.loglog(ax, view.label if i == len(part) - 1 else '', ERROR if j == 0 else '', chem=study.chem_acc_ha)
                    title = plots.system_title(study, system)
                    # the level after a comma: plots.mark_sector_kinds moves it to the title's second line
                    ax.set_title(f'{title}, {decided.level_label(decided.admission_factor(study) or EPSILON_2_FACTOR, level)}' if level is not None
                                 else title, fontsize=plots.TITLE_SIZE)
            if frames:
                keep_the_frame(axes, frames)
                for ax, (_, system) in frames.items():
                    label_where_it_leaves(ax, curves, system, study)
            plots.place_point_labels(fig)
            place_labels_with_leaders(fig)
            _configuration_legend(axes[0, 0], points, legend, scorers, extension_label, per_system)
            plots.legend_below(fig, axes, columns=2)
            rows_and_columns = (f'per system (a row) and {decided.admission_symbol(study)} (a column)' if len(part) > 1 or not per_system else
                                f'{plots.system_title(study, part[0])}, per {decided.admission_symbol(study)} (a column)')
            caption, counts, note = benchmark_curves_text(study, every_curve, part, axis) if declared_curves else ('', (), ())
            if per_system:
                caption = (' The $\\epsilon_1$ labels give the power of ten in Ha; each sits where it covers the fewest points, a thin leader '
                           'to its point.' + caption)
            made.append(emit(fig, output, f'rounds_decided_during_the_run/configurations_vs_{axis}',
                             description.replace('{quantity}', view.quantity).replace('{panels}', rows_and_columns) + caption,
                             rows[rows.system.astype(str).isin(part)] if len(parts) > 1 else rows, notes=(*notes, *note),
                             replicates=(*replicates, *counts), view=f'_{slug(part[0])}' if len(parts) > 1 else ''))
    return made


def _setting_lines(ax: Axes, points: pd.DataFrame, x: str, markersize: float) -> list[tuple[pd.DataFrame, ColorType]]:
    """Draw each setting's points and line through its epsilon_1 levels; returns the lines of two levels or more, with their colour."""
    lines = []
    for _, g in points.groupby('line', sort=False):
        g = g.sort_values('epsilon_1', key=lambda v: -v.astype(float))
        color = g.color.iloc[0]
        marker = plots.scorer_style(g.scorer.iloc[0])[2]
        # above the reference curves: at the headline's own epsilon_2 the points sit on its markers
        if 'extension' in g and g.extension.any():
            # the extension's points hollow (their seeds differ from the complete grid's), the line through both
            ax.plot(g[x], g['error_after_rotation'], color=color, lw=.7, alpha=.8, zorder=3)
            for hollow, h in g.groupby('extension'):
                ax.plot(h[x], h['error_after_rotation'], ls='none', color=color, alpha=.8, zorder=3, marker=marker,
                        markersize=markersize * (1.3 if hollow else 1), markeredgewidth=.8 if hollow else 0,
                        markerfacecolor='none' if hollow else color)
        else:
            ax.plot(g[x], g['error_after_rotation'], color=color, lw=.7, alpha=.8, zorder=3,
                    marker=marker, markersize=markersize, markeredgewidth=0)
        if 'error_low' in g and g.error_low.notna().any():
            plots.error_bars(ax, g[x], g['error_after_rotation'], ylow=g['error_low'], yhigh=g['error_high'],
                             xerr=g[f'{x}_sd'] if f'{x}_sd' in g else None, color=color)
        if g.epsilon_1.notna().sum() > 1:
            lines.append((g, color))
    return lines


def _epsilon_1_labels(ax: Axes, lines: list[tuple[pd.DataFrame, ColorType]], x: str, per_system: bool) -> None:
    """Label the epsilon_1 levels along the line whose points lie farthest apart, so that each label sits by its point."""
    low, high = np.log10(ax.dataLim.min), np.log10(ax.dataLim.max)

    # points that coincide (runs ending after the same round) are one point with one label: a range of levels
    def distinct(line: tuple[pd.DataFrame, ColorType]) -> list[pd.DataFrame]:
        g = line[0]
        return [p for _, p in g.groupby([g[x].map('{:.9g}'.format), g['error_after_rotation'].map('{:.9g}'.format)], sort=False)]

    def gap(line: tuple[pd.DataFrame, ColorType]) -> float:
        points = distinct(line)
        if len(points) < 2:
            return -np.inf
        logs = np.log10([p[[x, 'error_after_rotation']].iloc[0].to_numpy(float) for p in points]) / np.maximum(high - low, 1e-9)
        return np.hypot(*np.diff(logs, axis=0).T).min()

    line = max(lines, key=gap)
    color = line[1]
    for point in distinct(line):       # the line's colour, darkened: the light ramp colours are faint as text
        levels = sorted(point.epsilon_1.astype(float), reverse=True)
        text = epsilon_1_text(levels, short=per_system)
        # one figure per system: the label may sit away from the crowd, a thin leader to its point (place_labels_with_leaders)
        leader = dict(arrowprops=dict(arrowstyle='-', lw=.5, color=.6 * np.asarray(color[:3]), shrinkA=1, shrinkB=2)) if per_system else {}
        ax.annotate(text, (point[x].iloc[0], point['error_after_rotation'].iloc[0]),
                    xytext=(4, 3), textcoords='offset points', color=.6 * np.asarray(color[:3]), fontsize=0.7 * plots.LEGEND_SIZE,
                    gid=LABEL_WITH_A_LEADER if per_system else plots.POINT_LABEL, **leader)


def _configuration_legend(ax: Axes, points: pd.DataFrame, legend: list[tuple[str, ColorType]], scorers: list[str],
                          extension_label: str | None, per_system: bool) -> None:
    """The legend entries on ``ax``: the colours, a grey marker per scorer, the hollow extension, the thin lines through epsilon_1."""
    for label, color in legend:
        ax.scatter([], [], s=30, color=color, marker='o', label=label)
    for scorer in scorers:
        ax.scatter([], [], s=30, color='dimgray', marker=plots.scorer_style(scorer)[2], label=plots.allocation_label(scorer))
    if extension_label:
        ax.scatter([], [], s=30, facecolors='none', edgecolors='dimgray', linewidths=.8, marker='o', label=extension_label)
    eps1 = sorted(points.epsilon_1.dropna().unique(), reverse=True)
    if len(eps1) > 1:
        ax.plot([], [], color='dimgray', lw=.7, label='Thin line: one setting through $\\epsilon_1 = '
                f'{decided.power_of_ten(float(eps1[0]))} \\to {decided.power_of_ten(float(eps1[-1]))}$ Ha (the same runs stopped later'
                + ('; the numbers on one line per panel: $\\epsilon_1$ in Ha)' if per_system else ')'))


def epsilon_1_text(levels: list[float], *, short: bool) -> str:
    """The label of a point at the epsilon_1 ``levels`` (Ha, largest first): with the symbol and unit, or ``short`` the powers alone."""
    if short:
        return '–'.join(f'${decided.power_of_ten(level)}$' for level in (levels[:1] if len(levels) == 1 else (levels[0], levels[-1])))
    return (decided.level_label(EPSILON_1_FACTOR, levels[0]) if len(levels) == 1 else
            f'$\\epsilon_1 = {decided.power_of_ten(levels[0])}$ to ${decided.power_of_ten(levels[-1])}$ Ha')


def benchmark_curves_drawn(ax: Axes, curves: pd.DataFrame, system: str, axis: str, names: Mapping[str, str] | None = None,
                           floor: float | None = None) -> None:
    """Draw ``system``'s benchmark curves on a panel: per baseline, the figure-mean error with one-SD bars against ``axis``.

    ``names``: the legend names by baseline (benchmark_curves.name when absent). ``floor``: the error axis's lower end; a point below it is a
    triangle on the bottom axis and its line leaves the frame there."""
    column, sd_column = CONFIGURATION_AXES[axis].benchmark_column, CONFIGURATION_AXES[axis].benchmark_sd_column
    mine = curves[curves.system.astype(str) == system]
    for baseline, g in mine.groupby('baseline', sort=False):
        g = g.sort_values('shots')
        color, marker, ls = benchmark_curves.STYLES.get(baseline, ('dimgray', 'o', '-'))
        xs = g[column]
        good = (xs > 0) & (g['error_mean'] > 0)
        ax.plot(xs[good], g['error_mean'][good], color=color, ls=ls, marker=marker, lw=1.3, markersize=plots.MARKER_SIZE,
                label=(names or {}).get(baseline, benchmark_curves.name(baseline)), gid=plots.REFERENCE, zorder=2.5,
                **(dict(markerfacecolor='white', markeredgewidth=1.0) if baseline in benchmark_curves.HOLLOW else {}))
        above = good & (g['error_mean'] >= floor) if floor else good
        if floor:
            nonpositive_marks(ax, xs.to_numpy(float), g['error_mean'].where(~(good & ~above), 0).to_numpy(float), color, hollow=baseline in benchmark_curves.HOLLOW)
        plots.error_bars(ax, xs.where(above), g['error_mean'], ylow=g['error_low'], yhigh=g['error_high'],
                         xerr=g[sd_column] if sd_column else None, color=color)


# the marks of each baseline as the captions name them (benchmark_curves.STYLES)
BENCHMARK_MARKS: dict[str, str] = {name: f'{colour} {marker}, {line}' for name, (colour, marker, line) in {
    'ucj_sqd_pooled_alpha_and_beta_strings': ('black', 'squares', 'solid line'), 'random_cr_pooled_alpha_and_beta_strings': ('green', 'triangles', 'dash-dot line'),
    'ucj_sqd': ('grey', 'hexagons', 'solid line'), 'random_cr': ('dark green', 'triangles pointing left', 'dash-dot line'),
    'ucj_sqd_sampled_determinants_only': ('black', 'open diamonds', 'dashed line'),
    'random_cr_sampled_determinants_only': ('green', 'open triangles pointing down', 'dash-dot-dot line')}.items()}
PRODUCT_TEXT: dict[bool, str] = {True: 'diagonalized in U x U, U the sampled alpha and beta strings pooled (the published SQD recipe)',
                False: 'diagonalized in A x B, the sampled alpha strings times the sampled beta strings'}
SAMPLED_DETERMINANTS_TEXT = 'diagonalized in the span of the sampled determinants only (no product of strings)'


def product_text(baseline: str) -> str:
    """The space a baseline's samples are diagonalized in, as its caption says it."""
    return (SAMPLED_DETERMINANTS_TEXT if baseline in benchmark_curves.SAMPLED_DETERMINANTS_ONLY
            else PRODUCT_TEXT[baseline in benchmark_curves.POOLED_ARMS])


def benchmark_curves_text(study: Study, curves: pd.DataFrame, systems: list[str], axis: str, *, frame: str | None = None,
                          chosen: list[str] | None = None, names: Mapping[str, str] | None = None) -> tuple[str, tuple[str, ...], tuple[str, ...]]:
    """The caption sentence, the seed lines and the rotation note of a figure's benchmark curves for ``systems``.

    ``curves``: every declared curve's points. ``frame``: the sentence on the panels' range (:func:`random_cr_text`).
    ``chosen``: the baselines drawn (the study's benchmark_curves_drawn when absent). ``names``: their names in the figure."""
    declared, chosen = benchmark_curves.declared(study), (benchmark_curves.drawn(study) if chosen is None else chosen)
    mine = curves[curves.system.astype(str).isin(systems)] if len(curves) else curves
    drawn = [b for b in chosen if len(mine) and b in set(mine.baseline)]
    in_the_csv_only = [b for b in declared if b not in chosen and len(mine) and b in set(mine.baseline)]
    ucj = study.sections.get('benchmark', {}).get('ucj', {})
    reps = ', '.join(str(r) for r in ucj.get('curve', {}).get('reps', []))
    spins = {(True,): 'on', (False,): 'off'}.get(tuple(ucj.get('curve', {}).get('split_spins', [])), 'as declared')
    texts, counts, seed_lines = [], [], []
    smallest = benchmark_curves.smallest_shots(study)
    for baseline in drawn:
        g = mine[mine.baseline == baseline]
        from_the_report = declared.get(baseline) == benchmark_curves.FROM_THE_REPORT
        product = product_text(baseline)
        if from_the_report:
            what = (f'the declared curve ([benchmark.ucj.curve]: {reps} UCJ repetitions, split spins {spins}), its energy '
                    + ('after its own rotation' if ucj.get('rotated', False) else 'before any rotation'))
        elif baseline in benchmark_curves.UCJ_SQD:
            what = f'{reps} UCJ repetitions, split spins on, {product}, no rotation'
        else:
            what = f'its last recovery iteration, {product}, no rotation'
        budgets = sorted(g.shots.astype(float).unique())
        what += (f'; shots {shots_label(budgets[0])} to {shots_label(budgets[-1])}' if len(budgets) > 1 else '') + (
            f' (from {shots_label(smallest[baseline])}: the study\'s benchmark_curves_smallest_shots)' if baseline in smallest else '')
        frames = ', '.join(dict.fromkeys(g.frame.astype(str)))
        sources = ', '.join(dict.fromkeys(g.source.astype(str)))
        seeds = _seeds_over_the_systems(study, g)
        texts.append(f'{_baseline_name(baseline, names)} ({BENCHMARK_MARKS.get(baseline, "")}; {what}; {frames} frame; seeds: {seeds}; '
                     f'from {sources})')
        counts.append(f'Seeds, {baseline_short_name(baseline, names)}: {seeds}')
        seed_lines.append((baseline, seeds))
    missing = [_baseline_name(b, names) for b in chosen if b not in drawn]
    spread = (f'a point the {stats.figure_error_mean_text()} over its seeds of the error with its one-SD bar and '
              + CONFIGURATION_AXES[axis].benchmark_spread)
    # an error below the eigensolver tolerance is drawn at it (references.attach_errors); random-CR gets there at 10 orbitals
    floor = benchmark_curves.DEFAULT_SOLVER_TOL_HA
    at_the_floor = len(mine) and bool((mine[mine.baseline.isin(drawn)].error_mean <= floor * (1 + 1e-9)).any())
    caption = (f' Benchmark curves (owner, 2026-11-25), each through its shot budgets, {spread}; every error from the one exact energy of '
               f'the system' + (f', an error below the eigensolver tolerance ({floor:g} Ha) drawn at it' if at_the_floor else '')
               + f': {"; ".join(texts)}.' if texts else ' Benchmark curves: none drawn.')
    if missing:
        caption += f' Not drawn (no data yet): {", ".join(missing)}.'
    if in_the_csv_only:
        # the A x B arms (the drawn pooled arms' samples, diagonalized in A x B) apart from the others
        apart = [b for b in in_the_csv_only if b not in benchmark_curves.POOLED_ARMS + benchmark_curves.SAMPLED_DETERMINANTS_ONLY]
        groups = [', '.join(_baseline_name(b, names) for b in apart)
                  + (' (the same samples diagonalized in A x B)' if any(b in benchmark_curves.POOLED_ARMS for b in drawn) else '') if apart else '',
                  ', '.join(_baseline_name(b, names) for b in in_the_csv_only if b not in apart)]
        caption += f' In csv/benchmark_curves.csv and the ratio csv only, not drawn: {"; ".join(g for g in groups if g)}.'
    caption += random_cr_text(study, mine[mine.baseline.isin(drawn)], systems, axis, frame=frame, names=names)
    if names is not None:
        counts = _seed_lines_by_count(seed_lines, names)
    rotated = ucj.get('rotated', False)
    unrotated = list(dict.fromkeys(baseline_method(b) for b in drawn if not (declared.get(b) == benchmark_curves.FROM_THE_REPORT and rotated)))
    note = (f'{", ".join(unrotated)} and HCI: energies without orbital rotation',) if unrotated else ()
    return caption, tuple(counts), (*note, *baseline_spin_lines(mine[mine.baseline.isin(drawn)] if len(mine) else mine))


# the methods whose two kinds (with the product of strings, sampled determinants only) a figure may name as one
BASELINE_METHODS: dict[str, tuple[str, ...]] = {'UCJ-SQD': benchmark_curves.UCJ_SQD, 'Random-CR': benchmark_curves.RANDOM_CR}


def baseline_spin_lines(points: pd.DataFrame) -> list[str]:
    """The box line of the drawn baselines' spin: their soft singlet penalty, the largest <S^2>, the spin-contaminated seeds."""
    if not len(points) or 'soft_singlet_penalty' not in points:
        return []
    lines = []
    for penalty, g in points.groupby(points['soft_singlet_penalty'].fillna(0.0), sort=True):
        methods = ', '.join(dict.fromkeys(baseline_method(b) for b in g.baseline))
        if not penalty:
            lines.append(f'{methods}: lowest root of any spin')
            continue
        line = (f'{methods}: singlet enforced by the soft penalty $\\lambda (S^2)^2$, $\\lambda$ = {penalty:g} Ha '
                f'(Robledo-Moreno et al. 2025)')
        if g['S2_max'].notna().any():
            line += f'; largest $\\langle S^2 \\rangle$ {g.S2_max.max():.2g}'
            contaminated = int(g['spin_contaminated_seeds'].fillna(0).sum())
            if contaminated:
                line += (f', {contaminated} seed-points spin-contaminated '
                         f'($\\langle S^2 \\rangle$ > {benchmark_curves.SPIN_CONTAMINATION_THRESHOLD:g})')
        lines.append(line)
    return lines


def baseline_method(baseline: str) -> str:
    """The method of a baseline (:data:`BASELINE_METHODS`), else its short name."""
    return next((method for method, kinds in BASELINE_METHODS.items() if baseline in kinds), benchmark_curves.SHORT_NAMES.get(baseline, baseline))


def _baseline_name(baseline: str, names: Mapping[str, str] | None) -> str:
    """A baseline as a caption sentence names it: by ``names``, else benchmark_curves.name."""
    return (names or {}).get(baseline, benchmark_curves.name(baseline))


def baseline_short_name(baseline: str, names: Mapping[str, str] | None) -> str:
    """A baseline as a seed line or a label names it: by ``names``, else its short name."""
    return (names or {}).get(baseline, benchmark_curves.SHORT_NAMES.get(baseline, baseline))


def _seeds_over_the_systems(study: Study, curve: pd.DataFrame) -> str:
    """A baseline's seed counts: once when every system has the same, else per system."""
    per_system = {s: benchmark_curves.seeds_text(h) for s, h in curve.groupby(curve.system.astype(str), sort=False)}
    if len(per_system) <= 1:
        return benchmark_curves.seeds_text(curve)
    if len(set(per_system.values())) == 1:
        return f'{next(iter(per_system.values()))} and system'
    return '; '.join(f'{plots.system_title(study, s)}: {t}' for s, t in per_system.items())


def _seed_lines_by_count(seed_lines: list[tuple[str, str]], names: Mapping[str, str]) -> list[str]:
    """One seed line per seed count, its baselines together; a method's two kinds named once.

    ``seed_lines``: (baseline, seeds text) pairs."""
    grouped: dict[str, list[str]] = {}
    for baseline, seeds in seed_lines:
        grouped.setdefault(seeds, []).append(baseline)
    counts = []
    for seeds, members in grouped.items():
        kinds = {m: [b for b in members if baseline_method(b) == m] for m in dict.fromkeys(baseline_method(b) for b in members)}
        if all(len(k) > 1 for k in kinds.values()):
            who = f'{" and ".join(kinds)}, each with and without the product of strings'
        else:
            who = ', '.join(f'{m} (with and without the product of strings)' if len(k) > 1 else baseline_short_name(k[0], names)
                            for m, k in kinds.items())
        counts.append(f'Seeds, {who}: {seeds}')
    return counts


RANDOM_CR_QUOTED_DRAWS = 1000      # the budget whose random-CR dimension the shots captions quote


def random_cr_text(study: Study, curves: pd.DataFrame, systems: list[str], axis: str, *, frame: str | None = None,
                   names: Mapping[str, str] | None = None) -> str:
    """The caption sentence on random-CR against the shots: per system, its dimension at the quoted draws and where it fills the space.

    Empty against the dimension or without random-CR. ``frame``: the sentence on the panels' range ('' if the caption has it)."""
    mine = curves[curves.baseline.isin(benchmark_curves.RANDOM_CR)] if len(curves) else curves
    if not CONFIGURATION_AXES[axis].random_cr_leaves_the_frame or mine.empty:
        return ''
    parts = []
    for system in systems:
        space = hilbert_space_dimension(study, system)
        for baseline, g in mine[mine.system.astype(str) == system].groupby('baseline', sort=False):
            quoted = g[np.isclose(g.shots.astype(float), RANDOM_CR_QUOTED_DRAWS)]
            where = whole_space_text(g, space)
            parts.append(f'{plots.system_title(study, system)}, {baseline_short_name(baseline, names)}: '
                         + (f'{quoted.mean_dim.iloc[0]:,.0f} determinants at {RANDOM_CR_QUOTED_DRAWS:,} draws, ' if len(quoted) else '')
                         + (f'the whole FCI space ({space:,}) {where[0]} (mean {where[1]:,.0f})' if where else 'never the whole FCI space'))
    frame = (' On the shots axis the panels keep the range of the QSENSE, stored-headline and UCJ-SQD points (main session, '
             '2026-11-25); random-CR leaves it where labelled.') if frame is None else frame
    return frame + ' At 10 orbitals random-CR diagonalizes (means over its seeds) ' + '; '.join(parts) + '.'


CONFIGURATION_LINES_TEXT = ('A thin line joins the $\\epsilon_1$ levels of one setting (every other setting at one level): they are the same '
                            'runs stopped at different rounds, the largest $\\epsilon_1$ first; its levels are labelled along one line per '
                            'panel, the one whose points lie farthest apart. The stored headline at fixed N (dashed, at its total budget N) '
                            'and, against the dimension, HCI (dotted) and the FCI dimension (dotted, vertical) are '
                            'references. Chemical accuracy: the horizontal line.')
CONFIGURATION_STOP_NOTE = ('A run ends after the first round that lowers $E_0$ by less than $\\epsilon_1$, which sets the number of rounds, not the '
                          'error; the shots it used are an outcome')
EXTENSION_REPEATS_TEXT = (' Some of its configurations repeat another one exactly (two $\\epsilon_1$ levels that end a run after the same round): '
                          'they are drawn on top of each other. The other figures and tables of the grid read the complete factorial only; the '
                          'effects of the extension levels are in their own tables.')


@figure_family(position=140)
def rounds_decided_during_the_run_configurations(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """The configurations figures of a grid without its score-floor runs, or of a first-runs study's arms when it has no grid runs."""
    every_scorer = read(output, 'factorial_runs')
    if every_scorer.empty:
        return rounds_decided_during_the_run_arm_configurations(study, data, output)
    runs, not_drawn = decided.drawn(every_scorer, study), decided.scorers_not_drawn_text(study, every_scorer)
    # extension runs join their settings' lines, hollow while their seeds differ from the complete grid's
    extension = decided.drawn(read(output, 'factorial_extension_runs'), study)
    hollow = len(extension) > 0 and (set(zip(extension.system.astype(str), extension.seed)) != set(zip(runs.system.astype(str), runs.seed)))
    configs = pd.concat([decided.configurations(runs, study).assign(extension=False),
                         *([decided.configurations(extension, study).assign(extension=hollow)] if len(extension) else [])], ignore_index=True)
    declared = decided.figure_factors(study)
    by_column = {f['column']: name for name, f in declared.items()}
    floor, epsilon_2 = by_column.get('shots_per_round_policy_score_floor'), by_column.get('sector_admission_threshold')
    if floor in configs:
        configs = configs[configs[floor].isna()]
    designs = [d for d in decided.designs(study) if d['name'] in set(configs.design)]
    if not designs:
        return []
    labels = experiment_labels(study)
    points, legend = [], []
    for k, design in enumerate(designs):
        b, eps1 = decided.shots_factor(design, study), decided.epsilon_1_factor(design, study)
        levels = declared[b]['levels']
        ramp = colormaps[POLICY_RAMPS[k % len(POLICY_RAMPS)]]
        colors = {level: ramp_color(ramp, i, len(levels)) for i, level in enumerate(levels)}
        legend += [(f'{labels.get(design["experiment"], design["name"])}: $b = {decided.power_of_ten(float(level))}$', colors[level]) for level in levels]
        mine = configs[configs.design == design['name']]
        mine = mine.merge(configuration_spreads(pd.concat([runs, extension], ignore_index=True), design), on=['system', *design['factors']],
                          how='left', validate='one_to_one')
        setting = [f for f in design['factors'] if f != eps1]
        points.append(pd.DataFrame({
            'system': mine.system, 'b': mine[b].astype(float), 'scorer': mine['allocation_scorer'],
            'epsilon_1': mine[eps1].astype(float) if eps1 else np.nan, 'epsilon_2': mine[epsilon_2].astype(float) if epsilon_2 else np.nan,
            'mean_shots_used': mine.mean_shots_used, 'mean_dimension': mine.mean_dimension, 'error_after_rotation': mine.error_after_rotation,
            'error_low': mine.error_low, 'error_high': mine.error_high, 'mean_shots_used_sd': mine.mean_shots_used_sd,
            'mean_dimension_sd': mine.mean_dimension_sd,
            'line': [f'{design["name"]} {key}' for key in mine[setting].astype(str).agg(' '.join, axis=1)],
            'color': [colors[level] for level in mine[b]], 'extension': mine.extension}))
    description = ('Every configuration of the grid without a score floor: {panels}, the '
                   f'geometric mean over its seeds ({decided.seeds_text(runs, study)}) of the error after rotation (Ha) against the mean over the '
                   'same seeds of {quantity}, a point per configuration (colour: the shot policy and its b, darker for a larger b; marker: the '
                   'allocation scorer); error bars: one standard deviation over the seeds in both directions (of the error: the geometric '
                   'mean times and divided by the geometric standard deviation). ' + CONFIGURATION_LINES_TEXT +
                   ' Not drawn (owner, 2026-11-24): the runs with a score floor (every run of the lowest-scored policy).' + not_drawn)
    replicates, extension_label = (f'Seeds: {decided.seeds_text(runs, study)}',), None
    if len(extension) and not hollow:
        description += (f' The extension of the grid (2026-11-24), every configuration at {extension_text(study, extension)}, is drawn like '
                        'the complete grid (the same seeds).' + EXTENSION_REPEATS_TEXT)
    elif len(extension):
        seeds = decided.seeds_text(extension, study)
        description += (f' Hollow: the extension of the grid (2026-11-24), every configuration at {extension_text(study, extension)}, its seeds '
                        f'{seeds}, each point that configuration\'s geometric mean over them; a line through filled and hollow points joins '
                        'means over different seeds.' + EXTENSION_REPEATS_TEXT)
        replicates += (f'Hollow points (extension): seeds {seeds}',)
        extension_label = f'Hollow: the extension (seeds: {seeds.split(" per system")[0]} per system)'
    conditions = [c for d in designs for c in (d['condition'], *d['joined_conditions'], *d['extension_conditions'])]
    return configuration_figures(study, output, pd.concat(points, ignore_index=True), legend=legend,
                                 scorers=declared.get('allocation_scorer', {}).get('levels', []), description=description,
                                 notes=(CONFIGURATION_STOP_NOTE, 'Runs with a score floor not drawn'),
                                 replicates=replicates, rows=decided.drawn(data[data.condition.isin(conditions)], study),
                                 extension_label=extension_label)


# a point's one-SD bars and the entries of decided.figure_point they come from
SPREAD_COLUMNS: tuple[tuple[str, str], ...] = (('error_low', 'error_after_rotation_low'), ('error_high', 'error_after_rotation_high'),
                                               ('mean_shots_used_sd', 'shots_used_sd'), ('mean_dimension_sd', 'dimension_sd'))


def configuration_spreads(runs: pd.DataFrame, design: Mapping[str, Any]) -> pd.DataFrame:
    """Per system and configuration of ``design``: the one-SD bars of error, shots and dimension over its seeds (NaN with one seed)."""
    rows = []
    for key, g in runs[runs['design'] == design['name']].groupby(['system', *design['factors']], sort=False):
        point, several = decided.figure_point(g), g['seed'].nunique() > 1
        rows.append({**dict(zip(['system', *design['factors']], key)),
                     **{column: point[source] if several else np.nan for column, source in SPREAD_COLUMNS}})
    return pd.DataFrame(rows, columns=['system', *design['factors'], *dict(SPREAD_COLUMNS)])


def extension_text(study: Study, extension: pd.DataFrame) -> str:
    """The grid's extension in words: its extension levels, and the shot policies and allocation scorers of its runs ``extension``."""
    levels = ' or '.join(', '.join(decided.level_label(f, level) for level in f['extension_levels'])
                         for f in decided.factors(study).values() if f.get('extension_levels'))
    labels = experiment_labels(study)
    policies = ', '.join(labels.get(d['experiment'], d['name']) for d in decided.designs(study) if d['name'] in set(extension.design))
    scorers = ' and '.join(plots.scorer_style(s)[0] for s in dict.fromkeys(extension.scorer))     # a scorer's label holds commas
    return f'{levels}, for {policies} with the shot allocation scorers {scorers} only'


def rounds_decided_during_the_run_arm_configurations(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """The configurations figures of a first-runs study: a point per setting of the highest-scored policy's arms, by the commonest admission scorer."""
    arms = study.sections.get('rounds_decided_during_the_run', {}).get('arms', {})
    if not arms:
        return []
    every_scorer = pd.concat([decided.arm_rows(study, data, arm) for arm in arms], ignore_index=True)
    rows, not_drawn = decided.drawn(every_scorer, study), decided.scorers_not_drawn_text(study, every_scorer)
    rows = rows[rows.shots_per_round_policy == 'fixed_shots_to_highest_scored_state']
    if rows.empty:
        return []
    admission = rows.sector_admission_scorer.mode().iloc[0]
    other_admission = sorted(set(rows.arm[rows.sector_admission_scorer != admission]))
    rows = rows[rows.sector_admission_scorer == admission]
    keys = ['b', 'epsilon_1', 'epsilon_2', 'scorer']
    rows = rows.assign(b=rows.shots_per_round_policy_fixed_shots.astype(float), epsilon_1=rows[decided.EPSILON_1].astype(float),
                       epsilon_2=rows.sector_admission_threshold.astype(float))
    levels = sorted(rows.b.unique())
    ramp = colormaps[POLICY_RAMPS[0]]
    colors = {level: ramp_color(ramp, i, len(levels)) for i, level in enumerate(levels)}
    points = []
    for (system, *key), g in rows.groupby(['system', *keys], sort=False):
        g = g.drop_duplicates(['jsonl', 'line']) if {'jsonl', 'line'} <= set(g) else g       # a run in two arms counts once
        point, several = decided.figure_point(g), g.seed.nunique() > 1
        points.append({'system': system, **dict(zip(keys, key)), 'mean_shots_used': point['shots_used'], 'mean_dimension': point['dimension'],
                       'error_after_rotation': point['error_after_rotation'],
                       **{column: point[source] if several else np.nan for column, source in SPREAD_COLUMNS},
                       'line': f'{key[0]} {key[2]} {key[3]}', 'color': colors[key[0]]})
    # the seeds of each arm, per system where they differ
    seeds = {}
    for arm, g in rows.groupby('arm', sort=False):
        counts = g.groupby(g.system.astype(str)).seed.nunique()
        most = int(counts.max())
        fewer = ', '.join(f'{n} at {plots.system_title(study, s)}' for s, n in counts.items() if n != most)
        seeds.setdefault(f'{most} ({fewer})' if fewer else str(most), []).append(arm)
    seeds_line = 'Seeds: ' + '; '.join(f'{", ".join(names)}: {text}' for text, names in seeds.items())
    left_out = 'the lowest-scored arms (those with a score floor, owner 2026-11-24; those without one used up to 1e15 shots at 14 orbitals)'
    if other_admission:
        left_out += f', and {", ".join(other_admission)}, which admit sectors by another scorer at the same threshold'
    description = ('Every arm of the first runs in which the highest-scored state gets b shots each round: {panels}, '
                   'the geometric mean over its seeds of the error after rotation (Ha) against the mean over the '
                   'same seeds of {quantity}, a point per setting (colour: b, darker for a larger b; marker: the allocation scorer); error bars: '
                   'one standard deviation over the seeds in both directions, where a point has several. ' + CONFIGURATION_LINES_TEXT +
                   f' {seeds_line}. Not drawn: {left_out}.' + not_drawn)
    return configuration_figures(study, output, pd.DataFrame(points), legend=[(f'$b = {decided.power_of_ten(level)}$', colors[level]) for level in levels],
                                 scorers=[s for s in (decided.allocation_scorers_drawn(study) or sorted(set(rows.scorer))) if s in set(rows.scorer)],
                                 description=description,
                                 notes=(CONFIGURATION_STOP_NOTE, 'The highest-scored state gets b shots each round'),
                                 replicates=(seeds_line,), rows=rows, markersize=6)


# the variance-share bars: the seed, each factor (fixed colour order), the two-factor interactions together and the rest
SHARE_COLORS = {'seed': '#7f7f7f', 'two-factor interactions': '#c7c7c7', 'rest': '#ececec'}


@figure_family(position=150)
def rounds_decided_during_the_run_supporting_measures(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """The grid's supporting figures: variance shares per factor, heat maps of two settings at a time, rounds run against epsilon_1."""
    every_scorer = read(output, 'factorial_runs')
    if every_scorer.empty:
        return []
    runs, not_drawn = decided.drawn(every_scorer, study), decided.scorers_not_drawn_text(study, every_scorer)
    declared, designs = decided.figure_factors(study), decided.designs(study)
    systems = systems_of(study, runs)
    rows = decided.drawn(data[data.condition.isin([c for d in designs for c in (d['condition'], *d['joined_conditions'])])], study)
    seeds = f'Seeds: {decided.seeds_text(runs, study)}'
    made = _variance_shares_figures(study, output, runs, declared, designs, systems, rows, seeds, not_drawn)
    made += _two_settings_figures(study, output, runs, declared, designs, systems, rows, seeds, not_drawn)
    made.append(_rounds_run_figure(study, output, runs, declared, designs, systems, rows, seeds, not_drawn))
    return made


def _variance_shares_figures(study: Study, output: Path, runs: pd.DataFrame, declared: Mapping[str, Mapping[str, Any]],
                             designs: list[Mapping[str, Any]], systems: list[str], rows: pd.DataFrame, seeds: str, not_drawn: str) -> list[Made]:
    """The variance-shares figure: each factor's share of the sum of squares per outcome, design and system; [] without shares."""
    shares = decided.variance_shares(runs, study)
    if not len(shares):
        return []
    fig, axes = plots.grid(len(designs), len(systems), panel=(4.6, 2.9))
    outcomes = [decided.CRITERIA[o][1] for o in decided.VARIANCE_OUTCOMES]
    columns = list(dict.fromkeys(declared[f]['column'] for d in designs for f in d['factors']))
    by_column = {column: plots.VARIANT_COLORS[k % len(plots.VARIANT_COLORS)] for k, column in enumerate(columns)}
    drawn = set()
    for i, design in enumerate(designs):
        colors = {f: by_column[declared[f]['column']] for f in design['factors']}
        for j, system in enumerate(systems):
            ax = axes[i, j]
            mine = shares[(shares.design == design['name']) & (shares.system.astype(str) == system) & shares.term.notna()]
            grouped = mine.assign(part=mine.term.where(~mine.term.str.contains(' x '), 'two-factor interactions'))
            left = np.zeros(len(decided.VARIANCE_OUTCOMES))
            for part in ['seed', *design['factors'], 'two-factor interactions', 'rest']:
                width = np.array([grouped[(grouped.outcome == o) & (grouped.part == part)].share.sum() for o in decided.VARIANCE_OUTCOMES])
                label = declared[part]['label'] if part in declared else part.capitalize()
                key = declared[part]['column'] if part in declared else part
                ax.barh(range(len(outcomes)), width, left=left, color=colors.get(part, SHARE_COLORS.get(part)), edgecolor='white', lw=1,
                        label=label if key not in drawn else None)
                drawn.add(key)
                left += width
            ax.set_yticks(range(len(outcomes)), outcomes if j == 0 else [''] * len(outcomes))
            ax.invert_yaxis()
            ax.set_xlim(0, 1)
            if i == len(designs) - 1:
                ax.set_xlabel('Share of the total sum of squares')
            # the policy on the title's second line (plots.mark_sector_kinds keeps it there)
            ax.set_title(f'{plots.system_title(study, system)}: {labels_of(study, design)}', fontsize=plots.TITLE_SIZE)
    plots.legend_below(fig, axes, columns=4)
    return [emit(fig, output, 'rounds_decided_during_the_run/variance_shares', 'Which factor moves an outcome most: per shot policy (a row; '
                 'its name in the panel titles) and system, least squares of log10 of each outcome with the seed as a block, every main effect and every two-factor '
                 'interaction; the bar is split into the shares of the total sum of squares of the seed, each factor, the two-factor '
                 'interactions together (the table lists each one) and the rest (higher interactions and scatter). The design is balanced '
                 '(the table says when a cell is missing), so the shares do not depend on the order of the terms. No test is made from it.'
                 + not_drawn,
                 rows, replicates=(seeds,))]


def _two_settings_figures(study: Study, output: Path, runs: pd.DataFrame, declared: Mapping[str, Mapping[str, Any]],
                          designs: list[Mapping[str, Any]], systems: list[str], rows: pd.DataFrame, seeds: str, not_drawn: str) -> list[Made]:
    """Heat maps of each energy criterion over two settings at a time, one figure per design and criterion."""
    made = []
    pairs = decided.two_settings(runs, study)
    for design in designs:
        for criterion in [c for c in decided.ENERGY_CRITERIA if c in set(pairs.criterion)]:
            mine = pairs[(pairs.design == design['name']) & (pairs.criterion == criterion)]
            settings = list(dict.fromkeys(zip(mine['first'], mine['second'])))
            if not settings:
                continue
            fig, axes = plots.grid(len(systems), len(settings), panel=(3.6, 3.1))
            finite = np.log10(mine.geometric_mean[mine.geometric_mean > 0])
            limit = max(float(np.abs(finite).max()) if len(finite) else 1.0, 0.05)
            for i, system in enumerate(systems):
                for j, (first, second) in enumerate(settings):
                    ax = axes[i, j]
                    g = mine[(mine.system.astype(str) == system) & (mine['first'] == first) & (mine['second'] == second)]
                    rows_levels, cols_levels = declared[first]['levels'], declared[second]['levels']
                    grid_values = np.full((len(rows_levels), len(cols_levels)), np.nan)
                    for _, cell in g.iterrows():
                        r = next(k for k, v in enumerate(rows_levels) if decided.is_level(pd.Series([cell.level_first]), v)[0])
                        c = next(k for k, v in enumerate(cols_levels) if decided.is_level(pd.Series([cell.level_second]), v)[0])
                        grid_values[r, c] = cell.geometric_mean
                    image = ax.imshow(np.log10(grid_values), cmap='coolwarm', vmin=-limit, vmax=limit, aspect='auto')
                    for (r, c), value in np.ndenumerate(grid_values):
                        if np.isfinite(value):
                            ax.text(c, r, f'{value:.2g}', ha='center', va='center', fontsize=0.75 * plots.LEGEND_SIZE)
                    ax.set_xticks(range(len(cols_levels)), [decided.tick_label(declared[second], v) for v in cols_levels], rotation=25, ha='right')
                    ax.set_yticks(range(len(rows_levels)), [decided.tick_label(declared[first], v) for v in rows_levels])
                    ax.set(xlabel=decided.axis_label(declared[second]), ylabel=decided.axis_label(declared[first]))
                    ax.set_title(plots.system_title(study, system), fontsize=plots.TITLE_SIZE)
            fig.colorbar(image, ax=axes, shrink=.5, label=colour_bar_label(f'log$_{{10}}$ of ({decided.CRITERIA[criterion][1]})', len(systems)))
            plots.subtitle(fig, f'Each cell: (a run\'s error after rotation) / ({RATIO_DENOMINATORS[criterion]}); geometric mean over the seeds and '
                                'the other settings. Below 1 (blue): the run beats it')
            made.append(emit(fig, output, f'rounds_decided_during_the_run/two_settings_{design["name"]}_{criterion}', f'Two settings at a time, '
                             f'{labels_of(study, design)}: per system and pair of settings (plan section 4), the geometric mean over the seeds and '
                             f'the combinations of the other factors of the ratio {decided.CRITERIA[criterion][1]} (the number in each cell; colour: '
                             'its log10, blue below 1, red above). Every allocation scorer here has no amplitude access. A cell whose runs lie outside '
                             'the reference\'s stored points is empty.' + not_drawn,
                             rows, replicates=(seeds,)))
    return made


def _rounds_run_figure(study: Study, output: Path, runs: pd.DataFrame, declared: Mapping[str, Mapping[str, Any]],
                       designs: list[Mapping[str, Any]], systems: list[str], rows: pd.DataFrame, seeds: str, not_drawn: str) -> Made:
    """Rounds run against epsilon_1 per shot policy and system: the mean over the runs with one-SD bars."""
    eps1 = next(f for f in declared if declared[f]['column'] == 'rounds_policy_energy_lowering_threshold')
    levels = declared[eps1]['levels']
    fig, axes = panels(study, systems, panel=(4.0, 3.3))
    for j, system in enumerate(systems):
        ax = axes[0, j]
        for k, design in enumerate(designs):
            g = runs[(runs.design == design['name']) & (runs.system.astype(str) == system)]
            # the arithmetic mean over the runs, with one SD
            q = np.array([(r.mean(), r.std(ddof=1)) for r in (g[decided.is_level(g[eps1], level)].rounds_used for level in levels)])
            color = plots.VARIANT_COLORS[k % len(plots.VARIANT_COLORS)]
            ax.errorbar(np.arange(len(levels)) + 0.08 * (k - (len(designs) - 1) / 2), q[:, 0], yerr=q[:, 1],
                        color=color, marker='os'[k % 2], lw=1.6, capsize=3, label=labels_of(study, design) if j == 0 else None)
        ax.set_xticks(range(len(levels)), [decided.level_label(declared[eps1], v) for v in levels])
        ax.set_xlim(-.5, len(levels) - .5)
        ax.yaxis.set_major_locator(MaxNLocator(integer=True))
        ax.set(xlabel='Energy-lowering threshold $\\epsilon_1$ (Ha)', ylabel='Rounds run')
        ax.set_title(plots.system_title(study, system), fontsize=plots.TITLE_SIZE)
    plots.legend_below(fig, axes, columns=1)
    return emit(fig, output, 'rounds_decided_during_the_run/rounds_run_by_energy_lowering_threshold', 'Rounds run against the energy-lowering '
                'threshold $\\epsilon_1$, per shot policy and system: the arithmetic mean over the runs of every other setting, with one-SD '
                'error bars; the line joins the same runs stopped at different rounds. A run ends after the first round that lowers $E_0$ by '
                'less than $\\epsilon_1$, or before a round that funds no '
                'state (no_score_left; the table gives the stop reasons).' + not_drawn, rows, replicates=(seeds,))


@figure_family(position=160)
def rounds_decided_during_the_run_surfaces(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """Per declared surface and system, heat maps of the error after rotation (mHa): a panel per epsilon_1, b against epsilon_2, the grid's
    and the extension's levels together."""
    runs = pd.concat([read(output, 'factorial_runs'), read(output, 'factorial_extension_runs')], ignore_index=True)
    groups = decided.surface_groups(study)
    if runs.empty or not groups:
        return []
    declared = {name: decided.with_extension_levels(f) for name, f in decided.factors(study).items()}
    by_name, made = {d['name']: d for d in decided.designs(study)}, []
    chem = 1e3 * study.chem_acc_ha
    for group in groups:
        design = by_name[group['design']]
        b, eps1, eps2 = decided.surface_factors(design, study)
        cells = decided.surface_cells(runs, study, group)
        held = ', '.join(decided.level_label(declared[name], level) for name, level in group.get('held', {}).items())
        mine = runs[runs.design == design['name']]
        for name, level in group.get('held', {}).items():
            mine = mine[decided.is_level(mine[name], level)]
        seeds = f'Seeds: {decided.seeds_text(mine, study)}'
        rows = data[data.condition.isin([design['condition'], *design['joined_conditions'], *design['extension_conditions']])]
        notes = (group['title'], f'Held: {held}', CONFIGURATION_STOP_NOTE)
        b_levels, eps2_levels = declared[b]['levels'], declared[eps2]['levels']
        eps1_levels = [level for level in declared[eps1]['levels'] if len(rows_at(cells, {eps1: level}))]
        systems = systems_of(study, cells)
        for system in systems:
            made.append(_surface_figure(study, output, group, cells[cells.system.astype(str) == system], system, declared, (b, eps1, eps2),
                                        (b_levels, eps1_levels, eps2_levels), chem, held, rows[rows.system.astype(str) == system], notes, seeds,
                                        view=f'_{slug(system)}' if len(systems) > 1 else ''))
    return made


SURFACE_COLUMNS = 4      # panels per row of a surface figure


def _surface_figure(study: Study, output: Path, group: Mapping[str, Any], cells: pd.DataFrame, system: str,
                    declared: Mapping[str, Mapping[str, Any]], factors: tuple[str, str, str], levels: tuple[list[Any], list[Any], list[Any]],
                    chem: float, held: str, rows: pd.DataFrame, notes: tuple[str, ...], seeds: str, view: str) -> Made:
    """One system's heat maps: a panel per epsilon_1 level (:data:`SURFACE_COLUMNS` per row), b (rows) against epsilon_2 (columns), the colour
    the error after rotation (mHa) on one scale for the figure, chemical accuracy marked on the colour bar."""
    b, eps1, eps2 = factors
    b_levels, eps1_levels, eps2_levels = levels
    mha = 1e3 * cells['error_after_rotation'].to_numpy(float)
    norm, cmap = LogNorm(vmin=float(np.nanmin(mha)), vmax=float(np.nanmax(mha))), colormaps['Purples']
    marked = norm.vmin <= chem <= norm.vmax
    columns = min(SURFACE_COLUMNS, len(eps1_levels))
    fig, axes = plots.grid(-(-len(eps1_levels) // columns), columns, panel=(3.3, 2.9))
    for k, level in enumerate(eps1_levels):
        ax = axes[k // columns, k % columns]
        values = np.full((len(b_levels), len(eps2_levels)), np.nan)
        for (r, c), _ in np.ndenumerate(values):
            g = rows_at(cells, {b: b_levels[r], eps1: level, eps2: eps2_levels[c]})
            values[r, c] = 1e3 * g['error_after_rotation'].iloc[0] if len(g) else np.nan
        ax.imshow(values, origin='lower', cmap=cmap, norm=norm, aspect='auto')
        for (r, c), v in np.ndenumerate(values):
            if np.isfinite(v):
                ax.text(c, r, f'{v:.2g}', ha='center', va='center', fontsize=0.8 * plots.LEGEND_SIZE, color='white' if norm(v) > .6 else 'black')
        # turned as the two-settings heat maps' ticks: the square roots under the levels overlap on a narrow panel
        ax.set_xticks(range(len(eps2_levels)), [decided.tick_label(declared[eps2], v) for v in eps2_levels], rotation=25, ha='right')
        ax.set_yticks(range(len(b_levels)), [decided.tick_label(declared[b], v) for v in b_levels])
        ax.set(xlabel=decided.axis_label(declared[eps2]), ylabel=decided.axis_label(declared[b]) if k % columns == 0 else '')
        ax.set_title(f'{plots.system_title(study, system)}: {decided.level_label(declared[eps1], level)}', fontsize=plots.TITLE_SIZE)
    plots.hide_unused(axes, len(eps1_levels))
    bar = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), ax=axes, shrink=.7,
                       label=colour_bar_label(f'Error after rotation (mHa), {stats.figure_error_mean_text()} over the seeds', axes.shape[0]))
    if marked:
        bar.ax.axhline(chem, color='black', lw=1.6)
        bar.ax.annotate('Chemical\naccuracy', (0, chem), xytext=(-3, 0), textcoords='offset points', ha='right', va='center',
                        fontsize=plots.REFERENCE_SIZE, annotation_clip=False)
    what = (f'the {stats.figure_error_mean_text()} over the seeds of the error after rotation (mHa) at every combination of the fixed shots b, the '
            f'energy-lowering threshold $\\epsilon_1$ and the sector admission threshold $\\epsilon_2$ (the grid\'s levels and the '
            f'extension\'s together), with {held}; the colour is the error on one scale for the figure'
            + (', chemical accuracy the black line on the colour bar' if marked else f' (every cell below chemical accuracy, {chem:g} mHa)'))
    return emit(fig, output, f'rounds_decided_during_the_run/error_over_b_epsilon_1_and_epsilon_2_{group["name"]}',
                f'{group["title"]}, {plots.system_title(study, system)}: per energy-lowering threshold (a panel), {what}; in each panel b (rows) '
                f'against $\\epsilon_2$ (columns), the error written in the cell. The $\\epsilon_1$ levels at one b and $\\epsilon_2$ are the '
                f'same runs stopped at different rounds: $\\epsilon_1$ sets the number of rounds, not the error.', rows, notes=notes,
                replicates=(seeds,), view=view)
