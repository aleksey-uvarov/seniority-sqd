"""The benchmark figures after every round (``[[rounds_decided_during_the_run.benchmark_after_every_round]]``;
sqdlab.benchmark_after_every_round): a QSENSE curve per b through its rounds beside HCI and the block's benchmark curves.
"""
from __future__ import annotations
from collections.abc import Mapping
from pathlib import Path
from typing import Any
import numpy as np
import pandas as pd
from . import benchmark_after_every_round, benchmark_curves
from . import plots
from . import stats
from .config import Study
from . import rounds_decided_during_the_run as decided
from .seniority import dimension_lines as sector_dimension_lines
from .store import read
from .figures_shared import DIMENSION, dimension_lines, emit, ERROR, figure_hci, hci_curves, hci_options, Made
from .figures_configurations import benchmark_curves_drawn, benchmark_curves_text, CONFIGURATION_STOP_NOTE
from .figures_label_placement import FRAME_MARGIN, label_a_curve_where_it_leaves, whole_space_text

# the QSENSE curves of the benchmark figures after every round (owner, 2026-11-25): one vivid colour and marker per b, the smallest b first
# (not blue for it: the larger b continues the stored headline's electric blue); HCI keeps pink and grey, UCJ-SQD black, random-CR green
AFTER_EVERY_ROUND_STYLES = (('#FF8C00', 'D'), ('#1F51FF', 'o'), ('#7B2CBF', 's'), ('#E3170A', '^'))
AFTER_ROTATION_MARKER = '*'
# the line of a study's box that names the QSENSE energies its figures draw, and what these figures draw instead (main session, 2026-11-25)
QSENSE_ENERGIES_LINE = 'QSENSE energies:'
AFTER_EVERY_ROUND_ENERGIES = 'QSENSE energies: after every round, before the orbital rotation (the curves); after the rotation at the end of the run (the stars)'
# the bars of a curve of up to ~100 close points: thin, without caps and half transparent, so that the curve through the means stays legible
AFTER_EVERY_ROUND_BARS = dict(elinewidth=.6, capsize=0, alpha=.4)


def log_span(values: list[Any]) -> tuple[float, float]:
    """The range of the positive finite values of ``values`` (a list of arrays) with a margin of :data:`FRAME_MARGIN` of its log span on
    either side."""
    v = np.concatenate([np.atleast_1d(np.asarray(a, float)) for a in values])
    v = np.log10(v[np.isfinite(v) & (v > 0)])
    margin = FRAME_MARGIN * max(v.max() - v.min(), 1e-9)
    return 10 ** (v.min() - margin), 10 ** (v.max() + margin)


def coincident_stars_text(ends: pd.DataFrame, x: str) -> str:
    """The caption's sentence on after-rotation stars that lie on each other: the same mean ``x`` and error after rotation to 1 % (on a
    log panel they overlap; e.g. b levels whose runs end in the same space); empty when none do."""
    ends = ends.sort_values('b').reset_index(drop=True)
    groups, placed = [], set()
    for i, a in ends.iterrows():
        if i in placed:
            continue
        group = [j for j, c in ends.iterrows() if j not in placed and np.isclose(c[x], a[x], rtol=1e-2) and np.isclose(c.error_after, a.error_after, rtol=1e-2)]
        placed.update(group)
        groups.append(list(ends.b[group]))
    return ''.join(f'The stars of {" and ".join(f"$b = {decided.power_of_ten(float(b))}$" for b in g)} coincide (the same mean final '
                   f'{"dimension" if x == "dimension" else "shots"} and error after rotation to 1 %); the last drawn hides the others. '
                   for g in groups if len(g) > 1)


# the panels of a benchmark figure after every round share the y axis when each panel's own range covers at least this share (in
# decades) of their union: no panel is squeezed into less than two thirds of its height (main session, 2026-11-25)
SHARED_Y_SHARE = 2 / 3


def after_every_round_frame(means: pd.DataFrame, ends: pd.DataFrame, x: str, x_sd: str, end_x: str, extra_x: list[float],
                            chem: float | None) -> tuple[tuple[float, float], tuple[float, float]]:
    """A panel's frame (x and y limits): the QSENSE points with their bars (both ways) and stars with their bars, chemical accuracy and
    ``extra_x`` (the Hilbert space against the dimension), with the usual margin."""
    xs = [means[x], means[x] - means[x_sd].fillna(0), means[x] + means[x_sd].fillna(0), ends[end_x], np.asarray(extra_x, float)]
    ys = [means.error_low, means.error_high, ends.error_after_low, ends.error_after_high, np.asarray([chem] if chem else [], float)]
    return log_span(xs), log_span(ys)


def shared_y(frames: list[tuple[tuple[float, float], tuple[float, float]]]) -> tuple[float, float] | None:
    """The y range every panel takes: the union of the panels' own ranges when each covers at least :data:`SHARED_Y_SHARE` of it (in
    decades; one panel: its own), else None (each panel its own range)."""
    spans = np.log10(np.array([f[1] for f in frames], float))
    low, high = spans[:, 0].min(), spans[:, 1].max()
    if ((spans[:, 1] - spans[:, 0]) / max(high - low, 1e-9)).min() >= SHARED_Y_SHARE:
        return 10 ** low, 10 ** high
    return None


def after_every_round_figure(study: Study, output: Path, block: Mapping[str, Any], systems: list[str], axis: str, means: pd.DataFrame,
                             ends: pd.DataFrame, every_curve: pd.DataFrame, hci: pd.DataFrame, rows: pd.DataFrame) -> Made:
    """One benchmark figure of a block (:func:`rounds_decided_during_the_run_benchmark_after_every_round`) against one x axis: a panel per
    system of ``systems`` (owner, 2026-11-25: "all three geometries of N2 in the same figure"), one legend and one box."""
    if axis == 'dimension':
        x, x_sd, end_x, xlabel = 'dimension', 'dimension_sd', 'dimension', DIMENSION + ',\nmean over the seeds'
        quantity = 'the diagonalized dimension'
    else:
        x, x_sd, end_x, xlabel = 'shots_so_far', 'shots_so_far_sd', 'shots_used', 'Total shots so far,\nmean over the seeds'
        quantity = 'the total shots so far'
    listed = list(block['benchmark_curves'])
    curves = every_curve[every_curve.baseline.isin(listed)] if len(every_curve) else every_curve
    names = {b: benchmark_curves.KIND_NAMES.get(b, benchmark_curves.name(b)) for b in listed}
    levels = sorted(float(b) for b in block['b_levels'])
    spaces = {s: int(sector_dimension_lines(study, s, [])[0][1]) for s in systems}
    mine = {s: (means[means.system.astype(str) == s], ends[ends.system.astype(str) == s]) for s in systems}
    frames = [after_every_round_frame(*mine[s], x, x_sd, end_x, [spaces[s]] if axis == 'dimension' else [], study.chem_acc_ha) for s in systems]
    y_range = shared_y(frames)
    several = len(systems) > 1
    fig, axes = plots.grid(1, len(systems), panel=(5.0, 4.8) if several else (7.0, 5.0), sharey='row' if y_range and several else False)
    for j, system in enumerate(systems):
        ax, (m, e) = axes[0, j], mine[system]
        for k, level in enumerate(levels):
            color, marker = AFTER_EVERY_ROUND_STYLES[k % len(AFTER_EVERY_ROUND_STYLES)]
            g, end = m[np.isclose(m.b, level)].sort_values('round'), e[np.isclose(e.b, level)]
            if g.empty:
                continue
            ax.plot(g[x], g.error_mean, color=color, lw=.8, marker=marker, markersize=3, markeredgewidth=0, zorder=4,
                    label=f'QSENSE, $b = {decided.power_of_ten(level)}$: after every round (before the orbital rotation)')
            plots.error_bars(ax, g[x], g.error_mean, ylow=g.error_low, yhigh=g.error_high, xerr=g[x_sd], color=color, style=AFTER_EVERY_ROUND_BARS)
            ax.plot(end[end_x], end.error_after, ls='none', marker=AFTER_ROTATION_MARKER, markersize=13, color=color, markeredgecolor='black',
                    markeredgewidth=.6, zorder=5)
            plots.error_bars(ax, end[end_x], end.error_after, ylow=end.error_after_low, yhigh=end.error_after_high, color=color)
        if j == 0:
            ax.plot([], [], ls='none', marker=AFTER_ROTATION_MARKER, markersize=10, color='dimgray', markeredgecolor='black', markeredgewidth=.6,
                    label='After the orbital rotation (the end of the run; colour: its $b$)')
        mine_hci = hci[hci.system.astype(str) == system] if len(hci) else hci
        if axis == 'dimension':
            hci_curves(ax, mine_hci, ls=':', **hci_options(study))
            dimension_lines(ax, study, system, pd.DataFrame())
        if len(curves):
            benchmark_curves_drawn(ax, curves, system, axis, names=names)
        plots.loglog(ax, xlabel, ERROR if j == 0 else '', chem=study.chem_acc_ha)
        ax.set_xlim(*frames[j][0])
        ax.set_ylim(*(y_range or frames[j][1]))
        ax.set_title(plots.system_title(study, system), fontsize=plots.TITLE_SIZE)
    epsilon_2 = benchmark_after_every_round.held_levels(block, study)['epsilon_2_ha2']
    if epsilon_2 is not None:
        plots.subtitle(fig, f'Admission: {decided.admission_text(study, epsilon_2)}' if decided.admission_named_by_its_symbol(study)
                       else f'Admission: $\\sqrt{{D_\\mathrm{{res}}}} > {decided.square_root(epsilon_2)}$ Ha')
    plots.legend_below(fig, axes, columns=3 if several else 2)
    # the curves that leave a panel's frame labelled once the titles and the legend have taken their room (the layout is final)
    for j, system in enumerate(systems):
        ax, space = axes[0, j], spaces[system]
        for baseline, g in curves[curves.system.astype(str) == system].groupby('baseline', sort=False) if len(curves) else ():
            g = g.sort_values('shots')
            bx = g.mean_dim if axis == 'dimension' else g.shots
            good = (bx > 0) & (g.error_mean > 0)
            name = names.get(baseline, benchmark_curves.SHORT_NAMES.get(baseline, baseline))
            where = whole_space_text(g[good], space) if baseline in benchmark_curves.RANDOM_CR and axis == 'shots' else None
            label_a_curve_where_it_leaves(
                ax, bx[good], g.error_mean[good], color=benchmark_curves.STYLES.get(baseline, ('dimgray',))[0],
                leaves=f'{name}:\nthe whole Hilbert space ({space:,})\n{where[0]}' if where else f'{name}\nleaves the frame here',
                outside=f'{name}\npasses outside this range' + (f';\nthe whole Hilbert space ({space:,})\n{where[0]}' if where else ''),
                among_labels=True)
        mine_hci = hci[hci.system.astype(str) == system] if len(hci) else hci
        if axis == 'dimension' and len(mine_hci):
            for (seed, _), g in mine_hci.groupby(['seed', 'frame'], sort=False):
                g = g[(g.dim > 0) & (g.err > 0)].sort_values('dim')
                label_a_curve_where_it_leaves(ax, g.dim, g.err, color=plots.style.CB_PURPLE if seed == 'hf' else 'gray',
                                              leaves=f'HCI ({str(seed).upper()} seed)\nleaves the frame here',
                                              outside=f'HCI ({str(seed).upper()} seed)\npasses outside this range', among_labels=True)
    epsilon_1 = benchmark_after_every_round.held_levels(block, study)['epsilon_1_ha']
    seeds = int(ends[ends.system.astype(str).isin(systems)].seeds.max()) if len(ends) else 0
    per_system = '; '.join(
        (f'{plots.system_title(study, s)}: ' if several else '')
        + ', '.join(f'$b = {decided.power_of_ten(float(r.b))}$ after rounds {", ".join(map(str, r.rounds))}' for r in mine[s][1].sort_values('b').itertuples())
        for s in systems)
    stars = ''.join((f'{plots.system_title(study, s)}: ' if several and coincident_stars_text(mine[s][1], end_x) else '')
                    + coincident_stars_text(mine[s][1], end_x) for s in systems)
    panels = (f'a panel per system ({", ".join(plots.system_title(study, s) for s in systems)}), '
              + ('one y axis for all (each panel\'s own range covers at least two thirds of it)' if y_range else
                 'each with its own y axis (one would squeeze a panel)') + ', ') if several else ''
    caption, counts, note = benchmark_curves_text(study, every_curve, systems, axis, frame='', chosen=listed, names=names) \
        if benchmark_curves.declared(study) else ('', (), ())
    title = ', '.join(plots.system_title(study, s) for s in systems)
    description = (f'{title}, {block["title"]}: QSENSE\'s error (Ha) after every round against {quantity}, {panels}a curve '
                   f'per $b$ ({" and ".join(f"$b = {decided.power_of_ten(b)}$" for b in levels)}) through its rounds; a point: over the seeds '
                   f'({seeds}), the {stats.figure_error_mean_text()} of the error and the mean of the x value, with one-SD bars. QSENSE is '
                   'diagonalized in the span of its sampled determinants (no product of strings). A round\'s error is before the orbital '
                   'rotation, which runs once, at the end of a run; the star: the end of the runs after it (with its one-SD bar). ' + stars
                   + (f'The runs at the smallest $\\epsilon_1$ (${decided.power_of_ten(float(epsilon_1))}$ Ha), the longest: a larger $\\epsilon_1$ '
                      'stops the same run after one of these rounds. ' if epsilon_1 is not None else '')
                   + f'A run that has ended keeps its last point; the runs end: {per_system}. The frame of a panel: the QSENSE points with their '
                   'bars and stars, chemical accuracy' + (' and the Hilbert space' if axis == 'dimension' else '')
                   + '; a baseline that leaves it is labelled where it leaves. A baseline\'s product of strings is U x U, U the sampled alpha '
                   'and beta strings pooled.' + caption)
    replicates = (f'Seeds, QSENSE: {seeds} per $b$' + (' and system' if several else ''), *counts)
    # the setting with its epsilon_1, which ends the runs (the title need not give it), and the energies this figure draws
    setting = block['title'] + (f', $\\epsilon_1 = {decided.power_of_ten(float(epsilon_1))}$ Ha'
                                if epsilon_1 is not None and '\\epsilon_1' not in block['title'] else '')
    return emit(fig, output, f'rounds_decided_during_the_run/{block["name"]}_vs_{axis}', description, rows,
                notes=(f'Setting: {setting}', CONFIGURATION_STOP_NOTE, *note), replicates=replicates,
                replaced={QSENSE_ENERGIES_LINE: AFTER_EVERY_ROUND_ENERGIES})


def rounds_decided_during_the_run_benchmark_after_every_round(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """``[[rounds_decided_during_the_run.benchmark_after_every_round]]`` (owner, 2026-11-25: "another cleaner benchmark plot with just the
    largest and smallest value of b, only the most insightful value of epsilon2 ... a datapoint after each round"; "point per round, no
    epsilon1 (just use the smallest epsilon) and also only show PT scorer"; "all three geometries of N2 in the same figure"; "UCJ-SQD and
    random+CR with and without cartesian prod diagonalization"): per declared block and x axis (the diagonalized dimension; the total shots
    so far), one figure with a panel per system: a QSENSE curve per b through its rounds (sqdlab.benchmark_after_every_round: the error
    before the orbital rotation after every round, over the seeds, an ended run keeping its last round), each ending in a star after the
    rotation; HCI (against the dimension) and the block's own list of benchmark curves; each panel's frame kept to the QSENSE points and the
    reference lines, a baseline that leaves it labelled where it leaves."""
    blocks = benchmark_after_every_round.blocks(study)
    runs = pd.concat([read(output, 'factorial_runs'), read(output, 'factorial_extension_runs')], ignore_index=True) if blocks else pd.DataFrame()
    if runs.empty:
        return []
    links, round_runs, metrics = read(output, 'round_run_links'), read(output, 'round_runs'), read(output, 'round_metrics')
    hci = figure_hci(output)
    every_curve = read(output, 'benchmark_curves') if benchmark_curves.declared(study) else pd.DataFrame()
    made = []
    for block in blocks:
        chosen = benchmark_after_every_round.selected_runs(runs, block, study)
        if chosen.empty:
            continue
        values = benchmark_after_every_round.round_values(chosen, links, round_runs, metrics)
        means, ends = benchmark_after_every_round.round_means(values), benchmark_after_every_round.end_points(chosen)
        rows = data.merge(chosen[['jsonl', 'line']], on=['jsonl', 'line'], how='inner')
        systems = [s for s in study.systems if s in set(chosen.system.astype(str))]
        for axis in ('dimension', 'shots'):
            made.append(after_every_round_figure(study, output, block, systems, axis, means, ends, every_curve, hci, rows))
    return made
