"""The figures of runs whose rounds and shots are decided during the run (``[rounds_decided_during_the_run]``;
sqdlab.rounds_decided_during_the_run): the error against the shots and the dimension, the trajectories by round, the decisions (paired,
per factor, per policy), the factor bars and the scorer ratios.
"""
from __future__ import annotations
from collections.abc import Mapping
import textwrap
from pathlib import Path
from typing import Any
import numpy as np
import pandas as pd
from matplotlib.axes import Axes
from matplotlib import colormaps, rcParams
from matplotlib.font_manager import FontProperties
from matplotlib.colors import to_rgb
from matplotlib.ticker import FuncFormatter, LogLocator, MaxNLocator, NullFormatter
from . import plots
from . import stats
from .analysis import add_scorer, summarize
from .benchmark import role_curves
from .config import Study
from .error_bound_runs import FIGURE_GAMMA, figure_admission_term
from . import rounds_decided_during_the_run as decided
from .store import read
from .figures_shared import (DIMENSION, dimension_lines, DIMENSION_OF_THE_ROUND, emit, ERROR, error_bar_note, experiment_labels, figure_hci,
                             figure_mean, hci_curves, hci_options, labels_of, Made, nonpositive_marks, panels, SHOTS_IN_THE_ROUND, SHOTS_OF_THE_RUN,
                             SHOTS_UP_TO_THE_ROUND, systems_of)


def rounds_decided_during_the_run(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """``[rounds_decided_during_the_run]``: runs whose rounds and shots per round are decided during the run (sqdlab.rounds_decided_during_the_run),
    five figures per declared group. Their error after the rotation against the shots used and against the diagonalized dimension: one curve
    per (experiment, shot allocation scorer) through its levels of b or epsilon_1 (each labelled, at the mean of its replicates' shots
    used; the figure mean with one-SD error bars, no replicate drawn: owner, 2026-11-23), with the declared headline at fixed N as the
    reference curve, and HCI and the Hilbert-space dimension on the dimension axis. Then the rounds, per level, as the mean over the seeds
    still running: the lowering of E0 in each round against the round (the run ends after the first round below epsilon_1, drawn as a
    reference line), the shots of each round, and the error of each round's solve (before any rotation) against the shots drawn so far."""
    groups = decided.figure_groups(study)
    if not groups:
        return []
    reference, hci = role_curves(read(output, 'cells'), 'headline'), figure_hci(output)
    round_runs, metrics = read(output, 'round_runs'), read(output, 'round_metrics')
    labels = experiment_labels(study)
    made = []

    def sub(frame, system):
        return frame[frame.system.astype(str) == system] if len(frame) else frame

    for group in groups:
        every_scorer = data[data.condition.isin(group['conditions'])]
        rows, not_drawn = decided.drawn(every_scorer, study), decided.scorers_not_drawn_text(study, every_scorer)
        if rows.empty:
            continue
        keys = ['system', 'condition', 'scorer']
        levels = decided.varying_levels(rows, keys)
        cells = summarize(rows, [*keys, *levels, 'shots'])
        systems = systems_of(study, cells)
        curves = [tuple(c) for c in cells[['condition', 'scorer']].drop_duplicates().itertuples(index=False)]
        curves.sort(key=lambda c: (group['conditions'].index(c[0]), c[1]))
        colors = {c: plots.VARIANT_COLORS[i % len(plots.VARIANT_COLORS)] for i, c in enumerate(curves)}
        name = {c: f'{labels.get(c[0], c[0])}; {plots.allocation_label(c[1])}' for c in curves}
        title = group['title']
        notes = ('Points: the levels of b or $\\epsilon_1$ an experiment lists, each at the mean over its replicates of the total shots of '
                 'the run and of the dimension; a run ends after the first round that lowers $E_0$ by less than $\\epsilon_1$',)
        # a curve through epsilon_1 joins the means of the same runs stopped at different rounds, a curve through b different runs (owner,
        # 2026-11-22); no per-seed line (owner, 2026-11-23: the seed averages are joined)
        lines_note = ('A curve through b joins different runs; a curve through $\\epsilon_1$ joins the means of the same runs stopped at '
                      'different rounds.')

        def one(kind, description, draw, *, xlabel, ylabel, chem, log_x=True):
            fig, axes = panels(study, systems)
            for j, system in enumerate(systems):
                draw(axes[0, j], system)
                label = ylabel if j == 0 else ''        # one y label per row: a long one does not fit beside every panel
                if log_x:
                    plots.loglog(axes[0, j], xlabel, label, chem=study.chem_acc_ha if chem else None)
                else:
                    axes[0, j].set(yscale='log', xlabel=xlabel, ylabel=label)
                    axes[0, j].xaxis.set_major_locator(MaxNLocator(integer=True))
            plots.place_point_labels(fig)
            plots.legend_below(fig, axes, columns=2)
            made.append(emit(fig, output, f'rounds_decided_during_the_run/{kind}_{group["name"]}', description + not_drawn, rows,
                             notes=(title, *notes)))

        def error_vs(x):
            def draw(ax, system):
                for curve in curves:
                    g = sub(cells, system)
                    g = g[(g.condition == curve[0]) & (g.scorer == curve[1])].sort_values(x)
                    if g.empty:
                        continue
                    color, marker = colors[curve], plots.scorer_style(curve[1])[2]
                    plots.curve(ax, g[x], g['error_mean'], **plots.uncertainty(g, x, 'error_mean'), label=plots.curve_label(name[curve], g),
                                color=color, marker=marker)
                    varying = [k for k in levels if g[k].nunique(dropna=False) > 1]
                    for _, cell in g.iterrows() if varying else ():
                        ax.annotate(decided.level_text(cell, varying), (cell[x], cell['error_mean']), xytext=(4, 3), textcoords='offset points',
                                    color=color, fontsize=0.7 * plots.LEGEND_SIZE, gid=plots.POINT_LABEL)
                ref = sub(reference, system).sort_values(x)
                if len(ref):
                    color, marker = plots.HEADLINE_STYLES['headline'][0]
                    # named without commas, so that no part of it moves to the box (plots.shared_legend_parts)
                    plots.curve(ax, ref[x], ref['error_mean'], label=plots.curve_label(
                        f'Declared headline at fixed $N$ and R = {int(ref.rounds.iloc[0])} (reference); {plots.allocation_label(ref.scorer.iloc[0])}',
                        ref, rounds=[None]), color=color, marker=marker, ls='--')
                if x == 'mean_dim':
                    hci_curves(ax, sub(hci, system), ls=':', **hci_options(study))
                    dimension_lines(ax, study, system, pd.DataFrame())
            return draw

        one('error_vs_shots_used', f'{title}: error after the rotation against the total shots of the run (each point at the mean over '
            f'the replicates; the stored headline at its total budget N). {lines_note} {error_bar_note()}',
            error_vs('shots'), xlabel=SHOTS_OF_THE_RUN, ylabel=ERROR, chem=True)
        one('error_vs_dimension', f'{title}: error after the rotation against the diagonalized dimension (each point at the mean over the '
            f'replicates), with HCI and the dimension of the Hilbert space (dotted, vertical). {lines_note} '
            f'{error_bar_note()}', error_vs('mean_dim'), xlabel=DIMENSION, ylabel=ERROR, chem=True)
        rounds = decided.trajectories(round_runs, metrics, group['conditions'])
        if rounds.empty:
            continue
        rounds = decided.drawn(add_scorer(rounds), study)
        thresholds = sorted(rounds['rounds_policy_energy_lowering_threshold'].dropna().unique())

        def by_round(y, *, x='round', first_round=True, error=True):
            # per level, the mean over the seeds still running at each round (owner, 2026-11-23: no run drawn), one-SD error bars; ``error``:
            # the figure mean (an error or a lowering), else the arithmetic mean (shots)
            def draw(ax, system):
                for curve in curves:
                    own = sub(rounds, system)
                    own = own[(own.condition == curve[0]) & (own.scorer == curve[1])]
                    own = own if first_round else own[own['round'] >= 2]
                    varying = [k for k in levels if own[k].nunique(dropna=False) > 1]
                    for index, (level, runs_of_level) in enumerate(own.groupby(varying, dropna=False, sort=True) if varying else [((), own)]):
                        text = decided.level_text(runs_of_level.iloc[0], varying)
                        means = decided.means_over_seeds(runs_of_level, ['round'], [y] if error else [],
                                                         ([] if error else [y]) + ([x] if x != 'round' else []))
                        low, high = ((means[f'{y}_low'], means[f'{y}_high']) if error else (means[y] - means[f'{y}_sd'], means[y] + means[f'{y}_sd']))
                        ax.plot(means[x], means[y], color=colors[curve], ls=plots.LINESTYLES[index % len(plots.LINESTYLES)], lw=.9,
                                marker=plots.scorer_style(curve[1])[2], markersize=3, label=f'{name[curve]}' + (f'; {text}' if text else ''))
                        plots.error_bars(ax, means[x], means[y], ylow=low, yhigh=high, color=colors[curve])
                        if error and stats.FIGURE_ERROR_MEAN == 'geometric':
                            nonpositive_marks(ax, runs_of_level[x], runs_of_level[y], colors[curve])
                if y == 'lowering':
                    for threshold in thresholds:
                        plots.reference_line(ax, threshold, f'$\\epsilon_1 = {decided.power_of_ten(threshold)}$ Ha', vertical=False)
            return draw

        still = ('each point over the seeds still running at the round (a run ends after the first round that lowers $E_0$ by less than its '
                 '$\\epsilon_1$), with one-SD error bars')
        one('energy_lowering_by_round', f'{title}: the lowering of the subspace energy $E_0$ in each round, $E_0^{{(r-1)}} - E_0^{{(r)}}$ (Ha), '
            f'against the round, the {stats.figure_error_mean_text()} {still}'
            + (' (triangles: a seed whose lowering is at or below zero, which leaves its point without a geometric mean).'
               if stats.FIGURE_ERROR_MEAN == 'geometric' else '.'),
            by_round('lowering', first_round=False), xlabel='Round', ylabel='Lowering of $E_0$ in the round (Ha)', chem=False, log_x=False)
        one('shots_by_round', f'{title}: the shots drawn in each round (not summed over the rounds) against the round, the arithmetic mean '
            f'{still}.', by_round('shots_round', error=False), xlabel='Round', ylabel=SHOTS_IN_THE_ROUND, chem=False, log_x=False)
        one('error_by_round_vs_shots_so_far', f'{title}: the error of each round\'s solve (before any rotation; Ha) against the shots drawn up to '
            f'and including the round, the {stats.figure_error_mean_text()} of the error and the arithmetic mean of the shots {still}; a line '
            'joins the rounds. Runs that differ only in $\\epsilon_1$ replay the same rounds, so their lines overlap until the earlier stop.',
            by_round('err_E0', x='shots_cumulative'), xlabel=SHOTS_UP_TO_THE_ROUND, ylabel='Error of the round\'s solve (Ha)', chem=True)
    return made


STOP_MARKERS = ('x', '+', '1', '2')      # where the runs at the larger epsilon_1 levels stop, black, in the order of the levels


def rows_at(frame: pd.DataFrame, at: Mapping[str, Any]) -> pd.DataFrame:
    """The rows of ``frame`` at each column's value in ``at``: a number to 1e-9 relative, a name exactly (the system as a string)."""
    mask = np.ones(len(frame), dtype=bool)
    for column, value in at.items():
        numeric = isinstance(value, (int, float)) and not isinstance(value, bool)
        mask &= decided.is_level(frame[column], value) if numeric else (frame[column].astype(str) == str(value)).to_numpy()
    return frame[mask]


def rounds_decided_during_the_run_trajectories(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """``[[rounds_decided_during_the_run.trajectory]]`` (owner, 2026-11-21): per declared group, the error of each round's solve (before any
    rotation) against the shots drawn so far and (owner, 2026-11-24) against the determinants the round diagonalized, one figure each, one point per round and one curve per b (colour, darker for a larger b) and shot allocation
    scorer (marker and line style); each point the geometric mean of the error and the mean of the shots over the seeds that reached the
    round, faded once some seeds have stopped (sqdlab.rounds_decided_during_the_run.mean_trajectories). At each curve's end, open, the error
    after the final rotation, geometric mean over every seed at their mean shots used; the stored fixed-N headline (after rotation) dashed. In a grid the other factors are at the declared
    ``held`` levels, the curves are the smallest epsilon_1's, and black marks show where the larger epsilon_1 levels' runs stop (they replay
    the same rounds)."""
    groups = decided.trajectory_groups(study)
    if not groups:
        return []
    rounds = decided.trajectories(read(output, 'round_runs'), read(output, 'round_metrics'), [c for g in groups for c in g['conditions']])
    if rounds.empty:
        return []
    rounds, reference = decided.drawn(add_scorer(rounds), study), role_curves(read(output, 'cells'), 'headline')
    hci = figure_hci(output)
    declared, labels, made = decided.figure_factors(study), experiment_labels(study), []
    b = 'shots_per_round_policy_fixed_shots'
    for k, group in enumerate(groups):
        drawn, stopped = decided.trajectory_selection(rounds, study, group)
        every_scorer, _ = decided.trajectory_selection(data, study, group)
        finals, not_drawn = decided.drawn(every_scorer, study), decided.scorers_not_drawn_text(study, every_scorer)
        if drawn.empty:
            continue
        keys = ['condition', 'scorer', *decided.varying_levels(drawn, ['system', 'condition', 'scorer'])]
        means = decided.mean_trajectories(drawn, ['system', *keys])
        ends = decided.means_over_seeds(finals, ['system', *keys], ['err'], ['shots_used', 'dim'])
        eps1 = declared[group['stops_marked']]['column'] if 'stops_marked' in group else None
        stops = (decided.means_over_seeds(stopped.sort_values('round').groupby('run').tail(1), ['system', *keys, eps1], ['err_E0'],
                                          ['shots_cumulative', 'cumulative_unique_dets'])
                 if eps1 and len(stopped) else pd.DataFrame())
        stop_levels = sorted(stops[eps1].unique(), reverse=True) if len(stops) else []
        # colour: b on the ramp of the group's shot policy (as in the policy figure); marker and line style: the allocation scorer
        ramp = colormaps[POLICY_RAMPS[k % len(POLICY_RAMPS)]]
        b_levels = sorted(drawn[b].dropna().unique())
        color = {level: ramp(0.45 + 0.5 * i / max(len(b_levels) - 1, 1)) for i, level in enumerate(b_levels)}
        scorers = [s for s in declared.get('allocation_scorer', {}).get('levels', sorted(drawn.scorer.unique())) if s in set(drawn.scorer)]
        curves = sorted(means[keys].drop_duplicates().itertuples(index=False, name=None),
                        key=lambda c: (scorers.index(c[1]), float(dict(zip(keys, c)).get(b, 0)), group['conditions'].index(c[0])))
        twice = pd.Series([(c[1], dict(zip(keys, c)).get(b)) for c in curves]).duplicated(keep=False).to_numpy()

        def label(curve, repeated):
            scorer = plots.allocation_label(curve[1])
            text = f'{scorer[:1].upper()}{scorer[1:]}; $b = {decided.power_of_ten(float(dict(zip(keys, curve))[b]))}$'
            return f'{labels.get(curve[0], curve[0])}; {text}' if repeated else text

        systems = [s for s in study.systems if s in set(drawn.system.astype(str))]
        counts = sorted(set(means.seeds_of_curve))
        seeds = (f'{counts[0]} seed{"s" if counts[0] != 1 else ""} per curve' if len(counts) == 1
                 else f'{counts[0]} to {counts[-1]} seeds per curve')
        held = [decided.level_label(declared[name], level) for name, level in group.get('held', {}).items()]
        if eps1:
            held.append(decided.level_label(declared[group['stops_marked']], min(declared[group['stops_marked']]['levels'])))
        # against the shots drawn so far and (owner, 2026-11-24) against the determinants each round diagonalized: (name, the rounds' x, the
        # final runs' x, the reference's x, the axis label, what the x of a round is, what the x of a final run is)
        for kind, x, x_end, x_reference, xlabel, x_text, x_end_text in (
                ('error_by_round_vs_shots_so_far', 'shots_cumulative', 'shots_used', 'shots', SHOTS_UP_TO_THE_ROUND,
                 'the shots drawn up to and including the round (summed over rounds 1 to r)', 'total shots of the run'),
                ('error_by_round_vs_dimension', 'cumulative_unique_dets', 'dim', 'mean_dim', DIMENSION_OF_THE_ROUND,
                 'the determinants the round diagonalized (sampled so far, with their spin partners; at the last round, the run\'s dimension)',
                 'dimension of the final solve')):
            fig, axes = panels(study, systems, panel=(4.8, 3.9))
            named, curve_ends = set(), []
            for j, system in enumerate(systems):
                ax = axes[0, j]
                for curve, repeated in zip(curves, twice):
                    at = {'system': system, **dict(zip(keys, curve))}
                    g = rows_at(means, at)
                    if g.empty:
                        continue
                    g = g.sort_values('round')
                    every = (g['seeds'] == g['seeds_of_curve']).to_numpy()
                    style = dict(color=color[at[b]], marker=plots.scorer_style(curve[1])[2], markersize=4)
                    ax.plot(g[x], g['err_E0'], ls=plots.LINESTYLES[scorers.index(curve[1]) % len(plots.LINESTYLES)], lw=1.1,
                            markevery=list(every), label=label(curve, repeated) if curve not in named else None, **style)
                    named.add(curve)
                    ax.plot(g[x][~every], g['err_E0'][~every], ls='none', alpha=.35, **style)
                    plots.error_bars(ax, g[x], g['err_E0'], ylow=g['err_E0_low'], yhigh=g['err_E0_high'], color=style['color'])
                    for frame, px, y, marks in ((ends, x_end, 'err', None), (stops, x, 'err_E0', stop_levels)):
                        if frame.empty:
                            continue
                        for _, point in rows_at(frame, at).iterrows():
                            if marks is None:
                                ax.plot([point[px]], [point[y]], ls='none', markerfacecolor='none', **{**style, 'markersize': 7})
                            else:
                                ax.plot([point[px]], [point[y]], ls='none', color='black', markersize=7,
                                        marker=STOP_MARKERS[marks.index(point[eps1]) % len(STOP_MARKERS)])
                            plots.error_bars(ax, [point[px]], [point[y]], ylow=[point[f'{y}_low']], yhigh=[point[f'{y}_high']],
                                             color=style['color'] if marks is None else 'black')
                            if marks is None:
                                curve_ends.append((ax, rows_at(finals, at), point[px], point[y], style['color']))
                _reference_curves(ax, study, reference, hci if x_reference == 'mean_dim' else pd.DataFrame(), system, x_reference, label=j == 0)
                # the lines are each round's solve, before any rotation; the open markers and the headline, after the final rotation
                plots.loglog(ax, xlabel, ERROR, chem=study.chem_acc_ha)
                ax.set_title(plots.system_title(study, system), fontsize=plots.TITLE_SIZE)
            common = common_stop([runs for _, runs, *_ in curve_ends])
            for ax, runs, px, py, curve_color in curve_ends:
                if common is None or set(stop_reasons(runs)) != {common}:
                    stop_label(ax, runs, px, py, curve_color)
            plots.place_point_labels(fig)
            unlabelled = f' (unlabelled: every seed stopped on {STOP_TEXTS.get(common, common)})' if common else ''
            legend = axes[0, 0]
            legend.plot([], [], ls='none', marker='o', markerfacecolor='none', markersize=7, color='dimgray',
                        label=f'Error after the final rotation, {stats.figure_error_mean_text()} over every seed, at their mean {x_end_text}; '
                              f'beside it, how many seeds stopped how{unlabelled}')
            legend.plot([], [], ls='none', marker='o', markersize=4, color='dimgray', alpha=.35, label='Faded: some seeds had stopped before the round')
            for i, level in enumerate(stop_levels):
                legend.plot([], [], ls='none', color='black', markersize=7, marker=STOP_MARKERS[i % len(STOP_MARKERS)],
                            label=f'$\\epsilon_1 = {decided.power_of_ten(float(level))}$ Ha: where its runs stop (means over the seeds)')
            quantity = 'shots' if x == 'shots_cumulative' else 'determinants'
            notes = (group['title'], *([f'Held: {", ".join(held)}'] if held else []),
                     'A run ends after the first round that lowers $E_0$ by less than $\\epsilon_1$; lines: the error of each round\'s solve, before '
                     f'any rotation, each point the {stats.figure_error_mean_text()} of the error and the mean of the {quantity} over the seeds that reached the round')
            description = (f'{group["title"]}: the error of each round\'s solve (before any rotation; Ha) against {x_text}, one point per round and a '
                           f'curve per b and shot allocation scorer; each point is, over the seeds that reached the round ({seeds}), the '
                           f'{stats.figure_error_mean_text()} of the error and the arithmetic mean of those {quantity}, with one-SD error bars, faded '
                           'once some had stopped; a curve joins the rounds of the same runs. Open markers: the error after the final rotation, '
                           f'{stats.figure_error_mean_text()} over every seed, at the mean {x_end_text}. The stored headline at fixed N (after '
                           'rotation, dashed, at its total budget N' + (' and its mean dimension' if quantity == 'determinants' else '') + ') is the '
                           'reference' + ('; HCI dotted, the dimension of the Hilbert space the vertical line' if quantity == 'determinants' else '')
                           + '; chemical accuracy: the horizontal line. ' + stop_caption(study)
                           + (f' A curve whose seeds all stopped on {STOP_TEXTS.get(common, common)}, as most curves\' did, is not labelled.' if common else '')
                           + (f' Held: {", ".join(held)}.' if held else '')
                           + (' Black marks: where the runs at the larger $\\epsilon_1$ stop; they replay the drawn runs\' rounds.' if stop_levels else '')
                           + not_drawn)
            plots.legend_below(fig, axes, columns=2)
            made.append(emit(fig, output, f'rounds_decided_during_the_run/{kind}_mean_over_seeds_{group["name"]}', description,
                             finals, notes=notes, replicates=(f'Seeds: {seeds}',)))
    return made


# how a run of the new loop ended (adaptive_round_policies: the last round summary row's stop_reason), as a curve's end is labelled. A run
# whose next round would fund no state (no_score_left) stopped on epsilon_2 when it has no score floor: every admitted state's score was 0
# (all its determinants drawn) and no sector passed sqrt(epsilon_2) to be admitted; with a floor, every score was below the floor
STOP_TEXTS = {'energy_lowering_below_threshold': '$\\epsilon_1$', 'no_score_left': '$\\epsilon_2$', 'no_score_left_floor': 'floor',
              'no_ground_state': 'solve failed', 'estimated_error_below_threshold': '$\\delta$'}


def stop_reasons(runs: pd.DataFrame) -> pd.Series:
    """How each of ``runs`` ended, a key of STOP_TEXTS (no_score_left_floor: no_score_left in a run with a score floor)."""
    if 'stop_reason' not in runs:
        return pd.Series(dtype=object)
    floor = runs['shots_per_round_policy_score_floor'].notna() if 'shots_per_round_policy_score_floor' in runs else False
    return runs['stop_reason'].fillna('not recorded').where(~((runs['stop_reason'] == 'no_score_left') & floor), 'no_score_left_floor')


def stop_text(runs: pd.DataFrame) -> str:
    """How ``runs`` ended and how many of them each way: ``$\\epsilon_1$ 7`` or ``$\\epsilon_1$ 5, floor 2`` (STOP_TEXTS)."""
    return ', '.join(f'{STOP_TEXTS.get(reason, reason)} {n}' for reason, n in stop_reasons(runs).value_counts().items())


def common_stop(curves: list[pd.DataFrame]) -> str | None:
    """The way most of ``curves`` (each a curve's runs) stopped with every seed, or None if none did: a figure of many curves labels only
    the others (owner, 2026-11-24: the eight ends of a panel bunch)."""
    whole = [reasons.iloc[0] for reasons in map(stop_reasons, curves) if len(reasons) and reasons.nunique() == 1]
    return pd.Series(whole).mode().iloc[0] if whole else None


# the caption of the labels stop_label writes
def stop_caption(study: Study) -> str:
    """The caption of the labels stop_label writes, the admission threshold written as the study writes it."""
    return ('Beside each open marker, how the curve\'s seeds stopped and how many: "$\\epsilon_1$", the last round lowered $E_0$ by less '
            'than $\\epsilon_1$; "$\\epsilon_2$", the next round would fund no state because every admitted state\'s determinants were all '
            f'drawn and no sector passed {decided.admission_symbol(study)} to be admitted (a run without a score floor); "floor", the next round would '
            'fund no state because every score was below the floor.')


def stop_label(ax: Axes, runs: pd.DataFrame, x: float, y: float, color: Any) -> None:
    """Write :func:`stop_text` of ``runs`` beside a curve's end at (x, y), in a darker shade of the curve's colour, as a point label
    (plots.place_point_labels moves it off the points; owner, 2026-11-24)."""
    ax.annotate(stop_text(runs), (x, y), xytext=(4, 3), textcoords='offset points', color=.6 * np.asarray(to_rgb(color)),
                fontsize=0.7 * plots.LEGEND_SIZE, gid=plots.POINT_LABEL)


def threshold_lines(ax: Axes, rows: pd.DataFrame, study: Study) -> None:
    """Horizontal lines at the epsilon_1 and the square root of epsilon_2 that ``rows`` (runs or rounds) ran with, in Ha and named on the
    line (owner, 2026-11-24): epsilon_1 dashed, sqrt(epsilon_2) dash-dotted. A run admitting by the square root of D_res has its threshold
    in Ha already."""
    for value in sorted(rows[decided.EPSILON_1].dropna().astype(float).unique()) if decided.EPSILON_1 in rows else ():
        plots.reference_line(ax, value, f'$\\epsilon_1 = {decided.power_of_ten(value)}$ Ha', vertical=False, color='black', ls='--', lw=.9)
    if 'sector_admission_threshold' not in rows:
        return
    pairs = rows[['sector_admission_threshold', *(['sector_admission_scorer'] if 'sector_admission_scorer' in rows else [])]].dropna().drop_duplicates()
    for _, row in pairs.iterrows():
        rooted = str(row.get('sector_admission_scorer', '')).endswith('not_squared')
        level = float(row.sector_admission_threshold)
        value, text = (level, decided.power_of_ten(level)) if rooted else (float(np.sqrt(level)), decided.square_root(level))
        plots.reference_line(ax, value, f'${decided.admission_symbol(study).strip("$")} = {text}$ Ha', vertical=False, color='black', ls='-.', lw=.9)


def rounds_decided_during_the_run_smallest_and_largest_b(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """``[[rounds_decided_during_the_run.trajectory]]`` at the smallest and the largest b of each group only (owner, 2026-11-24): the error
    of each round's solve (before any rotation) against the shots drawn so far (top row) and against the diagonalized dimension after the
    round (bottom row), a column per system; colour: the shot allocation scorer (exact PT, the residual norm not squared), line style: b.
    Each point as in :func:`rounds_decided_during_the_run_trajectories` (the figure mean over the seeds still running, faded once some have
    stopped; open markers: the error after the final rotation), the stored headline and, on the dimension row, HCI; horizontal lines at
    the runs' epsilon_1 and sqrt(epsilon_2) (:func:`threshold_lines`)."""
    groups = decided.trajectory_groups(study)
    if not groups:
        return []
    rounds = decided.trajectories(read(output, 'round_runs'), read(output, 'round_metrics'), [c for g in groups for c in g['conditions']])
    if rounds.empty:
        return []
    rounds, reference, hci = decided.drawn(add_scorer(rounds), study), role_curves(read(output, 'cells'), 'headline'), figure_hci(output)
    b = 'shots_per_round_policy_fixed_shots'
    made = []
    for group in groups:
        drawn, _ = decided.trajectory_selection(rounds, study, group)
        every_scorer, _ = decided.trajectory_selection(data, study, group)
        finals, not_drawn = decided.drawn(every_scorer, study), decided.scorers_not_drawn_text(study, every_scorer)
        if drawn.empty:
            continue
        levels = sorted(drawn[b].dropna().astype(float).unique())
        extremes = sorted({levels[0], levels[-1]})
        drawn = drawn[drawn[b].astype(float).isin(extremes)]
        finals = finals[finals[b].astype(float).isin(extremes)]
        keys = ['system', 'scorer', b]
        means = decided.mean_trajectories(drawn, keys)
        ends = decided.means_over_seeds(finals, keys, ['err'], ['shots_used', 'dim'])
        scorers = sorted(set(drawn.scorer), key=lambda s: (s != 'en_noamp', s))
        colors = {scorer: OPTION_COLORS[i % len(OPTION_COLORS)] for i, scorer in enumerate(scorers)}
        styles = {level: ('-', '--')[i] for i, level in enumerate(extremes)}
        systems = [s for s in study.systems if s in set(drawn.system.astype(str))]
        fig, axes = plots.grid(2, len(systems), panel=(4.8, 3.9))
        for i, (x, x_end, x_reference, xlabel) in enumerate((('shots_cumulative', 'shots_used', 'shots', SHOTS_UP_TO_THE_ROUND),
                                                             ('cumulative_unique_dets', 'dim', 'mean_dim', DIMENSION_OF_THE_ROUND))):
            for j, system in enumerate(systems):
                ax = axes[i, j]
                for scorer in scorers:
                    for level in extremes:
                        at = {'system': system, 'scorer': scorer, b: level}
                        g = rows_at(means, at).sort_values('round')
                        if g.empty:
                            continue
                        every = (g['seeds'] == g['seeds_of_curve']).to_numpy()
                        style = dict(color=colors[scorer], marker=plots.scorer_style(scorer)[2], markersize=4)
                        name = f'{decided.tick_label({"column": "scorer"}, scorer)}; $b = {decided.power_of_ten(level)}$'
                        ax.plot(g[x], g['err_E0'], ls=styles[level], lw=1.2, markevery=list(every), label=name if i == j == 0 else None, **style)
                        ax.plot(g[x][~every], g['err_E0'][~every], ls='none', alpha=.35, **style)
                        plots.error_bars(ax, g[x], g['err_E0'], ylow=g['err_E0_low'], yhigh=g['err_E0_high'], color=style['color'])
                        for _, point in rows_at(ends, at).iterrows():
                            ax.plot([point[x_end]], [point['err']], ls='none', markerfacecolor='none', **{**style, 'markersize': 7})
                            plots.error_bars(ax, [point[x_end]], [point['err']], ylow=[point['err_low']], yhigh=[point['err_high']],
                                             color=style['color'])
                            stop_label(ax, rows_at(finals, at), point[x_end], point['err'], style['color'])
                _reference_curves(ax, study, reference, hci if x_reference == 'mean_dim' else pd.DataFrame(), system, x_reference,
                                  label=i == j == 0)
                threshold_lines(ax, drawn[drawn.system.astype(str) == system], study)
                plots.loglog(ax, xlabel, ERROR if j == 0 else '', chem=study.chem_acc_ha)
                if i == 0:
                    ax.set_title(plots.system_title(study, system), fontsize=plots.TITLE_SIZE)
        plots.place_point_labels(fig)
        legend = axes[0, 0]
        legend.plot([], [], ls='none', marker='o', markerfacecolor='none', markersize=7, color='dimgray',
                    label=f'Error after the final rotation, {stats.figure_error_mean_text()} over every seed; beside it, how many seeds stopped how')
        legend.plot([], [], ls='none', marker='o', markersize=4, color='dimgray', alpha=.35, label='Faded: some seeds had stopped before the round')
        counts = sorted(set(means.seeds_of_curve))
        seeds = f'{counts[0]} seed{"s" if counts[0] != 1 else ""} per curve' if len(counts) == 1 else f'{counts[0]} to {counts[-1]} seeds per curve'
        declared = decided.figure_factors(study)
        held = [decided.level_label(declared[name], level) for name, level in group.get('held', {}).items()]
        notes = (group['title'], *([f'Held: {", ".join(held)}'] if held else []),
                 f'b: the smallest and the largest of the group only ({", ".join(f"${decided.power_of_ten(v)}$" for v in extremes)})',
                 'Lines: the error of each round\'s solve, before any rotation; the threshold lines are thresholds, not errors',
                 'shot allocation scorers without amplitude access')
        description = (f'{group["title"]}, at the smallest and the largest b only: the error of each round\'s solve (before any rotation; Ha) '
                       'against the shots drawn up to and including the round (top row) and against the diagonalized dimension after the round '
                       '(bottom row; the determinants the round\'s solve diagonalized, spin partners included), a column per system. Colour: the '
                       'shot allocation scorer; line style: b (solid the smallest). Each point is, over the seeds that reached the round '
                       f'({seeds}), the {stats.figure_error_mean_text()} of the error and the arithmetic mean of the shots or the dimension, with '
                       'one-SD error bars, faded once some had stopped. Open markers: the error after the final rotation, over every seed, at the '
                       'mean total shots of the run or the mean final dimension. The stored headline at fixed N (dashed) and, on the dimension '
                       'row, HCI (dotted) and the dimension of the Hilbert space are references; chemical accuracy: the dotted horizontal line. '
                       'Black horizontal lines (owner, 2026-11-24), for scale: $\\epsilon_1$ (dashed), the energy lowering per round below which a run '
                       f'stops, and {decided.admission_symbol(study)} (dash-dotted), the threshold on $\\sqrt{{D_\\mathrm{{res}}}}$ of a sector at admission; both in Ha, '
                       'neither an error. ' + stop_caption(study)
                       + (f' Held: {", ".join(held)}.' if held else '') + not_drawn)
        plots.legend_below(fig, axes, columns=2)
        made.append(emit(fig, output, f'rounds_decided_during_the_run/error_by_round_smallest_and_largest_b_{group["name"]}', description,
                         finals, notes=notes, replicates=(f'Seeds: {seeds}',)))
    return made


def rounds_decided_during_the_run_decisions(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """``[[rounds_decided_during_the_run.decision]]``: one figure per decision the first runs of the new loop can inform, from the declared
    arms. ``paired``: per system, the error after the rotation, the diagonalized dimension and the shots used at each level of the decision,
    one series of arms per setting it is compared under, the geometric mean (error) or the mean (dimension, shots) over the seeds at each
    level with one-SD error bars, on log scales (owner, 2026-11-24: "why not keep log scale"): bars from the panel's bottom
    (:func:`bars_from_the_bottom`) where the levels are different runs (owner, 2026-11-24), a line where they are one run stopped at
    different rounds (epsilon_1; owner, 2026-11-22); the Hilbert-space dimension, and where the decision is between levels of epsilon_1, the
    error sqrt(epsilon_1) that the rule epsilon = delta^2 promises, between levels of epsilon_2 the bound's lines (owner, 2026-11-23: the
    admission term and each series' bound, :func:`bound_text`). ``trade_off``: per system, the error against the shots
    used and against the dimension, a curve per series through its arms (each labelled by its b), with the declared headline at fixed N as
    the reference curve and HCI and the Hilbert-space dimension on the dimension axis."""
    made = []
    reference, hci = role_curves(read(output, 'cells'), 'headline'), figure_hci(output)
    for decision in decided.decisions(study):
        every_scorer = [(s['label'], [decided.arm_rows(study, data, arm) for arm in s['arms']]) for s in decision['series']]
        not_drawn = decided.scorers_not_drawn_text(study, pd.concat([f for _, frames in every_scorer for f in frames], ignore_index=True))
        series = [(label, [decided.drawn(f, study) for f in frames]) for label, frames in every_scorer]
        arms = ', '.join(f'{label}: {" / ".join(arm for arm, f in zip(s["arms"], frames) if len(f))}'
                         for s, (label, frames) in zip(decision['series'], series))
        # a level whose arms are all left out (a shot allocation scorer the figures do not draw) is not drawn
        kept = [k for k in range(len(decision.get('levels', []))) if any(len(frames[k]) for _, frames in series)]
        if decision['kind'] == 'paired':
            series = [(label, [frames[k] for k in kept]) for label, frames in series]
        rows = pd.concat([frame for _, frames in series for frame in frames], ignore_index=True)
        systems = systems_of(study, rows)
        if not systems:
            continue
        colors = {label: plots.VARIANT_COLORS[i % len(plots.VARIANT_COLORS)] for i, (label, _) in enumerate(series)}
        markers = {label: ('o', 's', '^', 'D')[i % 4] for i, (label, _) in enumerate(series)}
        if decision['kind'] == 'paired':
            levels = [decision['levels'][k] for k in kept]
            quantities = (('err', ERROR, True), ('dim', DIMENSION, False), ('shots_used', SHOTS_OF_THE_RUN, False))
            promised = promised_errors(series)
            bounds = read(output, 'error_bound_runs') if promised is not None and promised[0] == EPSILON_2 else pd.DataFrame()
            if len(bounds):
                series = [(name, [decided.with_error_bounds(f, output) for f in frames]) for name, frames in series]
            # what a series' line joins: one run stopped at different rounds (epsilon_1), or different runs that share the seeds
            joined = {name: 'one run stopped at different rounds' if decided.one_run_stopped_at_each_level(
                          pd.concat(frames, ignore_index=True), 'arm') else 'different runs that share the seed' for name, frames in series}
            # different runs at each level are categories: bars (owner, 2026-11-24); one run stopped at different rounds keeps its line
            bars = 'one run stopped at different rounds' not in joined.values()
            width = .8 / len(series)
            fig, axes = plots.grid(len(systems), len(quantities), panel=(3.8, 3.1))
            for i, system in enumerate(systems):
                for j, (column, label, error) in enumerate(quantities):
                    ax = axes[i, j]
                    heights = []        # the bars, drawn once everything else is: they start at the panel's bottom (bars_from_the_bottom)
                    for k, (name, frames) in enumerate(series):
                        # no per-seed lines (owner, 2026-11-23): they showed only the seeds that ran every level, often one; the mean and
                        # one-SD error bars (the figure mean for the error, the arithmetic mean for the dimension and the shots)
                        here = [f[f.system == system] for f in frames]
                        points = pd.DataFrame([stats.figure_error_mean(f[column].to_numpy(float)) if error else
                                               {'error_mean': f[column].mean(), 'error_low': f[column].mean() - f[column].std(ddof=1),
                                                'error_high': f[column].mean() + f[column].std(ddof=1)} if len(f) else
                                               {'error_mean': np.nan, 'error_low': np.nan, 'error_high': np.nan} for f in here])
                        x = np.arange(len(levels)) + ((k - (len(series) - 1) / 2) * width if bars else 0)
                        if bars:
                            heights.append((x, points.error_mean.to_numpy(float), colors[name], name))
                        else:
                            ax.plot(x, points.error_mean, color=colors[name], lw=2, marker=markers[name], markersize=7, label=name)
                        plots.error_bars(ax, x, points.error_mean, ylow=points.error_low, yhigh=points.error_high,
                                         color='black' if bars else colors[name])
                        if column == 'err' and len(bounds):
                            ax.plot(x, [figure_mean(f['error_bound'].dropna()) if 'error_bound' in f and len(f) else np.nan for f in here],
                                    color='black' if bars else colors[name], lw=1.0, ls='none' if bars else '--', marker=markers[name],
                                    mfc='none', markersize=6)
                    ax.set_yscale('log')
                    ax.set_xticks(range(len(levels)), levels, rotation=15)
                    ax.set_xlim(*((-.5, len(levels) - .5) if bars else (-.4, len(levels) - .6)))
                    ax.set_ylabel(label.replace(' (', '\n(', 1) if len(label) > 30 else label)      # within the panel's height
                    ax.set_title(plots.system_title(study, system), fontsize=plots.TITLE_SIZE)
                    if column == 'err':
                        plots.reference_line(ax, study.chem_acc_ha, 'Chemical accuracy', vertical=False)
                        if promised is not None and promised[0] == EPSILON_1:
                            promised_error_line(ax, promised)
                        elif len(bounds):
                            admission_line(ax, [pd.concat([frames[k] for _, frames in series], ignore_index=True) for k in range(len(levels))], system,
                                           bars=bars)
                    if column == 'dim':
                        dimension_lines(ax, study, system, pd.DataFrame(), vertical=False)
                    if bars:
                        bars_from_the_bottom(ax, heights, .9 * width)
            description = (f'{decision["title"]}: per system, the error after the rotation (Ha), the diagonalized dimension and the total shots of '
                           f'the run at each level ({arms}): the {stats.figure_error_mean_text()} over the seeds (error) or their arithmetic mean (dimension, shots). '
                           + ('A bar per series at each level: the levels are different runs that share the seed. A log scale: a bar starts at '
                              'the panel\'s bottom, so its top, not its length, is the value. Error bars: one standard deviation over the seeds. '
                              'The dimension of the Hilbert space: dotted.' if bars else
                              'A line joins a series\' levels (' + '; '.join(f'{name}: {what}' for name, what in joined.items())
                              + '). Error bars: one standard deviation over the seeds. The dimension of the Hilbert space: dotted.')
                           + (f' Dashed black: the error $\\sqrt{{{promised[0]}}}$ that setting {promised[0]} = $\\delta^2$ promises for a wanted error '
                              '$\\delta$ (a heuristic: $\\epsilon_1$ is in Ha; an arm below it keeps the promise).' if promised is not None and promised[0] == EPSILON_1 else '')
                           + (' ' + bound_text(bounds).replace('dotted, in each level\'s colour, the admission term', 'dotted black, the admission term at each level')
                              if len(bounds) else ''))
        else:
            fig, axes = plots.grid(2, len(systems), panel=(4.0, 3.3))
            for j, system in enumerate(systems):
                for row, (x, xlabel) in enumerate((('shots', SHOTS_OF_THE_RUN), ('mean_dim', DIMENSION))):
                    ax = axes[row, j]
                    for name, frames in series:
                        here = pd.concat([f[f.system == system] for f in frames], ignore_index=True)
                        if here.empty:
                            continue
                        cells = summarize(here, ['arm', 'shots', 'shots_per_round_policy_fixed_shots']).sort_values(x)
                        plots.curve(ax, cells[x], cells['error_mean'], **plots.uncertainty(cells, x, 'error_mean'), label=name, color=colors[name],
                                    marker=markers[name])
                        for _, cell in cells.iterrows():
                            ax.annotate(decided.level_text(cell, ['shots_per_round_policy_fixed_shots']), (cell[x], cell['error_mean']), xytext=(4, 3),
                                        textcoords='offset points', color=colors[name], fontsize=0.7 * plots.LEGEND_SIZE, gid=plots.POINT_LABEL)
                    ref = reference[reference.system.astype(str) == system].sort_values(x) if len(reference) else reference
                    if len(ref):
                        color, marker = plots.HEADLINE_STYLES['headline'][0]
                        plots.curve(ax, ref[x], ref['error_mean'], label=f'Declared headline at fixed $N$ and R = {int(ref.rounds.iloc[0])} (reference)',
                                    color=color, marker=marker, ls='--')
                    if x == 'mean_dim':
                        if len(hci):
                            hci_curves(ax, hci[hci.system.astype(str) == system], ls=':', **hci_options(study))
                        dimension_lines(ax, study, system, pd.DataFrame())
                    plots.loglog(ax, xlabel, ERROR, chem=study.chem_acc_ha)
                    if row == 0:
                        ax.set_title(plots.system_title(study, system), fontsize=plots.TITLE_SIZE)
            description = (f'{decision["title"]}: per system, the error after the rotation against the total shots of the run (top) and against '
                           f'the diagonalized dimension (bottom), a curve per series through its arms, labelled by b ({arms}); a curve joins '
                           'different runs (one per b). Each point at the mean over its replicates of the total shots of the run or of the dimension; '
                           'the declared headline at fixed N (at its total budget N) as the reference; HCI; the '
                           'dimension of the Hilbert space (dotted, vertical). '
                           f'{error_bar_note()}')
        plots.place_point_labels(fig)
        plots.legend_below(fig, axes, columns=1)
        made.append(emit(fig, output, f'rounds_decided_during_the_run/decision_{decision["name"]}', description + not_drawn, rows,
                         notes=(decision['title'],)))
    return made


def rounds_decided_during_the_run_factor_decisions(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """``[[rounds_decided_during_the_run.decision]]`` of kind factor, on absolute scales (owner, 2026-11-20: absolute scales, the geometric
    mean only): a row per system, the error after rotation against the shots used and against the diagonalized dimension. A curve per
    design and level of the factor through the design's b (sqdlab.rounds_decided_during_the_run.level_curves), each point over the seeds and
    the combinations of the other factors the geometric mean of the error (a balanced design: two curves differ by the mean paired
    difference) and the mean of the shots and the dimension; colour by level, line and marker by design; the stored fixed-N headline and,
    against the dimension, HCI and the Hilbert-space dimension, as references. Each point has one-SD error bars (owner, 2026-11-23). A
    factor of epsilon_1: per level, the error sqrt(epsilon_1) that the rule epsilon = delta^2 promises, dashed in the level's colour (a
    heuristic: epsilon_1 is in Ha). A factor of epsilon_2, in a report with csv/error_bound_runs.csv: the bound's lines instead of
    sqrt(epsilon_2) (owner, 2026-11-23), :func:`bound_lines`. Reads ``csv/factorial_runs.csv``, the scorers the figures draw
    (sqdlab.rounds_decided_during_the_run.drawn); the verdicts are in the decision's table."""
    every_scorer = read(output, 'factorial_runs')
    if every_scorer.empty:
        return []
    runs, not_drawn = decided.drawn(every_scorer, study), decided.scorers_not_drawn_text(study, every_scorer)
    reference, hci = role_curves(read(output, 'cells'), 'headline'), figure_hci(output)
    declared, labels = decided.figure_factors(study), experiment_labels(study)
    made = []
    for decision in decided.factor_decisions(study):
        factor = declared[decision['factor']]
        if any(decision['factor'] == decided.shots_factor(d, study) for d in decided.designs(study) if decision['factor'] in d['factors']):
            continue        # D4 (b within a policy): its curves through b are the policy figure's (rounds_decided_during_the_run_policy_decisions)
        symbol = THRESHOLD_SYMBOLS.get(factor['column'])
        bounds = read(output, 'error_bound_runs') if symbol == EPSILON_2 else pd.DataFrame()
        bounded_runs = decided.with_error_bounds(runs, output) if len(bounds) else runs
        curves = decided.level_curves(bounded_runs, study, decision)
        bounded = len(bounds) and 'error_bound' in curves and curves['error_bound'].notna().any()
        systems = [s for s in study.systems if s in set(curves.system.astype(str))] if len(curves) else []
        if not systems:
            continue
        series = [d for d in decided.designs(study) if d['name'] in set(curves.design)]
        colors = {i: OPTION_COLORS[i % len(OPTION_COLORS)] for i in range(len(factor['levels']))}
        styles = {d['name']: (('-', 'o'), ('-.', 's'), (':', '^'))[i % 3] for i, d in enumerate(series)}
        prefixes = factor['column'] == decided.EPSILON_1      # the levels at one b are the same runs, stopped at different rounds
        fig, axes = plots.grid(len(systems), 2, panel=(4.8, 3.7))
        for i, system in enumerate(systems):
            for j, (x, reference_x, xlabel) in enumerate((('shots_used', 'shots', SHOTS_OF_THE_RUN + ' (mean)'),
                                                          ('dimension', 'mean_dim', DIMENSION + ' (mean)'))):
                ax = axes[i, j]
                for design in series:
                    ls, marker = styles[design['name']]
                    if prefixes:
                        # the points of the same runs are joined (owner, 2026-11-22): a thin grey line through the levels at each b
                        mine = curves[(curves.design == design['name']) & (curves.system.astype(str) == system)]
                        for _, g in mine.groupby('b', sort=False):
                            g = g.sort_values('level', key=lambda v: -v.astype(float))
                            ax.plot(g[x], g['error_after_rotation'], color='dimgray', lw=.8, alpha=.7, zorder=1.5)
                    for k, level in enumerate(factor['levels']):
                        g = curves[(curves.design == design['name']) & (curves.system.astype(str) == system)
                                   & decided.is_level(curves.level, level)].sort_values('b')
                        if g.empty:
                            continue
                        ax.plot(g[x], g['error_after_rotation'], color=colors[k], ls=ls, marker=marker, lw=1.6, markersize=6,
                                label=f'{decided.level_label(factor, level)}; {labels.get(design["experiment"], design["name"])}' if i == j == 0 else None)
                        plots.error_bars(ax, g[x], g['error_after_rotation'], ylow=g['error_after_rotation_low'],
                                         yhigh=g['error_after_rotation_high'], xerr=g[f'{x}_sd'], color=colors[k])
                        if bounded:
                            ax.plot(g[x], g['error_bound'], color=colors[k], ls='--', marker=marker, mfc='none', lw=1.0, markersize=5)
                        if j == 0 and level == factor['reference'] and decision['factor'] != decided.shots_factor(design, study):
                            for _, point in g.iterrows():       # b along the reference level's curve (the other curves run through the same b)
                                ax.annotate(f'$b = {decided.power_of_ten(float(point.b))}$', (point[x], point['error_after_rotation']), xytext=(4, 3),
                                            textcoords='offset points', color=colors[k], fontsize=0.7 * plots.LEGEND_SIZE, gid=plots.POINT_LABEL)
                ref = reference[reference.system.astype(str) == system].sort_values(reference_x) if len(reference) else reference
                if len(ref):
                    color, marker = plots.HEADLINE_STYLES['headline'][0]
                    ax.plot(ref[reference_x], ref['geom_mean'], color=color, ls='--', marker=marker, lw=1.4, markersize=6,
                            # named without commas, so that no part of it moves to the box (plots.shared_legend_parts)
                            label=f'Stored headline at fixed $N$ and R = {int(ref.rounds.iloc[0])} (reference)' if i == j == 0 else None)
                if j == 1:
                    hci_curves(ax, hci[hci.system.astype(str) == system] if len(hci) else hci, ls=':', **hci_options(study))
                    dimension_lines(ax, study, system, pd.DataFrame())
                for k, level in enumerate(factor['levels'] if symbol == EPSILON_1 else ()):
                    plots.reference_line(ax, float(np.sqrt(level)), f'$\\sqrt{{{symbol}}} = {decided.power_of_ten(float(f"{np.sqrt(level):.2g}"))}$ Ha',
                                         vertical=False, color=colors[k], ls='--', lw=1.0)
                if bounded:
                    mine = bounded_runs[bounded_runs.system.astype(str) == system]
                    bound_lines(ax, mine[mine.design.isin([d['name'] for d in series])], decision['factor'], factor, colors)
                plots.loglog(ax, xlabel, ERROR, chem=study.chem_acc_ha)
                ax.set_title(plots.system_title(study, system), fontsize=plots.TITLE_SIZE)
        rows = decided.drawn(data[data.condition.isin([d['condition'] for d in series])], study)
        per_point = ', '.join(f'{labels.get(d["experiment"], d["name"])}: '
                              f'{int(np.prod([len(declared[f]["levels"]) for f in d["factors"] if f not in (decision["factor"], decided.shots_factor(d, study))]))} '
                              'combinations' for d in series)
        description = (f'{decision["title"]}: per system, the error after rotation (Ha) against the total shots of the run and against the diagonalized '
                       'dimension. A curve per shot policy and level, through the policy\'s fixed shots b (labelled along the curve of the reference '
                       f'level, against the shots); each point is, over the seeds ({decided.seeds_text(runs, study)}) and the combinations of the other factors that the policy varies '
                       f'({per_point}), the {stats.figure_error_mean_text()} of the error and the arithmetic mean of the total shots of the run and of the dimension. A coloured curve joins different runs (one '
                       'set per b)' + ('; the thin grey line at each b joins its $\\epsilon_1$ levels, the same runs stopped at different rounds. '
                                       if prefixes else '. ')
                       + 'The stored headline at fixed N (dashed, at its total budget N) and HCI '
                       '(dotted) are reference curves; where a point lies below the headline at its own shots used, it beats it there (the '
                       'table lists, per level, over which b it does, with the seeds\' 95 % interval). Chemical accuracy: the horizontal line; '
                       f'the dimension of the Hilbert space: the dotted vertical line. Error bars: one standard deviation over the runs of the point.'
                       + (f' Dashed, in each level\'s colour: the error $\\sqrt{{{symbol}}}$ that setting ${symbol} = \\delta^2$ promises for a wanted '
                          'error $\\delta$ (a heuristic: $\\epsilon_1$ is in Ha); a curve below its own line keeps the promise.' if symbol == EPSILON_1 else '')
                       + (f' {bound_text(bounds)}' if bounded else ''))
        plots.place_point_labels(fig)
        plots.legend_below(fig, axes, columns=2)
        made.append(emit(fig, output, f'rounds_decided_during_the_run/factor_decision_{decision["name"]}', description + not_drawn, rows,
                         notes=(decision['title'], 'A run ends after the first round that lowers $E_0$ by less than $\\epsilon_1$; '
                                'the shots it used are an outcome'), replicates=(f'Seeds: {decided.seeds_text(runs, study)}',)))
    return made


def rounds_decided_during_the_run_factor_bars(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """``[[rounds_decided_during_the_run.decision]]`` of kind factor whose levels are different runs, as bars (owner, 2026-11-24: "I need to
    compare two options ... bar plots are the way to go", "a different bar for different epsilon and b combos"; the curves through b of
    :func:`rounds_decided_during_the_run_factor_decisions` stay): one figure per design that varies the factor, a column per system and a
    row per quantity (the error after rotation, the diagonalized dimension, the total shots of the run), a bar per level of the factor.
    Along x every combination of b and a second factor (epsilon_2, by its square root in Ha; for the epsilon_2 decision, the shot allocation
    scorer), the design's other factors at their reference levels: each bar is one configuration over its seeds. Each bar is
    sqdlab.rounds_decided_during_the_run.figure_point over its runs, on log scales from the panel's bottom (:func:`bars_from_the_bottom`).
    Not drawn: epsilon_1 (its levels are one run stopped at different rounds) and b within a policy (the policy figure's). Reads
    ``csv/factorial_runs.csv``, the scorers the figures draw."""
    every_scorer = read(output, 'factorial_runs')
    if every_scorer.empty:
        return []
    runs, not_drawn = decided.drawn(every_scorer, study), decided.scorers_not_drawn_text(study, every_scorer)
    declared = decided.figure_factors(study)
    by_column = {f['column']: name for name, f in declared.items()}
    quantities = (('error_after_rotation', ERROR), ('dimension', DIMENSION), ('shots_used', SHOTS_OF_THE_RUN))
    made = []
    for decision in decided.factor_decisions(study):
        name, factor = decision['factor'], declared[decision['factor']]
        if factor['column'] == decided.EPSILON_1 or any(name == decided.shots_factor(d, study) for d in decided.designs(study) if name in d['factors']):
            continue
        second = by_column.get('scorer' if factor['column'] == 'sector_admission_threshold' else 'sector_admission_threshold')
        for design in (d for d in decided.designs(study) if name in d['factors'] and second in d['factors']):
            b = decided.shots_factor(design, study)
            mine = runs[runs.design == design['name']]
            systems = [s for s in study.systems if s in set(mine.system.astype(str))]
            levels = [level for level in factor['levels'] if len(rows_at(mine, {name: level}))]
            if not systems or not levels:
                continue
            held = {f: declared[f]['reference'] for f in design['factors'] if f not in (name, b, second)}
            # the bar groups: b within each level of the second factor (a gap between blocks); each group is one configuration, so that the
            # box's held levels hold for every bar (2026-11-24: a last group over every setting broke them and its bars spread over decades)
            groups, blocks, position = [], [], 0.0
            for level in declared[second]['levels']:
                start = position
                for shots in declared[b]['levels']:
                    groups.append((position, decided.tick_label(declared[b], shots), {second: level, b: shots, **held}))
                    position += 1
                text = decided.level_label(declared[second], level) if declared[second]['column'] != 'scorer' else decided.tick_label(declared[second], level)
                blocks.append(((start + position - 1) / 2, text if '$' in text else textwrap.fill(text, 16)))
                position += .6
            position -= .6
            width = .8 / len(levels)
            # a row per quantity, a column per system: a panel of many bars needs the width
            fig, axes = plots.grid(len(quantities), len(systems), panel=(.36 * len(groups) + 1.3, 3.3))
            for i, system in enumerate(systems):
                here = mine[mine.system.astype(str) == system]
                for j, (column, label) in enumerate(quantities):
                    ax, heights = axes[j, i], []
                    for k, level in enumerate(levels):
                        points = [decided.figure_point(g) if len(g := rows_at(here, {name: level, **cell})) else {} for _, _, cell in groups]
                        x = np.array([p for p, _, _ in groups]) + (k - (len(levels) - 1) / 2) * width
                        top = np.array([p.get(column, np.nan) for p in points])
                        if column == 'error_after_rotation':
                            low, high = (np.array([p.get(f'{column}_{end}', np.nan) for p in points]) for end in ('low', 'high'))
                        else:
                            spread = np.array([p.get(f'{column}_sd', np.nan) for p in points])
                            low, high = top - spread, top + spread
                        plots.error_bars(ax, x, top, ylow=low, yhigh=high, color='black')
                        # the plain names in the legend: the scorer without its amplitude access (none has it; the box says so)
                        name_of = decided.tick_label(factor, level) if factor['column'] == 'scorer' else decided.level_label(factor, level)
                        heights.append((x, top, OPTION_COLORS[factor['levels'].index(level) % len(OPTION_COLORS)], name_of))
                    if column == 'error_after_rotation':
                        plots.reference_line(ax, study.chem_acc_ha, 'Chemical accuracy', vertical=False)
                    if column == 'dimension':
                        dimension_lines(ax, study, system, pd.DataFrame(), vertical=False)
                    ax.set_yscale('log')
                    bars_from_the_bottom(ax, heights, .9 * width)
                    ax.set_xticks([p for p, _, _ in groups], [tick for _, tick, _ in groups])
                    ax.set_xlim(-.6, position - .4)
                    if j == len(quantities) - 1:     # the second factor's level under each block of b, below the b ticks of the last row
                        under = ax.secondary_xaxis('bottom')
                        under.set_xticks([centre for centre, _ in blocks], [text for _, text in blocks])
                        under.tick_params(length=0, pad=2.6 * FontProperties(size=rcParams['xtick.labelsize']).get_size_in_points())
                        under.spines['bottom'].set_visible(False)
                        under.set_xlabel(decided.axis_label(declared[b]))
                    if i == 0:
                        ax.set_ylabel(label.replace(' (', '\n(', 1) if len(label) > 30 else label)
                    if j == 0:
                        ax.set_title(plots.system_title(study, system), fontsize=plots.TITLE_SIZE)
            plots.legend_below(fig, axes, columns=len(levels))
            held_text = ', '.join(decided.level_label(declared[f], v) for f, v in held.items())
            seeds = f'Seeds: {decided.seeds_text(mine, study)}'
            description = (f'{decision["title"]}, {labels_of(study, design)}: per system (a column), the error after rotation (Ha), the diagonalized '
                           f'dimension and the total shots of the run (a row each), a bar per {factor["label"]} level. Along x, each {decided.axis_label(declared[b])} in a '
                           f'block per {decided.axis_label(declared[second])}, with {held_text}: each bar one configuration over its seeds. Each bar: the {stats.figure_error_mean_text()} over the '
                           'runs of the error, the arithmetic means of the dimension and the shots; error bars: one standard deviation over the runs. '
                           'Log scales: a bar starts at the panel\'s bottom, so its top, not its length, is the value. Chemical accuracy and the '
                           'dimension of the Hilbert space: dotted. The paired tests are in the decision\'s table.')
            made.append(emit(fig, output, f'rounds_decided_during_the_run/factor_bars_{decision["name"]}_{design["name"]}', description + not_drawn,
                             decided.drawn(data[data.condition == design['condition']], study),
                             notes=(decision['title'], labels_of(study, design), f'Held: {held_text}', 'shot allocation scorers without amplitude access'),
                             replicates=(seeds,)))
    return made


# the denominator of each energy criterion (sqdlab.rounds_decided_during_the_run.CRITERIA) as a figure's subtitle states it
RATIO_DENOMINATORS = {'energy_for_the_shots': "the stored fixed-N headline's error at the run's own total shots",
                      'energy_for_the_dimension': "HCI's error (HF seed) at the run's own dimension",
                      'energy_for_the_dimension_against_af_seeded_hci': "HCI's error (AF seed) at the run's own dimension",
                      'energy_for_the_dimension_against_the_headline': "the stored fixed-N headline's error at the run's own dimension"}


# the quantities of the scorer ratio figures, one row (grid) or panel (first runs) each: the criterion (sqdlab.rounds_decided_during_the_run
# CRITERIA) and its label; the two "at the same" rows put each run on the stored fixed-N headline's scale first
RATIO_QUANTITIES = (('error_after_rotation', 'Error after rotation'),
                    ('energy_for_the_shots', 'Error / headline error\nat the same shots'),
                    ('energy_for_the_dimension_against_the_headline', 'Error / headline error\nat the same dimension'),
                    ('shots_used', 'Total shots of the run'), ('dimension', 'Diagonalized dimension'))


def ratio_axis(ax: Axes, ylabel: str) -> None:
    """A log axis of ratios around 1, the line at 1 named on it; its ticks: :func:`ratio_limits`."""
    plots.reference_line(ax, 1.0, 'Equal', vertical=False, color='black', ls='-', lw=.8)
    ax.set_yscale('log')
    ax.set_ylabel(ylabel)


def ratio_limits(axes: Any) -> None:
    """One y range for ``axes`` (a row that shares its y axis, or one panel): every bar and error bar of each, and 1; ticks written as
    numbers, denser the narrower the range (1, 2, 5 per decade over more than a decade; down to 0.9, 1, 1.1 near 1)."""
    lows = [a.dataLim.y0 for a in axes if np.isfinite(a.dataLim.y0) and a.dataLim.y0 > 0]
    highs = [a.dataLim.y1 for a in axes if np.isfinite(a.dataLim.y1) and a.dataLim.y1 > 0]
    low, high = (min(*lows, 1) / 1.15, max(*highs, 1) * 1.15) if lows and highs else (.5, 2)
    span = np.log10(high / low)
    subs = (1, 2, 5) if span > 1 else (1, 1.5, 2, 3, 5, 7) if span > .4 else (1, 1.1, 1.2, 1.5, 2, 3, 5, 7, 8, 9)
    for a in axes:
        a.set_ylim(low, high)
        a.yaxis.set_major_locator(LogLocator(subs=subs))
        a.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}'))
        a.yaxis.set_minor_formatter(NullFormatter())


def ratio_bars(ax: Axes, x: Any, effects: pd.DataFrame, width: float, color: Any, label: str | None) -> None:
    """Bars from 1 to each paired effect A / B (``effect``), with its 95 % interval (``low``, ``high``) as the error bar."""
    effect = effects['effect'].to_numpy(float)
    ax.bar(x, effect - 1, bottom=1, width=width, color=color, label=label, zorder=2)
    plots.error_bars(ax, x, effect, ylow=effects['low'], yhigh=effects['high'], color='black')


def scorer_ratio_subtitle(a: str, b: str) -> str:
    """The subtitle of a scorer ratio figure: the numerator and the denominator of every bar, and of the two "at the same" quantities."""
    scorer = {'column': 'scorer'}
    first, second = (name[0].lower() + name[1:] for name in (decided.tick_label(scorer, a), decided.tick_label(scorer, b)))
    return (f'Each bar: (a run with its shots allocated by the {first}) / (the run with its shots allocated by {second}, same seed and settings); '
            'geometric mean over the seeds, 95 % interval\n'
            '"Error / headline error": each run\'s error divided first by the fixed-N headline\'s error at that run\'s own shots or dimension')


def scorer_ratio_levels(study: Study) -> tuple[str, str] | None:
    """The two shot allocation scorers the figures draw, as (A, B) of the ratio A / B: B the declared reference (exact PT)."""
    drawn = decided.allocation_scorers_drawn(study) or []
    factor = decided.factors(study).get('allocation_scorer', {})
    if len(drawn) != 2:
        return None
    b = factor.get('reference') if factor.get('reference') in drawn else 'en_noamp' if 'en_noamp' in drawn else drawn[0]
    return next(s for s in drawn if s != b), b


def rounds_decided_during_the_run_scorer_ratios(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """The two shot allocation scorers the figures draw, compared seed by seed (owner, 2026-11-24: the error bars of the scorer bars are
    each scorer's spread over the seeds, which the two share; a decision reads the ratio): bars of the paired effect A / B (the residual
    norm not squared / exact PT), the geometric mean over the seeds of each seed's ratio, with its 95 % interval (Student t over the seeds),
    from a line at 1; a row per quantity (RATIO_QUANTITIES). The grid: a column per system, a group per b in a block per epsilon_2, a bar
    per epsilon_1, the design without a score floor (owner, 2026-11-24), every configuration its own seven pairs. The first runs: the
    pairs of arms of the allocation scorer decision without a score floor, from ``csv/arm_decision_effects.csv``, a bar per system and the
    systems pooled."""
    levels = scorer_ratio_levels(study)
    if levels is None:
        return []
    a, b = levels
    every_scorer = read(output, 'factorial_runs')
    if every_scorer.empty:
        return scorer_ratios_of_the_arms(study, data, output, a, b)
    declared = decided.figure_factors(study)
    by_column = {f['column']: name for name, f in declared.items()}
    scorer, floor = by_column.get('scorer'), by_column.get('shots_per_round_policy_score_floor')
    epsilon_1, epsilon_2 = by_column.get(decided.EPSILON_1), by_column.get('sector_admission_threshold')
    made = []
    for design in decided.designs(study):
        if scorer not in design['factors'] or floor in design['factors']:
            continue
        shots = decided.shots_factor(design, study)
        runs = every_scorer[every_scorer.design == design['name']]
        systems = [s for s in study.systems if s in set(runs.system.astype(str))]
        configuration = [f for f in design['factors'] if f != scorer]
        effects = []
        for criterion, _ in RATIO_QUANTITIES:
            pairs = decided.matched_pairs(runs, design, scorer, a, b, criterion)
            for key, g in pairs.groupby(['system', *configuration], sort=False):
                effect, _ = decided.paired_effect_of_levels(g, ['seed'])
                effects.append({'criterion': criterion, **dict(zip(['system', *configuration], key)), **effect})
        effects = pd.DataFrame(effects)
        eps1_levels = declared[epsilon_1]['levels'] if epsilon_1 in design['factors'] else [None]
        ramp = colormaps['Purples']
        colors = [ramp(0.45 + 0.5 * i / max(len(eps1_levels) - 1, 1)) for i in range(len(eps1_levels))]
        # the groups: b within each epsilon_2 level, as the scorer bars (rounds_decided_during_the_run_factor_bars)
        groups, blocks, position = [], [], 0.0
        for level in declared[epsilon_2]['levels'] if epsilon_2 in design['factors'] else [None]:
            start = position
            for b_level in declared[shots]['levels']:
                groups.append((position, decided.tick_label(declared[shots], b_level), {shots: b_level, **({epsilon_2: level} if level is not None else {})}))
                position += 1
            if level is not None:
                blocks.append(((start + position - 1) / 2, decided.level_label(declared[epsilon_2], level)))
            position += .6
        position -= .6
        width = .8 / len(eps1_levels)
        fig, axes = plots.grid(len(RATIO_QUANTITIES), len(systems), panel=(.15 * len(groups) * len(eps1_levels) + 1.3, 2.6), sharey='row')
        for i, system in enumerate(systems):
            for j, (criterion, label) in enumerate(RATIO_QUANTITIES):
                ax = axes[j, i]
                mine = effects[(effects.criterion == criterion) & (effects.system.astype(str) == system)]
                for k, eps1 in enumerate(eps1_levels):
                    rows = [rows_at(mine, {**cell, **({epsilon_1: eps1} if eps1 is not None else {})}) for _, _, cell in groups]
                    x = np.array([p for p, _, _ in groups]) + (k - (len(eps1_levels) - 1) / 2) * width
                    shown = pd.DataFrame([r.iloc[0] if len(r) else pd.Series({'effect': np.nan, 'low': np.nan, 'high': np.nan}) for r in rows])
                    ratio_bars(ax, x, shown, .9 * width, colors[k],
                               decided.level_label(declared[epsilon_1], eps1) if (eps1 is not None and i == j == 0) else None)
                ratio_axis(ax, label if i == 0 else '')
                ax.set_xticks([p for p, _, _ in groups], [tick for _, tick, _ in groups])
                ax.set_xlim(-.6, position - .4)
                if j == len(RATIO_QUANTITIES) - 1 and blocks:
                    under = ax.secondary_xaxis('bottom')
                    under.set_xticks([centre for centre, _ in blocks], [text for _, text in blocks])
                    under.tick_params(length=0, pad=2.6 * FontProperties(size=rcParams['xtick.labelsize']).get_size_in_points())
                    under.spines['bottom'].set_visible(False)
                    under.set_xlabel(decided.axis_label(declared[shots]))
                if j == 0:
                    ax.set_title(plots.system_title(study, system), fontsize=plots.TITLE_SIZE)
        for j in range(len(RATIO_QUANTITIES)):
            ratio_limits(axes[j, :])
        plots.subtitle(fig, scorer_ratio_subtitle(a, b))
        plots.legend_below(fig, axes, columns=len(eps1_levels))
        ratio = f'{decided.tick_label(declared[scorer], a)} / {decided.tick_label(declared[scorer], b)}'
        seeds = f'Seeds: {decided.seeds_text(runs, study)}'
        description = (f'The shot allocation scorer, seed by seed, {labels_of(study, design)}: per system (a column) and quantity (a row), the '
                       f'ratio {ratio} of every configuration, each seed\'s ratio of the two runs of that seed, and over the seeds its geometric '
                       'mean (the bar, from 1) with its 95 % interval (error bar, Student t over the seeds). Below 1 on an error row: the first '
                       'scorer reaches the lower error; above 1 on the shots or dimension row: it uses more. "At the same shots" and "at the same '
                       'dimension": each run\'s error over the stored fixed-N headline\'s at its own shots or dimension (no bar where the run lies '
                       f'outside the headline\'s points). Along x, each b in a block per {decided.admission_symbol(study)}, a bar per $\\epsilon_1$. The '
                       'design without a score floor only (owner, 2026-11-24).')
        made.append(emit(fig, output, f'rounds_decided_during_the_run/scorer_ratio_bars_{design["name"]}', description,
                         decided.drawn(data[data.condition == design['condition']], study),
                         notes=(f'Bars: {ratio}, paired by seed', labels_of(study, design), 'shot allocation scorers without amplitude access'),
                         replicates=(seeds,)))
    return made


def scorer_ratios_of_the_arms(study: Study, data: pd.DataFrame, output: Path, a: str, b: str) -> list[Made]:
    """:func:`rounds_decided_during_the_run_scorer_ratios` for the first runs: one panel per quantity, a bar per system and the systems
    pooled, for each pair of arms of the allocation scorer decision that differ in the scorer (A against B) and have no score floor."""
    effects = read(output, 'arm_decision_effects')
    arms = study.sections.get('rounds_decided_during_the_run', {}).get('arms', {})
    if effects.empty or not arms:
        return []
    rows_of = {arm: decided.arm_rows(study, data, arm) for arm in arms}
    def is_pair(row):
        first, second = rows_of.get(row.arm_a, pd.DataFrame()), rows_of.get(row.arm_b, pd.DataFrame())
        return (len(first) and len(second) and set(first.scorer) == {a} and set(second.scorer) == {b}
                and first.shots_per_round_policy_score_floor.isna().all() and second.shots_per_round_policy_score_floor.isna().all())
    effects = effects[[bool(is_pair(r)) for r in effects.itertuples()]]
    if effects.empty:
        return []
    systems = [s for s in study.systems if s in set(effects.system.astype(str))]
    scopes = systems + ([decided.POOLED] if decided.POOLED in set(effects.system.astype(str)) else [])
    pairs = list(dict.fromkeys(zip(effects.arm_a, effects.arm_b, effects.series)))
    ramp = colormaps['Purples']
    colors = [ramp(0.75 - 0.3 * i) for i in range(len(pairs))]
    width = .8 / len(pairs)
    fig, axes = plots.grid(1, len(RATIO_QUANTITIES), panel=(.7 * len(scopes) * len(pairs) + 1.4, 4.0))
    for j, (criterion, label) in enumerate(RATIO_QUANTITIES):
        ax = axes[0, j]
        for k, (arm_a, arm_b, series) in enumerate(pairs):
            mine = effects[(effects.criterion == criterion) & (effects.arm_a == arm_a) & (effects.arm_b == arm_b)]
            shown = pd.DataFrame([mine[mine.system.astype(str) == s].iloc[0] if (mine.system.astype(str) == s).any()
                                  else pd.Series({'effect': np.nan, 'low': np.nan, 'high': np.nan}) for s in scopes])
            x = np.arange(len(scopes)) + (k - (len(pairs) - 1) / 2) * width
            ratio_bars(ax, x, shown, .9 * width, colors[k], f'{series} ({arm_a} / {arm_b})' if j == 0 else None)
        ratio_axis(ax, label)
        ratio_limits([ax])
        names = [plots.system_title(study, s) if s != decided.POOLED else 'Pooled' for s in scopes]
        ax.set_xticks(np.arange(len(scopes)), names, rotation=25, ha='right')
        ax.set_xlim(-.6, len(scopes) - .4)
    plots.subtitle(fig, scorer_ratio_subtitle(a, b))
    plots.legend_below(fig, axes, columns=1)
    ratio = f'{plots.scorer_style(a)[0]} / {plots.scorer_style(b)[0]}'
    counts = effects[effects.criterion == 'error_after_rotation'].set_index('system').pairs
    seeds = 'Seed pairs: ' + '; '.join(f'{plots.system_title(study, s) if s != decided.POOLED else "pooled"} {int(n)}'
                                       for s, n in counts.groupby(level=0).max().reindex(scopes).dropna().items())
    description = (f'The shot allocation scorer, seed by seed: per quantity (a panel), the ratio {ratio} of the arms of the allocation '
                   'scorer decision that differ only in it, each seed\'s ratio of its two runs, and over the seeds its geometric mean (the bar, '
                   'from 1) with its 95 % interval (error bar, Student t over the seeds; none with one seed), per system and the systems pooled. '
                   'Below 1 on an error panel: the first scorer reaches the lower error; above 1 on the shots or dimension panel: it uses more. '
                   '"At the same shots" and "at the same dimension": each run\'s error over the stored fixed-N headline\'s at its own shots or '
                   'dimension (no bar where the run lies outside the headline\'s points). The arms with a score floor are not drawn (owner, '
                   '2026-11-24). The residual-norm scorer ran at one setting only, so no other epsilon_1 or epsilon_2 can be compared.')
    return [emit(fig, output, 'rounds_decided_during_the_run/scorer_ratio_bars', description,
                 decided.drawn(data[data.condition.isin({c for arm in {p[0] for p in pairs} | {p[1] for p in pairs} for c in rows_of[arm].condition})], study),
                 notes=(f'Bars: {ratio}, paired by seed', 'shot allocation scorers without amplitude access'), replicates=(seeds,))]


# the thresholds a rule epsilon = delta^2 sets for a wanted error delta (owner, 2026-11-23): epsilon_2 is in Ha^2, epsilon_1 in Ha (read as a
# number); the epsilon_2 figures draw the bound's lines instead (owner, 2026-11-23), the epsilon_1 figures keep sqrt(epsilon_1), a heuristic
EPSILON_1, EPSILON_2 = '\\epsilon_1', '\\epsilon_2'
THRESHOLD_SYMBOLS = {decided.EPSILON_1: EPSILON_1, 'sector_admission_threshold': EPSILON_2}


def bound_lines(ax: Axes, runs: pd.DataFrame, name: str, factor: Mapping[str, Any], colors: Mapping[int, Any]) -> None:
    """The admission term of the bound at each epsilon_2 level of ``factor`` (the run column ``name``), dotted in the level's colour, from
    the runs of one panel (sqdlab.error_bound_runs.figure_admission_term: their own certificates); the levels whose runs mostly fall
    below 1e-8 Ha share one black line there."""
    lines = [(k, *figure_admission_term(runs.loc[decided.is_level(runs[name], level), 'admission_certificate']))
             for k, level in enumerate(factor['levels'])]
    if any(upper for _, _, upper in lines):
        plots.reference_line(ax, 1e-8, '$E_\\mathrm{adm} < 10^{-8}$ Ha', vertical=False, color='black', ls=':', lw=1.2)
    for k, term, upper in lines:
        if np.isfinite(term) and not upper:
            plots.reference_line(ax, term, f'$E_\\mathrm{{adm}}$ = {term:.1e} Ha', vertical=False, color=colors[k], ls=':', lw=1.2)


def bound_text(bounds: pd.DataFrame) -> str:
    """The caption sentences of the bound's lines (sqdlab.error_bound_runs)."""
    done = bounds['issue'].isna() if 'issue' in bounds else pd.Series(True, index=bounds.index)
    return ('The bound\'s lines (owner, 2026-11-23; docs/unsolved/2026-11-23_error_bound_delta_gamma.md), every run\'s own estimate, '
            'computed from the run alone without FCI: dotted, in each level\'s colour, the admission term $E_\\mathrm{adm}$, the geometric '
            'mean over the level\'s runs of their certificate $\\sum_S D_\\mathrm{res}(S)/\\Delta_S$ over the sectors never admitted (a black '
            'line at $10^{-8}$ Ha where most runs fall below it); dashed, open markers, the bound $E_\\mathrm{adm} + Q_{1-\\gamma}$ of the same runs at '
            f'$\\gamma = {FIGURE_GAMMA:g}$ (the union bound on the second-order cost of the configurations a run can miss, with EN-PT2 '
            'against its final $\\psi_0$), their figure mean: with probability at least $1 - \\gamma$ a run\'s error lies below its own bound. '
            f'Runs with a bound: {int(done.sum())} of {len(bounds)}.')


def promised_errors(series: list[tuple[str, list[pd.DataFrame]]]) -> tuple[str, list[float]] | None:
    """A paired decision between levels of one threshold (the arms of every series differ in epsilon_1, or in epsilon_2 under one admission
    scorer, each arm at one value, the series at the same values): the threshold's symbol and its value at each level; None for any other
    decision."""
    frames = [f for _, fs in series for f in fs]
    for column, symbol in THRESHOLD_SYMBOLS.items():
        if column == 'sector_admission_threshold' and 'sector_admission_scorer' in pd.concat(frames) \
                and pd.concat(frames)['sector_admission_scorer'].nunique() > 1:
            continue        # D_res against its square root: thresholds in different units
        values = [[f[column].dropna().unique() if column in f else [] for f in fs] for _, fs in series]
        if any(len(v) != 1 for vs in values for v in vs):
            continue
        levels = {tuple(float(v[0]) for v in vs) for vs in values}
        if len(levels) == 1 and len(set(next(iter(levels)))) == len(next(iter(levels))):
            return symbol, [float(v) for v in next(iter(levels))]
    return None


def promised_error_line(ax: Axes, promised: tuple[str, list[float]]) -> None:
    """The errors sqrt(epsilon) that the rule epsilon = delta^2 promises at the levels of a paired decision (:func:`promised_errors`; x = 0,
    1, ...), dashed black, named at its last level."""
    symbol, values = promised[0], [float(np.sqrt(v)) for v in promised[1]]
    ax.plot(range(len(values)), values, color='black', ls='--', lw=1.2, zorder=1.6)
    ax.annotate(f'$\\sqrt{{{symbol}}}$', (len(values) - 1, values[-1]), xytext=(5, 0), textcoords='offset points', va='center',
                fontsize=plots.REFERENCE_SIZE)


def admission_line(ax: Axes, arms_at_levels: list[pd.DataFrame], system: str, *, bars: bool = False) -> None:
    """The admission term of the bound at each level of a paired decision between epsilon_2 levels (x = 0, 1, ...), from the runs of
    ``system`` of every series at that level (:func:`bound_lines`), dotted black, named at its last level; over bars, a black dash across
    each level's bars instead of a line between levels."""
    values = [figure_admission_term(f.loc[f.system.astype(str) == system, 'admission_certificate'] if 'admission_certificate' in f else [])
              for f in arms_at_levels]
    upper = any(u for _, u in values)
    ax.plot(range(len(values)), [v for v, _ in values], color='black', ls='none' if bars else ':', lw=1.2, zorder=2.6 if bars else 1.6,
            marker='_' if bars else None, markersize=40 if bars else None, markeredgewidth=1.2)
    # over bars, named above the last dash on a white ground (it lies on a bar)
    ax.annotate('$E_\\mathrm{adm} < 10^{-8}$ Ha' if upper else '$E_\\mathrm{adm}$', (len(values) - 1, values[-1][0]), xytext=(0, 3) if bars else (5, 0),
                textcoords='offset points', ha='center' if bars else 'left', va='bottom' if bars else 'center', fontsize=plots.REFERENCE_SIZE,
                zorder=2.7, bbox={'boxstyle': 'square,pad=0.1', 'facecolor': 'white', 'edgecolor': 'none', 'alpha': .7} if bars else None)


def bars_from_the_bottom(ax: Axes, heights: list[tuple[Any, np.ndarray, Any, str]], width: float) -> None:
    """The bars of a paired decision on a log axis (owner, 2026-11-24: keep the log scale), each (x, its tops, colour, label): a log axis has
    no zero, so every bar starts at the panel's bottom, the decade at least a quarter decade below everything drawn in the panel (its error
    bars, references and the bars' tops: an admission term at 1e-8 Ha stays off the axis); a bar's length is then not proportional to its
    value, its top is."""
    tops = np.concatenate([np.asarray(top, float) for _, top, _, _ in heights]) if heights else np.array([])
    drawn = [ax.dataLim.y0] if np.isfinite(ax.dataLim.y0) and ax.dataLim.y0 > 0 else []
    low = min([*drawn, *tops[np.isfinite(tops) & (tops > 0)]], default=np.nan)
    if not np.isfinite(low):
        return
    bottom = 10 ** np.floor(np.log10(low) - .25)
    for x, top, color, label in heights:
        ax.bar(x, np.asarray(top, float) - bottom, width=width, bottom=bottom, color=color, label=label)
    low, high = ax.get_ylim()
    if high > 10 * low:         # the decades only, as plots.loglog labels an x axis: minor labels crowd a panel of more than one
        ax.yaxis.set_minor_formatter(NullFormatter())


# the option curves of the decision figures take no blue: the stored headline drawn beside them is a vivid blue (plots.HEADLINE_STYLES)
OPTION_COLORS = tuple(c for c in plots.VARIANT_COLORS if c not in ('#0072B2', '#56B4E9', '#17becf'))


def _reference_curves(ax, study: Study, reference: pd.DataFrame, hci: pd.DataFrame, system: str, x: str, *, label: bool) -> None:
    """The stored fixed-N headline (dashed) on either axis and, against the dimension (``x`` = mean_dim), HCI from each seed the study has
    and the dimension of the Hilbert space."""
    ref = reference[reference.system.astype(str) == system].sort_values(x) if len(reference) else reference
    if len(ref):
        color, marker = plots.HEADLINE_STYLES['headline'][0]
        # named without commas, so that no part of it moves to the box (plots.shared_legend_parts)
        ax.plot(ref[x], ref['geom_mean'], color=color, ls='--', marker=marker, lw=1.4, markersize=6,
                label=f'Stored headline at fixed $N$ and R = {int(ref.rounds.iloc[0])} (reference)' if label else None)
    if x == 'mean_dim':
        hci_curves(ax, hci[hci.system.astype(str) == system] if len(hci) else hci, ls=':', **hci_options(study))
        dimension_lines(ax, study, system, pd.DataFrame())


def rounds_decided_during_the_run_policy_decisions(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """``[[rounds_decided_during_the_run.decision]]`` of kind policy (D3, and D4: b within each policy), on absolute scales: a row per system,
    the error after rotation against the shots used and against the diagonalized dimension, a curve per policy through its b (the second
    policy at each level of its ``each_level_of`` factor, the score floor), each point over the seeds and the combinations of the factors
    both policies vary the geometric mean of the error and the mean of the shots and the dimension
    (sqdlab.rounds_decided_during_the_run.policy_curves); the stored fixed-N headline, HCI and the Hilbert-space dimension as references. The verdicts are in the decision's table."""
    every_scorer = read(output, 'factorial_runs')
    if every_scorer.empty:
        return []
    runs, not_drawn = decided.drawn(every_scorer, study), decided.scorers_not_drawn_text(study, every_scorer)
    reference, hci = role_curves(read(output, 'cells'), 'headline'), figure_hci(output)
    labels = experiment_labels(study)
    by_name = {d['name']: d for d in decided.designs(study)}
    made = []
    for decision in decided.policy_decisions(study):
        curves = decided.policy_curves(runs, study, decision)
        systems = [s for s in study.systems if s in set(curves.system.astype(str))] if len(curves) else []
        if not systems:
            continue
        options = list(dict.fromkeys(curves.option))
        styles = {option: (OPTION_COLORS[i % len(OPTION_COLORS)], ('o', 's', '^', 'D', 'v')[i % 5]) for i, option in enumerate(options)}
        names = {option: option.replace(design, labels.get(by_name[design]['experiment'], design), 1)
                 for option, design in zip(curves.option, curves.design)}
        fig, axes = plots.grid(len(systems), 2, panel=(4.8, 3.7))
        for i, system in enumerate(systems):
            for j, (x, reference_x, xlabel) in enumerate((('shots_used', 'shots', SHOTS_OF_THE_RUN + ' (mean)'),
                                                          ('dimension', 'mean_dim', DIMENSION + ' (mean)'))):
                ax = axes[i, j]
                for option in options:
                    g = curves[(curves.option == option) & (curves.system.astype(str) == system)].sort_values('b')
                    color, marker = styles[option]
                    ax.plot(g[x], g['error_after_rotation'], color=color, marker=marker, lw=1.6, markersize=6,
                            label=names[option] if i == j == 0 else None)
                    plots.error_bars(ax, g[x], g['error_after_rotation'], ylow=g['error_after_rotation_low'], yhigh=g['error_after_rotation_high'],
                                     xerr=g[f'{x}_sd'], color=color)
                    first_of_its_policy = option == next(o for o in options if o.startswith(g.design.iloc[0])) if len(g) else False
                    for _, point in g.iterrows() if j == 0 and first_of_its_policy else ():     # the floors of one policy share their b
                        ax.annotate(f'$b = {decided.power_of_ten(float(point.b))}$', (point[x], point['error_after_rotation']), xytext=(4, 3),
                                    textcoords='offset points', color=color, fontsize=0.7 * plots.LEGEND_SIZE, gid=plots.POINT_LABEL)
                _reference_curves(ax, study, reference, hci, system, reference_x, label=i == j == 0)
                plots.loglog(ax, xlabel, ERROR, chem=study.chem_acc_ha)
                ax.set_title(plots.system_title(study, system), fontsize=plots.TITLE_SIZE)
        shared = [f for f in by_name[decision['designs'][0]]['factors'] if f in by_name[decision['designs'][1]]['factors']]
        combinations = int(np.prod([len(decided.figure_factors(study)[f]['levels']) for f in shared]))
        description = (f'{decision["title"]}: per system, the error after rotation (Ha) against the total shots of the run and against the diagonalized '
                       'dimension. A curve per shot policy (the lowest-scored one at each score floor) through its fixed shots b (labelled against '
                       f'the shots, along one curve of each policy); each point is, over the seeds ({decided.seeds_text(runs, study)}) and the {combinations} combinations of '
                       f'the factors both policies vary ({", ".join(decided.factors(study)[f]["label"] for f in shared)}), the {stats.figure_error_mean_text()} of the error '
                       'and the arithmetic mean of the total shots of the run and of the dimension, with one-SD error bars over those runs. A curve joins different runs (one set per b). The '
                       'stored headline at fixed N (dashed, at its total budget N), HCI (dotted) and the dimension of the Hilbert space (dotted, '
                       'vertical) are references. D4 (which b) reads the points of one curve. Chemical '
                       'accuracy: the horizontal line.' + not_drawn)
        plots.place_point_labels(fig)
        plots.legend_below(fig, axes, columns=2)
        rows = decided.drawn(data[data.condition.isin([by_name[name]['condition'] for name in decision['designs']])], study)
        made.append(emit(fig, output, f'rounds_decided_during_the_run/policy_decision_{decision["name"]}', description, rows,
                         notes=(decision['title'], 'A run ends after the first round that lowers $E_0$ by less than $\\epsilon_1$; '
                                'the shots it used are an outcome'), replicates=(f'Seeds: {decided.seeds_text(runs, study)}',)))
    return made


# a policy's b by lightness within its hue (magnitude within identity): the highest-scored policy in blues, the lowest-scored in oranges
POLICY_RAMPS = ('Oranges', 'Greens', 'Purples', 'Reds')      # no blue ramp: the stored headline is blue
