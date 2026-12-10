"""The benchmark figure of a fixed-round study (owner, 2026-11-25): the headline alone against HCI and the declared baseline curves
(UCJ-SQD, random-CR, with and without the product of strings), every curve inside the frame, an inset at the headline's largest runs.
"""
from __future__ import annotations
from pathlib import Path
import numpy as np
import pandas as pd
from matplotlib.axes import Axes
from . import benchmark_curves
from . import plots
from .benchmark import role_curves
from .config import Study
from .store import headline_selection, read
from .figures_shared import (DIMENSION, dimension_lines, emit, ERROR, error_bar_note, error_floor, ERROR_FLOOR_TEXT, figure_hci, hci_curves, hci_options,
                             headline_text, hilbert_space_dimension, inset_variants, Made, panels, systems_of)
from .figures_benchmark import COST_AXES, system_rows
from .figures_benchmark_after_every_round import (finish_inset, HCI_INSIDE, INSET_HALF_WIDTH_DECADES, inset_in_the_emptiest_corner, INSET_WINDOW_MARGIN, keep_the_legend_off,
                                                  log_span, window_around, Window)
from .figures_configurations import benchmark_curves_drawn, benchmark_curves_text
from .extension_points import figure_family
from . import rounds_decided_during_the_run as decided

FAMILY = 'benchmark/error_vs_{axis}_headline_against_the_baselines'


def headline_points(headline: pd.DataFrame, x: str) -> pd.DataFrame:
    """The headline's points of one panel as ``x``, ``y`` (Ha) and the bar ends ``low``, ``high``."""
    points = pd.DataFrame({'x': headline[x], 'y': headline['error_mean'], 'low': headline['error_low'], 'high': headline['error_high']}).astype(float)
    return points[(points.x > 0) & (points.y > 0)].reset_index(drop=True)


def largest_runs_window(points: pd.DataFrame, hci: pd.DataFrame, space: float | None) -> Window | None:
    """The window around the headline's largest runs: its largest x per curve averaged in logs, :data:`INSET_HALF_WIDTH_DECADES` either
    side, ending just past the Hilbert space ``space`` at most; None without a point."""
    if points.empty:
        return None
    (x0, x1), y = window_around(points, hci, float(np.log10(points.x.max())), INSET_HALF_WIDTH_DECADES)
    return (x0, min(x1, space * 10 ** INSET_WINDOW_MARGIN) if space else x1), y


def frame_of_everything(headline: pd.DataFrame, x: str, hci: pd.DataFrame, curves: pd.DataFrame, curve_x: str, extra_x: list[float],
                        chem: float | None, floor: float | None = None) -> Window:
    """A panel's (x, y) limits holding the headline with its bars, HCI, the benchmark curves' means, chemical accuracy and ``extra_x``."""
    spread = headline['std_dim'].fillna(0) if x == 'mean_dim' else 0
    xs = [headline[x], headline[x] - spread, headline[x] + spread, hci['dim'] if len(hci) else [], curves[curve_x] if len(curves) else [],
          np.asarray(extra_x, float)]
    ys = [headline['error_low'], headline['error_high'], hci['err'] if len(hci) else [], (curves['error_mean'].loc[lambda e: e >= floor] if floor else curves['error_mean']) if len(curves) else [],
          np.asarray([chem] if chem else [], float)]
    return log_span(xs), log_span(ys)


def headline_curves(ax: Axes, headline: pd.DataFrame, x: str) -> None:
    """Draw the headline, a curve per round count in the headline palette (``plots.HEADLINE_STYLES``), with its one-SD bars."""
    palette = plots.HEADLINE_STYLES['headline']
    for k, (rounds, g) in enumerate(headline.groupby('rounds', dropna=False, sort=True)):
        color, marker = palette[k % len(palette)]
        plots.curve(ax, g[x], g['error_mean'], **plots.uncertainty(g, x, 'error_mean'), color=color, marker=marker,
                    ls=plots.LINESTYLES[k % len(plots.LINESTYLES)],
                    label=plots.curve_label('SQuAD (the headline: adaptive sector admission and shot allocation)', g))


@figure_family(position=12)
def benchmark_against_the_baselines(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """Per cost axis, the headline against HCI and the declared baseline curves; none without a headline or declared curves."""
    if decided.is_a_study_of_these_runs(study) or not benchmark_curves.declared(study):
        return []
    headline = role_curves(read(output, 'cells'), 'headline')
    if headline.empty:
        return []
    systems = systems_of(study, headline)
    every_curve = read(output, 'benchmark_curves')
    listed = benchmark_curves.drawn(study)
    curves = every_curve[every_curve.baseline.isin(listed)] if len(every_curve) else every_curve
    names = {b: benchmark_curves.KIND_NAMES.get(b, benchmark_curves.name(b)) for b in listed}
    hci = figure_hci(output)
    made = []
    for x, axis_label, what, file_word in COST_AXES:
        made += [_figure(study, output, headline, curves, every_curve, listed, names, hci, systems, x, axis_label, what, file_word, with_inset)
                 for with_inset in (inset_variants(study) if x == 'mean_dim' else (True,))]
    return made


def _figure(study: Study, output: Path, headline: pd.DataFrame, curves: pd.DataFrame, every_curve: pd.DataFrame, listed: list[str],
            names: dict[str, str], hci: pd.DataFrame, systems: list[str], x: str, axis_label: str, what: str, file_word: str,
            with_inset: bool) -> Made:
    """One figure against ``x``; ``with_inset`` False: without the inset, named ``_no_inset``."""
    if True:
        against_the_dimension = x == 'mean_dim'
        curve_x = benchmark_curves.RATIO_AXES[0][2] if against_the_dimension else 'shots'
        axis = 'dimension' if against_the_dimension else 'shots'
        spaces = {s: hilbert_space_dimension(study, s) for s in systems}
        mine_hci = {s: (system_rows(hci, s) if against_the_dimension and len(hci) else hci.iloc[0:0]) for s in systems}
        mine_curves = {s: (curves[curves.system.astype(str) == s] if len(curves) else curves) for s in systems}
        floors = {s: error_floor(system_rows(headline, s)['error_low'], mine_hci[s]['err'] if len(mine_hci[s]) else []) for s in systems}
        frames = [frame_of_everything(system_rows(headline, s), x, mine_hci[s], mine_curves[s], curve_x,
                                      [spaces[s]] if against_the_dimension else [], study.chem_acc_ha, floors[s]) for s in systems]
        fig, axes = panels(study, systems, panel=(5.0, 4.8) if len(systems) > 1 else (7.0, 5.0))

        def draw(ax: Axes, system: str) -> None:
            headline_curves(ax, system_rows(headline, system), x)
            if against_the_dimension:
                hci_curves(ax, mine_hci[system], ls=':', **hci_options(study))
            if len(curves):
                benchmark_curves_drawn(ax, curves, system, axis, names=names, floor=floors[system])

        for j, system in enumerate(systems):
            ax = axes[0, j]
            draw(ax, system)
            if against_the_dimension:
                dimension_lines(ax, study, system, pd.DataFrame())
            plots.loglog(ax, axis_label, ERROR if j == 0 else '', chem=study.chem_acc_ha)
            ax.set_xlim(*frames[j][0])
            ax.set_ylim(*frames[j][1])
        plots.place_point_labels(fig)
        plots.legend_below(fig, axes, columns=3 if len(systems) > 1 else 2, inside=HCI_INSIDE)
        windows = {}
        for j, system in enumerate(systems):
            window = (largest_runs_window(headline_points(system_rows(headline, system), x), mine_hci[system], spaces[system])
                      if against_the_dimension and with_inset else None)
            if window is None:
                continue
            inset = inset_in_the_emptiest_corner(axes[0, j], window)
            if inset is None:
                continue
            draw(inset, system)
            finish_inset(axes[0, j], inset, window, study.chem_acc_ha, spaces[system])
            windows[system] = window
            keep_the_legend_off(axes[0, j], inset)
        caption, counts, note = benchmark_curves_text(study, every_curve, systems, axis, frame='', chosen=listed, names=names)
        caption += ERROR_FLOOR_TEXT if len(curves) else ''
        where = '; '.join((f'{plots.system_title(study, s)}: ' if len(systems) > 1 else '') + f'{x0:,.0f} to {x1:,.0f} determinants'
                          for s, ((x0, x1), _) in windows.items())
        inset_text = (f' The inset of a panel (its window the rectangle in the panel, its place the corner that covers the fewest drawn '
                      f'points; none where every corner would hide a curve) magnifies the headline\'s largest runs: {2 * INSET_HALF_WIDTH_DECADES:g} decades of dimension around its '
                      'largest mean dimension, the error range holding the headline\'s points inside, widened for HCI inside by at most a '
                      f'decade; the windows: {where}.' if windows else '')
        description = (f'The headline (SQuAD, Sample-Based Adaptive Quantum Diagonalization, with adaptive sector admission and adaptive shot '
                       'allocation, at each of its round counts) '
                       f'against {what}, beside' + (' HCI,' if against_the_dimension else '') + ' UCJ-SQD and random-CR, each with and '
                       'without the product of strings. QSENSE is diagonalized in the span of its sampled determinants (no product of '
                       f'strings). {error_bar_note()} The frame of a panel holds every curve.' + inset_text + caption)
        return emit(fig, output, FAMILY.format(axis=file_word) + ('' if with_inset else '_no_inset'), description, headline,
                    headline_text(headline_selection(output)), notes=note, replicates=counts, plain_titles=True)
