"""The benchmark figures after every round: a QSENSE curve per b through its rounds, beside HCI and the block's benchmark curves.
Every curve lies inside the frame; against the dimension an inset magnifies the region where QSENSE comes nearest HCI.
"""
from __future__ import annotations
from collections.abc import Iterator, Mapping, Sequence
from pathlib import Path
from typing import Any, NamedTuple
import numpy as np
import pandas as pd
from numpy.typing import ArrayLike
from matplotlib.axes import Axes
from matplotlib.markers import MarkerStyle
from matplotlib.ticker import LogFormatterSciNotation, LogLocator, NullFormatter
from matplotlib.typing import ColorType
from matplotlib.transforms import Bbox
from . import benchmark_after_every_round, benchmark_curves
from . import plots
from . import stats
from .config import Study
from . import rounds_decided_during_the_run as decided
from .store import read
from .figures_shared import (DIMENSION, dimension_lines, emit, ERROR, error_floor, ERROR_FLOOR_TEXT, figure_hci, hci_curves, hci_options, hilbert_space_dimension,
                             inset_variants, Made)
from .figures_configurations import benchmark_curves_text, benchmark_curves_drawn, CONFIGURATION_AXES, CONFIGURATION_STOP_NOTE
from .figures_label_placement import FRAME_MARGIN
from .extension_points import figure_family

# one colour and marker per b, smallest first; no blue for it: the larger b continues the headline's blue
AFTER_EVERY_ROUND_STYLES: tuple[tuple[str, str], ...] = (('#1F51FF', 'o'), ('#FF8C00', '<'), ('#7B2CBF', 'p'), ('#E3170A', '>'))   # electric blue first (owner, 2026-11-26)
AFTER_ROTATION_MARKER = plots.AFTER_ROTATION_MARKER
AFTER_ROTATION_LABEL = 'After orbital optimization'      # the stars' legend entry (supervisor's draft, 2026-12-15; was 'After orbital rotations')
BENCHMARK = 'benchmark'       # the figures folder that draws HCI; no other folder does (owner, 2026-12-02)
HCI_INSIDE: tuple[str, ...] = ('HCI',)      # legend entries drawn inside the first panel, not below the figure
LARGEST_MARKER_SIZE = plots.MARKER_SIZE                       # the curves' markers
AFTER_ROTATION_MARKER_SIZE = plots.AFTER_ROTATION_MARKER_SIZE      # the star 10 % larger than the largest marker (owner, 2026-11-26)


class Curve(NamedTuple):
    """One QSENSE curve of a figure after every round: its key in the round tables' ``b`` column, its legend text and style."""
    key: float
    label: str
    color: ColorType
    marker: str
    linestyle: str = '-'

# the box line naming the QSENSE energies drawn, and its replacement in these figures
QSENSE_ENERGIES_LINE = 'QSENSE energies:'
SQUAD = 'SQuAD'      # the method's name in the legends (owner, 2026-11-26); the box spells it out once
AFTER_EVERY_ROUND_ENERGIES = ('SQuAD (Sample-Based Adaptive Quantum Diagonalization) energies: after every round, before the orbital rotation '
                              '(the curves); after the rotation at the end of the run (the stars)')
# one-SD bars that read at publication size; a curve of many rounds is cluttered, its bars more transparent (owner, 2026-12-09:
# alpha .35 and .15 were too faint, try about .55)
AFTER_EVERY_ROUND_BARS: dict[str, float] = dict(elinewidth=1.0, capsize=2.5, capthick=1.0, alpha=.55)
CLUTTERED_CURVE_ROUNDS = 12          # a curve with more points than this is cluttered
CLUTTERED_CURVE_BARS: dict[str, float] = dict(AFTER_EVERY_ROUND_BARS, alpha=.35)
# epsilon_1 sets the number of rounds (docs/unsolved/extensions_and_future_plans/plan_2026-11-24_stop_on_the_estimated_error_and_second_order_corrected_energy.md)
EPSILON_1_ROLE = '$\\epsilon_1$ sets the number of rounds, not the error, which the admission threshold and $b$ set'

# the inset's window: around the ends of the runs (the stars), around the QSENSE point nearest HCI, or none
ENDS_OF_THE_RUNS = 'ends_of_the_runs'
CLOSEST_TO_HCI = 'closest_to_hci'
NO_INSET = 'none'
INSET_HALF_WIDTH_DECADES = .35      # the least half width of the window in x, in decades
INSET_HCI_DECADES = 1.0             # HCI inside the window widens the error range by at most this, in decades, beyond QSENSE's
INSET_WINDOW_MARGIN = .08           # the window's margin, a share of its log span on each side
QSENSE_LINE_WIDTH = .8               # the QSENSE curves' lines, points; a policies block may set its own (line_width)
INSET_SIZES = (.44, .34)            # the inset's width and height, a share of the panel's: the larger unless it covers data
INSET_MARGIN = .035                 # the inset's distance from the panel's right and top edges, a share of the panel's
INSET_LABEL_MARGIN = (.12, .09)     # its distance from the left and bottom edges: room for its tick labels
INSET_COVERING_PAD_POINTS = 4.0     # a point this close to the inset counts as covered (half the star's width)
INSET_COVERS_TOO_MUCH = 40          # no inset when the best place still covers this many drawn points (markers, or a stretch of curve)
INSET_TICK_LABEL_POINTS = (34.0, 16.0)      # the room its tick labels take left of and below the inset

Window = tuple[tuple[float, float], tuple[float, float]]      # ((x0, x1), (y0, y1)) in data units


class AfterEveryRoundAxis(NamedTuple):
    """How a benchmark figure after every round draws one x axis."""
    column: str                         # the round means' x column
    sd_column: str
    end_column: str                     # the end points' (the stars') x column
    label: str
    quantity: str                       # the x axis as the caption names it
    against_the_dimension: bool         # HCI and the Hilbert space drawn, and in the frame
    inset: str                          # CLOSEST_TO_HCI or NO_INSET


AFTER_EVERY_ROUND_AXES: dict[str, AfterEveryRoundAxis] = {
    'dimension': AfterEveryRoundAxis('dimension', 'dimension_sd', 'dimension', DIMENSION,
                                     'the diagonalized dimension', True, ENDS_OF_THE_RUNS),
    'shots': AfterEveryRoundAxis('shots_so_far', 'shots_so_far_sd', 'shots_used', 'Shots',
                                 'the total shots so far', False, NO_INSET)}
# the shots axis of a figure with a classical sampler's curve, and with a fixed list drawn at its requested budgets (supervisor's draft, 2026-12-15)
SHOTS_OR_CLASSICAL_DRAWS = 'Shots or classical draws'
REQUESTED_BUDGET_FOR_FIXED_LIST = '(requested budget for fixed list)'


def shots_axis_title(classical_draws: bool, requested_budget: bool) -> str:
    """The shots axis's title: ``Shots``, or :data:`SHOTS_OR_CLASSICAL_DRAWS` when a curve counts classical draws (Random-CR, uniform draws
    within each sector), followed by :data:`REQUESTED_BUDGET_FOR_FIXED_LIST` when a fixed list is drawn at its requested budgets."""
    title = SHOTS_OR_CLASSICAL_DRAWS if classical_draws else AFTER_EVERY_ROUND_AXES['shots'].label
    return f'{title} {REQUESTED_BUDGET_FOR_FIXED_LIST}' if requested_budget else title


def counts_classical_draws(benchmark_curve_kinds: Sequence[str]) -> bool:
    """Whether a figure's benchmark curves include Random-CR, whose cost is classical draws."""
    return any(kind.startswith('random_cr') for kind in benchmark_curve_kinds)


def log_span(values: list[ArrayLike], margin: float = FRAME_MARGIN) -> tuple[float, float]:
    """The range of the positive finite ``values`` (arrays), widened by ``margin`` of its log span on each side."""
    v = np.concatenate([np.atleast_1d(np.asarray(a, float)) for a in values])
    v = np.log10(v[np.isfinite(v) & (v > 0)])
    pad = margin * max(v.max() - v.min(), 1e-9)
    return 10 ** (v.min() - pad), 10 ** (v.max() + pad)


def b_text(b: float) -> str:
    """A b level as the captions name a curve: ``$b = 10^{3}$``."""
    return f'$b = {decided.power_of_ten(float(b))}$'


def coincident_stars_text(ends: pd.DataFrame, x: str, names: Mapping[float, str] | None = None) -> str:
    """The caption sentence naming the curves whose stars coincide (mean ``x`` and error after rotation within 1 %); '' if none.
    ``names``: a curve's key -> its name (``b_text`` when absent)."""
    ends = ends.sort_values('b').reset_index(drop=True)
    groups, placed = [], set()
    for i, a in ends.iterrows():
        if i in placed:
            continue
        group = [j for j, c in ends.iterrows() if j not in placed and np.isclose(c[x], a[x], rtol=1e-2) and np.isclose(c.error_after, a.error_after, rtol=1e-2)]
        placed.update(group)
        groups.append(list(ends.b[group]))
    name = (lambda key: names[float(key)]) if names else b_text
    return ''.join(f'The stars of {" and ".join(name(key) for key in g)} coincide (the same mean final '
                   f'{"dimension" if x == "dimension" else "shots"} and error after rotation to 1 %); the last drawn hides the others. '
                   for g in groups if len(g) > 1)


# panels share the y axis when each one's own range covers at least this share of their union, in decades
SHARED_Y_SHARE = 2 / 3


def _column(frame: pd.DataFrame, name: str) -> pd.Series:
    """``frame[name]`` as floats, or an empty series when the frame has no such column."""
    return pd.to_numeric(frame[name], errors='coerce') if name in frame else pd.Series(dtype=float)


def frame_of_everything(means: pd.DataFrame, ends: pd.DataFrame, x: str, x_sd: str, end_x: str, hci: pd.DataFrame, curves: pd.DataFrame,
                        curve_x: str, extra_x: list[float], chem: float | None, floor: float | None = None) -> Window:
    """A panel's (x, y) limits holding every curve: QSENSE's points with their bars and stars, HCI, the benchmark curves' means,
    chemical accuracy (Ha) and ``extra_x``, with the frame margin; the benchmark curves' points below ``floor`` are left out."""
    xs = [means[x], means[x] - means[x_sd].fillna(0), means[x] + means[x_sd].fillna(0), ends[end_x], _column(hci, 'dim'),
          _column(curves, curve_x), np.asarray(extra_x, float)]
    ys = [means.error_low, means.error_high, ends.error_after_low, ends.error_after_high, _column(hci, 'err'),
          _column(curves, 'error_mean').loc[lambda e: e >= floor] if floor else _column(curves, 'error_mean'), np.asarray([chem] if chem else [], float)]
    return log_span(xs), log_span(ys)


def shared_y(frames: list[Window]) -> tuple[float, float] | None:
    """The union of the panels' y ranges if each covers :data:`SHARED_Y_SHARE` of it (in decades), else None."""
    spans = np.log10(np.array([f[1] for f in frames], float))
    low, high = spans[:, 0].min(), spans[:, 1].max()
    if ((spans[:, 1] - spans[:, 0]) / max(high - low, 1e-9)).min() >= SHARED_Y_SHARE:
        return 10 ** low, 10 ** high
    return None


def qsense_points(means: pd.DataFrame, ends: pd.DataFrame, x: str, end_x: str) -> pd.DataFrame:
    """Every QSENSE point of a panel: the round means and the stars, as ``x``, ``y`` (Ha) and the bar ends ``low``, ``high``."""
    rounds = pd.DataFrame({'x': means[x], 'y': means.error_mean, 'low': means.error_low, 'high': means.error_high})
    stars = pd.DataFrame({'x': ends[end_x], 'y': ends.error_after, 'low': ends.error_after_low, 'high': ends.error_after_high})
    points = pd.concat([rounds, stars], ignore_index=True).astype(float)
    return points[(points.x > 0) & (points.y > 0)].reset_index(drop=True)


def hci_curves_in_logs(hci: pd.DataFrame) -> Iterator[tuple[np.ndarray, np.ndarray]]:
    """Each HCI curve of a panel (per seed, frame and spin) as its log10 dimensions and errors, in ascending dimension."""
    keys = [c for c in ('seed', 'frame', 'spin') if c in hci]
    for _, g in hci.groupby(keys, sort=False) if len(hci) else ():
        g = g[(g.dim > 0) & (g.err > 0)].sort_values('dim')
        if len(g) >= 2:
            yield np.log10(g.dim.to_numpy(float)), np.log10(g.err.to_numpy(float))


def hci_error_at(hci: pd.DataFrame, x: ArrayLike) -> np.ndarray:
    """The smallest HCI error (Ha) over a panel's HCI curves at each dimension ``x``, interpolated in log-log; NaN beyond every curve."""
    lx = np.log10(np.asarray(x, float))
    best = np.full(len(lx), np.nan)
    for gx, gy in hci_curves_in_logs(hci):
        inside = (lx >= gx.min()) & (lx <= gx.max())
        best[inside] = np.fmin(best[inside], 10 ** np.interp(lx[inside], gx, gy))
    return best


def window_around(points: pd.DataFrame, hci: pd.DataFrame, centre: float, half_width: float) -> Window:
    """The window ``half_width`` decades either side of ``centre`` (log10 x): its error range the QSENSE points inside, widened for HCI
    inside by at most :data:`INSET_HCI_DECADES`, with the window margin."""
    x0, x1 = 10 ** (centre - half_width), 10 ** (centre + half_width)
    inside = points[(points.x >= x0) & (points.x <= x1)]
    q_low, q_high = log_span([inside.y, inside.low, inside.high], 0)
    hci_inside = hci[(hci.dim >= x0) & (hci.dim <= x1) & (hci.err > 0)] if len(hci) else hci
    edges = [10 ** np.interp(np.log10([x0, x1]), gx, gy)[(np.log10([x0, x1]) >= gx.min()) & (np.log10([x0, x1]) <= gx.max())]
             for gx, gy in hci_curves_in_logs(hci)]      # the HCI curves where they cross the window's sides
    h = np.concatenate([np.atleast_1d(np.asarray(a, float)) for a in (_column(hci_inside, 'err'), *edges)])
    h = h[np.isfinite(h) & (h > 0)]
    low = max(min(q_low, h.min()), q_low / 10 ** INSET_HCI_DECADES) if len(h) else q_low
    high = min(max(q_high, h.max()), q_high * 10 ** INSET_HCI_DECADES) if len(h) else q_high
    return (x0, x1), log_span([[low, high]], INSET_WINDOW_MARGIN)


def ends_of_the_runs_window(points: pd.DataFrame, ends: pd.DataFrame, end_x: str, hci: pd.DataFrame) -> Window | None:
    """The window around the stars (the ends of the runs): their mean log dimension, at least :data:`INSET_HALF_WIDTH_DECADES` either side
    and a tenth of a decade beyond the outermost star; None without a star."""
    stars = np.log10(ends[end_x].to_numpy(float))
    stars = stars[np.isfinite(stars)]
    if not len(stars):
        return None
    return window_around(points, hci, float(stars.mean()), max(INSET_HALF_WIDTH_DECADES, (stars.max() - stars.min()) / 2 + .1))


def closest_to_hci_window(points: pd.DataFrame, hci: pd.DataFrame) -> Window | None:
    """The window around the QSENSE point nearest HCI (the smallest ratio of its error to HCI's at its dimension),
    :data:`INSET_HALF_WIDTH_DECADES` either side; None without HCI at a QSENSE point."""
    ratio = np.log10(points.y.to_numpy(float)) - np.log10(hci_error_at(hci, points.x))
    if not np.isfinite(ratio).any():
        return None
    return window_around(points, hci, float(np.log10(points.x.iloc[int(np.nanargmin(ratio))])), INSET_HALF_WIDTH_DECADES)


def inset_window(rule: str, means: pd.DataFrame, ends: pd.DataFrame, x: str, end_x: str, hci: pd.DataFrame,
                 space: float | None = None) -> Window | None:
    """The inset's window under ``rule`` (ENDS_OF_THE_RUNS or CLOSEST_TO_HCI), ending just past the Hilbert space ``space`` at most;
    None under NO_INSET or without one."""
    points = qsense_points(means, ends, x, end_x)
    window = (ends_of_the_runs_window(points, ends, end_x, hci) if rule == ENDS_OF_THE_RUNS else
              closest_to_hci_window(points, hci) if rule == CLOSEST_TO_HCI else None)
    if window is None or space is None:
        return window
    (x0, x1), y = window
    return (x0, min(x1, space * 10 ** INSET_WINDOW_MARGIN)), y


def inset_corners(size: float) -> tuple[tuple[float, float], ...]:
    """The corners an inset of ``size`` may take, best first: (x, y) of its lower-left corner in axes fraction."""
    return (INSET_LABEL_MARGIN, (1 - INSET_MARGIN - size, 1 - INSET_MARGIN - size), (1 - INSET_MARGIN - size, INSET_LABEL_MARGIN[1]),
            (INSET_LABEL_MARGIN[0], 1 - INSET_MARGIN - size))


def inset_in_the_emptiest_corner(ax: Axes, window: Window) -> Axes | None:
    """An inset axes in the corner of ``ax`` that covers the fewest drawn points, never its ``window``, of the largest :data:`INSET_SIZES`
    that fits; None when every place would hide a stretch of curve (:data:`INSET_COVERS_TOO_MUCH`)."""
    fig = ax.figure
    fig.draw_without_rendering()
    renderer = fig.canvas.get_renderer()
    points, frame = plots._data_points(ax), ax.get_window_extent(renderer)
    (x0, x1), (y0, y1) = window
    shown = Bbox(ax.transData.transform([[x0, y0], [x1, y1]]))
    scale = fig.dpi / 72
    pad, (label_width, label_height) = INSET_COVERING_PAD_POINTS * scale, (v * scale for v in INSET_TICK_LABEL_POINTS)
    references = [(line.reference_vertical, ax.transData.transform((line.reference_value, line.reference_value)))
                  for line in plots._visible_reference_lines(ax)]
    best = None
    for size in INSET_SIZES:
        for rank, (fx, fy) in enumerate(inset_corners(size)):
            box = Bbox([[frame.x0 + fx * frame.width, frame.y0 + fy * frame.height],
                        [frame.x0 + (fx + size) * frame.width, frame.y0 + (fy + size) * frame.height]])
            with_labels = Bbox([[box.x0 - label_width - pad, box.y0 - label_height - pad], [box.x1 + pad, box.y1 + pad]])
            covered = int(plots._points_inside(points, with_labels).sum())
            crossed = sum(box.x0 <= at[0] <= box.x1 if vertical else box.y0 <= at[1] <= box.y1 for vertical, at in references)
            score = covered + 20 * crossed + 1000 * box.overlaps(shown) + .01 * rank
            if best is None or score < best[0]:
                best = (score, (fx, fy, size))
        if best[0] < INSET_COVERS_TOO_MUCH:
            break           # the larger inset has a clean place
    if best[0] >= INSET_COVERS_TOO_MUCH:
        return None
    fx, fy, size = best[1]
    inset = ax.inset_axes([fx, fy, size, size])
    inset.set_zorder(6)
    return inset


LEGEND_PLACES: tuple[tuple[str, tuple[float, float] | None], ...] = (
    ('lower left', None), ('lower right', None), ('upper left', None), ('upper right', None), ('center left', None), ('center right', None),
    ('lower right', (.93, .0)), ('upper right', (.93, 1.0)), ('center right', (.93, .5)))      # (loc, anchor in axes fractions)


def keep_the_legend_off(ax: Axes, inset: Axes) -> None:
    """Move the small legend inside ``ax`` (HCI) to the place that hides the fewest drawn points, crosses no reference line and covers none of ``inset``."""
    legend = ax.get_legend()
    if legend is None:
        return
    fig = ax.figure
    if plots.move_legend_to_a_free_place(ax, [inset.get_tightbbox(fig.canvas.get_renderer())]):
        return
    points, best = plots._data_points(ax), None
    for loc, anchor in LEGEND_PLACES:
        legend.set_loc(loc)
        legend.set_bbox_to_anchor(None if anchor is None else (*anchor, 0, 0), transform=ax.transAxes)
        fig.draw_without_rendering()
        renderer = fig.canvas.get_renderer()
        box, inset_box = legend.get_window_extent(renderer), inset.get_tightbbox(renderer)
        crossed = sum(box.x0 <= at[0] <= box.x1 if line.reference_vertical else box.y0 <= at[1] <= box.y1
                      for line in plots._visible_reference_lines(ax)
                      for at in [ax.transData.transform((line.reference_value, line.reference_value))])
        score = int(plots._points_inside(points, box).sum()) + 20 * crossed + 1000 * box.overlaps(inset_box)
        if best is None or score < best[0]:
            best = (score, loc, anchor)
    legend.set_loc(best[1])
    legend.set_bbox_to_anchor(None if best[2] is None else (*best[2], 0, 0), transform=ax.transAxes)


def finish_inset(ax: Axes, inset: Axes, window: Window, chem: float | None, space: float | None) -> None:
    """Scale the inset to ``window``, draw chemical accuracy and the Hilbert space ``space`` plainly where inside, mark the window on ``ax``."""
    (x0, x1), (y0, y1) = window
    if chem and y0 <= chem <= y1:
        inset.axhline(chem, color='dimgray', ls=':', lw=.9)
    if space and x0 <= space <= x1:
        inset.axvline(space, color='black', ls=':', lw=1.3)
    inset.set(xscale='log', yscale='log', xlim=(x0, x1), ylim=(y0, y1))
    inset.tick_params(axis='both', which='both', labelsize=plots.REFERENCE_SIZE)
    for axis, (low, high) in ((inset.xaxis, (x0, x1)), (inset.yaxis, (y0, y1))):
        if high > 10 * low:
            axis.set_minor_formatter(NullFormatter())
        else:       # under a decade: the minor ticks at 2, 3 and 5 labelled (matplotlib takes linear ticks when fewer than two fall inside)
            axis.set_minor_locator(LogLocator(base=10, subs=(2.0, 3.0, 5.0), numticks=12))
            axis.set_minor_formatter(LogFormatterSciNotation(labelOnlyBase=False, minor_thresholds=(np.inf, np.inf)))
    ax.indicate_inset_zoom(inset, edgecolor='0.3', alpha=.8, lw=.8)


def after_every_round_figure(study: Study, output: Path, name: str, title: str, systems: list[str], axis: str, means: pd.DataFrame,
                             ends: pd.DataFrame, curves_drawn: Sequence[Curve], listed: list[str], every_curve: pd.DataFrame, hci: pd.DataFrame,
                             rows: pd.DataFrame, *, subtitle_text: str | None, setting: str, epsilon_1_text: str, what: str,
                             folder: str = BENCHMARK, with_inset: bool = True, replicates_extra: Sequence[str] = (), marker_size: float = plots.MARKER_SIZE,
                             legend_columns: int | None = None, plain_name: bool = False, notes_extra: Sequence[str] = (),
                             line_width: float = QSENSE_LINE_WIDTH, shots_title: str | None = None) -> Made:
    """One figure against ``axis`` (a key of :data:`AFTER_EVERY_ROUND_AXES`): a panel per system, a QSENSE curve per entry of
    ``curves_drawn`` through its rounds, the ``listed`` benchmark curves, one legend and one box.

    ``name``, ``title``: the figure's file name (under ``folder``) and the caption's name of what it compares. ``with_inset`` False: the
    same figure without the inset, named ``_no_inset``. ``subtitle_text``: the line above the panels.
    ``setting``: the box line of the setting. ``epsilon_1_text``: the caption sentence on epsilon_1. ``what``: the caption's words for
    the curves (``a curve per $b$ (...)``). ``marker_size``: the curves' markers, points; ``legend_columns``: the most columns of the
    legend (3 for several panels, else 2); ``plain_name``: no ``_no_inset`` in the name (a figure that has no inset variant); ``notes_extra``: more lines for the box.
    ``shots_title``: the shots axis's title (:func:`shots_axis_title`); several panels each break it before its parenthesis."""
    view = AFTER_EVERY_ROUND_AXES[axis]
    x, x_sd, end_x = view.column, view.sd_column, view.end_column
    curve_x = CONFIGURATION_AXES[axis].benchmark_column
    curves = every_curve[every_curve.baseline.isin(listed)] if len(every_curve) else every_curve
    names = {b: benchmark_curves.KIND_NAMES.get(b, benchmark_curves.name(b)) for b in listed}
    spaces = {s: hilbert_space_dimension(study, s) for s in systems}
    mine = {s: (means[means.system.astype(str) == s], ends[ends.system.astype(str) == s]) for s in systems}
    drawn_hci = view.against_the_dimension and folder == BENCHMARK          # HCI only in the benchmarks (owner, 2026-11-26, 2026-12-02)
    mine_hci = {s: (hci[hci.system.astype(str) == s] if len(hci) and drawn_hci else hci.iloc[0:0]) for s in systems}
    mine_curves = {s: (curves[curves.system.astype(str) == s] if len(curves) else curves) for s in systems}
    floors = {s: error_floor(mine[s][0].error_low, mine[s][1].error_after_low, _column(mine_hci[s], 'err')) for s in systems}
    frames = [frame_of_everything(*mine[s], x, x_sd, end_x, mine_hci[s], mine_curves[s], curve_x,
                                  [spaces[s]] if view.against_the_dimension else [], study.chem_acc_ha, floors[s]) for s in systems]
    y_range = shared_y(frames)
    several = len(systems) > 1
    x_title = shots_title if axis == 'shots' and shots_title else view.label
    x_title = x_title.replace(' (', '\n(') if several else x_title      # a panel of three is too narrow for the long shots title
    # a single panel is wide enough for the legend columns asked
    fig, axes = plots.grid(1, len(systems), panel=(5.0, 4.8) if several else (10.0 if legend_columns else 7.0, 5.0),
                           sharey='row' if y_range and several else False)

    def draw(ax: Axes, system: str) -> None:
        """The panel's curves: QSENSE per curve with its stars, HCI against the dimension, the benchmark curves."""
        _qsense_curves(ax, *mine[system], curves_drawn, x, x_sd, end_x, marker_size, line_width)
        if view.against_the_dimension:
            hci_curves(ax, mine_hci[system], ls=':', **hci_options(study))
        if len(curves):
            benchmark_curves_drawn(ax, curves, system, axis, names=names, floor=floors[system])

    for j, system in enumerate(systems):
        ax = axes[0, j]
        draw(ax, system)
        if j == 0:
            ax.plot([], [], ls='none', marker=AFTER_ROTATION_MARKER, markersize=AFTER_ROTATION_MARKER_SIZE, color='dimgray', markeredgecolor='black', markeredgewidth=.6,
                    label=AFTER_ROTATION_LABEL)
        if view.against_the_dimension:
            dimension_lines(ax, study, system, pd.DataFrame())
        plots.loglog(ax, x_title, ERROR if j == 0 else '', chem=study.chem_acc_ha)
        ax.set_xlim(*frames[j][0])
        ax.set_ylim(*(y_range or frames[j][1]))
        ax.set_title(plots.system_title(study, system), fontsize=plots.TITLE_SIZE)
    if subtitle_text:
        plots.subtitle(fig, subtitle_text)
    plots.place_point_labels(fig)
    plots.legend_below(fig, axes, columns=legend_columns or (3 if several else 2), inside=HCI_INSIDE)      # HCI's legend inside the panel (owner, 2026-11-26)
    # the insets once the frames are final: each in the corner of its panel that covers the fewest drawn points
    windows = {}
    for j, system in enumerate(systems):
        window = (inset_window(view.inset, *mine[system], x, end_x, mine_hci[system], spaces[system] if view.against_the_dimension else None)
                  if with_inset else None)
        if window is None:
            continue
        inset = inset_in_the_emptiest_corner(axes[0, j], window)
        if inset is None:
            continue
        draw(inset, system)
        finish_inset(axes[0, j], inset, window, study.chem_acc_ha, spaces[system] if view.against_the_dimension else None)
        windows[system] = window
        keep_the_legend_off(axes[0, j], inset)
    seeds = int(ends[ends.system.astype(str).isin(systems)].seeds.max()) if len(ends) else 0
    curve_names = {float(c.key): c.label.removeprefix(f'{SQUAD}, ').split(', $\\epsilon')[0] for c in curves_drawn}      # a curve's brief name
    per_system = '; '.join(
        (f'{plots.system_title(study, s)}: ' if several else '')
        + ', '.join(f'{curve_names[float(r.b)] if float(r.b) in curve_names else b_text(r.b)} after rounds {", ".join(map(str, r.rounds))}'
                    for r in mine[s][1].sort_values('b').itertuples())
        for s in systems)
    coincident = {s: coincident_stars_text(mine[s][1], end_x, curve_names) for s in systems}
    stars = ''.join((f'{plots.system_title(study, s)}: ' if several and text else '') + text for s, text in coincident.items())
    panels = (f'a panel per system ({", ".join(plots.system_title(study, s) for s in systems)}), '
              + ('one y axis for all (each panel\'s own range covers at least two thirds of it)' if y_range else
                 'each with its own y axis (one would squeeze a panel)') + ', ') if several else ''
    caption, counts, note = benchmark_curves_text(study, every_curve, systems, axis, frame='', chosen=listed, names=names) \
        if listed and benchmark_curves.declared(study) else ('', (), ())
    caption += ERROR_FLOOR_TEXT if len(curves) else ''
    description = (f'{", ".join(plots.system_title(study, s) for s in systems)}, {title}: QSENSE\'s error (Ha) after every round against '
                   f'{view.quantity}, {panels}{what} through its rounds; a point: over the seeds ({seeds}), the '
                   f'{stats.figure_error_mean_text()} of the error and the mean of the x value, with one-SD bars. QSENSE is '
                   'diagonalized in the span of its sampled determinants (no product of strings). A round\'s error is before the orbital '
                   'rotation, which runs once, at the end of a run; the star: the end of the runs after it (with its one-SD bar). ' + stars
                   + epsilon_1_text
                   + f'A run that has ended keeps its last point; the runs end: {per_system}. The frame of a panel holds every curve: the '
                   'QSENSE points with their bars and stars, the benchmark curves, chemical accuracy'
                   + ((', HCI and the FCI dimension' if drawn_hci else ' and the FCI dimension') if view.against_the_dimension else '') + '. ' + inset_text(study, windows, several, view.inset)
                   + ('A baseline\'s product of strings is U x U, U the sampled alpha and beta strings pooled.' if listed else '') + caption)
    fewer = tuple(f'Seeds, {curve_names[float(k)][0].lower() + curve_names[float(k)][1:]}: {n} per system' for k, n in
                  ends[ends.system.astype(str).isin(systems)].groupby('b').seeds.max().items() if n < seeds and float(k) in curve_names)      # a curve with fewer seeds
    replicates = (f'Seeds, {SQUAD}: {seeds} per curve' + (' and system' if several else ''), *fewer, *counts, *replicates_extra)
    return emit(fig, output, f'{folder}/{name}_vs_{axis}' + ('' if with_inset or plain_name else '_no_inset'), description, rows,
                notes=(f'Setting: {setting}', CONFIGURATION_STOP_NOTE, *notes_extra, *note), replicates=replicates,
                replaced={QSENSE_ENERGIES_LINE: AFTER_EVERY_ROUND_ENERGIES}, plain_titles=True)


# what each inset rule magnifies, as the caption says it
INSET_RULE_TEXT: dict[str, str] = {
    ENDS_OF_THE_RUNS: f'the ends of the runs: at least {2 * INSET_HALF_WIDTH_DECADES:g} decades of dimension around the stars (a tenth of a '
                      'decade beyond the outermost), where QSENSE comes nearest HCI at high dimension',
    CLOSEST_TO_HCI: f'{2 * INSET_HALF_WIDTH_DECADES:g} decades of dimension around the QSENSE point (a round mean or a star) with the '
                    'smallest ratio of its error to HCI\'s at the same dimension (HCI interpolated in log-log, the better seed where there are two)'}


def inset_text(study: Study, windows: Mapping[str, Window], several: bool, rule: str) -> str:
    """The caption sentences of the insets: their rule, their error range, and each panel's window; '' without an inset."""
    if not windows:
        return ''
    where = '; '.join((f'{plots.system_title(study, s)}: ' if several else '') + f'{x0:,.0f} to {x1:,.0f} determinants'
                      for s, ((x0, x1), _) in windows.items())
    return (f'The inset of a panel (its window the rectangle in the panel, its place the corner that covers the fewest drawn points; none '
            f'where every corner would hide a curve) magnifies {INSET_RULE_TEXT[rule]}; its error range holds the QSENSE points inside, '
            f'widened for HCI inside by at most {INSET_HCI_DECADES:g} decade; the windows: {where}. ')


def _qsense_curves(ax: Axes, means: pd.DataFrame, ends: pd.DataFrame, curves: Sequence[Curve], x: str, x_sd: str, end_x: str,
                   marker_size: float = plots.MARKER_SIZE, line_width: float = QSENSE_LINE_WIDTH) -> None:
    """Draw each QSENSE curve through its rounds, with its bars, and its star after the rotation; ``line_width`` in points."""
    for curve in curves:
        g, end = means[np.isclose(means.b, curve.key)].sort_values('round'), ends[np.isclose(ends.b, curve.key)]
        if g.empty:
            continue
        ax.plot(g[x], g.error_mean, color=curve.color, lw=line_width, ls=curve.linestyle, marker=curve.marker, markersize=marker_size, markeredgewidth=0 if MarkerStyle(curve.marker).is_filled() else 1.2, zorder=4,
                label=curve.label)
        plots.error_bars(ax, g[x], g.error_mean, ylow=g.error_low, yhigh=g.error_high, xerr=g[x_sd], color=curve.color,
                         style=CLUTTERED_CURVE_BARS if len(g) > CLUTTERED_CURVE_ROUNDS else AFTER_EVERY_ROUND_BARS)
        ax.plot(end[end_x], end.error_after, ls='none', marker=AFTER_ROTATION_MARKER, markersize=AFTER_ROTATION_MARKER_SIZE, color=curve.color, markeredgecolor='black',
                markeredgewidth=.6, zorder=5)
        plots.error_bars(ax, end[end_x], end.error_after, ylow=end.error_after_low, yhigh=end.error_after_high, color=curve.color)


def b_curves(levels: Sequence[float]) -> list[Curve]:
    """A curve per b level, smallest first, in :data:`AFTER_EVERY_ROUND_STYLES`."""
    return [Curve(float(level), f'{SQUAD}, {b_text(level)}', *AFTER_EVERY_ROUND_STYLES[k % len(AFTER_EVERY_ROUND_STYLES)])
            for k, level in enumerate(sorted(float(b) for b in levels))]


@figure_family(position=180)
def rounds_decided_during_the_run_benchmark_after_every_round(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """Per declared block and x axis (dimension, shots so far): a figure of QSENSE per b through its rounds, HCI and benchmark curves."""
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
        held = benchmark_after_every_round.held_levels(block, study)
        epsilon_1, epsilon_2 = held['epsilon_1_ha'], held['epsilon_2_ha2']
        # the legend states the setting with the curve: b, epsilon_1 and epsilon_2 (owner, 2026-11-26)
        thresholds = ''.join(f', $\\epsilon_1 = {decided.power_of_ten(float(epsilon_1))}$ Ha' if epsilon_1 is not None else ''
                             for _ in [0]) + (f', {decided.admission_text(study, epsilon_2)}' if epsilon_2 is not None else '')
        curves = [c._replace(label=c.label + thresholds) for c in b_curves(block['b_levels'])]
        # the setting names epsilon_1, which ends the runs, when the title does not
        setting = block['title'] + (f', $\\epsilon_1 = {decided.power_of_ten(float(epsilon_1))}$ Ha'
                                    if epsilon_1 is not None and '\\epsilon_1' not in block['title'] else '')
        epsilon_1_text = (f'The runs at the smallest $\\epsilon_1$ (${decided.power_of_ten(float(epsilon_1))}$ Ha), the longest: a larger $\\epsilon_1$ '
                          f'stops the same run after one of these rounds; {EPSILON_1_ROLE}. ' if epsilon_1 is not None else '')
        for axis in AFTER_EVERY_ROUND_AXES:
            for with_inset in inset_variants(study) if AFTER_EVERY_ROUND_AXES[axis].inset != NO_INSET else (True,):
                made.append(after_every_round_figure(
                    study, output, block['name'], block['title'], systems, axis, means, ends, curves, list(block['benchmark_curves']), every_curve,
                    hci, rows, subtitle_text=None,
                    setting=setting, epsilon_1_text=epsilon_1_text, what=f'a curve per $b$ ({" and ".join(c.label.split(", ")[1] for c in curves)})',
                    with_inset=with_inset, shots_title=shots_axis_title(counts_classical_draws(block['benchmark_curves']), False)))
    return made
