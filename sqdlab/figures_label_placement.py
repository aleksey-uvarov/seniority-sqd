"""Where a label goes in a crowded panel: the label of a curve that leaves the panel, where it leaves it; labels moved off their points
with a leader; and the frame of a row of panels kept to the range of the curves that matter.
"""
from __future__ import annotations
from collections.abc import Mapping
from typing import Any
import numpy as np
import pandas as pd
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib.text import Text
from . import benchmark_curves
from . import plots
from .config import Study
from .seniority import dimension_lines as sector_dimension_lines

FRAME_MARGIN = .04          # the shots axis kept to the other curves' range: a margin of this share of each log span on either side
# where the label of a curve that leaves the panel may sit, by the side it leaves through: (dx, dy) in points and the alignment
LEAVING_LABEL_PLACES = {'bottom': ((-5, 4, 'right', 'bottom'), (5, 4, 'left', 'bottom'), (-5, 24, 'right', 'bottom'), (5, 24, 'left', 'bottom')),
                        'top': ((-5, -4, 'right', 'top'), (5, -4, 'left', 'top')),
                        'right': ((-4, 5, 'right', 'bottom'), (-4, -5, 'right', 'top')),
                        'left': ((4, 5, 'left', 'bottom'), (4, -5, 'left', 'top'))}
LEAVING_LABEL_CORNERS = tuple(((x, y), 'axes fraction', ha, va) for y, va in ((.03, 'bottom'), (.3, 'center'), (.55, 'center'))
                              for x, ha in ((.02, 'left'), (.98, 'right')))     # the next places tried: the panel's sides, a leader to the exit
# among several labels (label_a_curve_where_it_leaves, among_labels): farther along the side it leaves through, and more places on the sides
_SLIDES = (5, 40, 80, 120, 160, 200)      # points along the side a curve leaves through, either way
LEAVING_LABEL_MORE_PLACES = {'bottom': tuple((sign * dx, dy, ha, 'bottom') for dy in (4, 24, 44, 64, 84) for dx in _SLIDES
                                             for sign, ha in ((-1, 'right'), (1, 'left')) if (dx, dy) not in ((5, 4), (5, 24))),
                             'top': tuple((sign * dx, dy, ha, 'top') for dy in (-4, -24, -44, -64) for dx in _SLIDES
                                          for sign, ha in ((-1, 'right'), (1, 'left')) if (dx, dy) not in ((5, -4),)),
                             'right': tuple((-4, sign * dy, 'right', va) for dy in (25, 45, 85, 125, 165) for sign, va in ((1, 'bottom'), (-1, 'top'))),
                             'left': tuple((4, sign * dy, 'left', va) for dy in (25, 45, 85, 125, 165) for sign, va in ((1, 'bottom'), (-1, 'top')))}
LEAVING_LABEL_MORE_CORNERS = tuple(((x, y), 'axes fraction', ha, 'center') for y in (.12, .2, .4, .7, .85) for x, ha in ((.02, 'left'), (.98, 'right')))


def keep_the_frame(axes: np.ndarray, frames: Mapping[Any, tuple[tuple[float, float, float, float], str]]) -> None:
    """Each row of a configurations figure against the shots (its panels share both axes) kept to the union of its panels' ranges of
    everything but random-CR (``frames``: axes -> ((x0, x1, y0, y1), system)), with a small margin in log space (:data:`FRAME_MARGIN`)."""
    for row in axes:
        boxes = [frames[ax][0] for ax in row if ax in frames]
        if not boxes:
            continue
        logs = np.log10(np.array(boxes, float))
        (x0, y0), (x1, y1) = logs[:, [0, 2]].min(axis=0), logs[:, [1, 3]].max(axis=0)
        dx, dy = FRAME_MARGIN * max(x1 - x0, 1e-9), FRAME_MARGIN * max(y1 - y0, 1e-9)
        for ax in row:
            ax.set_xlim(10 ** (x0 - dx), 10 ** (x1 + dx))
            ax.set_ylim(10 ** (y0 - dy), 10 ** (y1 + dy))


def whole_space_text(curve: pd.DataFrame, space: int) -> tuple[str, float] | None:
    """Where a random-CR curve reaches the whole Hilbert space: (``from 5,000 draws``, its mean dimension there), the first shot budget whose
    mean dimension is within 0.1 % of ``space``; None when none is."""
    whole = curve[curve.mean_dim >= (1 - 1e-3) * space].sort_values('shots')
    return (f'from {int(whole.shots.iloc[0]):,} draws', float(whole.mean_dim.iloc[0])) if len(whole) else None


def _clipped(p: np.ndarray, q: np.ndarray, low: np.ndarray, high: np.ndarray) -> tuple[float, float] | None:
    """The share (t0, t1) of the segment from ``p`` to ``q`` that lies inside the box from ``low`` to ``high`` (Liang-Barsky); None when no
    part of it does."""
    t0, t1 = 0.0, 1.0
    for d, a, b0, b1 in zip(q - p, p, low, high):
        if d == 0:
            if a < b0 or a > b1:
                return None
            continue
        u, v = sorted(((b0 - a) / d, (b1 - a) / d))
        t0, t1 = max(t0, u), min(t1, v)
        if t0 > t1:
            return None
    return t0, t1


def label_where_it_leaves(ax: Axes, curves: pd.DataFrame, system: str, study: Study) -> None:
    """A random-CR curve that leaves a panel kept to the other curves' range (:func:`keep_the_frame`) is labelled on the line where it
    leaves, with where it reaches the whole Hilbert space (main session, 2026-11-25); a curve that passes outside the panel altogether is
    labelled in a corner of it, saying so."""
    space = int(sector_dimension_lines(study, system, [])[0][1])
    mine = curves[(curves.system.astype(str) == system) & curves.baseline.isin(benchmark_curves.RANDOM_CR)]
    for baseline, g in mine.groupby('baseline', sort=False):
        g = g[(g.shots > 0) & (g.error_mean > 0)].sort_values('shots')
        where = whole_space_text(g, space)
        name = benchmark_curves.SHORT_NAMES.get(baseline, baseline)
        label_a_curve_where_it_leaves(
            ax, g.shots, g.error_mean, color=benchmark_curves.STYLES.get(baseline, ('dimgray',))[0],
            leaves=f'{name}: the whole Hilbert space\n({space:,} determinants) {where[0]}' if where else f'{name} leaves the frame here',
            outside=(f'{name} passes outside this range;\nthe whole Hilbert space ({space:,} determinants) {where[0]}' if where
                     else f'{name} passes outside this range'))


def label_a_curve_where_it_leaves(ax: Axes, x: Any, y: Any, *, color: Any, leaves: str, outside: str, among_labels: bool = False) -> None:
    """A curve through the points (``x``, ``y``), in that order, that leaves the panel's frame is labelled ``leaves`` on the line where it
    leaves it last, with a thin leader; one that passes outside the frame altogether is labelled ``outside`` in a corner of the panel; one
    that stays inside is not labelled. The label sits beside the place it leaves, or on a side of the panel, where it covers the fewest
    drawn points (:func:`label_where_it_leaves`). ``among_labels``: a panel where several curves are labelled (the benchmark figures after
    every round): more places are tried, and a place over a label already on the panel counts as covering many points."""
    (x0, x1), (y0, y1) = np.log10(ax.get_xlim()), np.log10(ax.get_ylim())
    low, high = np.array([x0, y0]), np.array([x1, y1])
    points = np.column_stack([np.log10(np.asarray(x, float)), np.log10(np.asarray(y, float))])
    # the last segment with a part inside the panel and its far end outside: where the curve leaves (entering through any edge)
    exits = [(k, clip[1]) for k in range(len(points) - 1) if (clip := _clipped(points[k], points[k + 1], low, high)) and clip[1] < 1]
    visible = any(_clipped(points[k], points[k + 1], low, high) for k in range(len(points) - 1))
    if exits:
        k, t = exits[-1]
        at = points[k] + t * (points[k + 1] - points[k])
        side = min((abs(at[0] - x1), 'right'), (abs(at[0] - x0), 'left'), (abs(at[1] - y0), 'bottom'), (abs(at[1] - y1), 'top'))[1]
    elif visible:
        return                       # it stays inside: nothing to label
    text = leaves if exits else outside
    if exits:
        label = ax.annotate(text, tuple(10 ** at), xytext=(5, 4), textcoords='offset points', color=color, fontsize=plots.REFERENCE_SIZE,
                            annotation_clip=False, arrowprops=dict(arrowstyle='-', lw=.5, color=color, shrinkA=1, shrinkB=1))
        places = [(xy, 'offset points', ha, va) for *xy, ha, va in LEAVING_LABEL_PLACES[side]
                  + (LEAVING_LABEL_MORE_PLACES[side] if among_labels else ())] + list(LEAVING_LABEL_CORNERS)
    else:
        label = ax.annotate(text, (.02, .03), xycoords='axes fraction', color=color, fontsize=plots.REFERENCE_SIZE, annotation_clip=False)
        places = list(LEAVING_LABEL_CORNERS)
    if among_labels:
        places += list(LEAVING_LABEL_MORE_CORNERS)
    # beside the place it leaves, or on a side of the panel with a thin leader to it: where it covers the fewest drawn points
    fig = ax.figure
    fig.draw_without_rendering()
    renderer, drawn_points, frame = fig.canvas.get_renderer(), _drawn_points(ax), ax.get_window_extent(fig.canvas.get_renderer())
    others = [Text.get_window_extent(t, renderer) for t in ax.texts if t is not label and t.get_visible()] if among_labels else []
    # among labels, a reference line (chemical accuracy, the Hilbert space) through a place counts as a label there: its name goes on it
    references = [(line.reference_vertical, float(ax.transData.transform((line.reference_value, line.reference_value))[0 if line.reference_vertical else 1]))
                  for line in ax.get_lines() if getattr(line, 'reference_name', None) and line.get_visible()] if among_labels else []
    if among_labels:
        # the leaders of the labels already on the panel, from their point to their text, sampled as drawn points
        for other in ax.texts:
            if other is label or getattr(other, 'arrow_patch', None) is None or getattr(other, 'xycoords', None) != 'data':
                continue
            start, box_ = ax.transData.transform(other.xy), Text.get_window_extent(other, renderer)
            end_ = np.array([np.clip(start[0], box_.x0, box_.x1), np.clip(start[1], box_.y0, box_.y1)])
            n = int(min(max(np.hypot(*(end_ - start)) / 3.0, 2), 2000))
            drawn_points = np.vstack([drawn_points, np.column_stack([np.linspace(start[0], end_[0], n), np.linspace(start[1], end_[1], n)])])
        # a large marker (the after-rotation stars) counts as its area, not as one point: a 5 x 5 grid over it
        grid, scale = np.linspace(-.5, .5, 5), fig.dpi / 72
        for line in ax.get_lines():
            if line.get_visible() and line.get_marker() not in (None, 'None', '', ' ', 'none') and line.get_markersize() >= 8:
                size = line.get_markersize() * scale
                centres = line.get_transform().transform(np.asarray(line.get_xydata(), float))
                drawn_points = np.vstack([drawn_points, *(centres[np.isfinite(centres).all(axis=1)] + size * np.array([dx, dy])
                                                          for dx in grid for dy in grid)])
    best = None
    for rank, (xy, coords, ha, va) in enumerate(places):
        label.set(ha=ha, va=va)
        label.anncoords = coords
        label.xyann = tuple(xy)
        if among_labels:
            # the text's transform for these coordinates (a side: axes fraction, not offset points). Without it a side is scored where the
            # label stood before (the configurations figures, whose labels are kept as they were drawn: with the sides scored where they
            # are and no cost for a long leader, their [2Fe-2S] shots label moved to a far side with a leader across the panel)
            label.update_positions(renderer)
        box = Text.get_window_extent(label, renderer)
        covered = ((drawn_points[:, 0] >= box.x0) & (drawn_points[:, 0] <= box.x1) & (drawn_points[:, 1] >= box.y0)
                   & (drawn_points[:, 1] <= box.y1)).sum()
        out_of_frame = not (frame.x0 <= box.x0 and box.x1 <= frame.x1 and frame.y0 <= box.y0 and box.y1 <= frame.y1)
        over_a_label = sum(box.overlaps(other) for other in others) + sum(
            (box.x0 <= at_ <= box.x1) if vertical else (box.y0 <= at_ <= box.y1) for vertical, at_ in references)
        crossed = 0
        if exits and among_labels:
            # the data the leader crosses, from 3 points off the place it leaves to the label, and its length (one point per 10 pt: a
            # corner's leader is long and crosses the other labels' leaders)
            anchor, scale = ax.transData.transform(10 ** at), fig.dpi / 72
            end = np.array([np.clip(anchor[0], box.x0, box.x1), np.clip(anchor[1], box.y0, box.y1)])
            gap = np.hypot(*(end - anchor))
            crossed = (_near_segment(drawn_points, anchor + (end - anchor) / gap * 3 * scale, end, scale) if gap > 3 * scale else 0) + gap / (10 * scale)
        score = int(covered) + crossed + 1000 * out_of_frame + 500 * over_a_label + .01 * rank
        if best is None or score < best[0]:
            best = (score, (xy, coords, ha, va))
    xy, coords, ha, va = best[1]
    label.set(ha=ha, va=va)
    label.anncoords = coords
    label.xyann = tuple(xy)


# the epsilon_1 labels of the configurations figures drawn one per system (configurations_figures = "one_figure_per_system"): placed by
# place_labels_with_leaders, not by plots.place_point_labels
LABEL_WITH_A_LEADER = 'label_with_a_leader'
LEADER_RADII = (6, 12, 20, 30, 44, 62, 85)          # points: the rings of places tried around a point, nearest first
LEADER_ANGLES = tuple(range(0, 360, 20))


def _drawn_points(ax: Axes, step: float = 3.0) -> np.ndarray:
    """The display positions an axes' data occupies (plots._data_points: markers and line segments) and the segments of its line
    collections (the error bars), sampled every ``step`` display units."""
    points = [plots._data_points(ax, step)]
    for collection in ax.collections:
        if not collection.get_visible() or not hasattr(collection, 'get_segments'):
            continue
        transform = collection.get_transform()
        for segment in collection.get_segments():
            xy = transform.transform(np.asarray(segment, float))
            xy = xy[np.isfinite(xy).all(axis=1)]
            for (x0, y0), (x1, y1) in zip(xy[:-1], xy[1:]):
                n = int(min(max(np.hypot(x1 - x0, y1 - y0) / step, 2), 2000))
                points.append(np.column_stack([np.linspace(x0, x1, n), np.linspace(y0, y1, n)]))
    present = [p for p in points if len(p)]
    return np.vstack(present) if present else np.empty((0, 2))


def _near_segment(points: np.ndarray, start: np.ndarray, end: np.ndarray, width: float) -> int:
    """How many of ``points`` lie within ``width`` of the segment from ``start`` to ``end`` (display units)."""
    if not len(points):
        return 0
    direction = end - start
    length = float(direction @ direction)
    t = np.clip(((points - start) @ direction) / length, 0, 1) if length else np.zeros(len(points))
    return int((np.hypot(*(points - (start + t[:, None] * direction)).T) <= width).sum())


def _segments_cross(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray) -> bool:
    """Whether the segments a-b and c-d cross (display units)."""
    def side(p, q, r):
        return np.sign((q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0]))
    return bool(side(a, b, c) * side(a, b, d) < 0 and side(c, d, a) * side(c, d, b) < 0)


def _box_crossed(box: Any, start: np.ndarray, end: np.ndarray) -> bool:
    """Whether the segment from ``start`` to ``end`` runs through ``box`` (display units)."""
    samples = np.linspace(start, end, 30)
    return bool(((samples[:, 0] >= box.x0) & (samples[:, 0] <= box.x1) & (samples[:, 1] >= box.y0) & (samples[:, 1] <= box.y1)).any())


def place_labels_with_leaders(fig: Figure) -> None:
    """Move every label with gid :data:`LABEL_WITH_A_LEADER` (the epsilon_1 labels of a configurations figure drawn per system) to the place
    around its point, on rings of growing radius (:data:`LEADER_RADII`, :data:`LEADER_ANGLES`), where it and its leader line cover the
    fewest drawn points (markers, lines, error bars) and no other text, inside its panel, a farther place costing a little more; the thin
    leader (the annotation's arrow) joins it to its point (owner, 2026-11-25: the labels by the points of a crowded panel could not be
    read). Call once every curve is drawn, after plots.place_point_labels and before the legends."""
    fig.draw_without_rendering()
    renderer = fig.canvas.get_renderer()
    for ax in fig.axes:
        labels = [text for text in ax.texts if text.get_gid() == LABEL_WITH_A_LEADER]
        if not ax.get_visible() or not labels:
            continue
        points = _drawn_points(ax)
        frame = ax.get_window_extent(renderer)
        blocked = [text.get_window_extent(renderer) for text in ax.texts if text.get_visible() and text.get_gid() != LABEL_WITH_A_LEADER]
        references = [(line.reference_vertical, ax.transData.transform((line.reference_value, line.reference_value)))
                      for line in ax.get_lines() if getattr(line, 'reference_name', None) and line.get_visible()]
        scale = fig.dpi / 72
        leaders, placed = [], []          # the leaders and label boxes placed so far: a later label and leader keep off them
        for text in labels:
            anchor = ax.transData.transform(text.xy)
            best = None
            for radius in LEADER_RADII:
                for angle in LEADER_ANGLES:
                    dx, dy = radius * np.cos(np.radians(angle)), radius * np.sin(np.radians(angle))
                    ha = 'left' if dx > .5 else 'right' if dx < -.5 else 'center'
                    va = 'bottom' if dy > .5 else 'top' if dy < -.5 else 'center'
                    text.set(ha=ha, va=va)
                    text.xyann = (dx, dy)
                    box = Text.get_window_extent(text, renderer)          # the text alone: an annotation's own extent holds its leader
                    near = box.padded(1.5 * scale)
                    inside = (points[:, 0] >= near.x0) & (points[:, 0] <= near.x1) & (points[:, 1] >= near.y0) & (points[:, 1] <= near.y1)
                    end = np.array([np.clip(anchor[0], box.x0, box.x1), np.clip(anchor[1], box.y0, box.y1)])
                    # the leader from 3 points off its own point to the box: the data it crosses
                    direction = end - anchor
                    gap = np.hypot(*direction)
                    start = anchor + direction / gap * 3 * scale if gap > 3 * scale else end
                    crossed = _near_segment(points, start, end, 1.0 * scale) if gap > 3 * scale else 0
                    crossings = sum(box.x0 <= x <= box.x1 if vertical else box.y0 <= y <= box.y1 for vertical, (x, y) in references)
                    outside = not (frame.x0 <= box.x0 and box.x1 <= frame.x1 and frame.y0 <= box.y0 and box.y1 <= frame.y1)
                    on_leaders = sum(bool(((samples[:, 0] >= box.x0) & (samples[:, 0] <= box.x1) & (samples[:, 1] >= box.y0)
                                           & (samples[:, 1] <= box.y1)).any()) for samples in leaders)
                    # a leader that crosses an earlier leader, or runs through an earlier label, reads as the wrong point's
                    tangled = sum(_segments_cross(start, end, samples[0], samples[-1]) for samples in leaders) if gap > 3 * scale else 0
                    through = sum(_box_crossed(b, start, end) for b in placed) if gap > 3 * scale else 0
                    score = (int(inside.sum()) + 2 * crossed + 4 * crossings + 1000 * sum(box.overlaps(b) for b in blocked)
                             + 1000 * (on_leaders + tangled + through) + 500 * outside + .08 * radius)
                    if best is None or score < best[0]:
                        best = (score, (dx, dy, ha, va), box, (start, end))
            dx, dy, ha, va = best[1]
            text.set(ha=ha, va=va)
            text.xyann = (dx, dy)
            blocked.append(best[2])
            placed.append(best[2])
            if np.hypot(*(best[3][1] - best[3][0])) > 0:
                leaders.append(np.linspace(*best[3], 20))
