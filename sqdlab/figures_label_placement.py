"""Where a label goes in a crowded panel: by a curve where it leaves the panel, or off its point with a leader. Also the frame
of a row of panels kept to the curves that matter.
"""
from __future__ import annotations
from collections.abc import Mapping
import numpy as np
import pandas as pd
from numpy.typing import ArrayLike
from matplotlib.axes import Axes
from matplotlib.backend_bases import RendererBase
from matplotlib.figure import Figure
from matplotlib.text import Text
from matplotlib.transforms import Bbox
from matplotlib.typing import ColorType
from . import benchmark_curves
from . import plots
from .config import Study
from .seniority import dimension_lines as sector_dimension_lines

FRAME_MARGIN = .04          # margin of a kept frame: this share of each log span, on either side
# a leaving curve's label places, by the side it leaves through: (dx, dy) in points, horizontal and vertical alignment
LEAVING_LABEL_PLACES: dict[str, tuple[tuple[int, int, str, str], ...]] = {
    'bottom': ((-5, 4, 'right', 'bottom'), (5, 4, 'left', 'bottom'), (-5, 24, 'right', 'bottom'), (5, 24, 'left', 'bottom')),
    'top': ((-5, -4, 'right', 'top'), (5, -4, 'left', 'top')),
    'right': ((-4, 5, 'right', 'bottom'), (-4, -5, 'right', 'top')),
    'left': ((4, 5, 'left', 'bottom'), (4, -5, 'left', 'top'))}
LEAVING_LABEL_CORNERS: tuple[tuple[tuple[float, float], str, str, str], ...] = tuple(
    ((x, y), 'axes fraction', ha, va) for y, va in ((.03, 'bottom'), (.3, 'center'), (.55, 'center'))
    for x, ha in ((.02, 'left'), (.98, 'right')))     # the next places tried: the panel's sides, a leader to the exit
# more places, tried among several labels: farther along the exit side, and more on the panel's sides
_SLIDES = (5, 40, 80, 120, 160, 200)      # points along the side a curve leaves through, either way
LEAVING_LABEL_MORE_PLACES: dict[str, tuple[tuple[int, int, str, str], ...]] = {
    'bottom': tuple((sign * dx, dy, ha, 'bottom') for dy in (4, 24, 44, 64, 84) for dx in _SLIDES
                    for sign, ha in ((-1, 'right'), (1, 'left')) if (dx, dy) not in ((5, 4), (5, 24))),
    'top': tuple((sign * dx, dy, ha, 'top') for dy in (-4, -24, -44, -64) for dx in _SLIDES
                 for sign, ha in ((-1, 'right'), (1, 'left')) if (dx, dy) not in ((5, -4),)),
    'right': tuple((-4, sign * dy, 'right', va) for dy in (25, 45, 85, 125, 165) for sign, va in ((1, 'bottom'), (-1, 'top'))),
    'left': tuple((4, sign * dy, 'left', va) for dy in (25, 45, 85, 125, 165) for sign, va in ((1, 'bottom'), (-1, 'top')))}
LEAVING_LABEL_MORE_CORNERS: tuple[tuple[tuple[float, float], str, str, str], ...] = tuple(
    ((x, y), 'axes fraction', ha, 'center') for y in (.12, .2, .4, .7, .85) for x, ha in ((.02, 'left'), (.98, 'right')))


def keep_the_frame(axes: np.ndarray, frames: Mapping[Axes, tuple[tuple[float, float, float, float], str]]) -> None:
    """Set each row of panels to the union of its panels' ranges without random-CR, with :data:`FRAME_MARGIN`.

    ``frames``: axes -> ((x0, x1, y0, y1), system)."""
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
    """('from N draws', mean dimension) at the first budget within 0.1 % of the Hilbert space ``space``; None if none."""
    whole = curve[curve.mean_dim >= (1 - 1e-3) * space].sort_values('shots')
    return (f'from {int(whole.shots.iloc[0]):,} draws', float(whole.mean_dim.iloc[0])) if len(whole) else None


def _clipped(p: np.ndarray, q: np.ndarray, low: np.ndarray, high: np.ndarray) -> tuple[float, float] | None:
    """The part (t0, t1) of the segment ``p``-``q`` inside the box ``low``-``high`` (Liang-Barsky); None if none."""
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
    """Label each random-CR curve of ``system`` where it leaves the kept frame, with where it reaches the whole Hilbert space."""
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


def label_a_curve_where_it_leaves(ax: Axes, x: ArrayLike, y: ArrayLike, *, color: ColorType, leaves: str, outside: str,
                                  among_labels: bool = False) -> None:
    """Label a curve ``leaves`` where it last leaves the frame, or ``outside`` in a corner if it is never inside.

    ``x``, ``y``: the curve's points, in order. The place chosen covers the fewest drawn points.
    ``among_labels``: other curves are labelled too: more places are tried, and other labels count as covered."""
    (x0, x1), (y0, y1) = np.log10(ax.get_xlim()), np.log10(ax.get_ylim())
    low, high = np.array([x0, y0]), np.array([x1, y1])
    points = np.column_stack([np.log10(np.asarray(x, float)), np.log10(np.asarray(y, float))])
    clips = [_clipped(points[k], points[k + 1], low, high) for k in range(len(points) - 1)]
    # where it leaves: the last segment partly inside with its far end outside
    exits = [(k, clip[1]) for k, clip in enumerate(clips) if clip and clip[1] < 1]
    if exits:
        k, t = exits[-1]
        at = points[k] + t * (points[k + 1] - points[k])
        side = min((abs(at[0] - x1), 'right'), (abs(at[0] - x0), 'left'), (abs(at[1] - y0), 'bottom'), (abs(at[1] - y1), 'top'))[1]
        label = ax.annotate(leaves, tuple(10 ** at), xytext=(5, 4), textcoords='offset points', color=color, fontsize=plots.REFERENCE_SIZE,
                            annotation_clip=False, arrowprops=dict(arrowstyle='-', lw=.5, color=color, shrinkA=1, shrinkB=1))
        places = [(xy, 'offset points', ha, va) for *xy, ha, va in LEAVING_LABEL_PLACES[side]
                  + (LEAVING_LABEL_MORE_PLACES[side] if among_labels else ())] + list(LEAVING_LABEL_CORNERS)
    elif any(clips):
        return                       # it stays inside: nothing to label
    else:
        label = ax.annotate(outside, (.02, .03), xycoords='axes fraction', color=color, fontsize=plots.REFERENCE_SIZE, annotation_clip=False)
        places = list(LEAVING_LABEL_CORNERS)
    if among_labels:
        places += list(LEAVING_LABEL_MORE_CORNERS)
    fig = ax.figure
    fig.draw_without_rendering()
    renderer, scale = fig.canvas.get_renderer(), fig.dpi / 72
    drawn_points, frame = _drawn_points(ax), ax.get_window_extent(renderer)
    others = [Text.get_window_extent(t, renderer) for t in ax.texts if t is not label and t.get_visible()] if among_labels else []
    # among labels, a reference line through a place counts as a label: its name sits on it
    references = [(vertical, float(xy[0 if vertical else 1])) for vertical, xy in _reference_lines(ax)] if among_labels else []
    if among_labels:
        drawn_points = _with_leaders_and_large_markers(ax, label, renderer, drawn_points, scale)
    best = None
    for rank, (xy, coords, ha, va) in enumerate(places):
        label.set(ha=ha, va=va)
        label.anncoords = coords
        label.xyann = tuple(xy)
        if among_labels:
            # update the transform for these coordinates, else a side is scored where the label stood before
            label.update_positions(renderer)
        box = Text.get_window_extent(label, renderer)
        covered = ((drawn_points[:, 0] >= box.x0) & (drawn_points[:, 0] <= box.x1) & (drawn_points[:, 1] >= box.y0)
                   & (drawn_points[:, 1] <= box.y1)).sum()
        out_of_frame = not (frame.x0 <= box.x0 and box.x1 <= frame.x1 and frame.y0 <= box.y0 and box.y1 <= frame.y1)
        over_a_label = sum(box.overlaps(other) for other in others) + sum(
            (box.x0 <= at_ <= box.x1) if vertical else (box.y0 <= at_ <= box.y1) for vertical, at_ in references)
        crossed = 0
        if exits and among_labels:
            # the leader's cost: the data it crosses from 3 points off the exit, plus one point per 10 pt of length
            anchor = ax.transData.transform(10 ** at)
            end = np.array([np.clip(anchor[0], box.x0, box.x1), np.clip(anchor[1], box.y0, box.y1)])
            gap = np.hypot(*(end - anchor))
            crossed = _near_segment(drawn_points, anchor + (end - anchor) / gap * 3 * scale, end, scale) if gap > 3 * scale else 0
            crossed += gap / (10 * scale)
        score = int(covered) + crossed + 1000 * out_of_frame + 500 * over_a_label + .01 * rank
        if best is None or score < best[0]:
            best = (score, (xy, coords, ha, va))
    xy, coords, ha, va = best[1]
    label.set(ha=ha, va=va)
    label.anncoords = coords
    label.xyann = tuple(xy)


def _with_leaders_and_large_markers(ax: Axes, label: Text, renderer: RendererBase, points: np.ndarray, scale: float) -> np.ndarray:
    """``points`` with the leaders of the panel's other labels and the area of its large markers added (display units).

    ``scale``: display units per point."""
    # the leaders of labels already on the panel count as drawn points
    for other in ax.texts:
        if other is label or getattr(other, 'arrow_patch', None) is None or getattr(other, 'xycoords', None) != 'data':
            continue
        start, box_ = ax.transData.transform(other.xy), Text.get_window_extent(other, renderer)
        end_ = np.array([np.clip(start[0], box_.x0, box_.x1), np.clip(start[1], box_.y0, box_.y1)])
        n = int(min(max(np.hypot(*(end_ - start)) / 3.0, 2), 2000))
        points = np.vstack([points, np.column_stack([np.linspace(start[0], end_[0], n), np.linspace(start[1], end_[1], n)])])
    # a large marker (the after-rotation stars) counts as its area: a 5 x 5 grid over it
    grid = np.linspace(-.5, .5, 5)
    for line in ax.get_lines():
        if line.get_visible() and line.get_marker() not in (None, 'None', '', ' ', 'none') and line.get_markersize() >= 8:
            size = line.get_markersize() * scale
            centres = line.get_transform().transform(np.asarray(line.get_xydata(), float))
            points = np.vstack([points, *(centres[np.isfinite(centres).all(axis=1)] + size * np.array([dx, dy]) for dx in grid for dy in grid)])
    return points


# the gid of the epsilon_1 labels of per-system configurations figures: place_labels_with_leaders places them
LABEL_WITH_A_LEADER = 'label_with_a_leader'
LEADER_RADII = (6, 12, 20, 30, 44, 62, 85)          # points: the rings of places tried around a point, nearest first
LEADER_ANGLES = tuple(range(0, 360, 20))           # degrees


def _reference_lines(ax: Axes) -> list[tuple[bool, np.ndarray]]:
    """The visible reference lines of a panel (plots.reference_line): whether each is vertical, and its value in display units."""
    return [(line.reference_vertical, ax.transData.transform((line.reference_value, line.reference_value)))
            for line in ax.get_lines() if getattr(line, 'reference_name', None) and line.get_visible()]


def _drawn_points(ax: Axes, step: float = 3.0) -> np.ndarray:
    """The display positions of an axes' markers, lines and line collections (error bars), sampled every ``step`` display units."""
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
    def side(p: np.ndarray, q: np.ndarray, r: np.ndarray) -> float:
        return np.sign((q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0]))
    return bool(side(a, b, c) * side(a, b, d) < 0 and side(c, d, a) * side(c, d, b) < 0)


def _box_crossed(box: Bbox, start: np.ndarray, end: np.ndarray) -> bool:
    """Whether the segment from ``start`` to ``end`` runs through ``box`` (display units)."""
    samples = np.linspace(start, end, 30)
    return bool(((samples[:, 0] >= box.x0) & (samples[:, 0] <= box.x1) & (samples[:, 1] >= box.y0) & (samples[:, 1] <= box.y1)).any())


def place_labels_with_leaders(fig: Figure) -> None:
    """Move each :data:`LABEL_WITH_A_LEADER` label to the ring place where it and its leader cover the fewest points and no text.

    Call once every curve is drawn, after plots.place_point_labels and before the legends."""
    fig.draw_without_rendering()
    renderer = fig.canvas.get_renderer()
    for ax in fig.axes:
        labels = [text for text in ax.texts if text.get_gid() == LABEL_WITH_A_LEADER]
        if not ax.get_visible() or not labels:
            continue
        points = _drawn_points(ax)
        frame = ax.get_window_extent(renderer)
        blocked = [text.get_window_extent(renderer) for text in ax.texts if text.get_visible() and text.get_gid() != LABEL_WITH_A_LEADER]
        references = _reference_lines(ax)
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
