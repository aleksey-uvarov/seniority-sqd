"""The curated figures of a study: a handful of families, each one function over the run table or the
CSVs the analysis modules wrote, faceted only by the knobs that vary in the data.

    figures/benchmark/     the declared headline scorer (exact PT at the study's default R) against UCJ-SQD, HCI and non-adaptive uniform
                           sampling over every sector (in every benchmark error figure), error against shots and
                           against dimension, one panel per system; the same against every QSENSE configuration [benchmark.variants] keeps
                           (the variants figures); UCJ reps, HCI seeds
    figures/ablations/     one figure per declared ``[[ablation]]`` (one knob switched on/off; ``curves_by`` draws e.g. the scorers as curves)
    figures/diagnostics/   every scorer at every round count (error against shots and dimension), one figure per declared ``[[comparison]]``
                           (categorical variants of one knob), wrong-spin heatmap, seniority weights;
                           with ``[diagnostics] statistical_and_sampling_figures = true`` also round shares, seniority shot share, runtime,
                           log-normality and residual Q-Q

Most figures have systems as columns; each is written as PDF and PNG, with a ``.tex`` next to it (``sqdlab.provenance``). Curves are
geometric means over independent replicates with a multiplicative-SEM band; every legend entry states the replicate count, the
pair-amplitude (angle) source and the adaptive rounds. Every dimension plot draws dotted lines for the Hilbert-space dimension
and the dimension of the full seniority sectors of the set in use. Line styles follow one convention: the smallest round count is
solid, the next dashed (``line_styles``); UCJ-SQD is a solid black line, HCI dotted. Nothing is pooled across settings: a setting that
varies inside a panel is an error in the declaration, not something the figure averages over.
"""
from __future__ import annotations
from collections.abc import Mapping
import itertools
import re
import textwrap
from pathlib import Path
from typing import Any, NamedTuple
import numpy as np
import pandas as pd
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib import colormaps
from matplotlib.ticker import MaxNLocator
from scipy.stats import probplot
from . import plots
from .analysis import (ablation_grid, add_scorer, contrast_rows, has_contrast, main_subset, no_data_note, panel_rows, prepare, replicate_points, restrict, select,
                       separating_knobs, shots_label, summarize, summarize_cells)
from .benchmark import CURVE
from .diagnose import SPIN_CELL
from .dmrg import describe as describe_dmrg
from .config import CONTRAST_FAMILY, Study, contrast_name, contrast_specs
from .provenance import Provenance, all_figures_tex, contrast_text, write_figure_tex
from .seniority import dimension_lines as sector_dimension_lines
from .stats import geometric_summary
from .store import headline_selection, manifest, read

SHOTS = 'Shots'
ERROR = 'Absolute energy error (Ha)'
DIMENSION = 'Diagonalized dimension'
RUNTIME = 'Wall time per calculation (s)'
RUNTIME_CAVEAT = ('Wall times are subprocess times as recorded; the load of the machine at the time (other sweep drivers, memory pressure) '
                  'is not recorded, so compare levels measured together rather than read them as an absolute cost.')
DIMENSION_COLORS = ('#cc79a7', '#8c564b', '#17becf', '#7f7f7f')      # one per seniority set (cycled) when the figure does not colour by set; the Hilbert space is black
HCI_MARKERS = '.x+*'                                                  # one per orbital frame
SUBSET_KEYS = [*CURVE, 'shots']
HATCHES = (None, '//', 'xx', '..')
POINT_COLUMN = {'shots': 'shots', 'mean_dim': 'dim', 'geom_mean': 'err'}      # the replicate-point column behind each summary axis
KEY_COLUMNS = ('system', 'condition', 'frame', 'senset', 'scorer', 'rounds', 'angles', 'pp_rot')       # what identifies one curve in a points table
AXES = {'shots': SHOTS, 'geom_mean': ERROR, 'mean_dim': DIMENSION}      # axis labels of the cost-axis views


class Made(NamedTuple):
    """A figure written: ``<family>/<name>``, its description (the first sentence is the short caption), the rows it was drawn
    from (None when there is no data to describe) and the selection that chose them (for the provenance in its ``.tex``)."""
    name: str
    description: str
    data: pd.DataFrame | None = None
    selection: str = ''
    result: bool = True        # whether the rows are errors the caption summarizes (Provenance.result_text); not for runtimes


FIXED_COLUMNS = ('csf_space', 'ucsf_space', 'senset', 'angles', 'theta_ref', 'orbene', 'pp_rot', 'window', 'beta', 'exploration', 'adaptation', 'rounds',
                 'round1_budget_share', 'initial_sectors', 'sector_expansions', 'sector_step', 'round1_share')
_STUDY: list[Study] = []      # the study being drawn (set by ``run``): ``emit`` puts its fixed conditions on every figure
_SPIN_TARGETED: dict[str, bool] = {}      # experiment -> whether its solves were spin-targeted (set by ``run``; main.py targets the singlet only)
# Settings a row without a value does not make vary: such a row is not a QSENSE run (UCJ-SQD, HCI), so the setting can still be fixed
NOT_APPLICABLE_WHEN_MISSING = ('angles',)


def _fixed_value(column: str, value: Any) -> str:
    if column == 'initial_sectors':
        return '{' + str(value).replace('-', ', ') + '}'
    return plots.level_label(value, column)


def fixed_conditions_lines(study: Study | None, data: pd.DataFrame | None) -> list[str]:
    """What a figure holds fixed: the study's declared lines, then each setting that takes one value in the figure's rows (``label: value``), or one
    value per system when it is constant within each system but differs between them (the initial sectors, for instance). A setting that varies inside a system is
    drawn in the figure (an axis, a curve, a panel) and is left out."""
    lines = list(study.fixed_conditions) if study is not None else []
    if data is None or not len(data) or 'system' not in data:
        return pack_lines(lines)
    for column in FIXED_COLUMNS:
        if column not in data or data[column].dropna().empty or (column == 'round1_share' and set(data[column].dropna()) == {'none'}):
            continue          # (a study without sector growth has nothing to say about it)
        # unset counts as a value: a setting present on some rows only (a growth arm against no growth) is not held fixed
        per_system = {str(system): list(pd.unique(g[column].dropna() if column in NOT_APPLICABLE_WHEN_MISSING else g[column]))
                      for system, g in data.groupby('system')}
        per_system = {k: v for k, v in per_system.items() if v}
        per_system = {k: v for k, v in per_system.items() if not (len(v) == 1 and pd.isna(v[0]))}
        if any(len(v) > 1 for v in per_system.values()):           # varies (or is unset somewhere) inside a system: drawn, not fixed
            if column == 'rounds':
                continue
            if column == 'round1_budget_share':
                rows = data[['rounds', 'round1_budget_share']].dropna().drop_duplicates()
                if all(abs(float(a) - 1 / float(r)) < 1e-3 for a, r in zip(rows.round1_budget_share, rows.rounds)):
                    lines.append('share of the budget in round 1: even split (1/R)')
                else:      # the arms differ in it (a share contrast): state the values per number of rounds
                    per_r = '; '.join(f'R = {int(r)}: ' + ', '.join(f'{v:.3g}' for v in sorted(g.round1_budget_share)) for r, g in rows.groupby('rounds'))
                    lines.append(f'share of the budget in round 1 ({per_r})')
            continue
        values = {k: _fixed_value(column, v[0]) for k, v in per_system.items()}
        title = {'theta_ref': r'$\psi_\mathrm{ref}$ seniority', 'round1_budget_share': 'share of the budget in round 1'}.get(column, plots.knob_title(column))
        if len(set(values.values())) == 1:
            lines.append(f'{title}: {next(iter(values.values()))}')
        else:
            lines.append(f'{title}: ' + '; '.join(f'{plots.system_title(study, system) if study is not None and system in study.systems else system} {value}' for system, value in values.items()))
    # spin targeting, once for the figure when every QSENSE curve in it has it (UCJ-SQD and HCI rows carry no angle source)
    qsense = data[data['angles'].notna()] if 'angles' in data else data.iloc[0:0]
    if len(qsense) and 'condition' in qsense and qsense['condition'].map(_SPIN_TARGETED).eq(True).all():
        lines.append('spin-targeted solves: singlet (S = 0)')
    shots = sorted(data.shots.dropna().unique()) if 'shots' in data else []
    if len(shots) > 1:
        lines.append(f'shots: {shots_label(shots[0])} to {shots_label(shots[-1])}')
    return pack_lines(lines)


def pack_lines(lines: list[str], width: int = 110) -> list[str]:
    """Consecutive items joined with `` | `` while a line stays under ``width`` characters, so the box is a few lines wide instead of a column."""
    packed: list[str] = []
    for line in lines:
        if packed and len(packed[-1]) + len(line) + 3 <= width:
            packed[-1] += ' | ' + line
        else:
            packed.append(line)
    return packed


def emit(fig: Figure, output: Path, name: str, description: str, data: pd.DataFrame | None = None, selection: str = '', view: str = '',
         result: bool = True) -> Made:
    """Write ``figures/<name>.pdf`` and ``.png`` (``name`` is ``<family>/<figure>``, extended by the angle sources and bandit windows of ``data``
    (``plots.tagged``) and then the ``view``, e.g. ``_vs_shots``) and return the record whose ``.tex`` and index entry use the same name."""
    name = plots.tagged(name, data) + view
    plots.fixed_box(fig, fixed_conditions_lines(_STUDY[-1] if _STUDY else None, data))
    plots.save(fig, Path(output) / 'figures' / name)
    return Made(name, description, data, selection, result)


def filter_text(filters: Mapping[str, Any]) -> str:
    return ', '.join(f'{key} = {value}' for key, value in filters.items())


def stacked(*frames: pd.DataFrame) -> pd.DataFrame:
    """The non-empty frames one under the other (a figure's provenance is that of every curve it draws)."""
    present = [f for f in frames if f is not None and len(f)]
    return pd.concat(present, ignore_index=True, sort=False) if present else pd.DataFrame()


def systems_of(study: Study, frame: pd.DataFrame) -> list[str]:
    """The study's systems that ``frame`` has rows for, in declaration order."""
    return [s for s in study.systems if s in set(frame['system'].astype(str))] if len(frame) else []


def keep_points(study: Study) -> bool:
    """Whether the curve figures draw the individual replicates behind each curve (``[benchmark.figures] drop_replicate_points``, default: draw them)."""
    return not study.sections.get('benchmark', {}).get('figures', {}).get('drop_replicate_points', False)


def band_note(study: Study) -> str:
    """The caption sentence that says what the shaded bands and points are."""
    return ('Shaded band: one standard deviation over the independent replicates (of the log error around the geometric mean on an error axis, of the dimension on a '
            'dimension axis)' + ('; points: the individual replicates.' if keep_points(study) else '.'))


def draw_points(ax: Axes, points: pd.DataFrame | None, curve: pd.DataFrame, x: str, y: str, *, color: str, marker: str) -> None:
    """The replicates of one curve (the rows of ``points`` that agree with the key columns of ``curve``), as small translucent points."""
    if points is None or points.empty or curve.empty:
        return
    mask = pd.Series(True, index=points.index)
    for column in KEY_COLUMNS:
        if column in points and column in curve:
            value = curve[column].iloc[0]
            mask &= points[column].isna() if pd.isna(value) else points[column] == value
    plots.replicates(ax, points.loc[mask, POINT_COLUMN[x]], points.loc[mask, POINT_COLUMN[y]], color=color, marker=marker)


def line_styles(frame: pd.DataFrame) -> dict[Any, int]:
    """An index into ``plots.LINESTYLES`` for each round count of ``frame``, ascending: solid, dashed, dash-dot (the convention of
    every figure; the bars hatch the second and third round counts alike). A figure's panels share it by sharing the mapping. A fourth
    round count reuses the first style, and a missing one (uniform sampling) is solid."""
    return {rounds: i for i, rounds in enumerate(sorted(frame['rounds'].dropna().unique()) if 'rounds' in frame else [])}


def admission_scorers(frame: pd.DataFrame) -> dict[str, str]:
    """Experiment (``condition``) -> its ``--sector_admission_scorer``, for the experiments of ``frame`` that admit sectors; empty when none
    does. A figure with any of them draws the admission score as the line style (``plots.ADMISSION_LINESTYLES``), not the round count."""
    if not {'condition', 'sector_admission_scorer'} <= set(frame):
        return {}
    rows = frame[['condition', 'sector_admission_scorer']].dropna()
    return dict(zip(rows.condition, rows.sector_admission_scorer))


def curve_linestyle(rounds: Any, styles: Mapping[Any, int], admission: Mapping[str, str] | None, condition: Any) -> str:
    """The admission score's line style when the figure holds admission runs (``admission``), else the round count's (``styles``)."""
    if admission:
        return plots.admission_linestyle(admission.get(condition))
    return plots.LINESTYLES[styles.get(None if pd.isna(rounds) else rounds, 0) % len(plots.LINESTYLES)]


def style_note(admission: Mapping[str, str] | None) -> str:
    """What the line style means in a figure's description."""
    return ('line style: admission score (dashed: residual norm, dotted: two-state energy lowering, solid: no admission)' if admission
            else 'line style: round count')


def scorer_curves(ax: Axes, frame: pd.DataFrame, x: str, y: str, *, experiments: Mapping[str, str] | None = None,
                  styles: Mapping[Any, int] | None = None, points: pd.DataFrame | None = None, name_experiment: bool = False,
                  admission: Mapping[str, str] | None = None) -> None:
    """One curve per (experiment, scorer, rounds, angle source): the scorer sets colour and marker, the round count the line style
    (:func:`line_styles`; the admission score instead when ``admission`` is given, :func:`curve_linestyle`). The legend entry states the
    replicates, angle source and rounds; the experiment is named when the frame holds
    several (``experiments`` maps a condition to its label), and curves that differ only there share colour and line style.
    ``styles`` (from :func:`line_styles` of the whole figure) keeps a line style the same in every panel. Shaded bands: one standard deviation over the
    replicates (:func:`plots.uncertainty`); ``points`` (``analysis.replicate_points``) adds each curve's replicates."""
    keys = [c for c in ('condition', 'scorer', 'rounds', 'angles') if c in frame]
    several = 'condition' in frame and (name_experiment or frame['condition'].nunique() > 1)      # name_experiment: always (the headline figures)
    styles = styles if styles is not None else line_styles(frame)
    for key, g in frame.groupby(keys, dropna=False, sort=False):
        row = dict(zip(keys, key))
        _, color, marker = plots.scorer_style(row['scorer'])
        ls = curve_linestyle(row.get('rounds'), styles, admission, row.get('condition'))
        text = plots.curve_label(plots.allocation_label(row['scorer']), g)
        if several and experiments:
            text += f', {experiments.get(row["condition"], row["condition"])}'
        plots.curve(ax, g[x], g[y], **plots.uncertainty(g, x, y), label=text, color=color, ls=ls, marker=marker)
        draw_points(ax, points, g, x, y, color=color, marker=marker)


def variant_curves(ax: Axes, frame: pd.DataFrame, x: str, y: str, *, colors: Mapping[str, str], experiments: Mapping[str, str], headline: set[str],
                   styles: Mapping[Any, int], points: pd.DataFrame | None = None, admission: Mapping[str, str] | None = None) -> None:
    """One curve per (experiment, scorer, rounds, angle source) of the variants figure: the experiment sets the colour (``colors``, the same in
    every panel), the scorer the marker, the round count the line style (:func:`line_styles`; the admission score instead when ``admission``
    is given, :func:`curve_linestyle`). The legend names the experiment, and the headline's experiment as such."""
    keys = [c for c in ('condition', 'scorer', 'rounds', 'angles') if c in frame]
    for key, g in frame.groupby(keys, dropna=False, sort=False):
        row = dict(zip(keys, key))
        label, marker = plots.allocation_label(row['scorer']), plots.scorer_style(row['scorer'])[2]
        ls = curve_linestyle(row.get('rounds'), styles, admission, row.get('condition'))
        name = experiments.get(row['condition'], row['condition']) + (' (headline)' if row['condition'] in headline else '')
        color = colors[row['condition']]
        plots.curve(ax, g[x], g[y], **plots.uncertainty(g, x, y), label=plots.curve_label(f'{name}: {label}', g), color=color, ls=ls, marker=marker)
        draw_points(ax, points, g, x, y, color=color, marker=marker)


def uniform_curve(ax: Axes, frame: pd.DataFrame, x: str, y: str, *, points: pd.DataFrame | None = None) -> None:
    """Non-adaptive uniform sampling over every sector of the seniority set (no rounds, no sector growth), at the headline's settings: the
    reference every benchmark error figure draws (``csv/uniform_curves.csv``)."""
    if frame.empty:
        return
    _, color, marker = plots.scorer_style('uniform')
    omega = plots.seniority_set_text(frame.get('senset'))      # the sectors it spread its shots over (owner, 2026-10-22)
    base = f'Uniform sampling over the seniority sectors {omega} (non-adaptive)' if omega else 'Uniform sampling over every sector (non-adaptive)'
    plots.curve(ax, frame[x], frame[y], **plots.uncertainty(frame, x, y), color=color, ls='-', marker=marker, label=plots.curve_label(base, frame))
    draw_points(ax, points, frame, x, y, color=color, marker=marker)


def ucj_best(output: Path) -> pd.DataFrame:
    """The best-reps UCJ-SQD rows the benchmark figures draw: one curve per UCJ experiment (orbital frame), else the headline's."""
    curves = read(output, 'ucj_best_by_source')
    return curves if len(curves) else read(output, 'headline_ucj_best')


def ucj_names(best: pd.DataFrame, labels: Mapping[str, str] | None = None) -> dict[Any, str]:
    """Legend entry of each UCJ-SQD experiment's curve, by ``source``: its fixed configuration (reps and split spins) or, when the rows mix several, the
    best one at each shot budget (the reps that won are annotated at the points); when several experiments are drawn, each one's label in ``labels``
    (the study's experiment labels), else its orbital frame."""
    names = {}
    for source, rows in best.groupby('source', sort=False):
        fixed = rows.reps.nunique() == 1 and (rows.split_spins.nunique() == 1 if 'split_spins' in rows else True)
        config = (f'reps = {int(rows.reps.iloc[0])}' + (f', split spins {plots.level_label(str(rows.split_spins.iloc[0]) == "True")}' if 'split_spins' in rows else '')
                  if fixed else 'best reps and split spins (reps annotated)')
        several = best.source.nunique() > 1
        base = (f'{labels[source]}, {config}' if several and labels and source in labels else
                f'UCJ-SQD, {rows.frame.iloc[0]} frame, {config}' if several else f'UCJ-SQD, {config}')
        names[source] = plots.curve_label(base, rows)
    return names


def ucj_curve(ax: Axes, frame: pd.DataFrame, x: str, y: str, *, label: str, index: int = 0, points: pd.DataFrame | None = None) -> None:
    """One best-reps UCJ-SQD curve (solid; black for the first experiment, then ``plots.UCJ_STYLES``), with the reps that won at each shot budget
    annotated at its points."""
    if frame.empty:
        return
    color, marker = plots.UCJ_STYLES[index % len(plots.UCJ_STYLES)]
    plots.curve(ax, frame[x], frame[y], **plots.uncertainty(frame, x, y), label=label, color=color, ls='-', marker=marker)
    if points is not None and len(points):
        plots.replicates(ax, points[POINT_COLUMN[x]], points[POINT_COLUMN[y]], color=color, marker=marker)
    if 'reps' in frame and frame.reps.nunique() > 1:         # annotate the winning reps only when they vary with the budget
        for xv, yv, reps in zip(frame[x], frame[y], frame['reps']):
            if pd.notna(xv) and pd.notna(yv) and pd.notna(reps) and xv > 0 and yv > 0:
                ax.annotate(f'r={int(reps)}', (xv, yv), textcoords='offset points', xytext=(3, 3), fontsize=6, color=color)


def ucj_draw(ax: Axes, best: pd.DataFrame, x: str, y: str, names: Mapping[Any, str], points: pd.DataFrame | None = None) -> None:
    """Every UCJ-SQD experiment's curve of one panel's rows; ``names`` (from the whole figure) keeps each one's style the same in every panel. ``points`` are
    the replicates of the drawn configurations (``csv/ucj_replicates.csv``)."""
    cell = ['system', 'source', 'reps', 'split_spins', 'shots']
    for source, rows in best.groupby('source', sort=False):
        mine = points.merge(rows[cell].drop_duplicates(), on=cell) if points is not None and len(points) else None
        ucj_curve(ax, rows, x, y, label=names[source], index=list(names).index(source), points=mine)


def hci_curves(ax: Axes, frame: pd.DataFrame, *, ls: str = ':', label_eps: bool = False) -> None:
    """One HCI curve per (seed, orbital frame): the seed sets the colour, the frame the marker; one point per declared threshold,
    which the legend says. ``label_eps``: each point is also labelled with its threshold (the headline dimension figures; owner, 2026-10-22)."""
    frames = list(dict.fromkeys(frame['frame']))
    for (seed, name), g in frame.groupby(['seed', 'frame'], sort=False):
        color = plots.style.CB_PURPLE if seed == 'hf' else 'gray'
        points = 'labelled by the selection threshold' if label_eps else 'points: selection threshold'
        plots.curve(ax, g['dim'], g['err'], label=f'HCI, {seed.upper()} seed, {name} frame ({points} $\\epsilon$)',
                    color=color, ls=ls, marker=HCI_MARKERS[frames.index(name) % len(HCI_MARKERS)])
        if label_eps:
            for dim, err, eps in zip(g['dim'], g['err'], g['eps']):
                mantissa, exponent = f'{eps:.0e}'.split('e')
                ax.annotate(f'{mantissa}e{int(exponent)}', (dim, err), xytext=(4, 3), textcoords='offset points', color=color,
                            fontsize=0.7 * plots.LEGEND_SIZE)


def dimension_lines(ax: Axes, study: Study, system: str, frame: pd.DataFrame, *, horizontal: bool,
                    colors: Mapping[str, str] | None = None) -> None:
    """The dimension lines of a dimension plot: the Hilbert space (black), and the full seniority sectors of each set the drawn rows use,
    in that set's colour from ``colors`` (its curve's, when the figure colours by set) or a distinct one. A sector as large as the
    Hilbert space is not drawn twice: its set is named in the Hilbert-space label. Vertical for a dimension axis at the bottom,
    horizontal for one at the side."""
    sensets = list(dict.fromkeys(frame['senset'].dropna().astype(str))) if 'senset' in frame else []
    (hilbert, space), *sectors = sector_dimension_lines(study, system, sensets)
    palette, draw = itertools.cycle(DIMENSION_COLORS), (ax.axhline if horizontal else ax.axvline)
    drawn = []
    for senset, (label, value) in zip(sensets, sectors):
        if value == space:
            hilbert += f' = {label[0].lower()}{label[1:]}'
        else:
            drawn.append((value, (colors or {}).get(senset) or next(palette), label))
    draw(space, color='black', ls=':', lw=1.3, zorder=1.5, label=hilbert)
    for value, color, label in drawn:
        draw(value, color=color, ls='--', lw=1.3, alpha=.9, zorder=1.5, label=label)


def panels(study: Study, systems: list[str], *, rows: int = 1, panel: tuple[float, float] = (4.0, 3.3)) -> tuple[Figure, np.ndarray]:
    fig, axes = plots.grid(rows, len(systems), panel=panel)
    for j, system in enumerate(systems):
        axes[0, j].set_title(plots.system_title(study, system))
    return fig, axes


def experiment_labels(study: Study) -> dict[str, str]:
    return {name: exp.label for name, exp in study.experiments.items()}


def subset_cells(study: Study, data: pd.DataFrame, free: tuple[str, ...] = ()) -> pd.DataFrame:
    """The main-analysis subset summarized per experiment, scorer, rounds, angle source and shot budget (never pooled); the ``free`` knobs
    of the ``[power]`` filter are not pinned (``('senset',)``: every seniority set the experiments ran)."""
    subset = main_subset(study, data, free)
    if subset.empty:
        return subset
    cells = summarize_cells(subset, SUBSET_KEYS)
    if cells.duplicated([c for c in SUBSET_KEYS if c not in {'frame', 'senset', 'pp_rot'} - set(free)]).any():
        raise ValueError('the [power] filter keeps several frames, seniority sets or rotations of one scorer; pin them, or the figures would draw them as one curve')
    return cells


def subset_points(study: Study, data: pd.DataFrame, free: tuple[str, ...] = ()) -> pd.DataFrame:
    """The replicates behind the cells of :func:`subset_cells`."""
    subset = main_subset(study, data, free)
    return replicate_points(subset, SUBSET_KEYS) if len(subset) else subset


def subset_selection(study: Study) -> str:
    """The selection a main-analysis figure states: the ``[power]`` filter (its system dropped: every system is drawn), or every row."""
    if 'power' not in study.sections:
        return 'every row of the study (no [power] main-analysis subset is declared)'
    power = study.sections['power']
    shown = {k: v for k, v in power.get('filter', {}).items() if k != 'system'}
    return (f'main-analysis subset ([power] filter without its system: {filter_text(shown)}; exact PT {exact_pt_text(study)}; '
            f'rotation preference {power.get("pp_rot", ["none"])})')


def exact_pt_text(study: Study) -> str:
    """Which exact-PT variant ``[benchmark] exact_pt_amplitude_access`` keeps."""
    variant = study.sections.get('benchmark', {}).get('exact_pt_amplitude_access', False)
    return 'with and without amplitude access' if variant == 'both' else ('with amplitude access' if variant else 'without amplitude access')


# ── benchmark ─────────────────────────────────────────────────────────────────────────────────

def slug(text: str) -> str:
    return re.sub(r'[^a-z0-9]+', '_', text.lower()).strip('_')


def figure_groups(cells: pd.DataFrame, *, by_angles: bool, by_scorer: bool) -> list[tuple[str, str, pd.DataFrame]]:
    """``(file suffix, title, rows)`` of each benchmark figure of the all-scorers family: one per angle source (``by_angles``) and/or per
    scorer family (``by_scorer``), only for the groups that hold rows. Neither gives one figure of everything."""
    if not (by_angles or by_scorer):
        return [('_all_scorers', '', cells)]
    keyed = cells.assign(family=cells.scorer.map(lambda scorer: plots.SCORER_FAMILIES.get(scorer, scorer)))
    columns = [c for c, on in (('angles', by_angles), ('family', by_scorer)) if on]
    groups = []
    for values, rows in keyed.groupby(columns, sort=False):
        values = values if isinstance(values, tuple) else (values,)
        labels = [plots.ANGLES.get(v, v) + ' angles' if c == 'angles' else v for c, v in zip(columns, values)]
        groups.append(('_' + '_'.join(slug(str(v)) for v in values), ', '.join(labels), rows))
    return groups



def benchmark(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """Headline scorers and every scorer of the main-analysis subset against UCJ-SQD (best reps) and HCI; nothing is drawn without a
    declared headline."""
    q, best = read(output, 'headline_curves'), ucj_best(output)
    if q.empty:
        return []
    systems = systems_of(study, q)
    hci, ucj = read(output, 'hci'), read(output, 'ucj_variants')
    options = study.sections.get('benchmark', {}).get('figures', {})
    chosen = select(data, options['filter']) if options.get('filter') else data
    cells = subset_cells(study, chosen, free=('rounds',))          # the diagnostic figures: every scorer at every round count
    cells = cells[cells.system.isin(systems)] if len(cells) else cells
    admission = admission_scorers(data)          # experiment -> admission score: its line style in every curve figure below
    show = keep_points(study)
    points = subset_points(study, chosen, ('rounds',)) if show else None
    headline_points = replicate_points(restrict(data, headline_selection(output)), [*CURVE, 'shots']) if show else None
    ucj_points = read(output, 'ucj_replicates') if show else None
    uniform, uniform_points = read(output, 'uniform_curves'), (read(output, 'uniform_replicates') if show else None)
    labels = experiment_labels(study)
    headline = headline_text(headline_selection(output))
    subset = subset_selection(study)
    frames = set(cells.frame) | set(q.frame) if len(cells) else set(q.frame)
    if not study.sections.get('benchmark', {}).get('ucj', {}).get('every_frame_in_figures', False):
        best = best[best.frame.isin(frames)] if best.frame.isin(frames).any() else best      # UCJ in the frame the QSENSE curves use
    ucj_label = ucj_names(best, labels)
    made = []

    def one(name, description, draw, *, xlabel, ylabel, source, selection, chem=True, wide=False, title=''):
        fig, axes = panels(study, systems, panel=(6.0, 5.0) if wide else (4.0, 3.3))
        if title:
            fig.suptitle(title, fontsize=plots.TITLE_SIZE)
        for j, system in enumerate(systems):
            draw(axes[0, j], system)
            plots.loglog(axes[0, j], xlabel, ylabel, chem=study.chem_acc_ha if chem else None)
        plots.legend_below(fig, axes, columns=2 if wide else 3)
        made.append(emit(fig, output, name, description, source, selection))

    def sub(frame, system):
        return frame[frame.system == system] if len(frame) else frame

    def error_vs(x, frame, pts, *, with_uniform=False):
        styles = line_styles(frame)

        def draw(ax, system):
            scorer_curves(ax, sub(frame, system), x, 'geom_mean', experiments=labels, styles=styles, points=pts, name_experiment=with_uniform,
                          admission=admission)
            if with_uniform:
                uniform_curve(ax, sub(uniform, system), x, 'geom_mean', points=uniform_points)
            ucj_draw(ax, sub(best, system), x, 'geom_mean', ucj_label, ucj_points)
            if x == 'mean_dim':
                hci_curves(ax, sub(hci, system), ls=':', label_eps=with_uniform)      # the headline figures label each HCI point with its threshold
                dimension_lines(ax, study, system, sub(frame, system), horizontal=False)
        return draw

    for x, axis, what in (('shots', SHOTS, 'shots'), ('mean_dim', DIMENSION, 'the diagonalized dimension')):
        one(f'benchmark/error_vs_{"shots" if x == "shots" else "dimension"}_headline', f'Error of the declared headline scorer and the UCJ-SQD baseline'
            + (' and HCI' if x == 'mean_dim' else '') + f', and non-adaptive uniform sampling over every sector, against {what}. {band_note(study)}',
            error_vs(x, q, headline_points, with_uniform=True), xlabel=axis, ylabel=ERROR,
            source=stacked(q, uniform, best, *([hci] if x == 'mean_dim' else [])), selection=headline,
            wide=q['condition'].nunique() > 1)      # a headline over several experiments names each one in the legend: longer entries
    split = dict(by_angles=options.get('by_angles', True), by_scorer=options.get('by_scorer', False))
    for suffix, title, group in (figure_groups(cells, **split) if len(cells) else []):
        of = f' ({title})' if title else ''
        for x, axis, what in (('shots', SHOTS, 'shots'), ('mean_dim', DIMENSION, 'the diagonalized dimension')):
            one(f'diagnostics/error_vs_{"shots" if x == "shots" else "dimension"}_all_scorers{suffix}',
                f'Error of every scorer at every round count of the main-analysis subset{of} (colour: scorer; {style_note(admission)}), with the UCJ-SQD '
                f'baseline' + (' and HCI (dashed vertical line: the dimension of the full seniority sectors; dotted: the Hilbert space)' if x == 'mean_dim' else '')
                + f', against {what}. {band_note(study)}', error_vs(x, group, points), xlabel=axis, ylabel=ERROR,
                source=stacked(group, best, *([hci] if x == 'mean_dim' else [])), selection=subset, wide=True, title=title)
    variants = read(output, 'variants_curves')
    if len(variants):
        variant_points = read(output, 'variants_replicates') if show else None
        order = {name: i for i, name in enumerate(study.experiments)}
        conditions = sorted(variants.condition.unique(), key=lambda c: order.get(c, len(order)))
        palette = [c for c in plots.CYCLE if c not in ('black', plots.style.CB_PURPLE, plots.scorer_style('uniform')[1])]      # UCJ-SQD, HCI, uniform sampling
        # one colour per legend label: an arm split into experiments by system group (one seed per group) under one label is one curve family
        names = list(dict.fromkeys(labels.get(c, c) for c in conditions))
        colors = {c: palette[names.index(labels.get(c, c)) % len(palette)] for c in conditions}
        styles, chosen_text = line_styles(variants), f"benchmark.variants: {filter_text(manifest(output).get('variants_selection', {}))}"

        def variant_vs(x):
            def draw(ax, system):
                variant_curves(ax, sub(variants, system), x, 'geom_mean', colors=colors, experiments=labels, headline=set(q.condition),
                               styles=styles, points=variant_points, admission=admission)
                uniform_curve(ax, sub(uniform, system), x, 'geom_mean', points=uniform_points)
                ucj_draw(ax, sub(best, system), x, 'geom_mean', ucj_label, ucj_points)
                if x == 'mean_dim':
                    hci_curves(ax, sub(hci, system), ls=':')
                    dimension_lines(ax, study, system, sub(variants, system), horizontal=False)
            return draw

        for x, axis, what in (('shots', SHOTS, 'shots'), ('mean_dim', DIMENSION, 'the diagonalized dimension')):
            one(f'benchmark/error_vs_{"shots" if x == "shots" else "dimension"}_variants',
                f'Error of every QSENSE configuration that [benchmark.variants] keeps, the headline among them (colour: experiment; marker: scorer; '
                f'{style_note(admission)}), with the UCJ-SQD baseline' + (' and HCI' if x == 'mean_dim' else '') + f', and non-adaptive uniform sampling over every '
                f'sector, against {what}. {band_note(study)}', variant_vs(x), xlabel=axis, ylabel=ERROR,
                source=stacked(variants, uniform, best, *([hci] if x == 'mean_dim' else [])),
                selection=chosen_text, wide=True)
    made += ucj_reps(study, ucj, systems, output)
    made += hci_seeds(study, hci, systems, output)
    return made


def ucj_reps(study: Study, ucj: pd.DataFrame, systems: list[str], output: Path) -> list[Made]:
    """UCJ-SQD at every reps, rotated against unrotated (rows: spin splitting, when it varies)."""
    ucj = ucj[ucj.system.isin(systems)] if len(ucj) else ucj
    if ucj.empty:
        return []
    splits = sorted(ucj.split_spins.dropna().unique())
    reps = sorted(ucj.reps.dropna().unique())
    fig, axes = panels(study, systems, rows=len(splits))
    for i, split in enumerate(splits):
        for j, system in enumerate(systems):
            ax = axes[i, j]
            for (r, rotation, source, frame, tol), g in ucj[(ucj.system == system) & (ucj.split_spins == split)].groupby(['reps', 'pp_rot', 'source', 'frame', 'tol'], sort=True, dropna=False):
                base = (f'reps={int(r)}, {"rotated" if rotation != "none" else "unrotated"}, {frame}, {source}' + ('' if pd.isna(tol) else f', tol {tol:g}'))
                plots.curve(ax, g['shots'], g['geom_mean'], factor=g['geom_sd_factor'], color=plots.CYCLE[reps.index(r) % len(plots.CYCLE)],
                            ls='-' if rotation != 'none' else '--', label=plots.curve_label(base, g))
            plots.loglog(ax, SHOTS, ERROR, chem=study.chem_acc_ha)
            if len(splits) > 1:
                ax.set_title(f'{plots.system_title(study, system)}, spin splitting {plots.level_label(split)}')
    plots.legend_below(fig, axes)
    return [emit(fig, output, 'benchmark/ucj_reps', 'Every UCJ-SQD variant (reps, split spins), with and without the post-sampling rotation. Shaded band: one standard deviation of the log error over the replicates.', ucj, 'UCJ variants eligible under benchmark.ucj')]


def hci_seeds(study: Study, hci: pd.DataFrame, systems: list[str], output: Path) -> list[Made]:
    """HCI error against dimension, one curve per seed, one point per threshold."""
    if hci.empty or hci.seed.nunique() < 2:
        return []
    fig, axes = panels(study, systems)
    for j, system in enumerate(systems):
        hci_curves(axes[0, j], hci[hci.system == system], ls='-')
        plots.loglog(axes[0, j], DIMENSION, ERROR, chem=study.chem_acc_ha)
    plots.legend_below(fig, axes)
    return [emit(fig, output, 'benchmark/hci_seeds', 'HCI error against dimension for each seed and orbital frame; points are the declared thresholds.', hci,
                 'declared HCI grid (benchmark.hci)')]


# ── ablations and comparisons ─────────────────────────────────────────────────────────────────


def level_text(level: Any, factor: str, rows: pd.DataFrame, counts: Any) -> str:
    """A level's legend entry: the level, then the angle source and rounds of its rows (unless the level is one of them) and the
    replicate count."""
    base = plots.level_label(level, factor)
    return plots.curve_label(f'{base} rounds' if factor == 'rounds' else base, angles=None if factor == 'angles' else rows.get('angles'),
                             rounds=None if factor == 'rounds' else rows.get('rounds'), counts=counts)


def contrast_panel(ax: Axes, frame: pd.DataFrame, spec: Mapping[str, Any], study: Study, *, as_bars: bool, x: str = 'shots',
                   reference: pd.DataFrame | None = None) -> None:
    """One panel: a curve (or a group of bars) per level of the factor (and per value of ``curves_by``, e.g. each scorer: its colour, the level
    its line style), the error against ``x`` (shots or mean dimension), with the replicates behind
    each curve and, on a dimension axis, the dimension lines. ``reference`` (uniform sampling of the panel's system) adds a grey reference curve
    when the panel has one angle source, seniority set and rotation and uniform sampling ran there."""
    factor = spec['factor']
    levels = [level for level in spec['levels'] if level in set(frame[factor])]
    if not levels:
        return
    scorer_factor = factor in ('method', 'scorer')
    budgets = sorted(frame.shots.unique())
    by = spec.get('curves_by')          # e.g. the scorer: its values share the panel, one colour each, the levels told apart by line style
    groups = [(value, panel_rows(frame, {by: value})) for value in pd.unique(frame[by])] if by else [(None, frame)]
    curves = [(g, value, part, level) for g, (value, part) in enumerate(groups) for level in levels if (part[factor] == level).any()]
    level_colors = {}
    for j, (g, value, part, level) in enumerate(curves):
        k = levels.index(level)
        rows = part[part[factor] == level]
        summary = summarize(rows, ['shots']).set_index('shots').reindex(budgets)
        label = level_text(level, factor, rows.drop(columns=[by]) if by else rows, summary.n)       # the curve group names its own value
        selections = rows['sector_selection'].dropna().unique() if 'sector_selection' in rows else []
        admission_ls = plots.admission_linestyle(plots.selection_admission_scorer(selections[0])) if len(selections) == 1 else '-'
        if by == 'sector_selection':      # one curve group per selection: its admission score sets the line style, the level (a scorer) the marker
            label = f'{plots.level_label(value, by)}, {label}'
            color = plots.CYCLE[g % len(plots.CYCLE)]
            ls, marker = admission_ls, plots.SCORERS[level][2] if level in plots.SCORERS else 'osD^v'[k % 5]
        elif by:
            label = f'{plots.level_label(value, by)}, {label}'
            color = plots.scorer_style(value)[1] if by in ('scorer', 'method') and value in plots.SCORERS else plots.CYCLE[g % len(plots.CYCLE)]
            ls, marker = plots.LINESTYLES[k % len(plots.LINESTYLES)], plots.SCORERS[value][2] if value in plots.SCORERS else 'o'
        else:
            color = plots.scorer_style(level)[1] if scorer_factor and level in plots.SCORERS else plots.CYCLE[k % len(plots.CYCLE)]
            ls, marker = admission_ls, plots.SCORERS[level][2] if scorer_factor and level in plots.SCORERS else 'o'
        level_colors[str(level)] = color
        if as_bars:
            width = .8 / len(curves)
            h, sd = summary.geom_mean.to_numpy(float), summary.geom_sd_factor.fillna(1.0).to_numpy(float)
            ax.bar(np.arange(len(budgets)) + j * width, h, width, color=color, label=label, yerr=[h - h / sd, h * sd - h],
                   error_kw={'lw': .7}, hatch=HATCHES[k % len(HATCHES)] if by else None)
        else:
            xs = summary.index if x == 'shots' else summary[x]
            plots.curve(ax, xs, summary.geom_mean, **plots.uncertainty(summary, x, 'geom_mean'), color=color, label=label, marker=marker, ls=ls)
            if keep_points(study):
                points = replicate_points(rows, ['shots'])
                plots.replicates(ax, points[POINT_COLUMN[x]], points.err, color=color, marker=marker)
    if reference is not None and len(reference) and not as_bars:
        same = [frame[c].dropna().unique() for c in ('angles', 'senset', 'pp_rot')]
        if all(len(v) == 1 for v in same):
            rows = reference[(reference.angles == same[0][0]) & (reference.senset == same[1][0]) & (reference.pp_rot == same[2][0])]
            spin = frame['enforce_spin_symmetry'].dropna().unique() if 'enforce_spin_symmetry' in frame else []
            if len(spin) == 1 and 'enforce_spin_symmetry' in rows:      # the uniform baseline solved as the drawn runs (spin-targeted or not), when the study has it
                matching = rows[rows.enforce_spin_symmetry.fillna(False).astype(bool) == bool(spin[0])]
                rows = matching if len(matching) else rows
            if len(rows):
                summary = summarize(rows, ['shots']).sort_values('shots')
                label, color, marker = plots.scorer_style('uniform')
                omega = plots.seniority_set_text(rows.get('senset'))
                label = f'{label} over the seniority sectors {omega}' if omega else label
                plots.curve(ax, summary['shots'] if x == 'shots' else summary[x], summary.geom_mean, **plots.uncertainty(summary, x, 'geom_mean'),
                            color=color, marker=marker, label=plots.curve_label(f'{label} (reference)', angles=rows.get('angles'), counts=summary.n))
    if as_bars:
        ax.set_xticks(np.arange(len(budgets)) + .4 - .4 / max(len(curves), 1), [shots_label(b) for b in budgets])
        ax.set(yscale='log', xlabel=SHOTS, ylabel=ERROR)
        ax.axhline(study.chem_acc_ha, color='dimgray', ls=':', lw=.9)
    else:
        if x == 'mean_dim':
            dimension_lines(ax, study, str(frame.system.iloc[0]), frame, horizontal=False, colors=level_colors if factor == 'senset' else None)
        plots.loglog(ax, AXES[x], ERROR, chem=study.chem_acc_ha)


def draw_contrast(study: Study, spec: Mapping[str, Any], frame: pd.DataFrame, combos: list[dict[str, Any]], systems: list[str], *,
                  x: str = 'shots', reference: pd.DataFrame | None = None) -> Figure:
    """The declaration's panel grid: systems are columns; a single system wraps its panel rows into a grid instead of a thin strip."""
    cells = [(combo, system) for combo in combos for system in systems]
    columns = len(systems) if len(systems) > 1 else min(len(combos), 4)
    fig, axes = plots.grid(-(-len(cells) // columns), columns, panel=(4.4, 3.5))
    for ax, (combo, system) in zip(axes.flat, cells):
        panel = panel_rows(frame[frame.system == system], combo)
        ax.set_title(', '.join([plots.system_title(study, system), *(f'{plots.knob_title(c)} = {plots.level_label(v, c)}' if isinstance(v, (int, float, np.number)) and not isinstance(v, bool) else f'{plots.knob_title(c)} {plots.level_label(v, c)}' for c, v in combo.items())]),
                     fontsize=plots.TITLE_SIZE)
        if panel.empty:
            ax.set_visible(False)
        else:
            contrast_panel(ax, panel, spec, study, as_bars=bool(spec.get('bars')), x=x,
                           reference=None if reference is None else reference[reference.system == system])
    plots.hide_unused(axes, len(cells))
    scorers = list(dict.fromkeys(frame.scorer.dropna())) if 'scorer' in frame else []
    fixed = f'; shot allocation scorer: {plots.scorer_style(scorers[0])[0]}' if len(scorers) == 1 and spec['factor'] not in ('method', 'scorer') and 'scorer' not in {c for combo in combos for c in combo} else ''
    plots.legend_below(fig, axes, columns=2, title=plots.knob_title(spec['factor']) + fixed)
    return fig


def contrast_figures(study: Study, section: str, data: pd.DataFrame, output: Path) -> list[Made]:
    """One figure per declaration of ``section`` (``ablation``: one knob switched on and off; ``comparison``: categorical variants of a
    knob), with its two cost-axis companions when declared. Written to ``figures/<family>/<section>_<name>``."""
    family, made = CONTRAST_FAMILY[section], []
    paired = section == 'ablation'          # an ablation pairs replicates: its figure shows the replicates its tests read
    effects, tests = (read(output, 'ablation_by_shots'), read(output, 'ablation_tests')) if paired else (None, None)
    for spec in contrast_specs(study, section):
        frame, combos = ablation_grid(spec, data, paired=paired)
        name = contrast_name(section, spec)
        folder = spec.get('folder', family)          # a declaration may send its outputs elsewhere, e.g. `tests` for confirmatory checks
        systems = systems_of(study, frame)
        if not systems or not has_contrast(frame, spec):
            print(no_data_note(name, frame, spec))
            continue
        facts = contrast_text(study, spec, frame, contrast_rows(spec, data) if paired else None, effects, tests)
        description = (spec.get('description', f"Error against shots for each level of {spec['factor']}.") + ' ' + facts
                       + (' ' + band_note(study) if not spec.get('bars') else ' Error bars: one standard deviation of the log error over the replicates.'))
        selection = f'{section} {spec["name"]}: {filter_text(spec.get("filter", {}))}'
        views = [('_vs_shots', description, {})]
        if spec.get('dimension') and not spec.get('bars'):
            views += [('_vs_dimension', 'Against the diagonalized dimension: ' + description, {'x': 'mean_dim'})]
        uniform = data[data.method == 'uniform']
        for suffix, text, view in views:
            made.append(emit(draw_contrast(study, spec, frame, combos, systems, reference=uniform, **view), output, f'{folder}/{name}', text, frame, selection,
                             view=suffix))
    return made


def ablations(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """One figure per declared ablation (with its cost-axis companions when declared), then the residual Q-Q plots when asked for. The effect sizes of all
    of them are in ``tables/ablation_tests`` and ``ablation_effects_by_shots``."""
    return [*contrast_figures(study, 'ablation', data, output), *(residual_qq(output) if statistical_and_sampling_figures(study) else [])]


def comparisons(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """One figure per declared comparison (categorical variants of one knob: scorers, angle sources, frames, ...), in the diagnostics."""
    return contrast_figures(study, 'comparison', data, output)


def residual_label(rows: pd.DataFrame) -> str:
    """What one ablation's OLS residuals pool: its angle sources, rounds, scorers, systems and seniority sets (the blocks of the model)."""
    parts = [(prefix, plots.values_text(rows[column], factor)) for column, prefix, factor in
             (('angles', '', 'angles'), ('rounds', 'R=', None), ('scorer', 'scorer ', 'scorer'), ('system', 'system ', None), ('senset', 'set ', None)) if column in rows]
    return '; '.join(f'{prefix}{value}' for prefix, value in parts if value)


def residual_qq(output: Path) -> list[Made]:
    residuals = read(output, 'ablation_residuals')
    if residuals.empty:
        return []
    names = list(dict.fromkeys(residuals.ablation))
    cols = min(4, len(names))
    fig, axes = plots.grid(-(-len(names) // cols), cols, panel=(3.4, 3.6))
    for ax, name in zip(axes.flat, names):
        rows = residuals[residuals.ablation == name]
        probplot(rows.residual, dist='norm', plot=ax)
        ax.set_title(f'{name}\n' + textwrap.fill(residual_label(rows), 44), fontsize=6 * plots.FONT_SCALE)
        ax.set_ylabel('Log-error residual')
    plots.hide_unused(axes, len(names))
    return [emit(fig, output, 'ablations/residual_qq', 'Normal Q-Q plots of each ablation OLS residuals; each panel states the angle sources, rounds, scorers, systems and '
                 'seniority sets whose residuals it pools.', residuals, 'every declared ablation')]


# ── diagnostics ───────────────────────────────────────────────────────────────────────────────

def statistical_and_sampling_figures(study: Study) -> bool:
    """``[diagnostics] statistical_and_sampling_figures`` (off by default): the log-normality and residual Q-Q checks, the per-round and
    per-seniority shot shares and the runtime figure."""
    return bool(study.sections.get('diagnostics', {}).get('statistical_and_sampling_figures', False))


def diagnostics(study: Study, output: Path) -> list[Made]:
    selection = headline_selection(output)
    extra = (round_shares, seniority_shares, runtime, lognormality) if statistical_and_sampling_figures(study) else ()
    made = []
    for draw in (*extra, spin, seniority_weights, error_vs_funded_ucsf_states, sector_rounds):
        made += draw(study, output, selection)
    return made


def headline_text(selection: Mapping[str, Any]) -> str:
    """The selection a headline-scorer figure states; without a declared headline it draws every row."""
    return f'declared headline (benchmark.qsense: {filter_text(selection)})' if selection else 'every row (no benchmark.qsense headline is declared)'


def largest_budget(frame: pd.DataFrame) -> pd.DataFrame:
    """Each system's rows at its own largest shot budget."""
    return frame[frame.shots == frame.groupby('system').shots.transform('max')] if len(frame) else frame


def round_shares(study: Study, output: Path, selection: Mapping[str, Any]) -> list[Made]:
    """Zero-score states and funded states without new determinants, per adaptive round, at the largest budget."""
    metrics = largest_budget(restrict(read(output, 'round_metrics'), selection))
    if metrics.empty:
        return []
    metrics = add_scorer(metrics)
    extra = separating_knobs(metrics, ['system', 'scorer', 'rounds'])
    systems = systems_of(study, metrics)
    quantities = [('zero_score_share', 'Zero-score fraction of states'), ('funded_zero_new_share', 'Funded states without new determinants')]
    fig, axes = plots.grid(len(quantities), len(systems))
    for j, system in enumerate(systems):
        axes[0, j].set_title(f'{plots.system_title(study, system)}, {shots_label(metrics[metrics.system == system].shots.iloc[0])} shots', fontsize=plots.TITLE_SIZE)
        for i, (column, ylabel) in enumerate(quantities):
            ax = axes[i, j]
            here = metrics[metrics.system == system]
            rounds = sorted(here.rounds.dropna().unique())
            admission = admission_scorers(here)
            for _, rows in here.groupby(['scorer', 'rounds', *extra], sort=False, dropna=False):
                first = rows.iloc[0]
                label, color, marker = plots.scorer_style(first.scorer)
                mean = rows.groupby(['replicate', 'round'])[column].mean().groupby('round').mean()
                ls = (curve_linestyle(first.rounds, {}, admission, first.get('condition')) if admission else
                      plots.LINESTYLES[rounds.index(first.rounds) % len(plots.LINESTYLES)] if pd.notna(first.rounds) else '-')
                ax.plot(mean.index, mean.values, color=color, marker=marker, markersize=3, ls=ls,
                        label=plots.curve_label(label + plots.knobs_text(first, extra), rows, counts=[rows.replicate.nunique()]))
            ax.set(xlabel='Adaptive round', ylabel=ylabel, ylim=(0, 1))
    plots.legend_below(fig, axes, columns=2)
    return [emit(fig, output, 'diagnostics/round_shares', 'Per adaptive round: zero-score states and funded states that add no determinants (headline scorers).',
                 metrics, headline_text(selection))]


ROUND_CURVE = ['condition', 'scorer', 'rounds']      # one curve per experiment, scorer and round count


def error_vs_funded_ucsf_states(study: Study, output: Path, selection: Mapping[str, Any]) -> list[Made]:
    """Error of every round's intermediate diagonalization against the states funded so far, at each system's largest budget."""
    metrics = largest_budget(read(output, 'round_metrics'))
    if metrics.empty or not {'E0', 'E_ref'} <= set(metrics) or (metrics.E0 - metrics.E_ref).isna().all():
        return []
    metrics = add_scorer(metrics).assign(round_error=lambda f: (f.E0 - f.E_ref).abs())
    links, labels = read(output, 'round_run_links'), experiment_labels(study)
    extra = separating_knobs(metrics, ['system', *ROUND_CURVE])
    arms = list(dict.fromkeys(metrics[['condition', 'scorer', *extra]].astype(str).itertuples(index=False, name=None)))
    rounds = sorted(metrics.rounds.dropna().unique())
    admission = admission_scorers(metrics)
    systems = systems_of(study, metrics)
    fig, axes = panels(study, systems, panel=(5.0, 4.0))
    for j, system in enumerate(systems):
        ax, here = axes[0, j], metrics[metrics.system == system]
        ax.set_title(f'{plots.system_title(study, system)}, {shots_label(here.shots.iloc[0])} shots', fontsize=plots.TITLE_SIZE)
        for _, rows in here.groupby([*ROUND_CURVE, *extra], sort=False, dropna=False):
            first = rows.iloc[0]
            color = plots.CYCLE[arms.index(tuple(first[['condition', 'scorer', *extra]].astype(str))) % len(plots.CYCLE)]
            mean = rows.groupby('round').agg(funded=('n_funded_cumulative', 'mean'),
                                             error=('round_error', lambda e: geometric_summary(e)['geom_mean']))
            ls = (curve_linestyle(first.rounds, {}, admission, first.condition) if admission
                  else plots.LINESTYLES[rounds.index(first.rounds) % len(plots.LINESTYLES)])
            ax.plot(mean.funded, mean.error, color=color, ls=ls,
                    marker='o', markersize=3, label=plots.curve_label(labels.get(first.condition, first.condition)
                                                                      + plots.knobs_text(first, extra), rows, counts=[rows.replicate.nunique()]))
            final = links[links.history_file.isin(rows.history_file)].final_error.dropna() if len(links) else []
            ax.plot([mean.funded.iloc[-1]] * len(final), final, ls='', marker='*', mfc='none', color=color, markersize=8)
        plots.loglog(ax, 'UCSF states funded so far', ERROR, chem=study.chem_acc_ha)
    axes[0, 0].plot([], [], ls='', marker='*', mfc='none', color='gray', label='Final reported error (one star per post-sampling processing)')
    plots.legend_below(fig, axes, columns=2)
    return [emit(fig, output, 'diagnostics/error_vs_funded_ucsf_states',
                 'Per adaptive round: error of the intermediate diagonalization (geometric mean over replicates) against the number of UCSF '
                 'states that have received shots so far, at each system\'s largest budget; open stars: the final reported error.',
                 metrics, 'every experiment')]


def sector_rounds(study: Study, output: Path, selection: Mapping[str, Any]) -> list[Made]:
    """Per round and seniority sector: the new determinants and the shots, one grid per round count (rows: experiments), at the largest budget."""
    sectors = largest_budget(read(output, 'sector_shots'))
    if sectors.empty or 'new_dets_round' not in sectors:
        return []
    sectors = add_scorer(sectors)
    labels = experiment_labels(study)
    extra = separating_knobs(sectors, ['system', *ROUND_CURVE, 'lead_sen'])
    seniorities = sorted(sectors.lead_sen.dropna().unique())
    colors = dict(zip(seniorities, colormaps['viridis'](np.linspace(0, .9, len(seniorities)))))
    systems = systems_of(study, sectors)
    made = []
    for count in sorted(sectors.rounds.dropna().unique()):
        at = sectors[sectors.rounds == count]
        arms = list(at.groupby(['condition', 'scorer', *extra], sort=False, dropna=False))
        for column, ylabel, what in (('new_dets_round', 'New determinants', 'new determinants added to the bag'), ('shots_round', 'Shots', 'shots')):
            fig, axes = plots.grid(len(arms), len(systems), panel=(3.4, 2.4))
            for i, (_, arm) in enumerate(arms):
                first = arm.iloc[0]
                for j, system in enumerate(systems):
                    ax, here = axes[i, j], arm[arm.system == system]
                    for sen, rows in here.groupby('lead_sen'):
                        mean = rows.groupby('round')[column].mean()
                        ax.plot(mean.index, mean.values, color=colors[sen], marker='o', markersize=3, label=f'Seniority {int(sen)}')
                    ax.set_yscale('symlog', linthresh=1)
                    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
                    ax.set(xlabel='Adaptive round', ylabel=ylabel)
                    ax.set_title(f'{plots.system_title(study, system)}: {labels.get(first.condition, first.condition)}'
                                 + plots.knobs_text(first, extra), fontsize=plots.TITLE_SIZE * .8)
            plots.legend_below(fig, axes, columns=len(seniorities))
            made.append(emit(fig, output, f'diagnostics/sector_{column}_rounds{int(count)}',
                             f'Per adaptive round and seniority sector, at {int(count)} rounds: the {what} (mean over replicates), one row per experiment, '
                             f'at each system\'s largest budget.', at, 'every experiment'))
    return made


def seniority_shares(study: Study, output: Path, selection: Mapping[str, Any]) -> list[Made]:
    """Share of the final shots each seniority sector received, against the uniform-over-states share."""
    shares = largest_budget(restrict(read(output, 'sector_shots_summary'), selection))
    if shares.empty:
        return []
    shares = add_scorer(shares)
    extra = separating_knobs(shares, ['system', 'scorer', 'rounds', 'lead_sen'])
    systems = systems_of(study, shares)
    fig, axes = panels(study, systems)
    for j, system in enumerate(systems):
        ax = axes[0, j]
        g = shares[shares.system == system]
        sectors = sorted(g.lead_sen.dropna().unique())
        uniform = g.groupby('lead_sen').uniform_share.mean().reindex(sectors)
        entries = [('Uniform over states', '#bbbbbb', uniform, None)]
        rounds = sorted(shares.rounds.dropna().unique())
        for _, s in g.groupby(['scorer', 'rounds', *extra], sort=False, dropna=False):
            first = s.iloc[0]
            label, color, _ = plots.scorer_style(first.scorer)
            entries.append((plots.curve_label(label + plots.knobs_text(first, extra), s, counts=s.n_replicates), color,
                            s.groupby('lead_sen').cumulative_share.mean().reindex(sectors),
                            HATCHES[rounds.index(first.rounds) % len(HATCHES)] if pd.notna(first.rounds) else None))
        width = .8 / len(entries)
        for k, (label, color, values, hatch) in enumerate(entries):
            ax.bar(np.arange(len(sectors)) + k * width, values, width, color=color, label=label, hatch=hatch, edgecolor='white')
        ax.set_xticks(np.arange(len(sectors)) + .4 - width / 2, [str(int(s)) for s in sectors])
        ax.set(xlabel='Seniority', ylabel='Share of shots')
    plots.legend_below(fig, axes, columns=2)
    return [emit(fig, output, 'diagnostics/seniority_shot_share', 'Share of the final cumulative shots per seniority sector, against uniform-over-states.',
                 shares, headline_text(selection))]


def runtime(study: Study, output: Path, selection: Mapping[str, Any]) -> list[Made]:
    """Wall time of a sample plus its processing against shots for the declared headline scorers (the one runtime figure; the other cuts are in
    ``csv/runtime_summary.csv``)."""
    times = restrict(read(output, 'runtime_summary'), selection)
    times = times[(times.metric == 't_end_to_end') & times.geom_mean.notna()] if len(times) else times
    if times.empty:
        return []
    times = add_scorer(times)
    systems = systems_of(study, times)
    fig, axes = panels(study, systems)
    styles = line_styles(times)
    for j, system in enumerate(systems):
        scorer_curves(axes[0, j], times[times.system == system], 'shots', 'geom_mean', styles=styles)
        plots.loglog(axes[0, j], SHOTS, RUNTIME)
    plots.legend_below(fig, axes)
    return [emit(fig, output, 'diagnostics/runtime_vs_shots', f'Wall time of a sample plus its processing against shots (headline scorers). {RUNTIME_CAVEAT}', times,
                 headline_text(selection), result=False)]


def spin(study: Study, output: Path, selection: Mapping[str, Any]) -> list[Made]:
    """Which replicates report the target spin state: one heatmap per system, a row per scorer, round count and angle source of the
    main-analysis subset, a column per shot budget; the colour is the fraction of replicates in the target spin state, the cell reads ``k/n``."""
    cells = read(output, 'spin_fractions')
    if cells.empty:
        return []
    systems = systems_of(study, cells)
    if not systems:
        return []
    order = {scorer: i for i, scorer in enumerate(plots.SCORERS)}
    extra = separating_knobs(cells, SPIN_CELL)            # the knobs spin_fractions kept apart (a sector-growth arm, ...): one row each
    row_keys = ['condition', 'angles', 'scorer', 'rounds', *extra]
    several = cells.groupby(['system', 'angles', 'scorer', 'rounds', *extra], dropna=False).condition.nunique().gt(1).any()
    labels = experiment_labels(study)
    fig, axes = plots.grid(1, len(systems), panel=(5.6, .5 * cells.groupby('system').apply(lambda g: len(g[row_keys].drop_duplicates()),
                                                                                         include_groups=False).max() + 1.6))
    image = None
    for j, system in enumerate(systems):
        ax, g = axes[0, j], cells[cells.system == system]
        ax.set_title(plots.system_title(study, system), fontsize=plots.TITLE_SIZE)
        keys = g[row_keys].drop_duplicates()
        keys = keys.assign(rank=keys.scorer.map(lambda scorer: order.get(scorer, len(order)))).sort_values(['angles', 'rank', 'rounds'], kind='stable', na_position='first')
        budgets = sorted(g.shots.unique())
        grid = np.full((len(keys), len(budgets)), np.nan)
        for r, (_, key) in enumerate(keys.iterrows()):
            row = panel_rows(g, {c: key[c] for c in row_keys})
            for c, shots in enumerate(budgets):
                cell = row[row.shots == shots]
                if len(cell):
                    grid[r, c] = cell.fraction.iloc[0]
                    ax.text(c, r, f'{int(cell.n_target.iloc[0])}/{int(cell.n.iloc[0])}', ha='center', va='center', fontsize=7)
        image = ax.imshow(grid, aspect='auto', cmap='RdYlGn', vmin=0, vmax=1)
        ax.set_xticks(range(len(budgets)), [shots_label(b) for b in budgets])
        ax.set_yticks(range(len(keys)), [textwrap.fill(plots.curve_label(plots.scorer_style(k.scorer)[0] + plots.knobs_text(k, extra), angles=k.angles,
                                                                         rounds=None if pd.isna(k.rounds) else k.rounds)
                                                       + (f', {labels.get(k.condition, k.condition)}' if several else ''), 45)     # wrapped: never wider than a panel
                                         for _, k in keys.iterrows()], fontsize=7)
        ax.set(xlabel=SHOTS)
        ax.tick_params(length=0)
    fig.colorbar(image, ax=axes.ravel().tolist(), shrink=.8, label='Fraction of replicates in the target spin state')
    wrong = cells[cells.fraction < 1]
    found = (f' Result: {len(wrong)} of {len(cells)} cells have a replicate outside the target spin state'
             + (f' (lowest fraction {wrong.fraction.min():.2g}).' if len(wrong) else '.'))
    return [emit(fig, output, 'diagnostics/spin', 'Replicates whose reported energy is in the target spin state, per scorer, round count and angle source: colour is the fraction, '
                 'a row per combination of the settings that differ; each cell reads k/n (k replicates of n with a known spin whose <S^2> is within 1e-3 of S(S+1); a replicate with any wrong-spin run counts as wrong).' + found,
                 cells, subset_selection(study))]


def lognormality(study: Study, output: Path, selection: Mapping[str, Any]) -> list[Made]:
    """Standardized within-cell errors and log errors against a normal (descriptive, pooled over cells)."""
    values = read(output, 'normality_qq_values')
    if values.empty:
        return []
    systems = systems_of(study, values)
    fig, axes = plots.grid(2, len(systems))
    for j, system in enumerate(systems):
        for i, scale in enumerate(('raw', 'log')):
            v = values[(values.system == system) & (values.scale == scale)].standardized_value
            if len(v) >= 3:
                probplot(v, dist='norm', plot=axes[i, j])
            axes[i, j].set_title(f'{plots.system_title(study, system)}: {scale} error', fontsize=plots.TITLE_SIZE)
            axes[i, j].set_ylabel('Standardized within cell')
    return [emit(fig, output, 'diagnostics/lognormality', 'Pooled normal Q-Q of standardized within-cell errors and log errors (descriptive).', values,
                 'every cell with enough replicates')]


def seniority_weights(study: Study, output: Path, selection: Mapping[str, Any]) -> list[Made]:
    """Probability weight of each seniority sector of the FCI ground state and of the DMRG ground states at the declared bond
    dimensions, per orbital frame (bars; linear scale above, logarithmic below)."""
    weights = read(output, 'seniority_weights')
    if weights.empty:
        return []
    systems = systems_of(study, weights)
    fig, axes = panels(study, systems, rows=2, panel=(5.0, 3.2))
    for j, system in enumerate(systems):
        g = weights[weights.system == system]
        frames, sources = list(dict.fromkeys(g.frame)), list(dict.fromkeys(g.source))
        sectors = sorted(g.seniority.unique())
        combos = list(dict.fromkeys(zip(g.source, g.frame)))
        width = .8 / len(combos)
        for i, log in enumerate((False, True)):
            ax = axes[i, j]
            for k, (source, frame) in enumerate(combos):
                values = g[(g.source == source) & (g.frame == frame)].set_index('seniority').weight.reindex(sectors)
                ax.bar(np.arange(len(sectors)) + k * width, values.where(values > 0) if log else values, width,
                       color=plots.CYCLE[frames.index(frame) % len(plots.CYCLE)], hatch=HATCHES[sources.index(source) % len(HATCHES)],
                       edgecolor='white', label=f'{source}, {frame} frame')
            ax.set_xticks(np.arange(len(sectors)) + .4 - width / 2, [str(int(s)) for s in sectors])
            ax.set(xlabel='Seniority', ylabel='Probability weight of the sector')
            if log:
                ax.set(yscale='log', ylim=(1e-8, 2))
            else:
                ax.set_ylim(0, 1)
    plots.legend_below(fig, axes, columns=2)
    versions = sorted(set(weights.block2.dropna().astype(str))) if 'block2' in weights else []
    return [emit(fig, output, 'diagnostics/seniority_weights', 'Probability weight in each seniority sector of the FCI ground state and of the DMRG ground states at low bond '
                 'dimension (BD), per orbital frame (bars; linear scale above, logarithmic below). ' + describe_dmrg(', '.join(versions) or None), weights,
                 'every declared frame; DMRG bond dimensions from [diagnostics]')]


# ── entry point ───────────────────────────────────────────────────────────────────────────────

def run(study: Study, runs: pd.DataFrame, *, output_dir: str | Path | None = None, provenance: Provenance | None = None) -> pd.DataFrame:
    """Draw every family and write the ``.tex`` next to each figure and ``figures/all_figures.tex``; writes ``csv/figures_index.csv``
    (figure, description) and returns it. ``provenance`` (built by the report) states the code regimes of the data in the captions."""
    output = Path(output_dir or study.output_dir)
    data = prepare(runs, study)
    _STUDY[:] = [study]
    plots.LEGEND_ANGLES = data['angles'].dropna().nunique() > 1 if 'angles' in data else True
    _SPIN_TARGETED.clear()
    if 'enforce_spin_symmetry' in data:
        _SPIN_TARGETED.update(data.groupby('condition')['enforce_spin_symmetry'].agg(lambda v: bool(v.fillna(False).astype(bool).all())))
    made = [*benchmark(study, data, output), *ablations(study, data, output),
            *comparisons(study, data, output), *diagnostics(study, output)]
    provenance = provenance or Provenance.build(study, {})
    (output / 'figures').mkdir(parents=True, exist_ok=True)
    (output / 'csv').mkdir(parents=True, exist_ok=True)
    for entry in made:
        write_figure_tex(output / 'figures' / entry.name, entry.description, provenance.caption(entry.data, entry.selection, entry.result))
    (output / 'figures' / 'all_figures.tex').write_text(all_figures_tex([entry.name for entry in made]))
    index = pd.DataFrame([(entry.name, entry.description) for entry in made], columns=['figure', 'description'])
    index.to_csv(output / 'csv' / 'figures_index.csv', index=False)
    return index
