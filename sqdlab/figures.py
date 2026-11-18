"""The curated figures of a study: a handful of families, each one function over the run table or the
CSVs the analysis modules wrote, faceted only by the knobs that vary in the data.

    figures/benchmark/     the declared headline scorer (exact PT at the study's default R) against UCJ-SQD, HCI and non-adaptive uniform
                           shot allocation over every state (in every benchmark error figure), with adaptive sampling over a fixed set of
                           sectors when ``[benchmark.fixed_sectors]`` declares it, the headline with flat draws within each state when
                           ``[benchmark.flat_draws_within_each_state]`` declares it and the headline's sector admission with shots uniform
                           over the active states when ``[benchmark.uniform_shots_over_active_states]`` declares it, error against shots and
                           against dimension, one panel per system; the same against every QSENSE configuration [benchmark.variants] keeps
                           (the variants figures); UCJ reps, HCI seeds
    figures/ablations/     one figure per declared ``[[ablation]]`` (one knob switched on/off; ``curves_by`` draws e.g. the scorers as curves)
    figures/diagnostics/   every scorer at every round count (error against shots and dimension), one figure per declared ``[[comparison]]``
                           (categorical variants of one knob); one figure per system (owner, 2026-10-24: more figures, not more panels) of the
                           wrong-spin heatmap, seniority weights, round errors against funded states (and the number of UCSF states), the
                           per-round sector shots and new determinants; one figure per number of rounds R (a row per system, a column per score)
                           of the round scores (mean and median of the allocation and the two admission scores per round) and their
                           distribution; with ``[diagnostics] statistical_and_sampling_figures = true`` also round shares, seniority shot share,
                           runtime, log-normality and residual Q-Q; with ``[diagnostics] subspace_state_analyses = true`` (sqdlab.round_states)
                           one figure per R (a panel per system on one scale) of the infidelity of psi_0 by round, the expected subspace energy by
                           round and the infidelity against it, the final state after the rotation as stars; with ``[diagnostics]
                           baseline_state_analyses = true`` (sqdlab.baseline_states) the first two also draw the UCJ circuit state, the UCJ-SQD
                           final states and the HCI state nearest each final subspace in size

Most figures have systems as columns; each is written as PDF and PNG, with a ``.tex`` next to it (``sqdlab.provenance``). Curves are
geometric means over independent replicates with a band of one geometric standard deviation; a legend names what tells its curves apart,
and what they share (rounds, angle source, replicate counts, ...) goes to the box above the figure and to the caption (``plots.legend_below``).
Every dimension plot draws a dotted line for the Hilbert-space dimension and a dashed one for the full seniority sectors of each set in use,
named on the line. Line styles follow one convention: the smallest round count is solid, the next dashed (``line_styles``); in a figure of
sector-admission runs the line style is the admission score instead, and the round count is told apart by colour (one scorer) or open
markers (the variants figure); several uniform-sampling seniority sets differ by line style; UCJ-SQD is a solid black line, HCI dotted. The
two headline figures give every curve its own colour and marker (``plots.HEADLINE_STYLES``, :func:`headline_curve_styles`). Nothing
is pooled across settings: a setting that varies inside a panel is an error in the declaration, not something the figure averages over.
"""
from __future__ import annotations
from collections.abc import Mapping
import itertools
import os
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
from matplotlib.transforms import blended_transform_factory, offset_copy
from scipy.stats import probplot
from . import plots
from .analysis import (ablation_grid, add_scorer, contrast_rows, has_contrast, main_subset, no_data_note, panel_rows, prepare, replicate_points, restrict,
                       sector_kind_by_condition, sector_kinds, select, separating_knobs, shots_label, summarize, summarize_cells)
from .benchmark import CURVE, role_curves, role_points, ucj_role
from .diagnose import SPIN_CELL
from .dmrg import describe as describe_dmrg
from .config import CONTRAST_FAMILY, Study, contrast_name, contrast_specs
from .provenance import Provenance, all_figures_tex, contrast_text, write_figure_tex
from .rounds import SCORE_BIN_EDGES, sector_share_summary
from .seniority import dimension_lines as sector_dimension_lines
from .stats import geometric_summary
from .store import headline_selection, manifest, read, read_rounds

SHOTS = 'Shots'
ERROR = 'Absolute energy error (Ha)'
DIMENSION = 'Diagonalized dimension'
RUNTIME = 'Wall time per calculation (s)'
RUNTIME_CAVEAT = ('Wall times are subprocess times as recorded; the load of the machine at the time (other sweep drivers, memory pressure) '
                  'is not recorded, so compare levels measured together rather than read them as an absolute cost.')
DIMENSION_COLORS = ('#cc79a7', '#8c564b', '#17becf', '#7f7f7f')      # one per seniority set (cycled) when the figure does not colour by set; the Hilbert space is black
HCI_MARKERS = '.x+*'                                                  # one per orbital frame
HCI_SEED_MARKERS = {'hf': 'o', 'af': 's'}                             # markers only ([benchmark.hci] lines = false): one per seed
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
    conditions: tuple[str, ...] = ()        # the box's lines, when the study puts them in the caption (fixed_conditions_in_caption)
    replicates: tuple[str, ...] = ()        # the exact replicate (seed) counts, in the box and the caption (owner, 2026-10-26)


FIXED_COLUMNS = ('csf_space', 'ucsf_space', 'senset', 'angles', 'theta_ref', 'orbene', 'pp_rot', 'window', 'beta', 'exploration', 'adaptation', 'rounds',
                 'round1_budget_share', 'initial_sectors', 'sector_expansions', 'sector_step', 'round1_share')
_STUDY: list[Study] = []      # the study being drawn (set by ``run``): ``emit`` puts its fixed conditions on every figure
_SPIN_TARGETED: dict[str, bool] = {}      # experiment -> whether its solves were spin-targeted (set by ``run``; main.py targets the singlet only)
_SECTOR_KINDS: dict[str, frozenset[str]] = {}      # experiment -> fixed and/or expanding sectors (set by ``run``; ``analysis.sector_kind_by_condition``)
_REPORT_PREFIX: list[str] = []      # the prefix of the report's own files, its csv/ among them (set by ``run``; ``plots.report_prefix``)
# Settings a row without a value does not make vary: such a row is not a QSENSE run (UCJ-SQD, HCI), so the setting can still be fixed
NOT_APPLICABLE_WHEN_MISSING = ('angles',)


def _fixed_value(column: str, value: Any) -> str:
    if column == 'initial_sectors':      # '0-2' or, read back from a CSV, 0.0
        return '{' + plots.level_label(value).replace('-', ', ') + '}'
    return plots.level_label(value, column)


def fixed_conditions_lines(study: Study | None, data: pd.DataFrame | None) -> list[str]:
    """What a figure holds fixed: the study's declared lines, then each setting that takes one value in the figure's rows (``label: value``), or one
    value per system when it is constant within each system but differs between them (the initial sectors, for instance). A setting that varies inside a system is
    drawn in the figure (an axis, a curve, a panel) and is left out."""
    lines = list(study.fixed_conditions) if study is not None else []
    if data is None or not len(data) or 'system' not in data:
        return lines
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
            if column == 'angles' and plots.UNNAMED_ANGLES in {a for v in per_system.values() for a in v}:     # the legends leave it unnamed
                lines.append(f'{plots.knob_title(column)}: {plots.level_label(plots.UNNAMED_ANGLES, column)} unless a legend entry names another source')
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
    return lines


def emit(fig: Figure, output: Path, name: str, description: str, data: pd.DataFrame | None = None, selection: str = '', view: str = '',
         result: bool = True, notes: tuple[str, ...] = (), replicates: tuple[str, ...] = (), box: bool = True) -> Made:
    """Write ``figures/<name>.pdf`` and ``.png`` (``name`` is ``<family>/<figure>``, the figure prefixed with the study's system and the sector kinds
    of the adaptive curves ``data`` holds (``plots.name_prefix``, ``analysis.sector_kinds``), extended by the angle sources and bandit windows of
    ``data`` (``plots.tagged``) and then the ``view``, e.g. ``_vs_shots``) and return the record whose ``.tex`` and index entry use the same name.
    The panel titles get the sector kinds after the system name. ``notes``: lines the box adds to the fixed conditions. ``replicates``: the exact
    replicate or seed counts of a figure whose legend does not carry them as curve labels (seed_lines); the counts the legend gave up
    (plots.shared_legend_parts, as count_lines formats them) join them, and both the box and the caption state them. ``box``: False leaves the
    box out and puts its lines in the caption, as ``fixed_conditions_in_caption`` does for every figure."""
    study = _STUDY[-1] if _STUDY else None
    kinds = sector_kinds(data, _SECTOR_KINDS) if data is not None else set()
    name = plots.prefixed(plots.tagged(name, data) + view, plots.name_prefix(study, kinds) if study is not None else '')
    if study is not None:
        plots.mark_sector_kinds(fig, study, kinds)
    fixed = fixed_conditions_lines(study, data)
    moved = getattr(fig, 'shared_legend_parts', [])
    counts = (*replicates, *count_lines(moved))
    lines = [*fixed, *notes, *shared_lines(moved, fixed)]
    conditions: tuple[str, ...] = ()
    if not box or (study is not None and study.fixed_conditions_in_caption):        # the counts are in the caption already
        conditions = tuple(lines)
    else:
        plots.fixed_box(fig, [*lines, *counts])
    plots.name_reference_lines(fig)
    plots.save(fig, Path(output) / 'figures' / name)
    return Made(name, description, data, selection, result, conditions, counts)


def shared_lines(moved: list[tuple[str, str, str]], fixed: list[str]) -> list[str]:
    """The parts the legend left out because its curves share them (plots.shared_legend_parts), as box lines: those of every curve as they are,
    the others after the curve they belong to (``UCJ-SQD: reps = 3, split spins on``; in brackets after a name with a colon); a round count the
    box already states as R is left out."""
    rounds_stated = any(re.search(r'\$R\$: \d', line) for line in fixed)
    grouped: dict[str, list[str]] = {}
    for curves, kind, text in moved:
        if not (kind == '# round' and rounds_stated) and kind not in plots.REPLICATE_KINDS:
            grouped.setdefault(curves, []).append(text)
    return [(f'{curves} ({", ".join(texts)})' if ': ' in curves else f'{curves}: {", ".join(texts)}') if curves else ', '.join(texts)
            for curves, texts in grouped.items()]


def count_lines(moved: list[tuple[str, str, str]]) -> list[str]:
    """The replicate and seed counts the legend gave up (plots.REPLICATE_KINDS; each with its curve's legend entry) as one line per kind,
    exact (owner, 2026-10-26: no ranges): the most common count, then the curves with another, named in quotes since legend entries hold commas
    (``Replicates: 3; 5 for “UCJ-SQD”``; a count that changes with the budget as ``3 (5 at 1e8)``); without a most common count, each
    with its curves (``Replicates: 5 for “UCJ-SQD”; 3 for “PT”``)."""
    lines = []
    for kind in plots.REPLICATE_KINDS:
        per_curve = {curve: re.sub(r'^(\S+) (?:replicates?|seeds?)\b', r'\1', text) for curve, k, text in moved if k == kind}
        if not per_curve:
            continue
        groups: dict[str, list[str]] = {}
        for curve, value in per_curve.items():
            groups.setdefault(value, []).append(curve)
        common, *others = sorted(groups, key=lambda value: -len(groups[value]))
        noun = 'Replicates' if kind == '# replicate' else 'Seeds'
        named = lambda values: '; '.join(f'{value} for ' + ', '.join(f'\u201c{c}\u201d' for c in groups[value]) for value in values)     # noqa: E731
        if others and len(groups[common]) == len(groups[others[0]]):          # no most common count: each with its curves
            lines.append(f'{noun}: {named([common, *others])}')
        else:
            lines.append(f'{noun}: {common}' + (f'; {named(others)}' if others else ''))
    return lines


def seed_lines(panels: list[tuple[Any, Any, str, pd.DataFrame]], column: str = 'seed', noun: str = 'Seeds') -> list[str]:
    """The exact seed (or run) count of every shot budget of a figure with a panel per system and experiment (panels as round_count_panels
    gives them): ``Seeds: 1e5: 2; 1e8: 2 (N2 1.10 Å, N2 1.50 Å), 3 (N2 2.50 Å)`` (owner, 2026-10-26: exact counts in the box and caption)."""
    per_budget: dict[float, dict[int, list[str]]] = {}
    for _, _, title, rows in panels:
        for shots, cell in rows.groupby('shots'):
            per_budget.setdefault(shots, {}).setdefault(int(cell[column].nunique()), []).append(' '.join(title.split()))
    if not per_budget:
        return []
    texts = []
    for shots in sorted(per_budget):
        counts = per_budget[shots]
        texts.append(f'{shots_label(shots)}: ' + (str(next(iter(counts))) if len(counts) == 1 else
                                                  ', '.join(f'{n} ({", ".join(titles)})' for n, titles in sorted(counts.items()))))
    return [f'{noun}: ' + '; '.join(texts)]


def csv_file(name: str) -> str:
    """``csv/<name>.csv`` as a caption names it: with the report's prefix, which the report gives every csv file once it is written
    (``report.prefix_files``)."""
    return f'csv/{plots.prefixed(name, _REPORT_PREFIX[-1] if _REPORT_PREFIX else "")}.csv'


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


def short_scorer_notes(frame: pd.DataFrame) -> tuple[str, ...]:
    """The box line that says what ``PT`` is, for a headline figure that names exact PT so (``plots.SHORT_SCORERS``)."""
    scorers = set(frame['scorer'].dropna()) & set(plots.SHORT_SCORERS) if 'scorer' in frame else set()
    if not scorers:
        return ()
    return (plots.SHORT_SCORER_NOTE + (', without amplitude access' if scorers == {'en_noamp'} else ''),)


def allocation_and_draw_notes(uniform: pd.DataFrame, flat: pd.DataFrame, uniform_active: pd.DataFrame | None = None) -> tuple[str, ...]:
    """The box lines of a headline figure that define its two axes once (owner, 2026-11-10): the shot allocation across states, when the
    figure draws uniform shot allocation (and uniform over the active states, ``uniform_active``; 2026-11-12), and the draws within each
    state, when it draws flat draws beside |c|^2."""
    return (((plots.UNIFORM_ALLOCATION_NOTE,) if len(uniform) else ())
            + ((plots.UNIFORM_OVER_ACTIVE_STATES_NOTE,) if uniform_active is not None and len(uniform_active) else ())
            + ((plots.DRAW_LAW_NOTE,) if len(flat) else ()))


def seniority_sets(frame: pd.DataFrame) -> list[str]:
    """The seniority sets of ``frame``'s rows, in order of appearance."""
    return list(dict.fromkeys(frame['senset'].dropna().astype(str))) if 'senset' in frame else []


def colored_sets(frame: pd.DataFrame, admission: Mapping[str, str] | None, styles: Mapping[Any, int]) -> list[str]:
    """The seniority sets the curves of ``frame`` are coloured by (owner, 2026-10-25): two or more, of one scorer at one round count, in a figure
    whose line style is not the admission score; else none (the scorer keeps its colour)."""
    sets = seniority_sets(frame)
    return sets if len(sets) > 1 and not admission and len(styles) <= 1 and frame['scorer'].nunique() == 1 else []


def selection_text(condition: Any, senset: Any, frame: pd.DataFrame, experiments: Mapping[str, str], admission: Mapping[str, str] | None) -> str | None:
    """Which states an adaptive curve of ``frame`` could fund, the first part of its legend entry (owner, 2026-10-22: the sector admission
    scorer, then the shot allocation scorer): its experiment's label when the experiment admits sectors; else its seniority sectors when the
    curves span several sets; else its experiment's label when the curves span several experiments; else nothing (one experiment)."""
    if admission and condition in admission:
        return experiments.get(condition, condition)
    if len(seniority_sets(frame)) > 1 and not admission:      # beside an admission curve a fixed-sector curve keeps its experiment's label ("Fixed sectors ...", owner, 2026-10-26)
        return f'adaptive sampling over the seniority sectors {plots.seniority_set_text(senset)}'
    return experiments.get(condition, condition) if frame['condition'].nunique() > 1 else None


def scorer_curves(ax: Axes, frame: pd.DataFrame, x: str, y: str, *, experiments: Mapping[str, str] | None = None,
                  styles: Mapping[Any, int] | None = None, points: pd.DataFrame | None = None, headline: bool = False,
                  admission: Mapping[str, str] | None = None, colors_by_set: Mapping[str, str] | None = None,
                  curve_styles: Mapping[tuple[Any, Any], tuple[str, str]] | None = None) -> None:
    """One curve per (experiment, seniority set, scorer, rounds, angle source): the scorer sets colour and marker, the round count the
    line style (:func:`line_styles`; the admission score instead when ``admission`` is given, :func:`curve_linestyle`). When one scorer's curves
    span several seniority sets (:func:`colored_sets`; the headline of a study that compares sets) the set sets the colour instead
    (``colors_by_set``: the whole figure's, so each set keeps its colour in every panel; owner, 2026-10-25); when the admission score holds the line style and one
    scorer runs at several round counts, the round count sets the colour (owner, 2026-10-26). ``curve_styles`` ((experiment, scorer, rounds) -> colour
    and marker, :func:`headline_curve_styles`) overrides both for the curves it names (the headline figures). The legend entry names the states the
    curve could fund (:func:`selection_text`; ``experiments`` maps a condition to its label), then the shot allocation scorer (``headline``:
    exact PT as ``PT``), the rounds, replicates and any angle source but the study's own (``plots.curve_label``); uniform sampling names its
    seniority sectors. ``styles`` (from :func:`line_styles` of the whole figure) keeps a line style the same in every panel. Shaded bands: one
    standard deviation over the replicates (:func:`plots.uncertainty`); ``points`` (``analysis.replicate_points``) adds each curve's replicates."""
    keys = [c for c in ('condition', 'senset', 'scorer', 'rounds', 'angles') if c in frame]
    styles = styles if styles is not None else line_styles(frame)
    by_rounds = bool(admission) and len(styles) > 1 and frame['scorer'].nunique() == 1
    for key, g in frame.groupby(keys, dropna=False, sort=False):
        row = dict(zip(keys, key))
        _, color, marker = plots.scorer_style(row['scorer'])
        ls = curve_linestyle(row.get('rounds'), styles, admission, row.get('condition'))
        if colors_by_set:
            color = colors_by_set.get(str(row['senset']), color)
        elif by_rounds and pd.notna(row.get('rounds')):
            color = plots.split_colors(sorted(styles), color).get(str(row['rounds']), color)
        color, marker = (curve_styles or {}).get((row.get('condition'), row['scorer'], row.get('rounds')), (color, marker))
        if row['scorer'] == 'uniform':
            text = plots.uniform_label(g.get('senset'))
        else:
            selection = selection_text(row.get('condition'), row.get('senset'), frame, experiments or {}, admission) if 'condition' in frame else None
            text = '; '.join(t for t in (selection, plots.allocation_label(row['scorer'], short=headline)) if t)
        plots.curve(ax, g[x], g[y], **plots.uncertainty(g, x, y), label=plots.curve_label(text, g), color=color, ls=ls, marker=marker)
        draw_points(ax, points, g, x, y, color=color, marker=marker)


def variant_curves(ax: Axes, frame: pd.DataFrame, x: str, y: str, *, colors: Mapping[str, str], experiments: Mapping[str, str], headline: set[str],
                   styles: Mapping[Any, int], points: pd.DataFrame | None = None, admission: Mapping[str, str] | None = None) -> None:
    """One curve per (experiment, scorer, rounds, angle source) of the variants figure: the experiment sets the colour (``colors``, the same in
    every panel), the scorer the marker, the round count the line style (:func:`line_styles`; the admission score instead when ``admission``
    is given, :func:`curve_linestyle`, and then every round count but the smallest has open markers). The legend names the experiment (its
    sector selection), and the headline's experiment as such, then the shot allocation scorer."""
    keys = [c for c in ('condition', 'scorer', 'rounds', 'angles') if c in frame]
    for key, g in frame.groupby(keys, dropna=False, sort=False):
        row = dict(zip(keys, key))
        label, marker = plots.allocation_label(row['scorer']), plots.scorer_style(row['scorer'])[2]
        ls = curve_linestyle(row.get('rounds'), styles, admission, row.get('condition'))
        name = experiments.get(row['condition'], row['condition']) + (' (headline)' if row['condition'] in headline else '')
        color = colors[row['condition']]
        hollow = bool(admission) and styles.get(None if pd.isna(row.get('rounds')) else row.get('rounds'), 0) > 0
        plots.curve(ax, g[x], g[y], **plots.uncertainty(g, x, y), label=plots.curve_label(f'{name}; {label}', g), color=color, ls=ls, marker=marker,
                    hollow=hollow)
        draw_points(ax, points, g, x, y, color=color, marker=marker)


def uniform_curve(ax: Axes, frame: pd.DataFrame, x: str, y: str, *, points: pd.DataFrame | None = None, sets: list[str] | None = None,
                  style: tuple[str, str] | None = None) -> None:
    """Non-adaptive uniform shot allocation over every state of the seniority set (no rounds, no sector growth), at the headline's settings: the
    reference every benchmark error figure draws (the ``uniform`` rows of ``csv/cells.csv``), a curve per seniority set (a headline over
    several sets may have uniform runs of more than one; their line styles tell them apart, in the order ``sets`` gives: the whole figure's,
    so a set keeps its style in every panel). ``style``: colour and marker instead of the uniform scorer's (the headline figures)."""
    color, marker = style or plots.scorer_style('uniform')[1:]
    order = sets or seniority_sets(frame)
    for senset, rows in frame.groupby('senset', sort=False) if 'senset' in frame else [(None, frame)]:
        k = order.index(str(senset)) if str(senset) in order else 0
        plots.curve(ax, rows[x], rows[y], **plots.uncertainty(rows, x, y), color=color, ls=plots.LINESTYLES[k % len(plots.LINESTYLES)],
                    marker=marker, label=plots.curve_label(plots.uniform_label(rows.get('senset')), rows))
        draw_points(ax, points, rows, x, y, color=color, marker=marker)


def ucj_best(output: Path, study: Study | None = None) -> pd.DataFrame:
    """The best-reps UCJ-SQD rows the benchmark figures draw: one curve per UCJ experiment (orbital frame), in the study's declaration order (each
    experiment keeps its style), else the headline's (rows of csv/ucj_variants.csv by role)."""
    ucj = read(output, 'ucj_variants')
    curves = ucj_role(ucj, 'best_by_source')
    if not len(curves):
        return ucj_role(ucj, 'headline_best')
    declared = {name: i for i, name in enumerate(study.experiments)} if study is not None else {}
    return curves.sort_values(['system', 'source', 'shots'], key=lambda c: c.map(declared) if c.name == 'source' else c, kind='stable').reset_index(drop=True)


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
                ax.annotate(f'r={int(reps)}', (xv, yv), textcoords='offset points', xytext=(3, 3), fontsize=plots.text_size(6), color=color)


def ucj_draw(ax: Axes, best: pd.DataFrame, x: str, y: str, names: Mapping[Any, str], points: pd.DataFrame | None = None) -> None:
    """Every UCJ-SQD experiment's curve of one panel's rows; ``names`` (from the whole figure) keeps each one's style the same in every panel. ``points`` are
    the replicates of the drawn configurations (the ``ucj`` rows of ``csv/replicates.csv``)."""
    cell = ['system', 'source', 'reps', 'split_spins', 'shots']
    for source, rows in best.groupby('source', sort=False):
        mine = points.merge(rows[cell].drop_duplicates(), on=cell) if points is not None and len(points) else None
        ucj_curve(ax, rows, x, y, label=names[source], index=list(names).index(source), points=mine)


def eps_text(eps: float) -> str:
    """A selection threshold as a point label: ``1e-4``."""
    mantissa, exponent = f'{eps:.0e}'.split('e')
    return f'{mantissa}e{int(exponent)}'


def hci_options(study: Study) -> dict[str, Any]:
    """How the HCI points are drawn: ``[benchmark.hci] lines`` (false: markers only) and ``labelled_eps`` (the labelled thresholds)."""
    hci = study.sections.get('benchmark', {}).get('hci', {})
    return {'lines': hci.get('lines', True), 'labelled': hci.get('labelled_eps')}


def hci_curves(ax: Axes, frame: pd.DataFrame, *, ls: str = ':', label_eps: bool = False, hf_color: str = plots.style.CB_PURPLE,
               lines: bool = True, labelled: list[float] | None = None) -> None:
    """One HCI curve per (seed, orbital frame): the seed sets the colour (``hf_color`` for the HF seed), the frame the marker; one point per
    declared threshold, which the legend says (a reference curve, ``plots.REFERENCE``: inside the panel when the legend below would be too
    wide). ``label_eps``: each point is also labelled with its threshold (the headline dimension figures; owner, 2026-10-22), or only the
    thresholds in ``labelled``. ``lines = False``: markers only, the seed setting the marker (owner, 2026-10-27, the Fe2S2 dense grid: the
    converged HCI dimension jumps with the threshold, and a line would bridge the jumps as if HCI had points there)."""
    frames = list(dict.fromkeys(frame['frame']))
    for (seed, name), g in frame.groupby(['seed', 'frame'], sort=False):
        color = hf_color if seed == 'hf' else 'gray'
        points = ('points: selection threshold $\\epsilon$' if not label_eps else 'labelled by the selection threshold $\\epsilon$' if labelled is None
                  else 'labelled: $\\epsilon$ = ' + ', '.join(eps_text(e) for e in labelled))
        plots.curve(ax, g['dim'], g['err'], label=f'HCI, {seed.upper()} seed, {name} frame ({points})', color=color, ls=ls if lines else 'none',
                    marker=HCI_MARKERS[frames.index(name) % len(HCI_MARKERS)] if lines else HCI_SEED_MARKERS[seed], gid=plots.REFERENCE)
        if label_eps:
            for dim, err, eps in zip(g['dim'], g['err'], g['eps']):
                if labelled is None or any(np.isclose(eps, e, rtol=1e-9, atol=0) for e in labelled):
                    ax.annotate(eps_text(eps), (dim, err), xytext=(4, 3), textcoords='offset points', color=color, fontsize=0.7 * plots.LEGEND_SIZE,
                                gid=plots.POINT_LABEL)      # its corner: plots.place_point_labels


def dimension_lines(ax: Axes, study: Study, system: str, frame: pd.DataFrame, *, colors: Mapping[str, str] | None = None) -> None:
    """The vertical dimension lines of a plot against the diagonalized dimension: the Hilbert space (black, dotted) and the full seniority
    sectors of each set the drawn rows use (dashed), in that set's colour from ``colors`` (its curve's, when the figure colours by set) or a
    distinct one. A set as large as the Hilbert space shares its line. Reference lines (``plots.reference_line``), each named on the line."""
    sensets = list(dict.fromkeys(frame['senset'].dropna().astype(str))) if 'senset' in frame else []
    (_, space), *sectors = sector_dimension_lines(study, system, sensets)
    hilbert = 'Hilbert space'          # short: named on the line (plots.name_reference_lines)
    palette = itertools.cycle(DIMENSION_COLORS)
    drawn = []
    for senset, (_, value) in zip(sensets, sectors):
        if value != space:          # a set as large as the Hilbert space shares its line (and its name: kept short, on the line)
            drawn.append((value, (colors or {}).get(senset) or next(palette), f'{plots.seniority_set_text([senset])} sectors'))
    plots.reference_line(ax, space, hilbert, vertical=True, color='black', ls=':', lw=1.3, zorder=1.5)
    for value, color, label in drawn:
        plots.reference_line(ax, value, label, vertical=True, color=color, ls='--', lw=1.3, alpha=.9, zorder=1.5)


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



def headline_curve_styles(q: pd.DataFrame, fixed: pd.DataFrame, flat: pd.DataFrame | None = None,
                          uniform_active: pd.DataFrame | None = None) -> dict[tuple[Any, Any, Any], tuple[str, str]]:
    """(experiment, scorer, rounds) -> colour and marker of each adaptive curve of the headline figures (``plots.HEADLINE_STYLES``; owner,
    2026-10-26: one colour and one marker per curve): the headline's curves by round count, then the fixed-sector curves, then the headline's
    with flat draws within each state (``flat``), then the headline's sector admission with shots uniform over the active states
    (``uniform_active``: the headline's experiment, so the scorer is in the key)."""
    styles = {}
    for role, frame in (('headline', q), ('fixed_sectors', fixed), ('flat_draws_within_each_state', flat),
                        ('uniform_shots_over_active_states', uniform_active)):
        if frame is None or frame.empty:
            continue
        palette = plots.HEADLINE_STYLES[role]
        curves = frame[['condition', 'scorer', 'rounds']].drop_duplicates().sort_values('rounds', kind='stable')
        for k, curve in enumerate(curves.itertuples(index=False)):
            styles[tuple(curve)] = palette[k % len(palette)]
    return styles


def benchmark(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """Headline scorers and every scorer of the main-analysis subset against UCJ-SQD (best reps) and HCI; nothing is drawn without a
    declared headline."""
    cells_table, replicates_table = read(output, 'cells'), read(output, 'replicates')
    q, best = role_curves(cells_table, 'headline'), ucj_best(output, study)
    if q.empty:
        return []
    systems = systems_of(study, q)
    hci, ucj = read(output, 'hci'), ucj_role(read(output, 'ucj_variants'), 'declared_frame')
    options = study.sections.get('benchmark', {}).get('figures', {})
    chosen = select(data, options['filter']) if options.get('filter') else data
    cells = subset_cells(study, chosen, free=('rounds',))          # the diagnostic figures: every scorer at every round count
    cells = cells[cells.system.isin(systems)] if len(cells) else cells
    admission = admission_scorers(data)          # experiment -> admission score: its line style in every curve figure below
    show = keep_points(study)
    points = subset_points(study, chosen, ('rounds',)) if show else None
    headline_points = replicate_points(restrict(data, headline_selection(output)), [*CURVE, 'shots']) if show else None
    ucj_points = role_points(replicates_table, 'ucj') if show else None
    uniform, uniform_points = role_curves(cells_table, 'uniform'), (role_points(replicates_table, 'uniform') if show else None)
    # [benchmark.fixed_sectors]: adaptive sampling over a fixed set of sectors, drawn as one more scorer curve beside the headline (its
    # experiment's label in the legend; line style: no admission)
    fixed = role_curves(cells_table, 'fixed_sectors')
    # [benchmark.flat_draws_within_each_state]: the headline with flat draws within each state, beside it (owner, 2026-11-10; legend: its
    # experiment's label, which names the draws)
    flat = role_curves(cells_table, 'flat_draws_within_each_state')
    # [benchmark.uniform_shots_over_active_states]: the headline's sector admission, shots uniform over the active states each round
    # (owner, 2026-11-12; legend: the headline's selection and "Uniform over the active states")
    uniform_active = role_curves(cells_table, 'uniform_shots_over_active_states')
    drawn = stacked(q, fixed, flat, uniform_active)
    drawn_points = stacked(headline_points, role_points(replicates_table, 'fixed_sectors'),
                           role_points(replicates_table, 'flat_draws_within_each_state'),
                           role_points(replicates_table, 'uniform_shots_over_active_states')) if show else None
    labels = experiment_labels(study)
    headline = headline_text(headline_selection(output))
    subset = subset_selection(study)
    frames = set(cells.frame) | set(q.frame) if len(cells) else set(q.frame)
    if not study.sections.get('benchmark', {}).get('ucj', {}).get('every_frame_in_figures', False):
        best = best[best.frame.isin(frames)] if best.frame.isin(frames).any() else best      # UCJ in the frame the QSENSE curves use
    ucj_label = ucj_names(best, labels)
    made = []

    def one(name, description, draw, *, xlabel, ylabel, source, selection, chem=True, wide=False, title='', notes=(), min_columns=1):
        fig, axes = panels(study, systems, panel=(6.0, 5.0) if wide else (4.0, 3.3))
        if title:
            fig.suptitle(title, fontsize=plots.TITLE_SIZE)
        for j, system in enumerate(systems):
            draw(axes[0, j], system)
            plots.loglog(axes[0, j], xlabel, ylabel, chem=study.chem_acc_ha if chem else None)
        plots.place_point_labels(fig)
        plots.legend_below(fig, axes, columns=2 if wide else 3, min_columns=min_columns)
        made.append(emit(fig, output, name, description, source, selection, notes=notes))

    def sub(frame, system):
        return frame[frame.system == system] if len(frame) else frame

    def error_vs(x, frame, pts, *, with_uniform=False):
        styles = line_styles(frame)
        sets = colored_sets(frame, admission, styles)       # a colour each, the same in every panel and for the set's dimension line
        colors = plots.split_colors(sets, plots.scorer_style(frame['scorer'].iloc[0])[1]) if sets else None
        headline_colors = with_uniform and not sets         # the headline figures: a colour and a marker per curve (plots.HEADLINE_STYLES)
        curve_styles = headline_curve_styles(q, fixed, flat, uniform_active) if headline_colors else None

        def draw(ax, system):
            scorer_curves(ax, sub(frame, system), x, 'geom_mean', experiments=labels, styles=styles, points=pts, headline=with_uniform,
                          admission=admission, colors_by_set=colors, curve_styles=curve_styles)
            if with_uniform:
                uniform_curve(ax, sub(uniform, system), x, 'geom_mean', points=uniform_points, sets=seniority_sets(uniform),
                              style=plots.HEADLINE_STYLES['uniform'][0] if headline_colors else None)
            ucj_draw(ax, sub(best, system), x, 'geom_mean', ucj_label, ucj_points)
            if x == 'mean_dim':
                hci_curves(ax, sub(hci, system), ls=':', label_eps=with_uniform,      # the headline figures label each HCI point with its threshold
                           **hci_options(study))
                dimension_lines(ax, study, system, sub(frame, system), colors=colors)
        return draw

    caption_note = study.sections.get('benchmark', {}).get('headline_caption_note', '')     # what the curves cannot show (Fe2S2: the uniform floor, O-36)
    for x, axis, what in (('shots', SHOTS, 'shots'), ('mean_dim', DIMENSION, 'the diagonalized dimension')):
        one(f'benchmark/error_vs_{"shots" if x == "shots" else "dimension"}_headline', f'Error of the declared headline scorer and the UCJ-SQD baseline'
            + (' and HCI' if x == 'mean_dim' else '') + ', and uniform shot allocation (non-adaptive: equal shots for every state of its seniority set)'
            + (', and adaptive shot allocation over a fixed set of sectors (every sector from round 1, benchmark.fixed_sectors)' if len(fixed) else '')
            + (', and the headline with flat draws within each state (probability 1/n for each determinant a state lists, instead of $|c|^2$; '
               'benchmark.flat_draws_within_each_state)' if len(flat) else '')
            + (', and the headline\'s sector admission with the shots of every round split equally over the active states '
               '(benchmark.uniform_shots_over_active_states)' if len(uniform_active) else '')
            + f', against {what}. {band_note(study)}' + (f' {caption_note}' if caption_note else ''),
            error_vs(x, drawn, drawn_points, with_uniform=True), xlabel=axis, ylabel=ERROR,
            source=stacked(drawn, uniform, best, *([hci] if x == 'mean_dim' else [])), selection=headline,
            wide=q['condition'].nunique() > 1, notes=(*short_scorer_notes(drawn), *allocation_and_draw_notes(uniform, flat, uniform_active)),      # a headline over several experiments names each one in the legend: longer
            # entries; the fixed-sector curve does not widen the panels (owner, 2026-10-26: wider panels shrink the text on the page)
            min_columns=2 if len(systems) > 1 else 1)      # several panels (N2): a two-column legend, its long entries broken (owner, 2026-10-27)
    split = dict(by_angles=options.get('by_angles', True), by_scorer=options.get('by_scorer', False))
    for suffix, title, group in (figure_groups(cells, **split) if len(cells) else []):
        of = f' ({title})' if title else ''
        for x, axis, what in (('shots', SHOTS, 'shots'), ('mean_dim', DIMENSION, 'the diagonalized dimension')):
            one(f'diagnostics/error_vs_{"shots" if x == "shots" else "dimension"}_all_scorers{suffix}',
                f'Error of every scorer at every round count of the main-analysis subset{of} (colour: scorer; {style_note(admission)}), with the UCJ-SQD '
                f'baseline' + (' and HCI (dashed vertical line: the dimension of the full seniority sectors; dotted: the Hilbert space)' if x == 'mean_dim' else '')
                + f', against {what}. {band_note(study)}', error_vs(x, group, points), xlabel=axis, ylabel=ERROR,
                source=stacked(group, best, *([hci] if x == 'mean_dim' else [])), selection=subset, wide=True, title=title)
    variants = role_curves(cells_table, 'variant')
    if len(variants):
        variant_points = role_points(replicates_table, 'variant') if show else None
        order = {name: i for i, name in enumerate(study.experiments)}
        conditions = sorted(variants.condition.unique(), key=lambda c: order.get(c, len(order)))
        palette = plots.VARIANT_COLORS
        # one colour per legend label: an arm split into experiments by system group (one seed per group) under one label is one curve family
        names = list(dict.fromkeys(labels.get(c, c) for c in conditions))
        colors = {c: palette[names.index(labels.get(c, c)) % len(palette)] for c in conditions}
        styles, chosen_text = line_styles(variants), f"benchmark.variants: {filter_text(manifest(output).get('variants_selection', {}))}"

        def variant_vs(x):
            def draw(ax, system):
                variant_curves(ax, sub(variants, system), x, 'geom_mean', colors=colors, experiments=labels, headline=set(q.condition),
                               styles=styles, points=variant_points, admission=admission)
                uniform_curve(ax, sub(uniform, system), x, 'geom_mean', points=uniform_points, sets=seniority_sets(uniform))
                ucj_draw(ax, sub(best, system), x, 'geom_mean', ucj_label, ucj_points)
                if x == 'mean_dim':
                    hci_curves(ax, sub(hci, system), ls=':', **hci_options(study))
                    dimension_lines(ax, study, system, sub(variants, system))
            return draw

        for x, axis, what in (('shots', SHOTS, 'shots'), ('mean_dim', DIMENSION, 'the diagonalized dimension')):
            one(f'benchmark/error_vs_{"shots" if x == "shots" else "dimension"}_variants',
                f'Error of every QSENSE configuration that [benchmark.variants] keeps, the headline among them (colour: experiment; marker: scorer; '
                f'{style_note(admission)}' + ('; open markers: every round count but the smallest' if admission and len(styles) > 1 else '')
                + '), with the UCJ-SQD baseline' + (' and HCI' if x == 'mean_dim' else '') + f', and uniform shot allocation over every '
                f'state (non-adaptive), against {what}. {band_note(study)}', variant_vs(x), xlabel=axis, ylabel=ERROR,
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
        hci_curves(axes[0, j], hci[hci.system == system], ls='-', **hci_options(study))
        plots.loglog(axes[0, j], DIMENSION, ERROR, chem=study.chem_acc_ha)
    plots.legend_below(fig, axes)
    return [emit(fig, output, 'benchmark/hci_seeds', 'HCI error against dimension for each seed and orbital frame; points are the declared thresholds.', hci,
                 'declared HCI grid (benchmark.hci)')]


# ── ablations and comparisons ─────────────────────────────────────────────────────────────────


def level_text(level: Any, factor: str, rows: pd.DataFrame, counts: Any) -> str:
    """A level's legend entry: the level (uniform sampling with its seniority sectors), then the angle source and rounds of its rows
    (unless the level is one of them) and the replicate count."""
    base = plots.uniform_label(rows.get('senset')) if factor in ('method', 'scorer') and level == 'uniform' else plots.level_label(level, factor)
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
        elif by and factor == 'senset':      # one colour per seniority set (owner, 2026-10-25); the curve group (e.g. the angle source) the line style
            label = f'{plots.level_label(value, by)}, {label}'
            color = plots.CYCLE[k % len(plots.CYCLE)]
            ls, marker = plots.LINESTYLES[g % len(plots.LINESTYLES)], plots.SCORERS[value][2] if value in plots.SCORERS else 'o'
        elif by == 'rounds':      # one colour per level, the round count the line style (R ascending: solid, dashed; owner, 2026-11-11)
            label = level_text(level, factor, rows, summary.n)
            color = plots.CYCLE[k % len(plots.CYCLE)]
            ls, marker = curve_linestyle(value, line_styles(frame), None, None), 'o'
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
            uniform_set = study.sections.get('benchmark', {}).get('uniform_senset', same[1][0])
            rows = reference[(reference.angles == same[0][0]) & (reference.senset == uniform_set) & (reference.pp_rot == same[2][0])]
            spin = frame['enforce_spin_symmetry'].dropna().unique() if 'enforce_spin_symmetry' in frame else []
            if len(spin) == 1 and 'enforce_spin_symmetry' in rows:      # the uniform baseline solved as the drawn runs (spin-targeted or not), when the study has it
                matching = rows[rows.enforce_spin_symmetry.fillna(False).astype(bool) == bool(spin[0])]
                rows = matching if len(matching) else rows
            if len(rows):
                summary = summarize(rows, ['shots']).sort_values('shots')
                _, color, marker = plots.scorer_style('uniform')
                plots.curve(ax, summary['shots'] if x == 'shots' else summary[x], summary.geom_mean, **plots.uncertainty(summary, x, 'geom_mean'),
                            color=color, marker=marker, label=plots.curve_label(f'{plots.uniform_label(rows.get("senset"))}, reference',
                                                                                angles=rows.get('angles'), counts=summary.n))
    if as_bars:
        ax.set_xticks(np.arange(len(budgets)) + .4 - .4 / max(len(curves), 1), [shots_label(b) for b in budgets])
        ax.set(yscale='log', xlabel=SHOTS, ylabel=ERROR)
        plots.reference_line(ax, study.chem_acc_ha, 'Chemical accuracy', vertical=False)
    else:
        if x == 'mean_dim':
            dimension_lines(ax, study, str(frame.system.iloc[0]), frame, colors=level_colors if factor == 'senset' else None)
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


MAX_PANELS = 6          # a contrast figure with more panels is drawn once per system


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
        # more than MAX_PANELS panels: a figure per system, the natural factor (owner, 2026-10-26); the facts above still pool every system
        parts = [[system] for system in systems] if len(systems) > 1 and len(systems) * len(combos) > MAX_PANELS else [systems]
        for suffix, text, view in views:
            for part in parts:
                rows, token = frame[frame.system.isin(part)], f'_{slug(part[0])}' if len(parts) > 1 else ''
                made.append(emit(draw_contrast(study, spec, rows, combos, part, reference=uniform, **view), output, f'{folder}/{name}{token}',
                                 text + (f' This figure: {plots.system_title(study, part[0])} (a figure per system).' if token else ''), rows, selection,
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
    for draw in (*extra, spin, seniority_weights, error_vs_funded_ucsf_states, sector_rounds, round_score_statistics,
                 round_score_distribution, infidelity_by_round, expected_energy_by_round, infidelity_vs_expected_energy):
        made += draw(study, output, selection)
    return made


def headline_text(selection: Mapping[str, Any]) -> str:
    """The selection a headline-scorer figure states; without a declared headline it draws every row."""
    return f'declared headline (benchmark.qsense: {filter_text(selection)})' if selection else 'every row (no benchmark.qsense headline is declared)'


def largest_budget(frame: pd.DataFrame) -> pd.DataFrame:
    """Each system's rows at its own largest shot budget."""
    return frame[frame.shots == frame.groupby('system').shots.transform('max')] if len(frame) else frame


def round_shares(study: Study, output: Path, selection: Mapping[str, Any]) -> list[Made]:
    """Zero-score states and funded states without new determinants, per adaptive round, at the largest budget; one figure per system."""
    metrics = largest_budget(restrict(read_rounds(output, 'round_metrics'), selection))
    if metrics.empty:
        return []
    metrics = add_scorer(metrics)
    extra = separating_knobs(metrics, ['system', 'scorer', 'rounds'])
    quantities = [('zero_score_share', 'Zero-score fraction of states'), ('funded_zero_new_share', 'Funded states without new determinants')]
    made = []
    for system in systems_of(study, metrics):
        here = metrics[metrics.system == system]
        fig, axes = plots.grid(1, len(quantities))
        rounds = sorted(here.rounds.dropna().unique())
        admission = admission_scorers(here)
        for ax, (column, ylabel) in zip(axes[0], quantities):
            ax.set_title(f'{plots.system_title(study, system)}, {shots_label(here.shots.iloc[0])} shots', fontsize=plots.TITLE_SIZE)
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
        made.append(emit(fig, output, f'diagnostics/round_shares_{slug(system)}',
                         f'Per adaptive round: zero-score states and funded states that add no determinants (headline scorers), {plots.system_title(study, system)}.',
                         here, headline_text(selection)))
    return made


ROUND_CURVE = ['condition', 'scorer', 'rounds']      # one curve per experiment, scorer and round count


def error_vs_funded_ucsf_states(study: Study, output: Path, selection: Mapping[str, Any]) -> list[Made]:
    """Error of every round's intermediate diagonalization against the states funded so far, at each system's largest budget; one figure per system."""
    metrics = largest_budget(read_rounds(output, 'round_metrics'))
    if metrics.empty or not {'E0', 'E_ref'} <= set(metrics) or (metrics.E0 - metrics.E_ref).isna().all():
        return []
    metrics = add_scorer(metrics).assign(round_error=lambda f: (f.E0 - f.E_ref).abs())
    links, labels = read_rounds(output, 'round_run_links'), experiment_labels(study)
    extra = separating_knobs(metrics, ['system', *ROUND_CURVE])
    arms = list(dict.fromkeys(metrics[['condition', 'scorer', *extra]].astype(str).itertuples(index=False, name=None)))
    rounds = sorted(metrics.rounds.dropna().unique())
    admission = admission_scorers(metrics)
    made = []
    for system in systems_of(study, metrics):
        fig, axes = plots.grid(1, 1, panel=(6.4, 4.6))
        ax, here = axes[0, 0], metrics[metrics.system == system]
        ax.set_title(f'{plots.system_title(study, system)}, {shots_label(here.shots.iloc[0])} shots', fontsize=plots.TITLE_SIZE)
        here_rounds = sorted(here.rounds.dropna().unique())
        for _, rows in here.groupby([*ROUND_CURVE, *extra], sort=False, dropna=False):
            first = rows.iloc[0]
            color = plots.CYCLE[arms.index(tuple(first[['condition', 'scorer', *extra]].astype(str))) % len(plots.CYCLE)]
            mean = rows.groupby('round').agg(funded=('n_funded_cumulative', 'mean'),
                                             error=('round_error', lambda e: geometric_summary(e)['geom_mean']))
            ls = (curve_linestyle(first.rounds, {}, admission, first.condition) if admission
                  else plots.LINESTYLES[rounds.index(first.rounds) % len(plots.LINESTYLES)])
            hollow = bool(admission) and here_rounds.index(first.rounds) > 0        # the line style is the admission score: R by open markers
            ax.plot(mean.funded, mean.error, color=color, ls=ls, mfc='none' if hollow else color,
                    marker='o', markersize=3, label=plots.curve_label(f'{labels.get(first.condition, first.condition)}; {plots.allocation_label(first.scorer)}'
                                                                      + plots.knobs_text(first, extra), rows, counts=[rows.replicate.nunique()]))
            final = links[links.history_file.isin(rows.history_file)].final_error.dropna() if len(links) else []
            ax.plot([mean.funded.iloc[-1]] * len(final), final, ls='', marker='*', mfc='none', color=color, markersize=8)
        plots.loglog(ax, 'UCSF states funded so far', ERROR, chem=study.chem_acc_ha)
        totals = sorted(here.n_states.dropna().unique())
        for total in totals:       # the states a round history lists: every UCSF state of the run's set (named when the figure has several)
            sets = here.loc[here.n_states == total, 'senset'] if 'senset' in here else pd.Series(dtype=str)
            named = plots.seniority_set_text(sets) if len(totals) > 1 else None
            plots.reference_line(ax, total, f'every UCSF state of {named or "the seniority set"} ({int(total):,})', vertical=True)
        ax.plot([], [], ls='', marker='*', mfc='none', color='gray', label='Final reported error (one star per post-sampling processing)')
        plots.legend_below(fig, axes, columns=1)
        made.append(emit(fig, output, f'diagnostics/error_vs_funded_ucsf_states_{slug(system)}',
                         'Per adaptive round: error of the intermediate diagonalization (geometric mean over replicates) against the number of UCSF '
                         f'states that have received shots so far, {plots.system_title(study, system)}, at the largest budget; open stars: the final reported error; '
                         'vertical dotted lines: the number of UCSF states the runs could fund (every state of a run\'s screened seniority set).'
                         + (' Line style: the admission score; open circles: every round count but the smallest.' if admission and len(here_rounds) > 1 else ''),
                         here, 'every experiment'))
    return made


def experiment_tokens(conditions: Any) -> dict[str, str]:
    """A file name token per experiment: its name without the start every experiment shares (cut at an underscore), slugged; empty for a
    single experiment. Full experiment names exceed the 255-character file name limit once prefixed."""
    conditions = list(dict.fromkeys(str(c) for c in conditions))
    if len(conditions) < 2:
        return dict.fromkeys(conditions, '')
    cut = os.path.commonprefix(conditions).rfind('_') + 1
    tokens = {c: '_' + (slug(c[cut:]) or slug(c)) for c in conditions}
    return tokens if len(set(tokens.values())) == len(tokens) else {c: '_' + slug(c) for c in conditions}


def sector_rounds(study: Study, output: Path, selection: Mapping[str, Any]) -> list[Made]:
    """Per round and seniority sector: the new determinants and the shots at each system's largest budget, one figure per round count,
    experiment and quantity (owner, 2026-10-26: a figure per experiment instead of one with every experiment's panels); a column per system
    and a row per allocation scorer and separating knob (one system: its panels wrapped, at most three a row)."""
    sectors = largest_budget(read_rounds(output, 'sector_shots'))
    if sectors.empty or 'new_dets_round' not in sectors:
        return []
    sectors = add_scorer(sectors)
    labels, tokens = experiment_labels(study), experiment_tokens(sectors.condition)
    extra = separating_knobs(sectors, ['system', *ROUND_CURVE, 'lead_sen'])
    seniorities = sorted(sectors.lead_sen.dropna().unique())
    colors = dict(zip(seniorities, colormaps['viridis'](np.linspace(0, .9, len(seniorities)))))
    made = []
    for count in sorted(sectors.rounds.dropna().unique()):
        for condition, experiment in sectors[sectors.rounds == count].groupby('condition', sort=False):
            systems = systems_of(study, experiment)
            arms = list(experiment.groupby(['scorer', *extra], sort=False, dropna=False))
            cells = [(system, arm[arm.system == system]) for _, arm in arms for system in systems]
            columns = len(systems) if len(systems) > 1 else min(3, len(arms))
            label = labels.get(condition, condition)
            budgets = experiment.groupby('system', sort=False).shots.first()
            budget = (f'{shots_label(budgets.iloc[0])} shots' if budgets.nunique() == 1 else
                      'the largest budget of each system (' + ', '.join(f'{plots.system_title(study, sy)}: {shots_label(n)}' for sy, n in budgets.items()) + ')')
            for column, ylabel, what in (('new_dets_round', 'New determinants', 'new determinants added to the bag'), ('shots_round', 'Shots', 'shots')):
                fig, axes = plots.grid(-(-len(cells) // columns), columns, panel=(4.2, 3.2))
                for ax, (system, arm) in zip(np.ravel(axes), cells):
                    if arm.empty:
                        ax.set_visible(False)
                        continue
                    first = arm.iloc[0]
                    for sen, rows in arm.groupby('lead_sen'):
                        mean = rows.groupby('round')[column].mean()
                        ax.plot(mean.index, mean.values, color=colors[sen], marker='o', markersize=3, label=f'Seniority {int(sen)}')
                    ax.set_yscale('symlog', linthresh=1)
                    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
                    ax.set(xlabel='Adaptive round', ylabel=ylabel)
                    ax.set_title(textwrap.fill(f'{plots.system_title(study, system)}: {plots.allocation_label(first.scorer)}' + plots.knobs_text(first, extra), 52),
                                 fontsize=plots.TITLE_SIZE * .7)
                plots.hide_unused(axes, len(cells))
                fig.suptitle(textwrap.fill(label, 110), fontsize=plots.TITLE_SIZE * .7)
                plots.legend_below(fig, axes, columns=len(seniorities))
                made.append(emit(fig, output, f'diagnostics/sector_{column}_rounds{int(count)}{tokens[str(condition)]}',
                                 f'Per adaptive round and seniority sector at {int(count)} rounds and {budget}, experiment {label}: the {what} (mean over '
                                 'replicates), ' + ('a column per system and a row per shot allocation scorer.' if len(systems) > 1 else
                                                    'a panel per shot allocation scorer.'), experiment, 'every experiment'))
    return made


def seniority_shares(study: Study, output: Path, selection: Mapping[str, Any]) -> list[Made]:
    """Share of the final shots each seniority sector received, against the uniform-over-states share."""
    shares = largest_budget(restrict(sector_share_summary(read_rounds(output, 'sector_shots')), selection))
    if shares.empty:
        return []
    shares = add_scorer(shares)
    extra = separating_knobs(shares, ['system', 'scorer', 'rounds', 'lead_sen'])
    made = []
    for system in systems_of(study, shares):
        fig, axes = plots.grid(1, 1, panel=(5.0, 3.6))
        ax = axes[0, 0]
        ax.set_title(plots.system_title(study, system), fontsize=plots.TITLE_SIZE)
        g = shares[shares.system == system]
        sectors = sorted(g.lead_sen.dropna().unique())
        uniform = g.groupby('lead_sen').uniform_share.mean().reindex(sectors)
        entries = [('Uniform shot allocation over the states', '#bbbbbb', uniform, None)]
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
        plots.legend_below(fig, axes, columns=1)
        made.append(emit(fig, output, f'diagnostics/seniority_shot_share_{slug(system)}',
                         f'Share of the final cumulative shots per seniority sector, against uniform-over-states, {plots.system_title(study, system)}.',
                         g, headline_text(selection)))
    return made


def runtime(study: Study, output: Path, selection: Mapping[str, Any]) -> list[Made]:
    """Wall time of a sample plus its processing against shots for the declared headline scorers (the one runtime figure; the other cuts are in
    ``csv/runtime_summary.csv``)."""
    times = restrict(read(output, 'runtime_summary'), selection)
    times = times[(times.metric == 't_end_to_end') & times.geom_mean.notna()] if len(times) else times
    if times.empty:
        return []
    times = add_scorer(times)
    styles = line_styles(times)
    made = []
    for system in systems_of(study, times):
        fig, axes = plots.grid(1, 1, panel=(5.0, 3.6))
        axes[0, 0].set_title(plots.system_title(study, system), fontsize=plots.TITLE_SIZE)
        scorer_curves(axes[0, 0], times[times.system == system], 'shots', 'geom_mean', styles=styles)
        plots.loglog(axes[0, 0], SHOTS, RUNTIME)
        plots.legend_below(fig, axes, columns=1)
        made.append(emit(fig, output, f'diagnostics/runtime_vs_shots_{slug(system)}',
                         f'Wall time of a sample plus its processing against shots (headline scorers), {plots.system_title(study, system)}. {RUNTIME_CAVEAT}',
                         times[times.system == system], headline_text(selection), result=False))
    return made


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
    made = []
    for system in systems:
        g = cells[cells.system == system]
        keys = g[row_keys].drop_duplicates()
        fig, axes = plots.grid(1, 1, panel=(7.6, .45 * len(keys) + 1.6))
        ax = axes[0, 0]
        ax.set_title(plots.system_title(study, system), fontsize=plots.TITLE_SIZE)
        keys = keys.assign(rank=keys.scorer.map(lambda scorer: order.get(scorer, len(order)))).sort_values(['angles', 'rank', 'rounds'], kind='stable', na_position='first')
        budgets = sorted(g.shots.unique())
        grid = np.full((len(keys), len(budgets)), np.nan)
        for r, (_, key) in enumerate(keys.iterrows()):
            row = panel_rows(g, {c: key[c] for c in row_keys})
            for c, shots in enumerate(budgets):
                cell = row[row.shots == shots]
                if len(cell):
                    grid[r, c] = cell.fraction.iloc[0]
                    ax.text(c, r, f'{int(cell.n_target.iloc[0])}/{int(cell.n.iloc[0])}', ha='center', va='center', fontsize=plots.text_size(7))
        image = ax.imshow(grid, aspect='auto', cmap='RdYlGn', vmin=0, vmax=1)
        ax.set_xticks(range(len(budgets)), [shots_label(b) for b in budgets])
        ax.set_yticks(range(len(keys)), [textwrap.fill(plots.curve_label(plots.scorer_style(k.scorer)[0] + plots.knobs_text(k, extra), angles=k.angles,
                                                                         rounds=None if pd.isna(k.rounds) else k.rounds)
                                                       + (f', {labels.get(k.condition, k.condition)}' if several else ''), 70)     # wrapped: never wider than the panel
                                         for _, k in keys.iterrows()], fontsize=plots.text_size(7))
        ax.set(xlabel=SHOTS)
        ax.tick_params(length=0)
        fig.colorbar(image, ax=ax, shrink=.8, label='Fraction of replicates in the target spin state')
        wrong = g[g.fraction < 1]
        found = (f' Result: {len(wrong)} of {len(g)} cells have a replicate outside the target spin state'
                 + (f' (lowest fraction {wrong.fraction.min():.2g}).' if len(wrong) else '.'))
        made.append(emit(fig, output, f'diagnostics/spin_{slug(system)}',
                         f'Replicates whose reported energy is in the target spin state, {plots.system_title(study, system)}, per scorer, round count and angle source: '
                         'colour is the fraction, a row per combination of the settings that differ; each cell reads k/n (k replicates of n with a known spin whose '
                         '<S^2> is within 1e-3 of S(S+1); a replicate with any wrong-spin run counts as wrong).' + found,
                         g, subset_selection(study)))
    return made


def lognormality(study: Study, output: Path, selection: Mapping[str, Any]) -> list[Made]:
    """Standardized within-cell errors and log errors against a normal (descriptive, pooled over cells)."""
    values = read(output, 'normality_qq_values')
    if values.empty:
        return []
    made = []
    for system in systems_of(study, values):
        fig, axes = plots.grid(1, 2)
        for ax, scale in zip(axes[0], ('raw', 'log')):
            v = values[(values.system == system) & (values.scale == scale)].standardized_value
            if len(v) >= 3:
                probplot(v, dist='norm', plot=ax)
            ax.set_title(f'{plots.system_title(study, system)}: {scale} error', fontsize=plots.TITLE_SIZE)
            ax.set_ylabel('Standardized within cell')
        made.append(emit(fig, output, f'diagnostics/lognormality_{slug(system)}',
                         f'Pooled normal Q-Q of standardized within-cell errors and log errors (descriptive), {plots.system_title(study, system)}.',
                         values[values.system == system], 'every cell with enough replicates'))
    return made


def seniority_weights(study: Study, output: Path, selection: Mapping[str, Any]) -> list[Made]:
    """Probability weight of each seniority sector of the FCI ground state and of the DMRG ground states at the declared bond
    dimensions, per orbital frame (bars; linear scale above, logarithmic below)."""
    weights = read(output, 'seniority_weights')
    if weights.empty:
        return []
    versions = sorted(set(weights.block2.dropna().astype(str))) if 'block2' in weights else []
    made = []
    for system in systems_of(study, weights):
        g = weights[weights.system == system]
        fig, axes = plots.grid(1, 2, panel=(5.0, 3.4))
        frames, sources = list(dict.fromkeys(g.frame)), list(dict.fromkeys(g.source))
        sectors = sorted(g.seniority.unique())
        combos = list(dict.fromkeys(zip(g.source, g.frame)))
        width = .8 / len(combos)
        for ax, log in zip(axes[0], (False, True)):
            for k, (source, frame) in enumerate(combos):
                values = g[(g.source == source) & (g.frame == frame)].set_index('seniority').weight.reindex(sectors)
                ax.bar(np.arange(len(sectors)) + k * width, values.where(values > 0) if log else values, width,
                       color=plots.CYCLE[frames.index(frame) % len(plots.CYCLE)], hatch=HATCHES[sources.index(source) % len(HATCHES)],
                       edgecolor='white', label=f'{source}, {frame} frame')
            ax.set_xticks(np.arange(len(sectors)) + .4 - width / 2, [str(int(s)) for s in sectors])
            ax.set(xlabel='Seniority', ylabel='Probability weight of the sector')
            ax.set_title(f'{plots.system_title(study, system)}, {"logarithmic" if log else "linear"} scale', fontsize=plots.TITLE_SIZE)
            if log:
                ax.set(yscale='log', ylim=(1e-8, 2))
            else:
                ax.set_ylim(0, 1)
        plots.legend_below(fig, axes, columns=2)
        made.append(emit(fig, output, f'diagnostics/seniority_weights_{slug(system)}',
                         f'Probability weight in each seniority sector of the FCI ground state and of the DMRG ground states at low bond dimension (BD), '
                         f'{plots.system_title(study, system)}, per orbital frame (bars; linear scale left, logarithmic right). ' + describe_dmrg(', '.join(versions) or None),
                         g, 'every declared frame; DMRG bond dimensions from [diagnostics]'))
    return made


# ── subspace states and round scores ──────────────────────────────────────────────────────────

STATE_TERMS = ('psi_0 of round r: the ground state of H projected onto the determinants the round has collected (the bag), the state the next '
               'round scores against. Fidelity F = |<psi|Psi_FCI>|^2 with the FCI ground state (psi normalized on its determinants, zero outside); '
               'infidelity 1 - F.')
EXPECTED_TERMS = ('Expected subspace energy E_alloc[E_0] of round r: the mean, over the shot noise of round r\'s draws (given the bag and psi_0 of round '
                  'r - 1 and the round\'s states and shots), of the subspace ground-state energy E_0 of round r. Estimated to first order: the realized E_0 '
                  'moved by the difference between the expected and the realized Epstein-Nesbet lowering (against psi_0 of round r - 1) of the round\'s '
                  'new determinants; a determinant\'s inclusion probability 1 - (1 - P)^n (P: its state\'s probability of the determinant\'s spatial '
                  'configuration, n: the state\'s shots) holds the sampling and the spin completion between rounds exactly, and the sampled states are '
                  'rebuilt from the run\'s caches. From round 2 (round 1 has no psi_0 to expand around). Expensive steps: H psi over the whole '
                  'determinant space and rebuilding the states, once per round and run (cached).')
EXPECTED_ERROR = r'$E_\mathrm{alloc}[E_0] - E_\mathrm{FCI}$ (Ha)'
NO_STATES_NOTE = ('Only runs since 2026-10-24 (and the reruns of [diagnostics] subspace_state_roots) saved their states: a budget missing '
                  'from a panel has no saved states, not no result (the energies of every run are in the benchmark figures).')
ROUND_SCORE_TEXT = {'score': ('Shot allocation score', 'the shot allocation score of every active state (rounds 2..R; the run\'s allocation scorer, '
                              'exact PT here: the Epstein-Nesbet lowering, against psi_0 of the previous round, of the state\'s determinants not yet drawn), Ha'),
                    'admission_support_residual_norm': ('Sector admission score D_res', 'the sector admission score D_res of every candidate state: the sum, '
                                                        'over its determinants d outside the bag, of <d|H|psi_0>^2 against psi_0 of the previous round '
                                                        '(a quarter of the squared energy gradient over its support), Ha^2'),
                    'admission_two_state_energy_lowering': ('Two-state lowering D_2state', 'the two-state energy lowering D_2state of every candidate '
                                                            'state (the lowering of a 2 x 2 diagonalization of psi_0 with the candidate\'s residual direction), Ha')}


SCORE_SHORT = {'score': ('exact PT allocation score', 'Ha'), 'admission_support_residual_norm': (r'$D_\mathrm{res}$', 'Ha$^2$'),
               'admission_two_state_energy_lowering': (r'$D_\mathrm{2state}$', 'Ha')}
DISPLAY_FLOOR_LOG10 = -16        # admission scores at or below 1e-16 (numerical zeros: symmetry-forbidden couplings) are counted, not drawn


def budget_color(shots: float) -> Any:
    """One colour per shot budget, the same in every figure: viridis by log10 of the shots between 1e4 and 1e8."""
    return colormaps['viridis'](.05 + .8 * float(np.clip((np.log10(shots) - 4) / 4, 0, 1)))


def geometric(values: Any) -> float:
    """Geometric mean of the values; nan without any, and nan when one is at or below zero: that point has no geometric mean, so the line has a
    gap there instead of a mean over the other seeds (owner, 2026-10-26); nonpositive_marks shows those seeds."""
    values = pd.to_numeric(pd.Series(values), errors='coerce').dropna()
    return float(10 ** np.log10(values).mean()) if len(values) and (values > 0).all() else np.nan


def nonpositive_marks(ax: Axes, x: Any, values: Any, color: Any, *, hollow: bool = False) -> None:
    """The values at or below zero, which a log axis cannot draw, as triangles on the bottom axis at their x (hollow for a second series)."""
    x, values = np.asarray(x, float), pd.to_numeric(pd.Series(values), errors='coerce').to_numpy()
    low = values <= 0
    if low.any():
        ax.plot(x[low], np.zeros(int(low.sum())), ls='none', marker='v', markersize=5, color=color, mfc='none' if hollow else color, clip_on=False,
                transform=blended_transform_factory(ax.transData, ax.transAxes))


def gaps_of(rows: pd.DataFrame, by: list[str], y: str) -> int:
    """How many points (groups of ``rows`` by ``by``) have a value of ``y`` at or below zero, so no geometric mean."""
    return int((rows.groupby(by)[y].min() <= 0).sum()) if len(rows) else 0


def gap_text(gaps: Mapping[str, int]) -> str:
    """The caption sentence for the points without a geometric mean, per panel (exact counts); empty when every point has one."""
    named = [f'{name}: {n}' for name, n in gaps.items() if n]
    if not named:
        return ''
    return ('A point with a seed at or below zero has no geometric mean (a gap in its line); those seeds are triangles on the bottom axis. '
            f'Points without one, per panel: {"; ".join(named)}.')


def state_arms(study: Study, frame: pd.DataFrame) -> list[tuple[tuple, str, pd.DataFrame]]:
    """The configurations of ``frame``, one panel each (experiment, shot allocation scorer and seniority set; ``frame`` has its ``scorer``,
    ``analysis.add_scorer``; nothing is pooled), with a wrapped panel title naming the scorer and the set when they vary."""
    labels, several, sets = experiment_labels(study), frame['scorer'].nunique() > 1, frame['senset'].nunique() > 1 if 'senset' in frame else False
    keys = ['condition', 'scorer', *(['senset'] if 'senset' in frame else [])]
    return [(key, textwrap.fill(labels.get(rows['condition'].iloc[0], rows['condition'].iloc[0])
                                + (f', {plots.allocation_label(rows["scorer"].iloc[0])}' if several else '')
                                + (f', {plots.seniority_set_text(rows["senset"])}' if sets else ''), 60, break_on_hyphens=False), rows)
            for key, rows in frame.groupby(keys, sort=False, dropna=False)]


def per_seed_lines(ax: Axes, rows: pd.DataFrame, x: str, y: str) -> int:
    """Each shot budget of ``rows`` (one round count): its seeds as small points and the geometric mean over seeds as a line; a seed at or
    below zero is a triangle on the bottom axis and leaves its point without a mean (:func:`geometric`). Returns how many points have none."""
    for shots, cell in rows.groupby('shots'):
        color = budget_color(shots)
        ax.plot(cell[x], cell[y].where(cell[y] > 0), ls='none', marker='o', markersize=3, color=color, alpha=.45)
        nonpositive_marks(ax, cell[x], cell[y], color)
        mean = cell.groupby(x)[y].agg(geometric)
        ax.plot(mean.index, mean.values, ls='-', marker='o', markersize=4, color=color)
    return gaps_of(rows, ['shots', x], y)


def budget_legend(ax: Axes, frame: pd.DataFrame) -> None:
    """One legend entry per shot budget; its seeds per panel are in the box and the caption (seed_lines)."""
    for shots in sorted(frame['shots'].unique()):
        ax.plot([], [], ls='-', marker='o', color=budget_color(shots), label=f'{shots_label(shots)} shots')


def round_count_panels(study: Study, frame: pd.DataFrame, count: Any, *, sharex: bool = False) -> tuple[pd.DataFrame, list, Figure, np.ndarray]:
    """The rows of ``frame`` at ``count`` rounds and their panels, a panel per system (and experiment, when the figure holds several; at
    most three a row), on one y scale (owner, 2026-10-24: the three N2 stretches side by side, a figure per number of rounds). No title above
    the panels (owner, 2026-10-28): a figure of one experiment names it in its caption (one_experiment_notes)."""
    at = frame[frame['rounds'] == count]
    several = at[[c for c in ('condition', 'scorer', 'senset') if c in at]].drop_duplicates().shape[0] > 1
    cells = [(system, key, textwrap.fill(plots.system_title(study, system) + (f': {title}' if several else ''), 60, break_on_hyphens=False), rows)
             for system in systems_of(study, at) for key, title, rows in state_arms(study, at[at.system == system])]
    columns = min(3, len(cells))
    fig, axes = plots.grid(-(-len(cells) // columns), columns, panel=(4.6, 4.0), sharex=sharex, sharey=True)
    plots.hide_unused(axes, len(cells))
    return at, cells, fig, axes


def one_experiment_notes(study: Study, at: pd.DataFrame) -> tuple[str, ...]:
    """The experiment of a round_count_panels figure that holds one, as a caption line (its panel titles name only the system)."""
    arms = state_arms(study, at)
    return (' '.join(arms[0][1].split()),) if len(arms) == 1 else ()


def rotated_finals(states: pd.DataFrame) -> pd.DataFrame:
    """The final states after the rotation of the adaptive runs (the rows with a round count)."""
    if states.empty or not {'state', 'rounds'} <= set(states):
        return pd.DataFrame(columns=['system', 'condition', 'scorer', 'senset', 'rounds', 'shots', 'infidelity', 'energy_error'])
    return states[(states.state == 'final_after_rotation') & states['rounds'].notna()]


def finals_of(final: pd.DataFrame, system: str, key: tuple, count: Any) -> pd.DataFrame:
    """The rotated final states of one panel (``key``: its configuration, :func:`state_arms`) at ``count`` rounds."""
    rows = final[(final.system == system) & (final['rounds'] == count)]
    for column, value in zip(('condition', 'scorer', 'senset'), key):
        rows = rows[rows[column] == value]
    return rows


def rotation_gain_text(study: Study, states: pd.DataFrame, count: Any) -> str:
    """How much the final orbital rotation lowers the energy error of the runs at ``count`` rounds, per system: the least and the most, as a
    share of the error before the rotation (per-system bounds, not one range over every system; owner rule)."""
    finals = states[states.state.isin(['final_before_rotation', 'final_after_rotation']) & (states['rounds'] == count)]
    run = [c for c in ('system', 'condition', 'scorer', 'shots', 'seed', 'file') if c in finals]       # one run: its before and after states
    wide = finals.pivot_table(index=run, columns='state', values='energy_error', aggfunc='first').dropna()
    if wide.empty or not {'final_before_rotation', 'final_after_rotation'} <= set(wide):
        return ''
    gain = 1 - wide.final_after_rotation / wide.final_before_rotation
    per_system = '; '.join(f'{plots.system_title(study, system)}: {100 * g.min():.2g} % and {100 * g.max():.2g} %'
                           for system, g in gain.groupby(level='system'))
    verb = 'lowers every run\'s error' if (gain > 0).all() else 'changes the runs\' errors'
    return f'the rotation {verb}; per system, the least and the most, as a share of the error before it: {per_system}'


def estimate_check_text(cells: list[tuple[Any, Any, str, pd.DataFrame]]) -> str:
    """How the realized round energies sit against the first-order estimate, per panel (system and configuration, as round_count_panels gives
    them): the lowest and the highest, over the panel's runs and rounds, of (E_0 - E_alloc) / first_order_sd and of
    realized_first_order_error (per-panel bounds, not one range over every system; owner rule)."""
    position, miss = [], []
    for _, _, title, rows in cells:
        name = ' '.join(title.split())
        z = ((rows.energy - rows.expected_energy) / rows.first_order_sd.where(rows.first_order_sd > 0)).dropna()
        if len(z):
            position.append(f'{name}: {z.min():+.2g} and {z.max():+.2g}')
        error = rows.realized_first_order_error.dropna()
        if len(error):
            miss.append(f'{name}: {error.min():.2g} and {error.max():.2g} Ha')
    if not position and not miss:
        return ''
    return ('Result, per panel, the lowest and the highest over its runs and rounds: '
            + (f'the realized E_0 lies {"; ".join(position)} first-order standard deviations from the expectation (the spread over the '
               f'round\'s draws, {csv_file("expected_subspace_energy")}: first_order_sd)' if position else '')
            + ('; ' if position and miss else '')
            + (f'first order alone misses the variational E_0 of the realized bag by {"; ".join(miss)} (realized_first_order_error), which the '
               'estimate cancels except for its draw-to-draw part' if miss else '') + '.')


ANGLE_REFERENCE_TEXT = {'fixed_reference': 'fixed-reference angles', 'previous_round_psi0': r'$\psi_0$ angles (referenced to the previous round)'}


def angle_reference_parts(output: Path, frame: pd.DataFrame) -> list[tuple[str, str, pd.DataFrame]]:
    """``frame`` (one round count) split by the EN-CSF angle reference of its experiments when it holds several: a figure per angle reference
    instead of one with every panel (owner, 2026-10-26: too many panels, split by a natural factor). Each part is (file name token, caption
    clause, rows); one part without a token when there is one reference, or when an experiment ran with several (round_runs.csv)."""
    runs = read(output, 'round_runs')
    if frame.empty or 'condition' not in frame or not {'condition', 'en_csf_angle_reference'} <= set(runs):
        return [('', '', frame)]
    references = runs.groupby('condition').en_csf_angle_reference.unique()
    if references.map(len).max() > 1:
        return [('', '', frame)]
    reference = frame.condition.map(references.map(lambda r: str(r[0]))).fillna('none')
    if reference.nunique() < 2:
        return [('', '', frame)]
    return [(f'_angleref_{slug(r)}', f', {ANGLE_REFERENCE_TEXT.get(r, r)}', frame[reference == r]) for r in dict.fromkeys(reference)]


def admission_parts(output: Path, frame: pd.DataFrame) -> list[tuple[str, str, pd.DataFrame]]:
    """``frame`` split by the sector admission of its experiments, the admission scorer and its threshold (round_runs.csv), when it holds
    several: a figure per admission instead of a panel each (owner, 2026-10-27: too many panels). The experiments without admission (fixed
    sectors) are one part, without a token (their file name already says fixed sectors). Each part is (file name token, caption clause, rows)."""
    runs = read(output, 'round_runs')
    if frame.empty or 'condition' not in frame or not {'condition', 'sector_admission_scorer', 'sector_admission_threshold'} <= set(runs):
        return [('', '', frame)]
    threshold = runs.sector_admission_threshold.map(lambda v: re.sub(r'e([+-])0*(\d)', r'e\1\2', f'{v:g}'), na_action='ignore')
    levels = (runs.sector_admission_scorer + '_' + threshold).groupby(runs.condition).unique()
    if levels.map(len).max() > 1:
        return [('', '', frame)]
    level = frame.condition.map(levels.map(lambda v: v[0])).fillna('none')
    if level.nunique() < 2:
        return [('', '', frame)]
    return [('', ', no sector admission', frame[level == v]) if v == 'none' else
            (f'_admission_{v}', f', {plots.level_label(v, "sector_selection")}', frame[level == v]) for v in dict.fromkeys(level)]


def state_figure_parts(output: Path, frame: pd.DataFrame) -> list[tuple[str, str, pd.DataFrame]]:
    """``frame`` (one round count) split into the figures of a per-round state family: by angle reference, then by sector admission."""
    return [(angle_token + token, angle_clause + clause, part)
            for angle_token, angle_clause, angles in angle_reference_parts(output, frame)
            for token, clause, part in admission_parts(output, angles)]


def headline_arms(output: Path, frame: pd.DataFrame, selection: Mapping[str, Any]) -> pd.DataFrame:
    """The rows of ``frame`` the per-round state figures draw: the headline's shot allocation scorer (its method and amplitude access) and
    the EN-CSF angle reference of the headline experiment (round_runs.csv) (owner, 2026-10-27: uniform allocation gives nearly the same
    states; no fixed-reference angles); every row without a declared headline."""
    frame = restrict(frame, {k: selection[k] for k in ('method', 'amp_access') if k in selection})
    runs = read(output, 'round_runs')
    if 'condition' not in selection or frame.empty or not {'condition', 'en_csf_angle_reference'} <= set(runs):
        return frame
    references = runs.groupby('condition').en_csf_angle_reference.first()
    headline = set(references.reindex(selection['condition']).dropna())
    return frame[frame.condition.map(references).isin(headline)] if headline else frame


def headline_arms_text(at: pd.DataFrame, selection: Mapping[str, Any], name: str) -> str:
    """The caption sentence of the rows headline_arms kept (``at``: a figure's rows; ``name``: the csv with the others)."""
    if not selection:
        return ''
    scorer = plots.allocation_label(at.scorer.iloc[0])
    return f'{scorer[:1].upper()}{scorer[1:]} and the headline\'s angle reference only (the other scorers and angle references are in {csv_file(name)}). '


HCI_STATE_MARKERS = {'hf': dict(marker='D'), 'af': dict(marker='D', mfc='none')}          # the HCI seed: the HF determinant, the AF pair


def nearest_hci(states: pd.DataFrame, system: str, frame: Any, size: float) -> pd.DataFrame:
    """For each HCI seed, the converged HCI state of ``system`` (csv/baseline_state_fidelity.csv) nearest ``size`` determinants, by the ratio of
    the sizes (in the panel's ``frame`` when HCI ran in it)."""
    hci = states[(states.state == 'hci') & (states.system == system)] if len(states) else states
    if hci.empty:
        return hci
    if frame in set(hci.frame):
        hci = hci[hci.frame == frame]
    distance = np.abs(np.log(hci.bag_size / size))
    return hci.assign(distance=distance).sort_values('distance', kind='stable').drop_duplicates('hci_seed').drop(columns='distance')


def draw_baselines(ax: Axes, states: pd.DataFrame, system: str, rows: pd.DataFrame, count: Any, y: str) -> list[dict]:
    """The baselines of one panel of a per-round state figure at ``count`` rounds (sqdlab.baseline_states): the UCJ circuit state as a line named
    on it, the UCJ-SQD final state of each seed (squares around R + 0.5) and, for each shot budget of ``rows`` (the panel's runs), the converged
    HCI state nearest in size to the subspace of round R (the median over the seeds; diamonds around R + 0.8, hollow from the AF seed), coloured
    by the budget and side by side by budget (several budgets can match the same HCI state). ``y``: infidelity or energy_error. Returns the HCI
    matches (budget, seed, HCI size over ours, <S^2>) for the caption."""
    mine = states[states.system == system] if len(states) else states
    if mine.empty:
        return []
    for _, circuit in mine[mine.state == 'ucj_circuit'].iterrows():
        plots.reference_line(ax, circuit[y], f'UCJ circuit state (reps {int(circuit.reps)})', vertical=False, color='black', ls='-.')
    ucj, matches = mine[mine.state == 'ucj_sqd'], []
    frame = rows.frame.iloc[0] if 'frame' in rows else None
    sizes = rows[rows['round'] == count].groupby('shots').bag_size.median()
    for k, (shots, size) in enumerate(sizes.items()):
        color, cell, shift = budget_color(shots), ucj[ucj.shots == shots], count + .05 * (k - (len(sizes) - 1) / 2)
        ax.plot([shift + .5] * len(cell), cell[y].where(cell[y] > 0), ls='none', marker='s', markersize=6, color=color)
        nonpositive_marks(ax, [shift + .5] * len(cell), cell[y], color)
        found = nearest_hci(mine, system, frame, size)
        for _, hci in found.sort_values('hci_seed', key=lambda seeds: seeds.map(list(HCI_STATE_MARKERS).index), kind='stable').iterrows():
            ax.plot([shift + .8], [hci[y] if hci[y] > 0 else np.nan], ls='none', markersize=6, color=color, **HCI_STATE_MARKERS[hci.hci_seed])
            nonpositive_marks(ax, [shift + .8], [hci[y]], color, hollow=hci.hci_seed == 'af')
            matches.append(dict(shots=shots, seed=hci.hci_seed, ratio=hci.bag_size / size, spin=hci.spin_square))
    return matches


def baseline_legend(ax: Axes, states: pd.DataFrame, matches: Mapping[str, list[dict]]) -> None:
    """The legend entries of the UCJ-SQD squares and the HCI diamonds (the UCJ circuit line is named on the line)."""
    ucj = states[states.state == 'ucj_sqd'] if len(states) else states
    if len(ucj):
        config = ucj.iloc[0]
        ax.plot([], [], ls='', marker='s', color='gray', label=f'UCJ-SQD final state (reps {int(config.reps)}'
                f'{", split spins" if bool(config.split_spins) else ""}; each seed, around R + 0.5)')
    for seed in dict.fromkeys(m['seed'] for found in matches.values() for m in found):
        ax.plot([], [], ls='', color='gray', label=f'HCI state nearest our size ({seed.upper()} seed, around R + 0.8)', **HCI_STATE_MARKERS[seed])


def baseline_seed_lines(study: Study, states: pd.DataFrame, systems: list[str]) -> list[str]:
    """The exact UCJ-SQD seed count per system of every shot budget the figure's ``systems`` draw (the box and the caption), as seed_lines
    gives the runs': ``UCJ-SQD seeds: 1e5: 5; 1e8: 5 (N2 1.10 Å), 4 (N2 2.50 Å)``."""
    ucj = states[(states.state == 'ucj_sqd') & states.system.isin(systems)] if len(states) else states
    if ucj.empty:
        return []
    texts = []
    for shots, cell in ucj.groupby('shots'):
        counts = cell.groupby('system').seed.nunique()
        texts.append(f'{shots_label(shots)}: ' + (str(int(counts.iloc[0])) if counts.nunique() == 1 else
                                                  ', '.join(f'{int(n)} ({plots.system_title(study, s)})' for s, n in counts.items())))
    return ['UCJ-SQD seeds: ' + '; '.join(texts)]


def baseline_text(study: Study, states: pd.DataFrame, systems: list[str], matches: Mapping[str, list[dict]]) -> str:
    """The caption sentences of the baselines a per-round state figure of ``systems`` draws (``matches``: draw_baselines' HCI matches by panel
    title)."""
    states = states[states.system.isin(systems)] if len(states) else states
    if states.empty:
        return ''
    ucj = states[states.state == 'ucj_sqd']
    spins = '; '.join(f'{plots.system_title(study, system)}: {g.spin_square.min():.2g} to {g.spin_square.max():.2g}' for system, g in ucj.groupby('system'))
    circuits = '; '.join(f'{plots.system_title(study, c.system)}: 1 - F = {c.infidelity:.2g}, E - E_FCI = {c.energy_error:.2g} Ha, <S^2> = {abs(c.spin_square):.2g}'
                         for c in states[states.state == 'ucj_circuit'].itertuples())
    hci = '; '.join(f'{name}: ' + ', '.join(f'{shots_label(m["shots"])} {m["seed"].upper()} x{m["ratio"]:.2g} ({m["spin"]:.2g})' for m in found)
                    for name, found in matches.items() if found)
    return (f'Baselines ({csv_file("baseline_state_fidelity")}; no baseline run saved its state, so each is rebuilt from its record and checked '
            'against it): dash-dotted line, the UCJ circuit state UCJ-SQD samples (CCSD-initialized, not optimized'
            + (f'; {circuits}' if circuits else '') + '); squares (around R + 0.5, the '
            'budgets side by side), the UCJ-SQD final state of each seed at the panel\'s budgets, the lowest root of any spin of its subspace, as UCJ-SQD solves it'
            + (f' (<S^2> per system, lowest and highest: {spins}; a state of another spin than the singlet has F = 0 with the FCI ground state)' if spins else '')
            + '; diamonds (around R + 0.8, side by side), at each budget the converged HCI state of the benchmark grid nearest in size to the subspace of round R (the median over '
            'the seeds), filled from the HF determinant, hollow from the AF pair. HCI size over ours and the HCI state\'s <S^2>, per panel and '
            f'budget: {hci or "no HCI state"}.')


PREPARATION_TEXT = ('Dashed lines, open circles: the QSENSE states the round drew its shots from, 1 - F_prep with the preparation fidelity '
                    'F_prep = <Psi_FCI|rho|Psi_FCI> = sum_j w_j |<Psi_FCI|phi_j>|^2, rho = sum_j w_j |phi_j><phi_j|, over the UCSF states phi_j the round funded (as the run sampled them, rebuilt from its '
                    'caches), w_j their shares of the round\'s shots: a shot-weighted mixture, never a coherent sum (geometric mean over the same '
                    'seeds as psi_0). Open pentagons (at R + 0.25, the budgets side by side): the QSENSE states of the whole run, 1 - F_prep over '
                    'the shots of rounds 1..R together (each seed), the counterpart of the UCJ circuit state, which draws every shot from one state.')


def draw_preparations(ax: Axes, preparations: pd.DataFrame, rows: pd.DataFrame, count: Any) -> None:
    """1 - F_prep (csv/preparation_state_fidelity.csv) of the runs ``rows`` draws psi_0 of: of each round's shots (scope ``round``), the
    geometric mean over their seeds per shot budget as a dashed line, a point with a seed whose F_prep is not reported having none; and of the
    shots of the whole run (scope ``through_round`` at round ``count``), each seed as an open pentagon at R + 0.25, side by side by budget."""
    if preparations.empty:
        return
    these = preparations[preparations.history_file.isin(set(rows.history_file))]
    these = these.assign(preparation_infidelity=1 - these.preparation_fidelity)
    for shots, cell in these[these.scope == 'round'].groupby('shots'):
        mean = cell.groupby('round').preparation_infidelity.agg(lambda v: geometric(v) if v.notna().all() else np.nan)
        ax.plot(mean.index, mean.values, ls='--', marker='o', mfc='none', markersize=5, color=budget_color(shots))
    whole = these[(these.scope == 'through_round') & (these['round'] == count)]
    budgets = sorted(whole.shots.unique())
    for k, shots in enumerate(budgets):
        cell = whole[whole.shots == shots].preparation_infidelity
        ax.plot([count + .25 + .05 * (k - (len(budgets) - 1) / 2)] * len(cell), cell.where(cell > 0), ls='none', marker='p', mfc='none',
                markersize=8, color=budget_color(shots))


def infidelity_by_round(study: Study, output: Path, selection: Mapping[str, Any]) -> list[Made]:
    """1 - F of psi_0 against the round and of the rotated final state, the headline's scorer and angle reference only (headline_arms), one
    figure per number of rounds R and sector admission (state_figure_parts), a panel per system; with the baselines (draw_baselines) and
    1 - F_prep of the QSENSE states each round and the whole run drew from (draw_preparations), when computed."""
    states = read(output, 'round_state_fidelity')
    if states.empty:
        return []
    states = add_scorer(states)
    rounds, final, baselines = states[states.state == 'round_psi0'], rotated_finals(states), read(output, 'baseline_state_fidelity')
    rounds = headline_arms(output, rounds, selection)
    preparations = read(output, 'preparation_state_fidelity')
    made = []
    for count in sorted(rounds['rounds'].dropna().unique()):
        for token, clause, part in state_figure_parts(output, rounds[rounds['rounds'] == count]):
            at, cells, fig, axes = round_count_panels(study, part, count)
            gaps, matches = {}, {}
            for ax, (system, key, title, rows) in zip(np.ravel(axes), cells):
                gaps[' '.join(title.split())] = per_seed_lines(ax, rows, 'round', 'infidelity')
                draw_preparations(ax, preparations, rows, count)
                matches[' '.join(title.split())] = draw_baselines(ax, baselines, system, rows, count, 'infidelity')
                after = finals_of(final, system, key, count)
                for shots, cell in after.groupby('shots'):
                    ax.plot([count + .25] * len(cell), cell.infidelity.where(cell.infidelity > 0), ls='none', marker='*', markersize=10,
                            color=budget_color(shots))
                    nonpositive_marks(ax, [count + .25] * len(cell), cell.infidelity, budget_color(shots))
                ax.set(yscale='log', xlabel='Adaptive round', ylabel=r'Infidelity $1 - F$, $F = |\langle\Psi_\mathrm{FCI}|\psi\rangle|^2$' if ax is axes[0, 0] else '')
                ax.set_xticks(range(int(rows['round'].min()), int(count) + 1))         # the rounds only: the markers right of R are not a round
                ax.set_title(title, fontsize=plots.TITLE_SIZE * .8)
            budget_legend(axes[0, 0], at)
            axes[0, 0].plot([], [], ls='', marker='*', markersize=10, color='gray', label='final state after the orbital rotation (at R + 0.25)')
            if not preparations.empty:
                axes[0, 0].plot([], [], ls='--', marker='o', mfc='none', color='gray', label=r'QSENSE states the round drew from: $1 - F_\mathrm{prep}$ with $F_\mathrm{prep} = \langle\Psi_\mathrm{FCI}|\rho|\Psi_\mathrm{FCI}\rangle$ '
                                      r"and $\rho = \sum_j w_j |\phi_j\rangle\langle\phi_j|$ ($w_j$: the share of the round's shots drawn from state $\phi_j$)")
                axes[0, 0].plot([], [], ls='', marker='p', mfc='none', markersize=8, color='gray',
                                label=r'QSENSE states of the whole run ($1 - F_\mathrm{prep}$ with $w_j$ the share of all its shots; each seed at R + 0.25)')
            baseline_legend(axes[0, 0], baselines, matches)
            plots.legend_below(fig, axes, columns=2)
            drawn = systems_of(study, at)
            made.append(emit(fig, output, f'diagnostics/infidelity_by_round_rounds{int(count)}{token}',
                             f'Infidelity with the FCI ground state of psi_0 of every adaptive round, at R = {int(count)} rounds{clause}: a panel per system and '
                             f'configuration, on one scale. {headline_arms_text(at, selection, "round_state_fidelity")}{STATE_TERMS} Colour: the shot budget; small points: each seed, line: their geometric mean. {gap_text(gaps)} '
                             'Stars: the final state after the orbital rotation (each seed), compared in the FCIDUMP orbitals; the final state before the rotation '
                             f'is psi_0 of round R. {PREPARATION_TEXT + " " if not preparations.empty else ""}'
                             f'{baseline_text(study, baselines, drawn, matches)} {NO_STATES_NOTE} Values per run in '
                             f'{csv_file("round_state_fidelity")} (with the captured FCI weight, an upper bound on F)'
                             + (f'; F_prep of the shots of rounds 1..r together for every r, the distribution fidelity F_dist of the raw preparation distribution '
                                f'and every run whose states were not exported in {csv_file("preparation_state_fidelity")}' if not preparations.empty else '')
                             + '.', at,
                             'every run that exported its subspace ground states', result=False,
                             replicates=(*seed_lines(cells), *baseline_seed_lines(study, baselines, drawn)),
                             notes=one_experiment_notes(study, at), box=False))
    return made


def expected_energy_by_round(study: Study, output: Path, selection: Mapping[str, Any]) -> list[Made]:
    """E_alloc[E_0] - E_FCI against the round, the headline's scorer and angle reference only (headline_arms), one figure per number of
    rounds R and sector admission (state_figure_parts) with a panel per system on one y scale; the realized E_0 - E_FCI as open markers
    and the final energy after the orbital rotation as stars at R + 0.25."""
    expected = read(output, 'expected_subspace_energy')
    if expected.empty:
        return []
    expected, states = add_scorer(expected), add_scorer(read(output, 'round_state_fidelity'))
    expected = headline_arms(output, expected, selection)
    final, baselines = rotated_finals(states), read(output, 'baseline_state_fidelity')
    made = []
    for count in sorted(expected['rounds'].dropna().unique()):
        for token, clause, part in state_figure_parts(output, expected[expected['rounds'] == count]):
            at, cells, fig, axes = round_count_panels(study, part, count)
            gaps, matches = {}, {}
            for ax, (system, key, title, rows) in zip(np.ravel(axes), cells):
                gaps[' '.join(title.split())] = per_seed_lines(ax, rows, 'round', 'expected_error')
                matches[' '.join(title.split())] = draw_baselines(ax, baselines, system, rows, count, 'energy_error')
                after = finals_of(final, system, key, count)
                for shots, cell in rows.groupby('shots'):
                    color = budget_color(shots)
                    ax.plot(cell['round'] + .08, cell.energy_error.where(cell.energy_error > 0), ls='none', marker='o', markersize=5, mfc='none', color=color)
                    error = after[after.shots == shots].energy_error
                    ax.plot([count + .25] * len(error), error.where(error > 0), ls='none', marker='*', markersize=10, color=color)
                    nonpositive_marks(ax, [count + .25] * len(error), error, color)
                plots.reference_line(ax, study.chem_acc_ha, 'Chemical accuracy', vertical=False)
                ax.set(yscale='log', xlabel='Adaptive round', ylabel=EXPECTED_ERROR if ax is axes[0, 0] else '')
                ax.set_xticks(range(int(rows['round'].min()), int(count) + 1))
                ax.set_title(title, fontsize=plots.TITLE_SIZE * .8)
            budget_legend(axes[0, 0], at)
            axes[0, 0].plot([], [], ls='', marker='o', mfc='none', color='gray', label=r'realized $E_0 - E_\mathrm{FCI}$ (shifted right by 0.08)')
            axes[0, 0].plot([], [], ls='', marker='*', markersize=10, color='gray', label=r'final energy after the orbital rotation ($E - E_\mathrm{FCI}$, at R + 0.25)')
            baseline_legend(axes[0, 0], baselines, matches)
            plots.legend_below(fig, axes, columns=2)
            drawn = systems_of(study, at)
            these = states[states.condition.isin(set(part.condition))] if 'condition' in states else states
            made.append(emit(fig, output, f'diagnostics/expected_energy_by_round_rounds{int(count)}{token}',
                             f'Expected subspace energy of every adaptive round from round 2, error to FCI, at R = {int(count)} rounds{clause}: a panel per system '
                             f'and configuration, on one scale. {headline_arms_text(at, selection, "expected_subspace_energy")}{EXPECTED_TERMS} Colour: the shot budget; small points: each seed, line: their geometric mean '
                             f'(the expected error can fall below zero: the first-order estimate can lie below FCI). {gap_text(gaps)} Open markers: the realized '
                             'E_0 - E_FCI of the same runs; stars: the final energy after the orbital rotation (each seed), the reported energy '
                             f'({rotation_gain_text(study, these, count) or "no rotated final state saved"}; a log axis shows it as a short step). '
                             f'{estimate_check_text(cells)} {baseline_text(study, baselines, drawn, matches)} Baseline energies: E - E_FCI of the rebuilt '
                             f'state. {NO_STATES_NOTE}', at, 'every run that exported its subspace ground states', result=False,
                             replicates=(*seed_lines(cells), *baseline_seed_lines(study, baselines, drawn)),
                             notes=one_experiment_notes(study, at), box=False))
    return made


def infidelity_vs_expected_energy(study: Study, output: Path, selection: Mapping[str, Any]) -> list[Made]:
    """1 - F of psi_0 against E_alloc[E_0] - E_FCI, every round from round 2 of every run of the headline's scorer and angle reference
    (headline_arms); one figure per number of rounds R and sector admission (state_figure_parts), a panel per system on one scale (both axes)."""
    expected = read(output, 'expected_subspace_energy')
    if expected.empty:
        return []
    expected = headline_arms(output, add_scorer(expected), selection)
    made = []
    for count in sorted(expected['rounds'].dropna().unique()):
        for token, clause, part in state_figure_parts(output, expected[expected['rounds'] == count]):
            at, cells, fig, axes = round_count_panels(study, part, count, sharex=True)
            for ax, (system, _, title, rows) in zip(np.ravel(axes), cells):
                for shots, cell in rows.groupby('shots'):
                    color = budget_color(shots)
                    for _, run in cell.groupby('seed'):
                        run = run.sort_values('round')
                        ax.plot(run.expected_error, run.infidelity, ls='-', lw=.6, alpha=.5, color=color, marker='o', markersize=4)
                plots.reference_line(ax, study.chem_acc_ha, 'Chemical accuracy', vertical=True)
                plots.loglog(ax, EXPECTED_ERROR, r'Infidelity $1 - F$, $F = |\langle\Psi_\mathrm{FCI}|\psi_0\rangle|^2$' if ax is axes[0, 0] else '')
                ax.set_title(title, fontsize=plots.TITLE_SIZE * .8)
            budget_legend(axes[0, 0], at)
            plots.legend_below(fig, axes, columns=3)
            made.append(emit(fig, output, f'diagnostics/infidelity_vs_expected_energy_rounds{int(count)}{token}',
                             f'Infidelity of psi_0 against the expected subspace energy, every adaptive round from round 2 of every run at R = {int(count)} '
                             f'rounds{clause} (one point each; a thin line joins the rounds of one run): a panel per system and configuration, on one scale. '
                             f'{headline_arms_text(at, selection, "expected_subspace_energy")}{STATE_TERMS} {EXPECTED_TERMS} Colour: the shot budget. {NO_STATES_NOTE}', at, 'every run that exported its subspace ground states',
                             result=False, replicates=tuple(seed_lines(cells)), notes=one_experiment_notes(study, at), box=False))
    return made


def score_rows(study: Study, frame: pd.DataFrame) -> list[tuple[str, tuple, str, pd.DataFrame]]:
    """The panel rows of a round-score figure, (system, configuration, title, rows): one per system and configuration of the headline
    (experiment, shot allocation scorer and seniority set; nothing is pooled across settings), titled by the system and, when a system has
    several, by what tells them apart (the seniority set and the scorer, else the experiment). ``frame`` has its ``scorer`` (``add_scorer``)."""
    keys = [c for c in ('condition', 'scorer', 'senset') if c in frame]
    labels, cells = experiment_labels(study), []
    for system in systems_of(study, frame):
        here = frame[frame.system == system]
        groups = list(here.groupby(keys, sort=False, dropna=False))
        varies = {c: c in here and here[c].nunique() > 1 for c in ('senset', 'scorer')}
        titled = []
        for key, rows in groups:
            names = [*([plots.seniority_set_text(rows['senset'])] if varies['senset'] else []),
                     *([plots.allocation_label(rows['scorer'].iloc[0])] if varies['scorer'] else [])]
            titled.append((key, rows, names))
        unique = len({tuple(names) for _, _, names in titled}) == len(titled)
        for key, rows, names in titled:      # the experiment too when the set and scorer alone do not tell the rows apart
            if len(titled) > 1 and not unique:
                names = [*names, labels.get(rows['condition'].iloc[0], rows['condition'].iloc[0])]
            cells.append((system, key, ', '.join([plots.system_title(study, system), *names]), rows))
    return cells


def share_text(share: float) -> str:
    """A share as a whole percentage, never ``0%`` for a share that is not zero (``<1%``)."""
    return '<1%' if 0 < share < .005 else f'{share:.0%}'


def score_selection(selection: Mapping[str, Any]) -> dict:
    """The headline selection without its round count: the round-score figures draw every R of the headline experiment."""
    return {k: v for k, v in selection.items() if k != 'rounds'}


def round_score_statistics(study: Study, output: Path, selection: Mapping[str, Any]) -> list[Made]:
    """The mean (solid) and median (dashed) over the states of each round, of the three round scores, the headline experiment (none without a
    declared headline: the curves would pool experiments); one figure per number of rounds R, a row per system and configuration of the headline
    (:func:`score_rows`) and a column per score."""
    statistics = restrict(read_rounds(output, 'round_score_statistics'), score_selection(selection)) if 'condition' in selection else pd.DataFrame()
    if statistics.empty:
        return []
    statistics = add_scorer(statistics)
    made = []
    for count in sorted(statistics['rounds'].dropna().unique()):
        at = statistics[statistics['rounds'] == count]
        cells, scores = score_rows(study, at), [c for c in ROUND_SCORE_TEXT if c in set(at.score)]
        fig, axes = plots.grid(len(cells), len(scores), panel=(4.2, 3.2), sharex=True, sharey='col')
        gaps: dict[str, int] = {}
        for i, (_, _, title, part) in enumerate(cells):
            for j, score in enumerate(scores):
                ax, rows = axes[i, j], part[part.score == score]
                for shots, cell in rows.groupby('shots'):
                    color = budget_color(shots)
                    for column, ls, marker in (('mean', '-', 'o'), ('median', '--', 's')):
                        ax.plot(cell['round'], cell[column].where(cell[column] > 0), ls='none', marker=marker, markersize=2.5, color=color, alpha=.4)
                        nonpositive_marks(ax, cell['round'], cell[column], color, hollow=column == 'median')
                        line = cell.groupby('round')[column].agg(geometric)
                        ax.plot(line.index, line.values, ls=ls, marker=marker, markersize=3.5, color=color)
                    ax.plot([], [], ls='-', color=color, label=f'{shots_label(shots)} shots')
                for column in ('mean', 'median'):
                    gaps[f'{" ".join(title.split())}, {SCORE_SHORT[score][0]} {column}'] = gaps_of(rows, ['shots', 'round'], column)
                gating = rows[rows.sector_admission_scorer == score.removeprefix('admission_')] if 'sector_admission_scorer' in rows else rows.iloc[:0]
                for threshold in gating.sector_admission_threshold.dropna().unique():
                    plots.reference_line(ax, threshold, 'admission threshold', vertical=False)
                short, unit = SCORE_SHORT[score]
                ax.set(yscale='log', xlabel='Adaptive round' if i == len(cells) - 1 else '',
                       ylabel='Mean or median over the states' if j == 0 else '')
                ax.xaxis.set_major_locator(MaxNLocator(integer=True))
                ax.set_title(f'{title}: {short} ({unit})', fontsize=plots.TITLE_SIZE * .8)
        axes[0, 0].plot([], [], ls='-', marker='o', color='gray', label='mean over the states (geometric mean over seeds)')
        axes[0, 0].plot([], [], ls='--', marker='s', color='gray', label='median over the states (geometric mean over seeds)')
        plots.legend_below(fig, axes, columns=4)
        made.append(emit(fig, output, f'diagnostics/round_scores_rounds{int(count)}',
                         f'Round scores per adaptive round at R = {int(count)} rounds: the mean (solid) and median (dashed) over the states of the round, a row '
                         'per system and configuration of the headline' + (' and a column per score (each column on one scale)' if len(scores) > 1 else '') + ': '
                         + '; '.join(ROUND_SCORE_TEXT[score][1] for score in scores) + '. '
                         'Colour: the shot budget; small points: each seed, lines: their geometric mean. A candidate is scored again every '
                         'round until admitted. ' + gap_text(gaps).replace('those seeds are triangles', 'those seeds are triangles (hollow: a median)')
                         + ' Values per run and round, with the counts, exact zeros, standard deviation (ddof = 1), quartiles and extremes, '
                         f'in {csv_file("round_score_statistics")}.', at, headline_text(score_selection(selection)), result=False,
                         replicates=tuple(seed_lines(cells))))
    return made


def round_score_distribution(study: Study, output: Path, selection: Mapping[str, Any]) -> list[Made]:
    """The distribution over the states of the three round scores in each round (a line per round), the headline experiment (none without a
    declared headline); one figure per number of rounds R, a row per system and configuration of the headline (:func:`score_rows`) and a column
    per score."""
    counts_table = restrict(read_rounds(output, 'round_score_histogram'), score_selection(selection)) if 'condition' in selection else pd.DataFrame()
    if counts_table.empty:
        return []
    counts_table = add_scorer(counts_table)
    made = []
    for count in sorted(counts_table['rounds'].dropna().unique()):
        at = counts_table[counts_table['rounds'] == count]
        cells, scores = score_rows(study, at), [c for c in ROUND_SCORE_TEXT if c in set(at.score)]
        fig, axes = plots.grid(len(cells), len(scores), panel=(4.4, 3.4), sharex='col', sharey='col')
        for i, (_, _, title, part) in enumerate(cells):
            for j, score in enumerate(scores):
                ax, rows = axes[i, j], part[part.score == score]
                gating = rows[rows.sector_admission_scorer == score.removeprefix('admission_')] if 'sector_admission_scorer' in rows else rows.iloc[:0]
                thresholds = sorted(gating.sector_admission_threshold.dropna().unique())
                for r, cell in rows.groupby('round'):
                    pooled = cell.groupby(['log10_low', 'log10_high'])['count'].sum().reset_index()
                    total = pooled['count'].sum()
                    binned = np.zeros(len(SCORE_BIN_EDGES) - 1)       # back onto the contiguous grid (the table keeps non-empty bins)
                    np.add.at(binned, np.rint((pooled.log10_low.to_numpy() - SCORE_BIN_EDGES[0]) / np.diff(SCORE_BIN_EDGES[:2])).astype(int), pooled['count'])
                    first = int(np.searchsorted(SCORE_BIN_EDGES, DISPLAY_FLOOR_LOG10 - 1e-9))
                    below = binned[:first].sum() / total
                    above = ', '.join(f'{share_text(binned[int(np.searchsorted(SCORE_BIN_EDGES, np.log10(t) - 1e-9)):].sum() / total)} > {t:g}'
                                      for t in thresholds)
                    label = f'round {int(r)}: {total:,} rows' + (f', {above}' if above else '') + (f', {share_text(below)} at or below 1e-16' if below else '')
                    shown = np.flatnonzero(binned[first:]) + first
                    color = colormaps['plasma'](.85 * (int(r) - 2) / max(int(count) - 2, 1))      # early rounds dark, late ones light
                    if len(shown):
                        ax.stairs(binned[shown[0]:shown[-1] + 1] / total, 10 ** SCORE_BIN_EDGES[shown[0]:shown[-1] + 2], color=color, label=label)
                    else:
                        ax.plot([], [], color=color, label=label)
                for t in thresholds:
                    plots.reference_line(ax, t, 'admission threshold', vertical=True)
                short, unit = SCORE_SHORT[score]
                ax.set(xscale='log', ylabel='Fraction of the round\'s rows' if j == 0 else '')        # the title names the score: no x label under the legend
                ax.set_title(f'{title}: {short} ({unit})', fontsize=plots.TITLE_SIZE * .8)
                below_axes = offset_copy(ax.transAxes, fig=fig, y=-24 if i == len(cells) - 1 else -4, units='points')     # the last row: under its tick labels
                ax.legend(fontsize=plots.text_size(6.5), frameon=False, loc='upper left', bbox_to_anchor=(0, 0), bbox_transform=below_axes)
        made.append(emit(fig, output, f'diagnostics/round_score_distribution_rounds{int(count)}',
                         f'Distribution of the round scores over the states of each adaptive round at R = {int(count)} rounds, a row per system and '
                         'configuration of the headline' + (' and a column per score (each column on one scale)' if len(scores) > 1 else '') + ': '
                         + '; '.join(ROUND_SCORE_TEXT[score][1] for score in scores) + '. '
                         'The rows of every shot budget and seed of the headline experiment are pooled (bins of a quarter decade; '
                         'dotted: the admission threshold of the runs that gate on the score; scores at or below 1e-16, numerical zeros of symmetry-forbidden '
                         'couplings or states with nothing left to draw, are counted in the legend and not drawn). A candidate is scored again every round '
                         'until admitted, so the admission rows of a round are the candidates still outside; the allocation rows are the admitted states. '
                         f'Per run and round in {csv_file("round_score_histogram")} and {csv_file("round_score_statistics")}.',
                         at, headline_text(score_selection(selection)), result=False, replicates=tuple(seed_lines(cells, 'history_file', 'Pooled runs'))))
    return made


# ── entry point ───────────────────────────────────────────────────────────────────────────────

def all_figures_name(prefix: str) -> str:
    """The LaTeX document that collects a report's figures, without its extension: ``<prefix>_all_figures`` (``plots.report_prefix``)."""
    return plots.prefixed('all_figures', prefix)


def run(study: Study, runs: pd.DataFrame, *, output_dir: str | Path | None = None, provenance: Provenance | None = None,
        prefix: str | None = None) -> pd.DataFrame:
    """Draw every family and write the ``.tex`` next to each figure and ``figures/<prefix>_all_figures.tex``; returns the index (figure,
    description) the README lists. ``provenance`` (built by the report) states the code regimes of the data in the captions; ``prefix`` is the
    report's file prefix (``plots.report_prefix``, computed here when not given). The module state the figure families read (the study, its spin
    targeting and sector kinds, the prefix, the angle source the legends leave unnamed) holds for this call only."""
    output = Path(output_dir or study.output_dir)
    data = prepare(runs, study)
    headline_angles = role_curves(read(output, 'cells'), 'headline').get('angles', pd.Series(dtype=str)).dropna().unique()
    study_angles = data['angles'].dropna().unique() if 'angles' in data else []
    try:
        _STUDY[:] = [study]
        plots.set_font_scale(study.sections.get('benchmark', {}).get('figures', {}).get('font_scale', plots.DEFAULT_FONT_SCALE))
        plots.UNNAMED_ANGLES = next(iter(headline_angles if len(headline_angles) == 1 else study_angles if len(study_angles) == 1 else []), None)
        if 'enforce_spin_symmetry' in data:
            _SPIN_TARGETED.update(data.groupby('condition')['enforce_spin_symmetry'].agg(lambda v: bool(v.fillna(False).astype(bool).all())))
        _SECTOR_KINDS.update(sector_kind_by_condition(data))
        _REPORT_PREFIX[:] = [prefix or plots.report_prefix(study, data, output)]
        made = [*benchmark(study, data, output), *ablations(study, data, output),
                *comparisons(study, data, output), *diagnostics(study, output)]
        provenance = provenance or Provenance.build(study, {})
        (output / 'figures').mkdir(parents=True, exist_ok=True)
        (output / 'csv').mkdir(parents=True, exist_ok=True)
        for entry in made:
            write_figure_tex(output / 'figures' / entry.name, entry.description, provenance.caption(entry.data, entry.selection, entry.result),
                             entry.conditions, entry.replicates)
        (output / 'figures' / f'{all_figures_name(_REPORT_PREFIX[-1])}.tex').write_text(all_figures_tex([entry.name for entry in made]))
    finally:
        for state in (_STUDY, _SPIN_TARGETED, _SECTOR_KINDS, _REPORT_PREFIX):
            state.clear()
        plots.UNNAMED_ANGLES = None
        plots.set_font_scale()
    return pd.DataFrame([(entry.name, entry.description) for entry in made], columns=['figure', 'description'])
