"""What every figure family uses (the families are the ``figures_*`` modules; ``figures.run`` draws them all): the record of a
figure written (:class:`Made`) and :func:`emit`, which names it, states what it holds fixed and saves it; the axis labels; the curve, line-style
and legend helpers of the scorer, uniform, UCJ-SQD and HCI curves; the dimension lines; the means over replicates a figure draws. The module
state (:data:`_STUDY`, :data:`_SPIN_TARGETED`, :data:`_SECTOR_KINDS`, :data:`_REPORT_PREFIX`) is set by ``figures.run`` and holds for that
call only.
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
from matplotlib.transforms import blended_transform_factory
from . import plots
from . import stats
from .analysis import main_subset, sector_kinds, shots_label, summarize_cells
from .benchmark import CURVE, ucj_role
from .config import Study
from . import rounds_decided_during_the_run as decided
from .seniority import dimension_lines as sector_dimension_lines
from .store import read

SHOTS = 'Total shots of the run (N)'      # a run at a declared budget N: its total over the rounds (owner, 2026-11-23, A6)
# which shots a shots axis of the new loop counts (owner, 2026-11-22: he could not tell): a run's total, those drawn up to and including a
# round, or a round's own
SHOTS_OF_THE_RUN = 'Total shots of the run'
SHOTS_UP_TO_THE_ROUND = 'Shots drawn up to and including the round'
DIMENSION_OF_THE_ROUND = 'Diagonalized dimension after the round\n(determinants)'
SHOTS_IN_THE_ROUND = 'Shots drawn in the round'
ERROR = 'Absolute energy error (Ha)'
DIMENSION = 'Diagonalized dimension (determinants)'
RUNTIME = 'Wall time per calculation (s)'
RUNTIME_CAVEAT = ('Wall times are subprocess times as recorded; the load of the machine at the time (other sweep drivers, memory pressure) '
                  'is not recorded, so compare levels measured together rather than read them as an absolute cost.')
DIMENSION_COLORS = ('#cc79a7', '#8c564b', '#17becf', '#7f7f7f')      # one per seniority set (cycled) when the figure does not colour by set; the Hilbert space is black
HCI_MARKERS = '.x+*'                                                  # one per orbital frame
HCI_SEED_MARKERS = {'hf': 'o', 'af': 's'}                             # markers only ([benchmark.hci] lines = false): one per seed
SUBSET_KEYS = [*CURVE, 'shots']
HATCHES = (None, '//', 'xx', '..')
AXES = {'shots': SHOTS, 'error_mean': ERROR, 'mean_dim': DIMENSION}      # axis labels of the cost-axis views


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
# the bandit's knobs, which a run whose rounds and shots are decided during the run (rounds_policy set) does not use: main.py requires
# exploration 0 and adaptation 1 of it (adaptive_round_policies), so the box of its figures does not state them (2026-11-24)
NOT_USED_BY_RUNS_DECIDED_DURING_THE_RUN = ('exploration', 'adaptation')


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
    decided_during_the_run = 'rounds_policy' in data and data['rounds_policy'].notna().all()
    for column in FIXED_COLUMNS:
        if column not in data or data[column].dropna().empty or (column == 'round1_share' and set(data[column].dropna()) == {'none'}):
            continue          # (a study without sector growth has nothing to say about it)
        if decided_during_the_run and column in NOT_USED_BY_RUNS_DECIDED_DURING_THE_RUN:
            continue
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
    # the budgets N of the runs given one: a run that ends by a threshold has none (its ``shots`` is its cell's median shots used, which
    # places it on a shot axis), and the box of its figures never states one (plan 2026-11-20, section 5)
    given = data[data['rounds_policy'].isna()] if 'rounds_policy' in data else data
    shots = sorted(given.shots.dropna().unique()) if 'shots' in given else []
    if len(shots) > 1:
        lines.append(f'shots: {shots_label(shots[0])} to {shots_label(shots[-1])}')
    return lines


def emit(fig: Figure, output: Path, name: str, description: str, data: pd.DataFrame | None = None, selection: str = '', view: str = '',
         result: bool = True, notes: tuple[str, ...] = (), replicates: tuple[str, ...] = (), box: bool = True,
         replaced: Mapping[str, str] | None = None) -> Made:
    """Write ``figures/<name>.pdf`` and ``.png`` (``name`` is ``<family>/<figure>``, the figure prefixed with the study's system and the sector kinds
    of the adaptive curves ``data`` holds (``plots.name_prefix``, ``analysis.sector_kinds``), extended by the angle sources and bandit windows of
    ``data`` (``plots.tagged``) and then the ``view``, e.g. ``_vs_shots``) and return the record whose ``.tex`` and index entry use the same name.
    The panel titles get the sector kinds after the system name. ``notes``: lines the box adds to the fixed conditions. ``replicates``: the exact
    replicate or seed counts of a figure whose legend does not carry them as curve labels (seed_lines); the counts the legend gave up
    (plots.shared_legend_parts, as count_lines formats them) join them, and both the box and the caption state them. ``box``: False leaves the
    box out and puts its lines in the caption, as ``fixed_conditions_in_caption`` does for every figure. ``replaced``: a study line that starts with
    a key is replaced by its value in this figure (a figure that draws other energies than the study's line names)."""
    study = _STUDY[-1] if _STUDY else None
    kinds = sector_kinds(data, _SECTOR_KINDS) if data is not None else set()
    name = plots.prefixed(plots.tagged(name, data) + view, plots.name_prefix(study, kinds) if study is not None else '')
    if study is not None:
        plots.mark_sector_kinds(fig, study, kinds)
    fixed = [next((new for start, new in (replaced or {}).items() if line.startswith(start)), line) for line in fixed_conditions_lines(study, data)]
    if study is not None and decided.admission_named_by_its_symbol(study):
        fixed.append(decided.ADMISSION_DEFINITION)          # the symbol defined once in every box (owner, 2026-11-25: "just epsilon2 now")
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


def error_bar_note() -> str:
    """The caption sentence that says what a point and its error bars are (owner, 2026-11-23: the mean only, no replicate points)."""
    spread = ('a factor exp(SD of the log error) either side' if stats.FIGURE_ERROR_MEAN == 'geometric' else 'plus and minus one SD of the error')
    return (f'Each point: the {stats.figure_error_mean_text()} of the error over the independent replicates and the arithmetic mean of the '
            f'dimension; error bars: one standard deviation over the replicates ({spread} on an error axis, of the dimension on a dimension '
            'axis).')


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
                  styles: Mapping[Any, int] | None = None, headline: bool = False,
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
    seniority sectors. ``styles`` (from :func:`line_styles` of the whole figure) keeps a line style the same in every panel. Error bars: one
    standard deviation over the replicates (:func:`plots.uncertainty`)."""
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


def variant_curves(ax: Axes, frame: pd.DataFrame, x: str, y: str, *, colors: Mapping[str, str], experiments: Mapping[str, str], headline: set[str],
                   styles: Mapping[Any, int], admission: Mapping[str, str] | None = None) -> None:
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


def uniform_curve(ax: Axes, frame: pd.DataFrame, x: str, y: str, *, sets: list[str] | None = None,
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
        pooled = rows['pool_alpha_and_beta_strings'].astype(bool) if 'pool_alpha_and_beta_strings' in rows else pd.Series(False, index=rows.index)
        fixed = rows.reps.nunique() == 1 and (rows.split_spins.nunique() == 1 if 'split_spins' in rows else True) and pooled.nunique() == 1
        config = (f'reps = {int(rows.reps.iloc[0])}' + (f', split spins {plots.level_label(str(rows.split_spins.iloc[0]) == "True")}' if 'split_spins' in rows else '')
                  + (', alpha and beta strings pooled' if pooled.iloc[0] else '')
                  if fixed else 'best reps and split spins (reps annotated)')
        several = best.source.nunique() > 1
        base = (f'{labels[source]}, {config}' if several and labels and source in labels else
                f'UCJ-SQD, {rows.frame.iloc[0]} frame, {config}' if several else f'UCJ-SQD, {config}')
        names[source] = plots.curve_label(base, rows)
    return names


def ucj_curve(ax: Axes, frame: pd.DataFrame, x: str, y: str, *, label: str, index: int = 0) -> None:
    """One best-reps UCJ-SQD curve (solid; black for the first experiment, then ``plots.UCJ_STYLES``), with the reps that won at each shot budget
    annotated at its points."""
    if frame.empty:
        return
    color, marker = plots.UCJ_STYLES[index % len(plots.UCJ_STYLES)]
    plots.curve(ax, frame[x], frame[y], **plots.uncertainty(frame, x, y), label=label, color=color, ls='-', marker=marker)
    if 'reps' in frame and frame.reps.nunique() > 1:         # annotate the winning reps only when they vary with the budget
        for xv, yv, reps in zip(frame[x], frame[y], frame['reps']):
            if pd.notna(xv) and pd.notna(yv) and pd.notna(reps) and xv > 0 and yv > 0:
                ax.annotate(f'r={int(reps)}', (xv, yv), textcoords='offset points', xytext=(3, 3), fontsize=plots.text_size(6), color=color)


def ucj_draw(ax: Axes, best: pd.DataFrame, x: str, y: str, names: Mapping[Any, str]) -> None:
    """Every UCJ-SQD experiment's curve of one panel's rows; ``names`` (from the whole figure) keeps each one's style the same in every panel."""
    for source, rows in best.groupby('source', sort=False):
        ucj_curve(ax, rows, x, y, label=names[source], index=list(names).index(source))


def eps_text(eps: float) -> str:
    """A selection threshold as a point label: ``1e-4``."""
    mantissa, exponent = f'{eps:.0e}'.split('e')
    return f'{mantissa}e{int(exponent)}'


def hci_options(study: Study) -> dict[str, Any]:
    """How the HCI points are drawn: ``[benchmark.hci] lines`` (false: markers only) and ``labelled_eps`` (the labelled thresholds)."""
    hci = study.sections.get('benchmark', {}).get('hci', {})
    return {'lines': hci.get('lines', True), 'labelled': hci.get('labelled_eps')}


def figure_hci(output: Path) -> pd.DataFrame:
    """The HCI points the figures draw: csv/hci.csv (the lowest root of any spin, ``spin`` = any) and, when the study asks for it
    (``[benchmark.hci] singlet``), csv/hci_singlet.csv (the singlet enforced, ``spin`` = singlet; owner, 2026-11-23: both drawn). Every
    comparison with HCI reads csv/hci.csv alone."""
    any_spin = read(output, 'hci').assign(spin='any')
    both = stacked(any_spin, read(output, 'hci_singlet').assign(spin='singlet'))
    return both if len(both) else any_spin          # an empty table keeps its columns


def hci_curves(ax: Axes, frame: pd.DataFrame, *, ls: str = ':', label_eps: bool = False, hf_color: str = plots.style.CB_PURPLE,
               lines: bool = True, labelled: list[float] | None = None) -> None:
    """One HCI curve per (seed, orbital frame): the seed sets the colour (``hf_color`` for the HF seed), the frame the marker; one point per
    declared threshold, which the legend says (a reference curve, ``plots.REFERENCE``: inside the panel when the legend below would be too
    wide). ``label_eps``: each point is also labelled with its threshold (the headline dimension figures; owner, 2026-10-22), or only the
    thresholds in ``labelled``. ``lines = False``: markers only, the seed setting the marker (owner, 2026-10-27, the Fe2S2 dense grid: the
    converged HCI dimension jumps with the threshold, and a line would bridge the jumps as if HCI had points there). With the
    singlet-enforced curves (:func:`figure_hci`, column ``spin``): those dashed with open markers, each label saying which spin
    (owner, 2026-11-23); the thresholds are labelled on the any-spin curve only."""
    if frame.empty:
        return
    frames = list(dict.fromkeys(frame['frame']))
    spin = frame['spin'] if 'spin' in frame else pd.Series('any', index=frame.index)
    both = spin.nunique() > 1
    for (seed, name, kind), g in frame.assign(spin=spin).groupby(['seed', 'frame', 'spin'], sort=False):
        color, singlet = hf_color if seed == 'hf' else 'gray', kind == 'singlet'
        points = ('points: selection threshold $\\epsilon$' if not label_eps or singlet else 'labelled by the selection threshold $\\epsilon$'
                  if labelled is None else 'labelled: $\\epsilon$ = ' + ', '.join(eps_text(e) for e in labelled))
        which = (', singlet enforced' if singlet else ', lowest root of any spin') if both else ''
        plots.curve(ax, g['dim'], g['err'], label=f'HCI, {seed.upper()} seed, {name} frame{which} ({points})', color=color,
                    ls=('--' if singlet else ls) if lines else 'none', hollow=singlet,
                    marker=HCI_MARKERS[frames.index(name) % len(HCI_MARKERS)] if lines else HCI_SEED_MARKERS[seed], gid=plots.REFERENCE)
        if label_eps and not singlet:
            for dim, err, eps in zip(g['dim'], g['err'], g['eps']):
                if labelled is None or any(np.isclose(eps, e, rtol=1e-9, atol=0) for e in labelled):
                    ax.annotate(eps_text(eps), (dim, err), xytext=(4, 3), textcoords='offset points', color=color, fontsize=0.7 * plots.LEGEND_SIZE,
                                gid=plots.POINT_LABEL)      # its corner: plots.place_point_labels


def dimension_lines(ax: Axes, study: Study, system: str, frame: pd.DataFrame, *, colors: Mapping[str, str] | None = None,
                    vertical: bool = True) -> None:
    """The vertical dimension lines of a plot against the diagonalized dimension: the Hilbert space (black, dotted) and the full seniority
    sectors of each set the drawn rows use (dashed), in that set's colour from ``colors`` (its curve's, when the figure colours by set) or a
    distinct one. A set as large as the Hilbert space shares its line. Reference lines (``plots.reference_line``), each named on the line;
    horizontal (``vertical`` False) on a panel with the dimension on its y axis. An empty ``frame``: the Hilbert space alone."""
    sensets = list(dict.fromkeys(frame['senset'].dropna().astype(str))) if 'senset' in frame else []
    (_, space), *sectors = sector_dimension_lines(study, system, sensets)
    hilbert = 'Hilbert space'          # short: named on the line (plots.name_reference_lines)
    palette = itertools.cycle(DIMENSION_COLORS)
    drawn = []
    for senset, (_, value) in zip(sensets, sectors):
        if value != space:          # a set as large as the Hilbert space shares its line (and its name: kept short, on the line)
            drawn.append((value, (colors or {}).get(senset) or next(palette), f'{plots.seniority_set_text([senset])} sectors'))
    plots.reference_line(ax, space, hilbert, vertical=vertical, color='black', ls=':', lw=1.3, zorder=1.5)
    for value, color, label in drawn:
        plots.reference_line(ax, value, label, vertical=vertical, color=color, ls='--', lw=1.3, alpha=.9, zorder=1.5)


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


def slug(text: str) -> str:
    return re.sub(r'[^a-z0-9]+', '_', text.lower()).strip('_')


def statistical_and_sampling_figures(study: Study) -> bool:
    """``[diagnostics] statistical_and_sampling_figures`` (off by default): the log-normality and residual Q-Q checks, the per-round and
    per-seniority shot shares and the runtime figure."""
    return bool(study.sections.get('diagnostics', {}).get('statistical_and_sampling_figures', False))


def headline_text(selection: Mapping[str, Any]) -> str:
    """The selection a headline-scorer figure states; without a declared headline it draws every row."""
    return f'declared headline (benchmark.qsense: {filter_text(selection)})' if selection else 'every row (no benchmark.qsense headline is declared)'


def figure_mean(values: Any) -> float:
    """The figure mean of the values (stats.figure_error_mean); nan without any, and under the geometric mean nan when one is at or below
    zero: that point has no mean, so the line has a gap there instead of a mean over the other seeds (owner, 2026-10-26); nonpositive_marks
    shows those seeds."""
    return stats.figure_error_mean(pd.to_numeric(pd.Series(values), errors='coerce').dropna())['error_mean']


def figure_means(rows: pd.DataFrame, by: str, y: str) -> pd.DataFrame:
    """Per value of ``by`` in ``rows`` (its seeds): the figure mean of ``y`` and the ends of its one-SD error bar (stats.figure_error_mean)."""
    return pd.DataFrame([{by: key, **stats.figure_error_mean(pd.to_numeric(g[y], errors='coerce').dropna())}
                         for key, g in rows.groupby(by, sort=True)], columns=[by, 'error_mean', 'error_low', 'error_high'])


def mean_line(ax: Axes, rows: pd.DataFrame, x: str, y: str, *, color: Any, ls: str = '-', marker: str = 'o', markersize: float = 4,
              hollow: bool = False, shift: float = 0.0) -> None:
    """The figure mean over the seeds of ``rows`` of ``y`` at each ``x`` (shifted right by ``shift``), joined by ``ls`` (``'none'``: markers
    only), with its one-SD error bars; no seed is drawn (owner, 2026-11-23), except a seed at or below zero under the geometric mean, a
    triangle on the bottom axis where the line has its gap."""
    means = figure_means(rows, x, y)
    xs = means[x].to_numpy(float) + shift
    ax.plot(xs, means.error_mean, ls=ls, marker=marker, markersize=markersize, mfc='none' if hollow else None, color=color)
    plots.error_bars(ax, xs, means.error_mean, ylow=means.error_low, yhigh=means.error_high, color=color)
    if stats.FIGURE_ERROR_MEAN == 'geometric':
        nonpositive_marks(ax, rows[x].to_numpy(float) + shift, rows[y], color, hollow=hollow)


def nonpositive_marks(ax: Axes, x: Any, values: Any, color: Any, *, hollow: bool = False) -> None:
    """The values at or below zero, which a log axis cannot draw, as triangles on the bottom axis at their x (hollow for a second series)."""
    x, values = np.asarray(x, float), pd.to_numeric(pd.Series(values), errors='coerce').to_numpy()
    low = values <= 0
    if low.any():
        ax.plot(x[low], np.zeros(int(low.sum())), ls='none', marker='v', markersize=5, color=color, mfc='none' if hollow else color, clip_on=False,
                transform=blended_transform_factory(ax.transData, ax.transAxes))


def colour_bar_label(text: str, rows: int) -> str:
    """A heat map's colour-bar label, wrapped to the bar's length: the bar of a one-row figure ([2Fe-2S]) is short, and a label wrapped as on
    three rows (N2) ran off the figure (2026-11-24)."""
    return textwrap.fill(text, 18 if rows == 1 else 36)


def labels_of(study: Study, design: Mapping[str, Any]) -> str:
    """A design as the legends name it: its experiment's label."""
    return experiment_labels(study).get(design['experiment'], design['name'])
