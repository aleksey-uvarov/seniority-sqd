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
means over independent replicates (the geometric mean of an error, ``stats.FIGURE_ERROR_MEAN``; the arithmetic mean of shots and
dimensions) with one-SD error bars, and no replicate is drawn (owner, 2026-11-23); a legend names what tells its curves apart,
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
from matplotlib import colormaps, rcParams
from matplotlib.cm import ScalarMappable
from matplotlib.font_manager import FontProperties
from matplotlib.text import Text
from matplotlib.colors import LogNorm, to_rgb
from matplotlib.ticker import FuncFormatter, LogLocator, MaxNLocator, NullFormatter
from matplotlib.transforms import blended_transform_factory, offset_copy
from scipy.stats import probplot
from . import benchmark_after_every_round, benchmark_curves, setting_diagnostics
from . import plots
from . import stats
from .analysis import (ablation_grid, add_scorer, contrast_rows, has_contrast, main_subset, no_data_note, panel_rows, prepare, restrict,
                       sector_kind_by_condition, sector_kinds, select, separating_knobs, shots_label, summarize, summarize_cells)
from .benchmark import CURVE, role_curves, ucj_role, with_ucj_pooling
from .diagnose import SPIN_CELL
from .dmrg import describe as describe_dmrg
from .config import CONTRAST_FAMILY, Study, contrast_name, contrast_specs
from .provenance import Provenance, all_figures_tex, contrast_text, write_figure_tex
from .rounds import SCORE_BIN_EDGES, sector_share_summary
from . import rounds_decided_during_the_run as decided
from .seniority import dimension_lines as sector_dimension_lines
from .store import headline_selection, manifest, read, read_rounds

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
    cells_table = read(output, 'cells')
    q, best = role_curves(cells_table, 'headline'), ucj_best(output, study)
    if q.empty:
        return []
    systems = systems_of(study, q)
    hci, ucj = figure_hci(output), ucj_role(read(output, 'ucj_variants'), 'declared_frame')
    options = study.sections.get('benchmark', {}).get('figures', {})
    chosen = select(data, options['filter']) if options.get('filter') else data
    cells = subset_cells(study, chosen, free=('rounds',))          # the diagnostic figures: every scorer at every round count
    cells = cells[cells.system.isin(systems)] if len(cells) else cells
    admission = admission_scorers(data)          # experiment -> admission score: its line style in every curve figure below
    uniform = role_curves(cells_table, 'uniform')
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

    def error_vs(x, frame, *, with_uniform=False):
        styles = line_styles(frame)
        sets = colored_sets(frame, admission, styles)       # a colour each, the same in every panel and for the set's dimension line
        colors = plots.split_colors(sets, plots.scorer_style(frame['scorer'].iloc[0])[1]) if sets else None
        headline_colors = with_uniform and not sets         # the headline figures: a colour and a marker per curve (plots.HEADLINE_STYLES)
        curve_styles = headline_curve_styles(q, fixed, flat, uniform_active) if headline_colors else None

        def draw(ax, system):
            scorer_curves(ax, sub(frame, system), x, 'error_mean', experiments=labels, styles=styles, headline=with_uniform,
                          admission=admission, colors_by_set=colors, curve_styles=curve_styles)
            if with_uniform:
                uniform_curve(ax, sub(uniform, system), x, 'error_mean', sets=seniority_sets(uniform),
                              style=plots.HEADLINE_STYLES['uniform'][0] if headline_colors else None)
            ucj_draw(ax, sub(best, system), x, 'error_mean', ucj_label)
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
            + f', against {what}. {error_bar_note()}' + (f' {caption_note}' if caption_note else ''),
            error_vs(x, drawn, with_uniform=True), xlabel=axis, ylabel=ERROR,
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
                + f', against {what}. {error_bar_note()}', error_vs(x, group), xlabel=axis, ylabel=ERROR,
                source=stacked(group, best, *([hci] if x == 'mean_dim' else [])), selection=subset, wide=True, title=title)
    variants = role_curves(cells_table, 'variant')
    if len(variants):
        order = {name: i for i, name in enumerate(study.experiments)}
        conditions = sorted(variants.condition.unique(), key=lambda c: order.get(c, len(order)))
        palette = plots.VARIANT_COLORS
        # one colour per legend label: an arm split into experiments by system group (one seed per group) under one label is one curve family
        names = list(dict.fromkeys(labels.get(c, c) for c in conditions))
        colors = {c: palette[names.index(labels.get(c, c)) % len(palette)] for c in conditions}
        styles, chosen_text = line_styles(variants), f"benchmark.variants: {filter_text(manifest(output).get('variants_selection', {}))}"

        def variant_vs(x):
            def draw(ax, system):
                variant_curves(ax, sub(variants, system), x, 'error_mean', colors=colors, experiments=labels, headline=set(q.condition),
                               styles=styles, admission=admission)
                uniform_curve(ax, sub(uniform, system), x, 'error_mean', sets=seniority_sets(uniform))
                ucj_draw(ax, sub(best, system), x, 'error_mean', ucj_label)
                if x == 'mean_dim':
                    hci_curves(ax, sub(hci, system), ls=':', **hci_options(study))
                    dimension_lines(ax, study, system, sub(variants, system))
            return draw

        for x, axis, what in (('shots', SHOTS, 'shots'), ('mean_dim', DIMENSION, 'the diagonalized dimension')):
            one(f'benchmark/error_vs_{"shots" if x == "shots" else "dimension"}_variants',
                f'Error of every QSENSE configuration that [benchmark.variants] keeps, the headline among them (colour: experiment; marker: scorer; '
                f'{style_note(admission)}' + ('; open markers: every round count but the smallest' if admission and len(styles) > 1 else '')
                + '), with the UCJ-SQD baseline' + (' and HCI' if x == 'mean_dim' else '') + f', and uniform shot allocation over every '
                f'state (non-adaptive), against {what}. {error_bar_note()}', variant_vs(x), xlabel=axis, ylabel=ERROR,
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
            here = with_ucj_pooling(ucj[(ucj.system == system) & (ucj.split_spins == split)])      # pooled (U x U) and A x B rows: two curves
            for (r, rotation, source, frame, tol, pooled), g in here.groupby(['reps', 'pp_rot', 'source', 'frame', 'tol', 'pool_alpha_and_beta_strings'], sort=True, dropna=False):
                base = (f'reps={int(r)}, {"rotated" if rotation != "none" else "unrotated"}, {frame}, {source}' + ('' if pd.isna(tol) else f', tol {tol:g}')
                        + (', strings pooled' if pooled else ''))
                plots.curve(ax, g['shots'], g['error_mean'], **plots.uncertainty(g, 'shots', 'error_mean'), color=plots.CYCLE[reps.index(r) % len(plots.CYCLE)],
                            ls='-' if rotation != 'none' else '--', label=plots.curve_label(base, g))
            plots.loglog(ax, SHOTS, ERROR, chem=study.chem_acc_ha)
            if len(splits) > 1:
                ax.set_title(f'{plots.system_title(study, system)}, spin splitting {plots.level_label(split)}')
    plots.legend_below(fig, axes)
    return [emit(fig, output, 'benchmark/ucj_reps', 'Every UCJ-SQD variant (reps, split spins), with and without the post-sampling rotation. Shaded band: one standard deviation of the log error over the replicates.', ucj, 'UCJ variants eligible under benchmark.ucj')]


def hci_seeds(study: Study, hci: pd.DataFrame, systems: list[str], output: Path) -> list[Made]:
    """HCI error against dimension, one curve per seed, one point per threshold, with the dimension of the Hilbert space (owner, 2026-11-23:
    every plot with the diagonalized dimension on an axis draws it)."""
    if hci.empty or hci.seed.nunique() < 2:
        return []
    fig, axes = panels(study, systems)
    for j, system in enumerate(systems):
        hci_curves(axes[0, j], hci[hci.system == system], ls='-', **hci_options(study))
        dimension_lines(axes[0, j], study, system, pd.DataFrame())
        plots.loglog(axes[0, j], DIMENSION, ERROR, chem=study.chem_acc_ha)
    plots.legend_below(fig, axes)
    return [emit(fig, output, 'benchmark/hci_seeds', 'HCI error against dimension for each seed and orbital frame; points are the declared thresholds. '
                 'The dimension of the Hilbert space: dotted.', hci,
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
    its line style), the error against ``x`` (shots or mean dimension), each point the figure mean with its one-SD error bars and, on a
    dimension axis, the dimension lines. ``reference`` (uniform sampling of the panel's system) adds a grey reference curve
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
            h = summary.error_mean.to_numpy(float)
            low, high = summary.error_low.fillna(summary.error_mean).to_numpy(float), summary.error_high.fillna(summary.error_mean).to_numpy(float)
            ax.bar(np.arange(len(budgets)) + j * width, h, width, color=color, label=label, yerr=[h - low, high - h],
                   error_kw={'lw': .7}, hatch=HATCHES[k % len(HATCHES)] if by else None)
        else:
            xs = summary.index if x == 'shots' else summary[x]
            plots.curve(ax, xs, summary.error_mean, **plots.uncertainty(summary, x, 'error_mean'), color=color, label=label, marker=marker, ls=ls)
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
                plots.curve(ax, summary['shots'] if x == 'shots' else summary[x], summary.error_mean, **plots.uncertainty(summary, x, 'error_mean'),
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
                       + ' ' + error_bar_note())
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
            mean = rows.groupby('round').agg(funded=('n_funded_cumulative', 'mean')).join(figure_means(rows, 'round', 'round_error').set_index('round'))
            ls = (curve_linestyle(first.rounds, {}, admission, first.condition) if admission
                  else plots.LINESTYLES[rounds.index(first.rounds) % len(plots.LINESTYLES)])
            hollow = bool(admission) and here_rounds.index(first.rounds) > 0        # the line style is the admission score: R by open markers
            ax.plot(mean.funded, mean.error_mean, color=color, ls=ls, mfc='none' if hollow else color,
                    marker='o', markersize=3, label=plots.curve_label(f'{labels.get(first.condition, first.condition)}; {plots.allocation_label(first.scorer)}'
                                                                      + plots.knobs_text(first, extra), rows, counts=[rows.replicate.nunique()]))
            plots.error_bars(ax, mean.funded, mean.error_mean, ylow=mean.error_low, yhigh=mean.error_high, color=color)
            final = links[links.history_file.isin(rows.history_file)].final_error.dropna() if len(links) else pd.Series(dtype=float)
            if len(final):
                end = stats.figure_error_mean(final.to_numpy(float))
                ax.plot([mean.funded.iloc[-1]], [end['error_mean']], ls='', marker='*', mfc='none', color=color, markersize=8)
                plots.error_bars(ax, [mean.funded.iloc[-1]], [end['error_mean']], ylow=[end['error_low']], yhigh=[end['error_high']], color=color)
        plots.loglog(ax, 'UCSF states funded so far', ERROR, chem=study.chem_acc_ha)
        totals = sorted(here.n_states.dropna().unique())
        for total in totals:       # the states a round history lists: every UCSF state of the run's set (named when the figure has several)
            sets = here.loc[here.n_states == total, 'senset'] if 'senset' in here else pd.Series(dtype=str)
            named = plots.seniority_set_text(sets) if len(totals) > 1 else None
            plots.reference_line(ax, total, f'every UCSF state of {named or "the seniority set"} ({int(total):,})', vertical=True)
        ax.plot([], [], ls='', marker='*', mfc='none', color='gray', label='Final reported error (mean over the post-sampling processings)')
        plots.legend_below(fig, axes, columns=1)
        made.append(emit(fig, output, f'diagnostics/error_vs_funded_ucsf_states_{slug(system)}',
                         f'Per adaptive round: error of the intermediate diagonalization ({stats.figure_error_mean_text()} over replicates, one-SD error '
                         'bars) against the arithmetic mean over the replicates of the number of UCSF '
                         f'states that have received shots so far, {plots.system_title(study, system)}, at the largest budget; open stars: the final reported error (the same mean); '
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
            for column, ylabel, what in (('new_dets_round', 'New determinants in the round', 'new determinants added to the bag'),
                                         ('shots_round', SHOTS_IN_THE_ROUND, 'shots drawn')):
                fig, axes = plots.grid(-(-len(cells) // columns), columns, panel=(4.2, 3.2))
                for ax, (system, arm) in zip(np.ravel(axes), cells):
                    if arm.empty:
                        ax.set_visible(False)
                        continue
                    first = arm.iloc[0]
                    for sen, rows in arm.groupby('lead_sen'):
                        mean = rows.groupby('round')[column].agg(['mean', 'std'])
                        ax.plot(mean.index, mean['mean'], color=colors[sen], marker='o', markersize=3, label=f'Seniority {int(sen)}')
                        plots.error_bars(ax, mean.index, mean['mean'], yerr=mean['std'], color=colors[sen])
                    ax.set_yscale('symlog', linthresh=1)
                    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
                    ax.set(xlabel='Adaptive round', ylabel=ylabel)
                    ax.set_title(textwrap.fill(f'{plots.system_title(study, system)}: {plots.allocation_label(first.scorer)}' + plots.knobs_text(first, extra), 52),
                                 fontsize=plots.TITLE_SIZE * .7)
                plots.hide_unused(axes, len(cells))
                fig.suptitle(textwrap.fill(label, 110), fontsize=plots.TITLE_SIZE * .7)
                plots.legend_below(fig, axes, columns=len(seniorities))
                made.append(emit(fig, output, f'diagnostics/sector_{column}_rounds{int(count)}{tokens[str(condition)]}',
                                 f'Per adaptive round and seniority sector at {int(count)} rounds and {budget}, experiment {label}: the {what} (arithmetic '
                                 'mean over the replicates, one-SD error bars), ' + ('a column per system and a row per shot allocation scorer.' if len(systems) > 1 else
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


def gaps_of(rows: pd.DataFrame, by: list[str], y: str) -> int:
    """How many points (groups of ``rows`` by ``by``) have a value of ``y`` at or below zero, so no geometric mean (none under the
    arithmetic mean)."""
    return int((rows.groupby(by)[y].min() <= 0).sum()) if len(rows) and stats.FIGURE_ERROR_MEAN == 'geometric' else 0


def seeds_mean_text() -> str:
    """What a seed-averaged point of the per-round figures is (owner, 2026-11-23: the mean only, no seed drawn)."""
    return f'each point the {stats.figure_error_mean_text()} over the seeds with one-SD error bars (no seed drawn)'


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


def budget_mean_lines(ax: Axes, rows: pd.DataFrame, x: str, y: str) -> int:
    """Each shot budget of ``rows`` (one round count): the figure mean over its seeds as a line with one-SD error bars (:func:`mean_line`).
    Returns how many points have no mean (a seed at or below zero under the geometric mean)."""
    for shots, cell in rows.groupby('shots'):
        mean_line(ax, cell, x, y, color=budget_color(shots))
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
    on it, the UCJ-SQD final state (the figure mean over its seeds with one-SD error bars, a square around R + 0.5) and, for each shot budget of
    ``rows`` (the panel's runs), the converged HCI state nearest in size to the subspace of round R (the arithmetic mean over the seeds,
    owner 2026-11-23; diamonds around R + 0.8, hollow from the AF seed), coloured
    by the budget and side by side by budget (several budgets can match the same HCI state). ``y``: infidelity or energy_error. Returns the HCI
    matches (budget, seed, HCI size over ours, <S^2>) for the caption."""
    mine = states[states.system == system] if len(states) else states
    if mine.empty:
        return []
    for _, circuit in mine[mine.state == 'ucj_circuit'].iterrows():
        plots.reference_line(ax, circuit[y], f'UCJ circuit state (reps {int(circuit.reps)})', vertical=False, color='black', ls='-.')
    ucj, matches = mine[mine.state == 'ucj_sqd'], []
    frame = rows.frame.iloc[0] if 'frame' in rows else None
    sizes = rows[rows['round'] == count].groupby('shots').bag_size.mean()
    for k, (shots, size) in enumerate(sizes.items()):
        color, cell, shift = budget_color(shots), ucj[ucj.shots == shots], count + .05 * (k - (len(sizes) - 1) / 2)
        if len(cell):
            mean_line(ax, cell.assign(at=shift + .5), 'at', y, color=color, ls='none', marker='s', markersize=6)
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
                f'{", split spins" if bool(config.split_spins) else ""}; mean over the seeds, around R + 0.5)')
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
            f'budgets side by side), the UCJ-SQD final state at the panel\'s budgets ({seeds_mean_text()}), the lowest root of any spin of its subspace, as UCJ-SQD solves it'
            + (f' (<S^2> per system, lowest and highest: {spins}; a state of another spin than the singlet has F = 0 with the FCI ground state)' if spins else '')
            + '; diamonds (around R + 0.8, side by side), at each budget the converged HCI state of the benchmark grid nearest in size to the subspace of round R (the arithmetic mean over '
            'the seeds), filled from the HF determinant, hollow from the AF pair. HCI size over ours and the HCI state\'s <S^2>, per panel and '
            f'budget: {hci or "no HCI state"}.')


PREPARATION_TEXT = ('Dashed lines, open circles: the QSENSE states the round drew its shots from, 1 - F_prep with the preparation fidelity '
                    'F_prep = <Psi_FCI|rho|Psi_FCI> = sum_j w_j |<Psi_FCI|phi_j>|^2, rho = sum_j w_j |phi_j><phi_j|, over the UCSF states phi_j the round funded (as the run sampled them, rebuilt from its '
                    'caches), w_j their shares of the round\'s shots: a shot-weighted mixture, never a coherent sum (the same seeds as psi_0). '
                    'Open pentagons (at R + 0.25, the budgets side by side): the QSENSE states of the whole run, 1 - F_prep over '
                    'the shots of rounds 1..R together, the counterpart of the UCJ circuit state, which draws every shot from one state.')


def draw_preparations(ax: Axes, preparations: pd.DataFrame, rows: pd.DataFrame, count: Any) -> None:
    """1 - F_prep (csv/preparation_state_fidelity.csv) of the runs ``rows`` draws psi_0 of: of each round's shots (scope ``round``), the
    figure mean over their seeds per shot budget as a dashed line with one-SD error bars, a point with a seed whose F_prep is not reported
    having none; and of the shots of the whole run (scope ``through_round`` at round ``count``), the mean as an open pentagon at R + 0.25, side
    by side by budget."""
    if preparations.empty:
        return
    these = preparations[preparations.history_file.isin(set(rows.history_file))]
    these = these.assign(preparation_infidelity=1 - these.preparation_fidelity)
    for shots, cell in these[these.scope == 'round'].groupby('shots'):
        reported = cell.groupby('round').preparation_infidelity.transform(lambda v: v.notna().all())
        mean_line(ax, cell[reported.astype(bool)], 'round', 'preparation_infidelity', color=budget_color(shots), ls='--', markersize=5, hollow=True)
    whole = these[(these.scope == 'through_round') & (these['round'] == count)]
    budgets = sorted(whole.shots.unique())
    for k, shots in enumerate(budgets):
        mean_line(ax, whole[whole.shots == shots].assign(at=count + .25 + .05 * (k - (len(budgets) - 1) / 2)), 'at', 'preparation_infidelity',
                  color=budget_color(shots), ls='none', marker='p', markersize=8, hollow=True)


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
                gaps[' '.join(title.split())] = budget_mean_lines(ax, rows, 'round', 'infidelity')
                draw_preparations(ax, preparations, rows, count)
                matches[' '.join(title.split())] = draw_baselines(ax, baselines, system, rows, count, 'infidelity')
                after = finals_of(final, system, key, count)
                for shots, cell in after.groupby('shots'):
                    mean_line(ax, cell.assign(at=count + .25), 'at', 'infidelity', color=budget_color(shots), ls='none', marker='*', markersize=10)
                ax.set(yscale='log', xlabel='Adaptive round', ylabel=r'Infidelity $1 - F$, $F = |\langle\Psi_\mathrm{FCI}|\psi\rangle|^2$' if ax is axes[0, 0] else '')
                ax.set_xticks(range(int(rows['round'].min()), int(count) + 1))         # the rounds only: the markers right of R are not a round
                ax.set_title(title, fontsize=plots.TITLE_SIZE * .8)
            budget_legend(axes[0, 0], at)
            axes[0, 0].plot([], [], ls='', marker='*', markersize=10, color='gray', label='final state after the orbital rotation (at R + 0.25)')
            if not preparations.empty:
                axes[0, 0].plot([], [], ls='--', marker='o', mfc='none', color='gray', label=r'QSENSE states the round drew from: $1 - F_\mathrm{prep}$ with $F_\mathrm{prep} = \langle\Psi_\mathrm{FCI}|\rho|\Psi_\mathrm{FCI}\rangle$ '
                                      r"and $\rho = \sum_j w_j |\phi_j\rangle\langle\phi_j|$ ($w_j$: the share of the round's shots drawn from state $\phi_j$)")
                axes[0, 0].plot([], [], ls='', marker='p', mfc='none', markersize=8, color='gray',
                                label=r'QSENSE states of the whole run ($1 - F_\mathrm{prep}$ with $w_j$ the share of all its shots; at R + 0.25)')
            baseline_legend(axes[0, 0], baselines, matches)
            plots.legend_below(fig, axes, columns=2)
            drawn = systems_of(study, at)
            made.append(emit(fig, output, f'diagnostics/infidelity_by_round_rounds{int(count)}{token}',
                             f'Infidelity with the FCI ground state of psi_0 of every adaptive round, at R = {int(count)} rounds{clause}: a panel per system and '
                             f'configuration, on one scale. {headline_arms_text(at, selection, "round_state_fidelity")}{STATE_TERMS} Colour: the shot budget; {seeds_mean_text()}. {gap_text(gaps)} '
                             'Stars: the final state after the orbital rotation, compared in the FCIDUMP orbitals; the final state before the rotation '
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
                gaps[' '.join(title.split())] = budget_mean_lines(ax, rows, 'round', 'expected_error')
                matches[' '.join(title.split())] = draw_baselines(ax, baselines, system, rows, count, 'energy_error')
                after = finals_of(final, system, key, count)
                for shots, cell in rows.groupby('shots'):
                    color = budget_color(shots)
                    mean_line(ax, cell, 'round', 'energy_error', color=color, ls='none', markersize=5, hollow=True, shift=.08)
                    finals = after[after.shots == shots]
                    if len(finals):
                        mean_line(ax, finals.assign(at=count + .25), 'at', 'energy_error', color=color, ls='none', marker='*', markersize=10)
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
                             f'and configuration, on one scale. {headline_arms_text(at, selection, "expected_subspace_energy")}{EXPECTED_TERMS} Colour: the shot budget; {seeds_mean_text()} '
                             f'(the expected error can fall below zero: the first-order estimate can lie below FCI). {gap_text(gaps)} Open markers: the realized '
                             'E_0 - E_FCI of the same runs; stars: the final energy after the orbital rotation, the reported energy '
                             f'({rotation_gain_text(study, these, count) or "no rotated final state saved"}; a log axis shows it as a short step). '
                             f'{estimate_check_text(cells)} {baseline_text(study, baselines, drawn, matches)} Baseline energies: E - E_FCI of the rebuilt '
                             f'state. {NO_STATES_NOTE}', at, 'every run that exported its subspace ground states', result=False,
                             replicates=(*seed_lines(cells), *baseline_seed_lines(study, baselines, drawn)),
                             notes=one_experiment_notes(study, at), box=False))
    return made


def infidelity_vs_expected_energy(study: Study, output: Path, selection: Mapping[str, Any]) -> list[Made]:
    """1 - F of psi_0 against E_alloc[E_0] - E_FCI, every round from round 2, the figure mean over the seeds of the headline's scorer and
    angle reference (headline_arms); one figure per number of rounds R and sector admission (state_figure_parts), a panel per system on one scale (both axes)."""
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
                    # per round, the figure mean over the seeds of both, a line through the rounds (owner, 2026-11-23: no seed drawn)
                    x, y = figure_means(cell, 'round', 'expected_error'), figure_means(cell, 'round', 'infidelity')
                    color = budget_color(shots)
                    ax.plot(x.error_mean, y.error_mean, ls='-', lw=1, color=color, marker='o', markersize=4)
                    plots.error_bars(ax, x.error_mean, y.error_mean, ylow=y.error_low, yhigh=y.error_high, xlow=x.error_low, xhigh=x.error_high,
                                     color=color)
                plots.reference_line(ax, study.chem_acc_ha, 'Chemical accuracy', vertical=True)
                plots.loglog(ax, EXPECTED_ERROR, r'Infidelity $1 - F$, $F = |\langle\Psi_\mathrm{FCI}|\psi_0\rangle|^2$' if ax is axes[0, 0] else '')
                ax.set_title(title, fontsize=plots.TITLE_SIZE * .8)
            budget_legend(axes[0, 0], at)
            plots.legend_below(fig, axes, columns=3)
            made.append(emit(fig, output, f'diagnostics/infidelity_vs_expected_energy_rounds{int(count)}{token}',
                             f'Infidelity of psi_0 against the expected subspace energy, every adaptive round from round 2 at R = {int(count)} '
                             f'rounds{clause} ({seeds_mean_text()}, on both axes; a line joins the rounds): a panel per system and configuration, on one scale. '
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
                        mean_line(ax, cell, 'round', column, color=color, ls=ls, marker=marker, markersize=3.5, hollow=column == 'median')
                    ax.plot([], [], ls='-', color=color, label=f'{shots_label(shots)} shots')
                for column in ('mean', 'median'):
                    gaps[f'{" ".join(title.split())}, {SCORE_SHORT[score][0]} {column}'] = gaps_of(rows, ['shots', 'round'], column)
                gating = rows[rows.sector_admission_scorer == score.removeprefix('admission_')] if 'sector_admission_scorer' in rows else rows.iloc[:0]
                for threshold in gating.sector_admission_threshold.dropna().unique():
                    plots.reference_line(ax, threshold, 'admission threshold', vertical=False)
                short, unit = SCORE_SHORT[score]
                ax.set(yscale='log', xlabel='Adaptive round' if i == len(cells) - 1 else '',
                       ylabel=f'Mean or median ({unit})')        # over the states: the legend says so; short enough for a row
                ax.xaxis.set_major_locator(MaxNLocator(integer=True))
                ax.set_title(f'{title}: {short} ({unit})', fontsize=plots.TITLE_SIZE * .8)
        axes[0, 0].plot([], [], ls='-', marker='o', color='gray', label=f'mean over the states ({stats.figure_error_mean_text()} over seeds)')
        axes[0, 0].plot([], [], ls='--', marker='s', mfc='none', color='gray', label=f'median over the states ({stats.figure_error_mean_text()} over seeds)')
        plots.legend_below(fig, axes, columns=4)
        made.append(emit(fig, output, f'diagnostics/round_scores_rounds{int(count)}',
                         f'Round scores per adaptive round at R = {int(count)} rounds: the mean (solid) and median (dashed) over the states of the round, a row '
                         'per system and configuration of the headline' + (' and a column per score (each column on one scale)' if len(scores) > 1 else '') + ': '
                         + '; '.join(ROUND_SCORE_TEXT[score][1] for score in scores) + '. '
                         f'Colour: the shot budget; {seeds_mean_text()}. A candidate is scored again every '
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
    from .error_bound_runs import figure_admission_term
    lines = [(k, *figure_admission_term(runs.loc[decided.is_level(runs[name], level), 'admission_certificate']))
             for k, level in enumerate(factor['levels'])]
    if any(upper for _, _, upper in lines):
        plots.reference_line(ax, 1e-8, '$E_\\mathrm{adm} < 10^{-8}$ Ha', vertical=False, color='black', ls=':', lw=1.2)
    for k, term, upper in lines:
        if np.isfinite(term) and not upper:
            plots.reference_line(ax, term, f'$E_\\mathrm{{adm}}$ = {term:.1e} Ha', vertical=False, color=colors[k], ls=':', lw=1.2)


def bound_text(bounds: pd.DataFrame) -> str:
    """The caption sentences of the bound's lines (sqdlab.error_bound_runs)."""
    from .error_bound_runs import FIGURE_GAMMA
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
    from .error_bound_runs import figure_admission_term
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


# the two thresholds as the configurations figures label them (a grid study declares the same as factors)
EPSILON_1_FACTOR = {'column': decided.EPSILON_1, 'label': '$\\epsilon_1$', 'unit': 'Ha'}
EPSILON_2_FACTOR = {'column': 'sector_admission_threshold', 'label': '$\\epsilon_2$', 'unit': 'Ha$^2$', 'square_root_unit': 'Ha'}


def configuration_figures(study: Study, output: Path, points: pd.DataFrame, *, legend: list[tuple[str, Any]], scorers: list[str],
                          description: str, notes: tuple[str, ...], replicates: tuple[str, ...], rows: pd.DataFrame,
                          markersize: float = 3.5, extension_label: str | None = None) -> list[Made]:
    """The configurations figures (against the shots of the run and against the dimension) of ``points``, one row per configuration and
    system: ``b``, ``epsilon_1``, ``epsilon_2`` (Ha^2), ``scorer``, ``mean_shots_used``, ``mean_dimension``, ``error_after_rotation`` and,
    where a point has error bars (two seeds or more), ``error_low`` / ``error_high`` and the SDs ``mean_shots_used_sd`` /
    ``mean_dimension_sd`` (one-SD bars in both directions, owner 2026-11-23); ``line`` (the setting without epsilon_1) and ``color``. A row per system
    and a column per epsilon_2 level (owner, 2026-11-24: "show the epsilon 2 values"); a line per setting through its epsilon_1 levels,
    largest first (the same runs stopped at different rounds, owner, 2026-11-22), the levels labelled along one line per panel, the one
    whose points lie farthest apart (owner, 2026-11-24); the points above the stored fixed-N headline and HCI. ``legend``: the colour
    entries (label, colour); ``markersize``: small for a grid of hundreds of points. Points with ``extension`` true (a design's extension
    experiments) are drawn hollow, on the line of their setting, and ``extension_label`` is their legend entry. ``description``: the caption,
    with ``{quantity}`` (the x axis) and ``{panels}`` (what the rows and columns are) filled in here.

    With ``[rounds_decided_during_the_run] benchmark_curves`` (owner, 2026-11-25): the baselines' curves of csv/benchmark_curves.csv beside
    HCI (:func:`benchmark_curves_drawn`), the caption saying which are drawn, from what and over how many seeds, and which are not (no data
    yet). With ``configurations_figures = "one_figure_per_system"`` (owner, 2026-11-25: the epsilon_1 labels of the 15-panel N2 figure could
    not be read; "more figures, not more panels"): a figure per system (named by it when there are several, a row of epsilon_2 panels each)
    and the epsilon_1 labels by the power of ten alone, the legend giving the symbol and the unit."""
    reference, hci = role_curves(read(output, 'cells'), 'headline'), figure_hci(output)
    declared_curves = benchmark_curves.declared(study)
    every_curve = read(output, 'benchmark_curves') if declared_curves else pd.DataFrame()
    curves = every_curve[every_curve.baseline.isin(benchmark_curves.drawn(study))] if len(every_curve) else every_curve
    per_system = study.sections.get('rounds_decided_during_the_run', {}).get('configurations_figures') == 'one_figure_per_system'
    systems = [s for s in study.systems if s in set(points.system.astype(str))]
    parts = [[s] for s in systems] if per_system and len(systems) > 1 else [systems]
    columns = sorted(points.epsilon_2.dropna().unique(), reverse=True) or [None]
    made = []
    for axis, (x, _) in decided.FRONT_AXES.items():
        reference_x, xlabel = (('shots', SHOTS_OF_THE_RUN + ',\nmean over the seeds') if axis == 'shots'
                               else ('mean_dim', DIMENSION + ',\nmean over the seeds'))
        for part in parts:
            fig, axes = plots.grid(len(part), len(columns), panel=(4.8, 4.8) if per_system else (4.8, 3.9), sharex='row', sharey='row')
            frames = {}         # the shots axis: each panel's range of everything but random-CR, and its system
            for i, system in enumerate(part):
                for j, level in enumerate(columns):
                    ax = axes[i, j]
                    mine = points[points.system.astype(str) == system]
                    mine = mine[decided.is_level(mine.epsilon_2, level)] if level is not None else mine
                    lines = []
                    for _, g in mine.groupby('line', sort=False):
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
                    if lines:
                        # epsilon_1 along one line per panel: the one whose points lie farthest apart on the panel, so that each label sits by
                        # its own point. Points that coincide (one run that ended after the same round at several epsilon_1) are one point
                        # with one label, the range of its levels
                        low, high = np.log10(ax.dataLim.min), np.log10(ax.dataLim.max)
                        def distinct(line):
                            g = line[0]
                            return [p for _, p in g.groupby([g[x].map('{:.9g}'.format), g['error_after_rotation'].map('{:.9g}'.format)], sort=False)]
                        def gap(line):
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
                    _reference_curves(ax, study, reference, hci, system, reference_x, label=i == j == 0)
                    if len(curves):
                        # random-CR last: on the shots axis the panel keeps the range of the other curves (main session, 2026-11-25: it
                        # reaches the whole Hilbert space at a few thousand draws, far below and left of everything else)
                        framed_out = curves.baseline.isin(benchmark_curves.RANDOM_CR)
                        benchmark_curves_drawn(ax, curves[~framed_out], system, axis)
                        if axis == 'shots' and framed_out.any():
                            frames[ax] = ((ax.dataLim.x0, ax.dataLim.x1, ax.dataLim.y0, ax.dataLim.y1), system)
                        benchmark_curves_drawn(ax, curves[framed_out], system, axis)
                    plots.loglog(ax, xlabel if i == len(part) - 1 else '', ERROR if j == 0 else '', chem=study.chem_acc_ha)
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
            # the legend: the colours, one entry per scorer (its marker, in grey), one for the lines through epsilon_1
            for label, color in legend:
                axes[0, 0].scatter([], [], s=30, color=color, marker='o', label=label)
            for scorer in scorers:
                axes[0, 0].scatter([], [], s=30, color='dimgray', marker=plots.scorer_style(scorer)[2], label=plots.allocation_label(scorer))
            if extension_label:
                axes[0, 0].scatter([], [], s=30, facecolors='none', edgecolors='dimgray', linewidths=.8, marker='o', label=extension_label)
            eps1 = sorted(points.epsilon_1.dropna().unique(), reverse=True)
            if len(eps1) > 1:
                axes[0, 0].plot([], [], color='dimgray', lw=.7, label='Thin line: one setting through $\\epsilon_1 = '
                                f'{decided.power_of_ten(float(eps1[0]))} \\to {decided.power_of_ten(float(eps1[-1]))}$ Ha (the same runs stopped later'
                                + ('; the numbers on one line per panel: $\\epsilon_1$ in Ha)' if per_system else ')'))
            plots.legend_below(fig, axes, columns=2)
            quantity = 'the total shots of the run' if axis == 'shots' else 'the diagonalized dimension'
            panels = (f'per system (a row) and {decided.admission_symbol(study)} (a column)' if len(part) > 1 or not per_system else
                      f'{plots.system_title(study, part[0])}, per {decided.admission_symbol(study)} (a column)')
            caption, counts, note = benchmark_curves_text(study, every_curve, part, axis) if declared_curves else ('', (), ())
            if per_system:
                caption = (' The $\\epsilon_1$ labels give the power of ten in Ha; each sits where it covers the fewest points, a thin leader '
                           'to its point.' + caption)
            made.append(emit(fig, output, f'rounds_decided_during_the_run/configurations_vs_{axis}',
                             description.replace('{quantity}', quantity).replace('{panels}', panels) + caption,
                             rows[rows.system.astype(str).isin(part)] if len(parts) > 1 else rows, notes=(*notes, *note),
                             replicates=(*replicates, *counts), view=f'_{slug(part[0])}' if len(parts) > 1 else ''))
    return made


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


def epsilon_1_text(levels: list[float], *, short: bool) -> str:
    """The label of a configurations point at the epsilon_1 ``levels`` (largest first; several when the runs ended after the same round at
    each): ``$\\epsilon_1 = 10^{-2}$ Ha`` (``$\\epsilon_1 = 10^{-1}$ to $10^{-2}$ Ha``), or ``short`` the powers of ten alone (``$10^{-2}$``,
    ``$10^{-1}$-$10^{-2}$``), which the legend names."""
    if short:
        return '–'.join(f'${decided.power_of_ten(level)}$' for level in (levels[:1] if len(levels) == 1 else (levels[0], levels[-1])))
    return (decided.level_label(EPSILON_1_FACTOR, levels[0]) if len(levels) == 1 else
            f'$\\epsilon_1 = {decided.power_of_ten(levels[0])}$ to ${decided.power_of_ten(levels[-1])}$ Ha')


def benchmark_curves_drawn(ax: Axes, curves: pd.DataFrame, system: str, axis: str, names: Mapping[str, str] | None = None) -> None:
    """The benchmark curves of one system (csv/benchmark_curves.csv, sqdlab.benchmark_curves) on a configurations panel, beside HCI (owner,
    2026-11-25): each baseline through its shot budgets, a point the figure mean of its error over the seeds with its one-SD bar, against
    its mean dimension (with the dimension's one-SD bar) or its shot budget (a fixed budget: no spread); one colour, marker and line style
    each (benchmark_curves.STYLES; open markers for benchmark_curves.HOLLOW), a reference curve (``plots.REFERENCE``) like HCI. ``names``:
    the legend names (benchmark_curves.name when absent)."""
    mine = curves[curves.system.astype(str) == system]
    for baseline, g in mine.groupby('baseline', sort=False):
        g = g.sort_values('shots')
        color, marker, ls = benchmark_curves.STYLES.get(baseline, ('dimgray', 'o', '-'))
        xs = g['mean_dim'] if axis == 'dimension' else g['shots']
        good = (xs > 0) & (g['error_mean'] > 0)
        ax.plot(xs[good], g['error_mean'][good], color=color, ls=ls, marker=marker, lw=1.3, markersize=5,
                label=(names or {}).get(baseline, benchmark_curves.name(baseline)), gid=plots.REFERENCE, zorder=2.5,
                **(dict(markerfacecolor='white', markeredgewidth=1.0) if baseline in benchmark_curves.HOLLOW else {}))
        plots.error_bars(ax, xs.where(good), g['error_mean'], ylow=g['error_low'], yhigh=g['error_high'],
                         xerr=g['std_dim'] if axis == 'dimension' else None, color=color)


# the marks of each baseline as the captions name them (benchmark_curves.STYLES)
BENCHMARK_MARKS = {name: f'{colour} {marker}, {line}' for name, (colour, marker, line) in {
    'ucj_sqd_pooled_alpha_and_beta_strings': ('black', 'squares', 'solid line'), 'random_cr_pooled_alpha_and_beta_strings': ('green', 'triangles', 'dash-dot line'),
    'ucj_sqd': ('grey', 'plus signs', 'solid line'), 'random_cr': ('dark green', 'triangles pointing down', 'dash-dot line'),
    'ucj_sqd_sampled_determinants_only': ('black', 'open squares', 'dashed line'),
    'random_cr_sampled_determinants_only': ('green', 'open triangles', 'dash-dot-dot line')}.items()}
PRODUCT_TEXT = {True: 'diagonalized in U x U, U the sampled alpha and beta strings pooled (the published SQD recipe)',
                False: 'diagonalized in A x B, the sampled alpha strings times the sampled beta strings'}
SAMPLED_DETERMINANTS_TEXT = 'diagonalized in the span of the sampled determinants only (no product of strings)'


def product_text(baseline: str) -> str:
    """The space a baseline's samples are diagonalized in, as its caption says it."""
    return (SAMPLED_DETERMINANTS_TEXT if baseline in benchmark_curves.SAMPLED_DETERMINANTS_ONLY
            else PRODUCT_TEXT[baseline in benchmark_curves.POOLED_ARMS])


def benchmark_curves_text(study: Study, curves: pd.DataFrame, systems: list[str], axis: str, *, frame: str | None = None,
                          chosen: list[str] | None = None, names: Mapping[str, str] | None = None) -> tuple[str, tuple[str, ...], tuple[str, ...]]:
    """What a configurations figure of ``systems`` says about its benchmark curves (``curves``: every declared one's points): the caption's
    sentence (which baselines are drawn, from what, with their seeds; which are in the csv files only, ``benchmark_curves_drawn``; which
    are not drawn for want of data; on the shots axis, where random-CR leaves the panels and where it reaches the whole Hilbert space), the
    seed lines of the box and caption (exact counts, owner 2026-10-26), and the box's line on the rotation (none of the baselines and HCI
    is rotated: owner, 2026-11-25, for HCI)."""
    # ``chosen``: the baselines this figure draws (the study's benchmark_curves_drawn when absent); ``names``: their names in it
    declared, chosen = benchmark_curves.declared(study), (benchmark_curves.drawn(study) if chosen is None else chosen)
    named = lambda b: (names or {}).get(b, benchmark_curves.name(b))
    mine = curves[curves.system.astype(str).isin(systems)] if len(curves) else curves
    drawn = [b for b in chosen if len(mine) and b in set(mine.baseline)]
    in_the_csv_only = [b for b in declared if b not in chosen and len(mine) and b in set(mine.baseline)]
    ucj = study.sections.get('benchmark', {}).get('ucj', {})
    reps = ', '.join(str(r) for r in ucj.get('curve', {}).get('reps', []))
    spins = {(True,): 'on', (False,): 'off'}.get(tuple(ucj.get('curve', {}).get('split_spins', [])), 'as declared')
    texts, counts, seed_lines = [], [], []
    smallest = benchmark_curves.smallest_shots(study)
    # by method: the two kinds of one method (product of strings, sampled determinants only) are one entry where they agree
    method = lambda b: 'UCJ-SQD' if b in benchmark_curves.UCJ_SQD else 'Random-CR' if b in benchmark_curves.RANDOM_CR else benchmark_curves.SHORT_NAMES.get(b, b)
    for baseline in drawn:
        g = mine[mine.baseline == baseline]
        from_the_report = declared.get(baseline) == benchmark_curves.FROM_THE_REPORT
        product = product_text(baseline)
        what = (f'the declared curve ([benchmark.ucj.curve]: {reps} UCJ repetitions, split spins {spins}), its energy '
                + ('after its own rotation' if ucj.get('rotated', False) else 'before any rotation') if from_the_report
                else f'{reps} UCJ repetitions, split spins on, {product}, no rotation' if baseline in benchmark_curves.UCJ_SQD
                else f'its last recovery iteration, {product}, no rotation')
        budgets = sorted(g.shots.astype(float).unique())
        what += (f'; shots {shots_label(budgets[0])} to {shots_label(budgets[-1])}' if len(budgets) > 1 else '') + (
            f' (from {shots_label(smallest[baseline])}: the study\'s benchmark_curves_smallest_shots)' if baseline in smallest else '')
        frames = ', '.join(dict.fromkeys(g.frame.astype(str)))
        sources = ', '.join(dict.fromkeys(g.source.astype(str)))
        per_system = {s: benchmark_curves.seeds_text(h) for s, h in g.groupby(g.system.astype(str), sort=False)}
        # the same for every system: said once (main session, 2026-11-25: not once per geometry)
        seeds = (f'{next(iter(per_system.values()))} and system' if len(set(per_system.values())) == 1 else
                 '; '.join(f'{plots.system_title(study, s)}: {t}' for s, t in per_system.items())) if len(per_system) > 1 else benchmark_curves.seeds_text(g)
        texts.append(f'{named(baseline)} ({BENCHMARK_MARKS.get(baseline, "")}; {what}; {frames} frame; seeds: {seeds}; from {sources})')
        counts.append(f'Seeds, {(names or {}).get(baseline, benchmark_curves.SHORT_NAMES.get(baseline, baseline))}: {seeds}')
        seed_lines.append((baseline, seeds))
    missing = [named(b) for b in chosen if b not in drawn]
    spread = (f'a point the {stats.figure_error_mean_text()} over its seeds of the error with its one-SD bar and '
              + ('the arithmetic mean of the dimension with its SD' if axis == 'dimension' else 'its shot budget (fixed: no spread)'))
    # an error below the eigensolver's tolerance is drawn at it, as every error of the report (sqdlab.references.attach_errors): random-CR
    # reaches the whole space at a few thousand draws at 10 orbitals
    floor = benchmark_curves.DEFAULT_SOLVER_TOL_HA
    at_the_floor = len(mine) and bool((mine[mine.baseline.isin(drawn)].error_mean <= floor * (1 + 1e-9)).any())
    caption = (f' Benchmark curves (owner, 2026-11-25), each through its shot budgets, {spread}; every error from the one exact energy of '
               f'the system' + (f', an error below the eigensolver tolerance ({floor:g} Ha) drawn at it' if at_the_floor else '')
               + f': {"; ".join(texts)}.' if texts else ' Benchmark curves: none drawn.')
    if missing:
        caption += f' Not drawn (no data yet): {", ".join(missing)}.'
    if in_the_csv_only:
        # the A x B arms (the same samples as the drawn pooled arms, diagonalized in A x B) apart from the others
        apart = [b for b in in_the_csv_only if b not in benchmark_curves.POOLED_ARMS + benchmark_curves.SAMPLED_DETERMINANTS_ONLY]
        groups = [', '.join(named(b) for b in apart) + (' (the same samples diagonalized in A x B)' if any(b in benchmark_curves.POOLED_ARMS for b in drawn)
                                                         else '') if apart else '',
                  ', '.join(named(b) for b in in_the_csv_only if b not in apart)]
        caption += f' In csv/benchmark_curves.csv and the ratio csv only, not drawn: {"; ".join(g for g in groups if g)}.'
    caption += random_cr_text(study, mine[mine.baseline.isin(drawn)], systems, axis, frame=frame, names=names)
    if names is not None:
        # a figure that names its baselines (both kinds of each method): one line per seed count, the baselines that share it together
        grouped: dict[str, list[str]] = {}
        for baseline, seeds in seed_lines:
            grouped.setdefault(seeds, []).append(baseline)
        counts = []
        for seeds, members in grouped.items():
            kinds = {m: [b for b in members if method(b) == m] for m in dict.fromkeys(method(b) for b in members)}
            if all(len(k) > 1 for k in kinds.values()):
                who = f'{" and ".join(kinds)}, each with and without the product of strings'
            else:
                who = ', '.join(f'{m} (with and without the product of strings)' if len(k) > 1 else names.get(k[0], benchmark_curves.SHORT_NAMES.get(k[0], k[0]))
                                for m, k in kinds.items())
            counts.append(f'Seeds, {who}: {seeds}')
    rotated = ucj.get('rotated', False)
    unrotated = list(dict.fromkeys(method(b) for b in drawn if not (declared.get(b) == benchmark_curves.FROM_THE_REPORT and rotated)))
    note = (f'{", ".join(unrotated)} and HCI: energies without orbital rotation',) if unrotated else ()
    return caption, tuple(counts), note


RANDOM_CR_QUOTED_DRAWS = 1000      # the budget whose random-CR dimension the shots captions quote (main session, 2026-11-25)


def random_cr_text(study: Study, curves: pd.DataFrame, systems: list[str], axis: str, *, frame: str | None = None,
                   names: Mapping[str, str] | None = None) -> str:
    """The caption's sentence on the random-CR curves of a figure against the shots (:func:`keep_the_frame`, :func:`label_where_it_leaves`):
    the panels keep the other curves' range; per system, its mean dimension at :data:`RANDOM_CR_QUOTED_DRAWS` draws and where it reaches the
    whole Hilbert space. Empty against the dimension or without random-CR."""
    mine = curves[curves.baseline.isin(benchmark_curves.RANDOM_CR)] if len(curves) else curves
    if axis != 'shots' or mine.empty:
        return ''
    parts = []
    for system in systems:
        space = int(sector_dimension_lines(study, system, [])[0][1])
        for baseline, g in mine[mine.system.astype(str) == system].groupby('baseline', sort=False):
            quoted = g[np.isclose(g.shots.astype(float), RANDOM_CR_QUOTED_DRAWS)]
            where = whole_space_text(g, space)
            parts.append(f'{plots.system_title(study, system)}, {(names or {}).get(baseline, benchmark_curves.SHORT_NAMES.get(baseline, baseline))}: '
                         + (f'{quoted.mean_dim.iloc[0]:,.0f} determinants at {RANDOM_CR_QUOTED_DRAWS:,} draws, ' if len(quoted) else '')
                         + (f'the whole Hilbert space ({space:,}) {where[0]} (mean {where[1]:,.0f})' if where else 'never the whole Hilbert space'))
    # ``frame``: the sentence on the panels' range (another figure's own; '' when its caption says it already)
    frame = (' On the shots axis the panels keep the range of the QSENSE, stored-headline and UCJ-SQD points (main session, '
             '2026-11-25); random-CR leaves it where labelled.') if frame is None else frame
    return frame + ' At 10 orbitals random-CR diagonalizes (means over its seeds) ' + '; '.join(parts) + '.'


CONFIGURATION_LINES_TEXT = ('A thin line joins the $\\epsilon_1$ levels of one setting (every other setting at one level): they are the same '
                            'runs stopped at different rounds, the largest $\\epsilon_1$ first; its levels are labelled along one line per '
                            'panel, the one whose points lie farthest apart. The stored headline at fixed N (dashed, at its total budget N) '
                            'and, against the dimension, HCI (dotted) and the dimension of the Hilbert space (dotted, vertical) are '
                            'references. Chemical accuracy: the horizontal line.')
CONFIGURATION_STOP_NOTE = 'A run ends after the first round that lowers $E_0$ by less than $\\epsilon_1$; the shots it used are an outcome'


def rounds_decided_during_the_run_configurations(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """D3, D4 and D9 on every configuration of the grid (plan section 5, figure 2; :func:`configuration_figures`): the geometric-mean error
    after rotation over the seeds against the mean over the seeds of the total shots of the run and of the dimension, a point per
    configuration, its colour by policy (hue) and b (lightness), its marker by the allocation scorer. Not drawn: the runs with a score
    floor (owner, 2026-11-24; in the grids every run of the lowest-scored policy has one). No front line (owner, 2026-11-23: it distracts;
    D9's front is in its table). A study of the first runs draws the same from its arms (:func:`rounds_decided_during_the_run_arm_configurations`)."""
    every_scorer = read(output, 'factorial_runs')
    if every_scorer.empty:
        return rounds_decided_during_the_run_arm_configurations(study, data, output)
    runs, not_drawn = decided.drawn(every_scorer, study), decided.scorers_not_drawn_text(study, every_scorer)
    # the runs at extension levels (owner, 2026-11-24), on the lines of their settings: hollow while their seeds differ from the complete
    # grid's, filled like the others once they have the same seeds (owner, 2026-11-25: "now they basically have the same conditions")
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
        colors = {level: ramp(0.45 + 0.5 * i / max(len(levels) - 1, 1)) for i, level in enumerate(levels)}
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
                        'the complete grid (the same seeds). Some of its configurations repeat another one exactly (two $\\epsilon_1$ levels that '
                        'end a run after the same round): they are drawn on top of each other. The other figures and tables of the grid read the '
                        'complete factorial only; the effects of the extension levels are in their own tables.')
    elif len(extension):
        seeds = decided.seeds_text(extension, study)
        description += (f' Hollow: the extension of the grid (2026-11-24), every configuration at {extension_text(study, extension)}, its seeds '
                        f'{seeds}, each point that configuration\'s geometric mean over them; a line through filled and hollow points joins '
                        'means over different seeds. Some of its configurations repeat another one exactly (two $\\epsilon_1$ levels that end '
                        'a run after the same round): they are drawn on top of each other. The other figures and tables of the grid read the '
                        'complete factorial only; the effects of the extension levels are in their own tables.')
        replicates += (f'Hollow points (extension): seeds {seeds}',)
        extension_label = f'Hollow: the extension (seeds: {seeds.split(" per system")[0]} per system)'
    conditions = [c for d in designs for c in (d['condition'], *d['extension_conditions'])]
    return configuration_figures(study, output, pd.concat(points, ignore_index=True), legend=legend,
                                 scorers=declared.get('allocation_scorer', {}).get('levels', []), description=description,
                                 notes=(CONFIGURATION_STOP_NOTE, 'Runs with a score floor not drawn'),
                                 replicates=replicates, rows=decided.drawn(data[data.condition.isin(conditions)], study),
                                 extension_label=extension_label)


def configuration_spreads(runs: pd.DataFrame, design: Mapping[str, Any]) -> pd.DataFrame:
    """Per system and configuration of ``design`` (the keys of decided.configurations), over its seeds: the ends of the one-SD error bar of
    the error after rotation and the SDs of the shots used and the dimension (decided.figure_point); NaN with one seed (no bar)."""
    rows = []
    for key, g in runs[runs['design'] == design['name']].groupby(['system', *design['factors']], sort=False):
        point, several = decided.figure_point(g), g['seed'].nunique() > 1
        rows.append({**dict(zip(['system', *design['factors']], key)),
                     **{column: point[source] if several else np.nan for column, source in
                        (('error_low', 'error_after_rotation_low'), ('error_high', 'error_after_rotation_high'),
                         ('mean_shots_used_sd', 'shots_used_sd'), ('mean_dimension_sd', 'dimension_sd'))}})
    return pd.DataFrame(rows, columns=['system', *design['factors'], 'error_low', 'error_high', 'mean_shots_used_sd', 'mean_dimension_sd'])


def extension_text(study: Study, extension: pd.DataFrame) -> str:
    """The extension of a grid in words: its levels (``extension_levels`` of the factors, e.g. ``$\\epsilon_1 = 10^{-1}$ Ha, ...``), the
    shot policies (designs) and the allocation scorers its runs (``extension``, factorial_extension_runs) have."""
    levels = ' or '.join(', '.join(decided.level_label(f, level) for level in f['extension_levels'])
                         for f in decided.factors(study).values() if f.get('extension_levels'))
    labels = experiment_labels(study)
    policies = ', '.join(labels.get(d['experiment'], d['name']) for d in decided.designs(study) if d['name'] in set(extension.design))
    scorers = ' and '.join(plots.scorer_style(s)[0] for s in dict.fromkeys(extension.scorer))     # a scorer's label holds commas
    return f'{levels}, for {policies} with the shot allocation scorers {scorers} only'


def rounds_decided_during_the_run_arm_configurations(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """The configurations figures of a study of the first runs (owner, 2026-11-24: the 14-orbital runs too; :func:`configuration_figures`):
    a point per arm of the highest-scored policy, or per setting where arms share runs, at the geometric mean over its seeds of the error
    after rotation and the means of the shots and the dimension, one-SD error bars where it has several seeds. Not drawn: the lowest-scored
    arms (those with a score floor, owner 2026-11-24; those without one used up to 1e15 shots at 14 orbitals) and the arms that admit by
    another sector admission scorer than most (D1: the square root of D_res at the same threshold; its decision figure has it)."""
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
    colors = {level: ramp(0.45 + 0.5 * i / max(len(levels) - 1, 1)) for i, level in enumerate(levels)}
    points = []
    for (system, *key), g in rows.groupby(['system', *keys], sort=False):
        g = g.drop_duplicates(['jsonl', 'line']) if {'jsonl', 'line'} <= set(g) else g       # a run in two arms counts once
        point, several = decided.figure_point(g), g.seed.nunique() > 1
        points.append({'system': system, **dict(zip(keys, key)), 'mean_shots_used': point['shots_used'], 'mean_dimension': point['dimension'],
                       'error_after_rotation': point['error_after_rotation'],
                       'error_low': point['error_after_rotation_low'] if several else np.nan,
                       'error_high': point['error_after_rotation_high'] if several else np.nan,
                       'mean_shots_used_sd': point['shots_used_sd'] if several else np.nan,
                       'mean_dimension_sd': point['dimension_sd'] if several else np.nan,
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


def rounds_decided_during_the_run_supporting_measures(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """Plan section 4, the measures that explain the verdicts: which factor moves an outcome most (stacked bars of the shares of the total
    sum of squares, per design and system); two settings at a time (heat maps of each energy criterion, per design); and the rounds run
    against epsilon_1 per policy."""
    every_scorer = read(output, 'factorial_runs')
    if every_scorer.empty:
        return []
    runs, not_drawn = decided.drawn(every_scorer, study), decided.scorers_not_drawn_text(study, every_scorer)
    declared, designs = decided.figure_factors(study), decided.designs(study)
    systems = [s for s in study.systems if s in set(runs.system.astype(str))]
    rows = decided.drawn(data[data.condition.isin([d['condition'] for d in designs])], study)
    seeds = f'Seeds: {decided.seeds_text(runs, study)}'
    made = []
    shares = decided.variance_shares(runs, study)
    if len(shares):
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
        made.append(emit(fig, output, 'rounds_decided_during_the_run/variance_shares', 'Which factor moves an outcome most: per shot policy (a row; '
                         'its name in the panel titles) and system, least squares of log10 of each outcome with the seed as a block, every main effect and every two-factor '
                         'interaction; the bar is split into the shares of the total sum of squares of the seed, each factor, the two-factor '
                         'interactions together (the table lists each one) and the rest (higher interactions and scatter). The design is balanced '
                         '(the table says when a cell is missing), so the shares do not depend on the order of the terms. No test is made from it.'
                         + not_drawn,
                         rows, replicates=(seeds,)))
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
    eps1 = next(f for f in declared if declared[f]['column'] == 'rounds_policy_energy_lowering_threshold')
    fig, axes = panels(study, systems, panel=(4.0, 3.3))
    for j, system in enumerate(systems):
        ax = axes[0, j]
        for k, design in enumerate(designs):
            g = runs[(runs.design == design['name']) & (runs.system.astype(str) == system)]
            levels = declared[eps1]['levels']
            # the arithmetic mean over the runs with one SD (owner, 2026-11-23: the mean and its SD error bars)
            q = np.array([(r.mean(), r.std(ddof=1)) for r in (g[decided.is_level(g[eps1], level)].rounds_used for level in levels)])
            color = plots.VARIANT_COLORS[k % len(plots.VARIANT_COLORS)]
            ax.errorbar(np.arange(len(levels)) + 0.08 * (k - (len(designs) - 1) / 2), q[:, 0], yerr=q[:, 1],
                        color=color, marker='os'[k % 2], lw=1.6, capsize=3, label=labels_of(study, design) if j == 0 else None)
        ax.set_xticks(range(len(declared[eps1]['levels'])), [decided.level_label(declared[eps1], v) for v in declared[eps1]['levels']])
        ax.set_xlim(-.5, len(declared[eps1]['levels']) - .5)
        ax.yaxis.set_major_locator(MaxNLocator(integer=True))
        ax.set(xlabel='Energy-lowering threshold $\\epsilon_1$ (Ha)', ylabel='Rounds run')
        ax.set_title(plots.system_title(study, system), fontsize=plots.TITLE_SIZE)
    plots.legend_below(fig, axes, columns=1)
    made.append(emit(fig, output, 'rounds_decided_during_the_run/rounds_run_by_energy_lowering_threshold', 'Rounds run against the energy-lowering '
                     'threshold $\\epsilon_1$, per shot policy and system: the arithmetic mean over the runs of every other setting, with one-SD '
                     'error bars; the line joins the same runs stopped at different rounds. A run ends after the first round that lowers $E_0$ by '
                     'less than $\\epsilon_1$, or before a round that funds no '
                     'state (no_score_left; the table gives the stop reasons).' + not_drawn, rows, replicates=(seeds,)))
    return made


def rounds_decided_during_the_run_surfaces(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """``[[rounds_decided_during_the_run.surface]]`` (owner, 2026-11-23: "one axis epsilon 1 and the other epsilon 2 and the other b"): the
    figure mean over the seeds of the error after rotation at every combination of b, epsilon_1 and epsilon_2 of one design, its other
    factors held (sqdlab.rounds_decided_during_the_run.surface_cells), as heat maps (owner, 2026-11-23: heat maps, not 3-D): a row per
    system, a panel per epsilon_1, b against epsilon_2, the error written in each cell, the colour on one scale per figure, chemical accuracy
    marked on the colour bar."""
    runs = read(output, 'factorial_runs')
    groups = decided.surface_groups(study)
    if runs.empty or not groups:
        return []
    declared, by_name, made = decided.factors(study), {d['name']: d for d in decided.designs(study)}, []
    chem = 1e3 * study.chem_acc_ha
    for group in groups:
        design = by_name[group['design']]
        b, eps1, eps2 = decided.surface_factors(design, study)
        cells = decided.surface_cells(runs, study, group)
        systems = [s for s in study.systems if s in set(cells.system.astype(str))]
        if not systems:
            continue
        mha = 1e3 * cells['error_after_rotation'].to_numpy(float)
        norm, cmap = LogNorm(vmin=float(np.nanmin(mha)), vmax=float(np.nanmax(mha))), colormaps['Purples']
        held = ', '.join(decided.level_label(declared[name], level) for name, level in group.get('held', {}).items())
        mine = runs[(runs.design == design['name'])]
        for name, level in group.get('held', {}).items():
            mine = mine[decided.is_level(mine[name], level)]
        seeds = f'Seeds: {decided.seeds_text(mine, study)}'
        rows = data[data.condition == design['condition']]
        notes = (group['title'], f'Held: {held}', 'A run ends after the first round that lowers $E_0$ by less than $\\epsilon_1$')
        marked = norm.vmin <= chem <= norm.vmax

        def colour_bar(fig, axes):
            bar = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), ax=axes, shrink=.7,
                               label=colour_bar_label(f'Error after rotation (mHa), {stats.figure_error_mean_text()} over the seeds', len(systems)))
            if marked:
                bar.ax.axhline(chem, color='black', lw=1.6)
                bar.ax.annotate('Chemical\naccuracy', (0, chem), xytext=(-3, 0), textcoords='offset points', ha='right', va='center',
                                fontsize=plots.REFERENCE_SIZE, annotation_clip=False)

        fig, axes = plots.grid(len(systems), len(declared[eps1]['levels']), panel=(3.3, 2.9))
        for i, system in enumerate(systems):
            for k, level in enumerate(declared[eps1]['levels']):
                ax = axes[i, k]
                values = np.full((len(declared[b]['levels']), len(declared[eps2]['levels'])), np.nan)
                for (r, c), _ in np.ndenumerate(values):
                    g = rows_at(cells, {'system': system, b: declared[b]['levels'][r], eps1: level, eps2: declared[eps2]['levels'][c]})
                    values[r, c] = 1e3 * g['error_after_rotation'].iloc[0] if len(g) else np.nan
                ax.imshow(values, origin='lower', cmap=cmap, norm=norm, aspect='auto')
                for (r, c), v in np.ndenumerate(values):
                    if np.isfinite(v):
                        ax.text(c, r, f'{v:.2g}', ha='center', va='center', fontsize=0.8 * plots.LEGEND_SIZE,
                                color='white' if norm(v) > .6 else 'black')
                # turned as the two-settings heat maps' ticks: the square roots under the levels overlap on a narrow panel
                ax.set_xticks(range(len(declared[eps2]['levels'])), [decided.tick_label(declared[eps2], v) for v in declared[eps2]['levels']],
                              rotation=25, ha='right')
                ax.set_yticks(range(len(declared[b]['levels'])), [decided.tick_label(declared[b], v) for v in declared[b]['levels']])
                ax.set(xlabel=decided.axis_label(declared[eps2]), ylabel=decided.axis_label(declared[b]) if k == 0 else '')
                ax.set_title(f'{plots.system_title(study, system)}: {decided.level_label(declared[eps1], level)}', fontsize=plots.TITLE_SIZE)
        colour_bar(fig, axes)
        what = (f'the {stats.figure_error_mean_text()} over the seeds of the error after rotation (mHa) at every combination of the fixed shots b, the '
                f'energy-lowering threshold $\\epsilon_1$ and the sector admission threshold $\\epsilon_2$, with {held}; the colour is the '
                'error on one scale for the figure' + (', chemical accuracy the black line on the colour bar' if marked
                                                       else f' (every cell below chemical accuracy, {chem:g} mHa)'))
        made.append(emit(fig, output, f'rounds_decided_during_the_run/error_over_b_epsilon_1_and_epsilon_2_{group["name"]}',
                         f'{group["title"]}: per system (a row) and energy-lowering threshold (a panel), {what}; in each panel b (rows) against '
                         '$\\epsilon_2$ (columns), the error written in the cell. The $\\epsilon_1$ levels at one b and $\\epsilon_2$ are the '
                         'same runs stopped at different rounds.', rows, notes=notes, replicates=(seeds,)))
    return made


def colour_bar_label(text: str, rows: int) -> str:
    """A heat map's colour-bar label, wrapped to the bar's length: the bar of a one-row figure ([2Fe-2S]) is short, and a label wrapped as on
    three rows (N2) ran off the figure (2026-11-24)."""
    return textwrap.fill(text, 18 if rows == 1 else 36)


def labels_of(study: Study, design: Mapping[str, Any]) -> str:
    """A design as the legends name it: its experiment's label."""
    return experiment_labels(study).get(design['experiment'], design['name'])


def all_figures_name(prefix: str) -> str:
    """The LaTeX document that collects a report's figures, without its extension: ``<prefix>_all_figures`` (``plots.report_prefix``)."""
    return plots.prefixed('all_figures', prefix)


# ── the diagnostics of one setting of a grid of the new loop (owner, 2026-11-25; sqdlab.setting_diagnostics) ──────────────────────────

SENIORITY_COLORS = 'viridis'        # a state's or sector's lead seniority, as the sector figures colour it
STATE_RANK = 'UCSF state, ranked by its exact weight (largest first)'


def seniority_color(sen: Any, seniorities: list[Any]) -> Any:
    """The colour of a lead seniority, the same in every figure of every system: viridis over the even seniorities from 0 to the largest of
    ``seniorities`` or 10 (the open-shell orbitals of the 10-orbital spaces), as :func:`sector_rounds` colours them."""
    scale = list(range(0, int(max([10, *seniorities])) + 1, 2))
    return colormaps[SENIORITY_COLORS](np.linspace(0, .9, len(scale)))[scale.index(int(sen))]


ZERO_BAND = .05          # the bottom share of a log axis kept for the zeros of a per-state figure (zero_band)


def at_the_bottom(ax: Axes, x: Any, *, marker: str, color: Any, label: str | None = None, hollow: bool = False) -> None:
    """Points of a zero (or of a value below the precision) at ``x``, in the band at the bottom of the panel that :func:`zero_band` keeps free
    of data and labels 0: a log axis cannot draw them, and they must not look like small values."""
    x = np.asarray(x, float)
    ax.plot(x, np.full(len(x), ZERO_BAND / 2), ls='none', marker=marker, markersize=4.5, color=color, mfc='none' if hollow else color,
            clip_on=False, transform=blended_transform_factory(ax.transData, ax.transAxes), label=label, zorder=4)


def zero_band(ax: Axes, smallest: float | None = None) -> None:
    """The bottom :data:`ZERO_BAND` of a log y axis kept for zeros: the lower limit moved so that nothing drawn (or ``smallest``, the lowest
    value the panel may draw) falls in it, a dotted line on top of it and a tick label 0 beside it."""
    low, high = np.log10(ax.get_ylim())
    lowest = np.log10(smallest) if smallest else np.log10(max(ax.dataLim.y0, 10 ** low))
    room = 1.6 * ZERO_BAND
    ax.set_ylim(bottom=10 ** min(low, (lowest - room * high) / (1 - room)))
    ax.plot([0, 1], [ZERO_BAND, ZERO_BAND], transform=ax.transAxes, color='lightgray', ls=':', lw=.8)
    ax.text(-.008, ZERO_BAND / 2, '0', transform=ax.transAxes, ha='right', va='center', fontsize=rcParams['ytick.labelsize'])


def ranked_states(states: pd.DataFrame) -> pd.DataFrame:
    """Per UCSF state (its open-shell orbitals) of one system over the setting's seeds: its exact weight and lead seniority, its rank by exact
    weight (1: the largest; ties by seniority and orbitals), the mean and SD over the seeds of its shots and of its missing weight, and in how
    many seeds it got shots and was listed."""
    per = states.groupby('open_shell_orbitals', dropna=False).agg(
        exact_weight=('exact_weight', 'first'), lead_sen=('lead_sen', 'first'), seeds=('seed', 'nunique'),
        shots=('shots_total', 'mean'), shots_sd=('shots_total', 'std'), seeds_with_shots=('shots_total', lambda v: int((v > 0).sum())),
        missing=('exact_weight_missing', 'mean'), missing_sd=('exact_weight_missing', 'std'),
        missing_zero=('exact_weight_missing', lambda v: int((v == 0).sum())), listed=('listed_by_the_run', 'sum')).reset_index()
    per = per.sort_values(['exact_weight', 'lead_sen', 'open_shell_orbitals'], ascending=[False, True, True], kind='stable').reset_index(drop=True)
    return per.assign(rank=np.arange(1, len(per) + 1))


def floor_line(ax: Axes, ranked: pd.DataFrame) -> None:
    """The vertical line after which the states' exact weights are zero to the FCI solve's precision."""
    below = ranked[ranked.exact_weight < setting_diagnostics.EXACT_WEIGHT_FLOOR]
    if len(below):
        plots.reference_line(ax, float(below['rank'].iloc[0]) - .5, f'right: exact weight < {setting_diagnostics.EXACT_WEIGHT_FLOOR:g}', vertical=True)


def setting_shots_per_state(study: Study, output: Path, group: Mapping[str, Any], system: str, ranked: pd.DataFrame, rows: pd.DataFrame,
                            notes: tuple[str, ...], replicates: tuple[str, ...]) -> Made:
    """The total shots of each UCSF state in a run, the mean over the setting's seeds with one-SD bars, against the state's rank by its
    exact weight; a state no seed gave shots on the bottom axis (owner, 2026-11-25: "the number of shots per state per run")."""
    fig, axes = plots.grid(1, 1, panel=(9.0, 4.6))
    ax = axes[0, 0]
    seniorities = sorted(ranked.lead_sen.unique())
    for sen, g in ranked.groupby('lead_sen'):
        color, funded = seniority_color(sen, seniorities), g[g.shots > 0]
        if funded.empty:
            continue
        ax.plot(funded['rank'], funded.shots, ls='none', marker='o', markersize=4, color=color, label=f'Seniority {int(sen)}')
        plots.error_bars(ax, funded['rank'], funded.shots, yerr=funded.shots_sd.fillna(0), color=color)
    none = ranked[ranked.shots == 0]
    if len(none):
        at_the_bottom(ax, none['rank'], marker='x', color='dimgray', label='No shots in any seed (in the band labelled 0)')
    floor_line(ax, ranked)
    ax.set(xscale='log', yscale='log', xlabel=STATE_RANK, ylabel='Shots to the state in the run (mean over the seeds)')
    zero_band(ax)
    ax.set_title(plots.system_title(study, system), fontsize=plots.TITLE_SIZE)
    plots.legend_below(fig, axes, columns=4)
    funded = ranked[ranked.shots > 0]
    description = (f'{plots.system_title(study, system)}, {group["title"]}: the total shots each UCSF state received in a run (the run\'s '
                   'ucsf_states file), the arithmetic mean over the seeds with one-SD error bars, against the state\'s rank by its exact weight (the FCI '
                   'ground state\'s weight on its determinants, largest first; colour: its lead seniority). A state no seed gave shots is a cross in the '
                   f'band labelled 0 at the bottom ({len(ranked) - len(funded)} of {len(ranked)} states); {len(funded)} states got shots in at least one seed, '
                   f'{int((ranked.seeds_with_shots == ranked.seeds).sum())} in every seed. A state a run does not list (no candidate in that run) counts '
                   'as no shots there. Right of the dotted line the exact weights are below '
                   f'{setting_diagnostics.EXACT_WEIGHT_FLOOR:g}, zero to the FCI solve\'s precision. Per run and state: {csv_file("setting_diagnostics_states")}.')
    return emit(fig, output, f'diagnostics/{group["name"]}_shots_per_state_{slug(system)}', description, rows, notes=notes, replicates=replicates,
                result=False)


def setting_remaining_weight(study: Study, output: Path, group: Mapping[str, Any], system: str, ranked: pd.DataFrame, rows: pd.DataFrame,
                             notes: tuple[str, ...], replicates: tuple[str, ...], checks: pd.DataFrame) -> Made:
    """Each UCSF state's exact weight (the reference) and the part of it the runs never diagonalized, the mean over the setting's seeds with
    one-SD bars, against the state's rank by its exact weight (owner, 2026-11-25: "the remaining CI weight per state per run")."""
    floor = setting_diagnostics.EXACT_WEIGHT_FLOOR
    fig, axes = plots.grid(1, 1, panel=(9.0, 4.6))
    ax = axes[0, 0]
    shown = ranked[ranked.exact_weight >= floor]
    ax.plot(shown['rank'], shown.exact_weight, color='dimgray', lw=1.0, marker='.', markersize=3, label='Exact weight of the state (FCI ground state)')
    seniorities = sorted(ranked.lead_sen.unique())
    for sen, g in ranked.groupby('lead_sen'):
        color, left = seniority_color(sen, seniorities), g[g.missing >= floor]
        if left.empty:
            continue
        ax.plot(left['rank'], left.missing, ls='none', marker='o', markersize=4, color=color, label=f'Missing: seniority {int(sen)}')
        plots.error_bars(ax, left['rank'], left.missing, yerr=left.missing_sd.fillna(0), color=color)
    nothing = ranked[(ranked.missing == 0)]
    tiny = ranked[(ranked.missing > 0) & (ranked.missing < floor)]
    if len(nothing):
        at_the_bottom(ax, nothing['rank'], marker='o', color='black', hollow=True, label='Nothing missing in any seed (in the band labelled 0)')
    if len(tiny):
        at_the_bottom(ax, tiny['rank'], marker='x', color='dimgray', label=f'Missing below {floor:g} (zero to precision; in the band labelled 0)')
    floor_line(ax, ranked)
    ax.set(xscale='log', yscale='log', ylim=(floor / 3, 2), xlabel=STATE_RANK,
           ylabel='Weight of the FCI ground state (sum of $|c|^2$)')
    zero_band(ax, smallest=floor)
    ax.set_title(plots.system_title(study, system), fontsize=plots.TITLE_SIZE)
    plots.legend_below(fig, axes, columns=3)
    mine = checks[checks.system.astype(str) == system]
    largest = ranked.sort_values('missing', ascending=False).head(3)
    named = '; '.join(f'seniority {int(r.lead_sen)}, open-shell orbitals {{{r.open_shell_orbitals.replace("-", ", ") if isinstance(r.open_shell_orbitals, str) else ""}}}: '
                      f'{r.missing:.2g} of {r.exact_weight:.2g}' for r in largest.itertuples() if r.missing > 0)
    unlisted = mine.weight_on_unlisted_patterns.max() if len(mine) else np.nan
    description = (f'{plots.system_title(study, system)}, {group["title"]}: per UCSF state, its exact weight (grey: the FCI ground state\'s weight on its '
                   'determinants, in the sampling frame, before the orbital rotation) and the part of it on determinants the run never put into its '
                   'diagonalized space (the final bag of its post-processing; colour: the lead seniority), the arithmetic mean over the seeds with one-SD error '
                   'bars, against the state\'s rank by its exact weight. The states partition the determinants by their open-shell orbitals (checked: one '
                   'state per pattern, its determinant count). In the band labelled 0 at the bottom: a state with nothing missing in any seed (open circles: every '
                   f'determinant diagonalized) and a missing weight below {floor:g} (crosses: zero to the FCI solve\'s precision). A state a run does not list '
                   '(no candidate in that run) has all of its weight missing there. Weight inside the diagonalized space: '
                   f'{mine.weight_inside.mean():.6f} (mean over the seeds; missing in all: {mine.missing_weight_sum.mean() + max(unlisted, 0):.2e}); on states '
                   f'no run lists: up to {unlisted:.1e}. Largest missing weights (mean): {named}. Per run and state: {csv_file("setting_diagnostics_states")}.')
    return emit(fig, output, f'diagnostics/{group["name"]}_remaining_exact_weight_per_state_{slug(system)}', description, rows, notes=notes,
                replicates=replicates, result=False)


def missing_by_round(by_round: pd.DataFrame, ranked: pd.DataFrame) -> tuple[pd.DataFrame, pd.Series]:
    """Per state (open-shell orbitals; its rank from ``ranked``) and round 1..R (R: the last round of any seed), over every seed: the mean and
    SD of the exact weight missing after the round, a seed that has ended keeping the space of its last round (owner, 2026-11-25: averaged
    over all replicates), and how many seeds had a value of zero; with the seeds still running in each round (a Series by round)."""
    by_round = by_round.assign(open_shell_orbitals=by_round.open_shell_orbitals.fillna(''))      # the closed-shell state: no orbital
    ranked = ranked.assign(open_shell_orbitals=ranked.open_shell_orbitals.fillna(''))
    last = by_round.groupby('run')['round'].max()
    rounds = range(1, int(last.max()) + 1)
    table = by_round.pivot_table(index='open_shell_orbitals', columns=['run', 'round'], values='exact_weight_missing', aggfunc='first', dropna=False)
    rows = []
    for number in rounds:
        values = pd.concat({run: table[(run, min(number, int(end)))] for run, end in last.items()}, axis=1)
        rows.append(pd.DataFrame({'open_shell_orbitals': values.index, 'round': number, 'missing': values.mean(axis=1).to_numpy(),
                                  'missing_sd': values.std(axis=1, ddof=1).to_numpy(), 'zero_seeds': (values == 0).sum(axis=1).to_numpy(),
                                  'seeds': values.notna().sum(axis=1).to_numpy()}))
    means = pd.concat(rows, ignore_index=True).merge(ranked[['open_shell_orbitals', 'rank', 'exact_weight', 'lead_sen']], on='open_shell_orbitals', how='left')
    running = pd.Series({number: int((last >= number).sum()) for number in rounds})
    return means, running


def round_color(number: int, last: int) -> Any:
    """A round's colour, early rounds dark (plasma, as the round-score distributions)."""
    return colormaps['plasma'](.85 * (number - 1) / max(last - 1, 1))


def running_text(running: pd.Series) -> str:
    """The seeds still running in each round, exact (``round 1: 7; ...; round 7: 2``)."""
    return '; '.join(f'round {int(r)}: {int(n)}' for r, n in running.items())


def rounds_without_an_export_text(by_round: pd.DataFrame) -> str:
    """The rounds a run's round_psi0 file has no entry for (it funded no state; the table carries the space before), with the seeds."""
    absent = by_round[by_round.space_of_round != by_round['round']].groupby('round').run.nunique()
    return ('Rounds without an export (the run funded no state; its space is the round before\'s): '
            + '; '.join(f'round {int(r)} in {int(n)} seeds' for r, n in absent.items()) + '. ') if len(absent) else ''


def setting_remaining_weight_by_round(study: Study, output: Path, group: Mapping[str, Any], system: str, ranked: pd.DataFrame,
                                      by_round: pd.DataFrame, rows: pd.DataFrame, notes: tuple[str, ...], replicates: tuple[str, ...]) -> Made:
    """The exact weight each UCSF state still misses after every round (owner, 2026-11-25: "the remaining CI weight per state per round
    averaged over all replicates"): over the states ranked by their exact weight, the mean over every seed (a seed that has ended keeps its
    final space) of the missing weight after each round, one colour per round with one-SD bars, the exact weight as the reference line,
    nothing missing in the band labelled 0."""
    floor = setting_diagnostics.EXACT_WEIGHT_FLOOR
    means, running = missing_by_round(by_round, ranked)
    last = int(running.index.max())
    fig, axes = plots.grid(1, 1, panel=(9.0, 5.0))
    ax = axes[0, 0]
    shown = ranked[ranked.exact_weight >= floor]
    ax.plot(shown['rank'], shown.exact_weight, color='dimgray', lw=1.0, label='Exact weight of the state (FCI ground state)', zorder=1)
    # a state in the band labelled 0 once, at the first round after which (almost) nothing of it is missing; it stays there afterwards.
    # A state whose exact weight is below the floor (right of the dotted line) has nothing to miss: not drawn
    first_without = means[(means.missing < floor) & (means.exact_weight >= floor)].groupby('open_shell_orbitals')['round'].min()
    rises = int((means.sort_values('round').groupby('open_shell_orbitals').missing.diff() > setting_diagnostics.CHECK_TOLERANCE).sum())
    for number, g in means.groupby('round'):
        color = round_color(int(number), last)
        # the rounds of one state side by side within its rank, only where some of the state is diagonalized (else it is on the grey line)
        dodge = .8 * (int(number) - (last + 1) / 2) / max(last, 1)
        g = g.assign(x=g['rank'] + dodge)
        left = g[(g.missing >= floor) & (g.missing < g.exact_weight * (1 - 1e-9))]
        nothing = g[g.open_shell_orbitals.map(first_without) == number]
        if left.empty and nothing.empty:
            continue                                                         # a round that changes nothing: no legend entry
        ax.plot(left.x, left.missing, ls='none', marker='o', markersize=2.6, color=color, label=f'After round {int(number)}', zorder=3)
        plots.error_bars(ax, left.x, left.missing, yerr=left.missing_sd.fillna(0), color=color)
        if len(nothing):
            at_the_bottom(ax, nothing['rank'], marker='o', color=color, hollow=True)
    if len(first_without):
        ax.plot([], [], ls='none', marker='o', mfc='none', color='dimgray',
                label=f'Missing below {floor:g} from this round on (in the band labelled 0; colour: the round)')
    untouched = means[(means.missing >= means.exact_weight * (1 - 1e-9)) & (means.exact_weight >= floor)]
    floor_line(ax, ranked)
    ax.set(xscale='log', yscale='log', ylim=(floor / 3, 2), xlabel=STATE_RANK, ylabel='FCI weight missing after the round (sum of $|c|^2$)')
    zero_band(ax, smallest=floor)
    ax.set_title(plots.system_title(study, system), fontsize=plots.TITLE_SIZE)
    plots.legend_below(fig, axes, columns=4)
    totals = means.groupby('round').missing.sum()
    drawn = sorted({int(n) for n, g in means.groupby('round') if ((g.missing >= floor) & (g.missing < g.exact_weight * (1 - 1e-9))).any()
                    or (g.open_shell_orbitals.map(first_without) == n).any()})
    unchanged = [int(n) for n in running.index if int(n) not in drawn]
    exports = rounds_without_an_export_text(by_round)
    unchanged_text = (f'Not in the legend, nothing to draw: round{"s" if len(unchanged) > 1 else ""} {", ".join(map(str, unchanged))} (every state '
                      'untouched, or nothing of it missing since an earlier round). ' if unchanged else '')
    description = (f'{plots.system_title(study, system)}, {group["title"]}: per UCSF state, ranked by its exact weight (grey: the FCI ground '
                   'state\'s weight on its determinants, in the sampling frame), the weight on its determinants outside the space diagonalized after '
                   'each round (the run\'s round_psi0 export; a round without an export keeps the space before it), one colour per round, early rounds '
                   f'dark; each point the arithmetic mean over all the seeds ({int(running.iloc[0])}) with its one-SD bar, a seed that has ended keeping '
                   f'the space of its last round. Seeds still running: {running_text(running)}. A state none of whose determinants any seed has diagonalized after a round is not '
                   f'drawn for that round: it misses its exact weight, the grey line ({len(untouched)} state-rounds). In the band labelled 0 (open '
                   f'circles): a state of which less than {floor:g} is missing (every determinant diagonalized), drawn once, at the first round '
                   f'after which that holds ({len(first_without)} states); it stays there in later rounds (the mean missing weight of a state rises '
                   f'from one round to the next {rises} times). Right of the dotted line the exact weights are below {floor:g}, zero to the FCI '
                   'solve\'s precision: nothing to miss, not drawn. The rounds of one state sit side by side within its rank. A state a run does not list (no candidate in that run) has all of its weight missing there. Total missing weight (mean '
                   'over the seeds): ' + '; '.join(f'round {int(r)}: {v:.3g}' for r, v in totals.items()) + '. ' + exports + unchanged_text +
                   f'Per run, round and state: {csv_file("setting_diagnostics_states_by_round")}.')
    return emit(fig, output, f'diagnostics/{group["name"]}_remaining_exact_weight_per_state_by_round_{slug(system)}', description, rows,
                notes=notes, replicates=replicates, result=False)


def setting_remaining_weight_by_round_heat_map(study: Study, output: Path, group: Mapping[str, Any], system: str, ranked: pd.DataFrame,
                                               by_round: pd.DataFrame, rows: pd.DataFrame, notes: tuple[str, ...], replicates: tuple[str, ...]) -> Made:
    """The same means as :func:`setting_remaining_weight_by_round` as a heat map: a column per state (ranked by exact weight, the states with
    an exact weight of at least the floor), a row per round, the colour the log10 of the mean missing weight; nothing missing in white."""
    floor = setting_diagnostics.EXACT_WEIGHT_FLOOR
    means, running = missing_by_round(by_round, ranked)
    means = means[means.exact_weight >= floor]
    means = means.assign(fraction=np.where(means.missing >= floor, means.missing / means.exact_weight, np.nan))
    grid = means.pivot_table(index='round', columns='rank', values='fraction', aggfunc='first', dropna=False)
    fig, axes = plots.grid(1, 1, panel=(10.0, 1.0 + .45 * len(grid)))
    ax = axes[0, 0]
    image = ax.imshow(np.log10(grid.to_numpy(float)), aspect='auto', cmap='viridis', vmin=-6, vmax=0, interpolation='nearest',
                      extent=(.5, grid.columns.max() + .5, grid.index.max() + .5, .5))
    ax.set(xlabel=STATE_RANK.replace('largest first', 'largest first; states with exact weight $\\geq 10^{-12}$'), ylabel='After round')
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax.set_title(plots.system_title(study, system), fontsize=plots.TITLE_SIZE)
    fig.colorbar(image, ax=ax, label="log$_{10}$ share of the state's\nexact weight still missing", shrink=.9)
    description = (f'{plots.system_title(study, system)}, {group["title"]}: per UCSF state (a column, ranked by its exact weight, the states with an exact '
                   f'weight of at least {floor:g}) and round (a row), the share of the state\'s exact weight on determinants outside the space '
                   'diagonalized after the round (colour, log10; 1: nothing of the state diagonalized yet), from the arithmetic mean over all the seeds '
                   f'({int(running.iloc[0])}) of the missing weight, a seed that has ended keeping the space of its last round; white: less than '
                   f'{floor:g} missing. The SDs over the seeds are not drawn: they are in {csv_file("setting_diagnostics_states_by_round")} (per run). '
                   f'Seeds still running: {running_text(running)}. {rounds_without_an_export_text(by_round)}').rstrip()
    return emit(fig, output, f'diagnostics/{group["name"]}_remaining_exact_weight_heat_map_{slug(system)}', description, rows,
                notes=notes, replicates=replicates, result=False)


def setting_round_scores(study: Study, output: Path, group: Mapping[str, Any], system: str, run_ids: set, rows: pd.DataFrame,
                         notes: tuple[str, ...], replicates: tuple[str, ...]) -> Made | None:
    """The older reports' round scores for one setting: per adaptive round, the mean (solid) and median (dashed) over the states of each round
    score, the figure mean over the seeds with one-SD bars; D_res as its square root, in Ha (the admission threshold is stated on it)."""
    statistics = read(output, 'round_score_statistics')
    statistics = statistics[statistics.run.isin(run_ids)] if len(statistics) else statistics
    if statistics.empty:
        return None
    statistics = statistics.copy()
    rooted = statistics.score == 'admission_support_residual_norm'
    statistics.loc[rooted, ['mean', 'median']] = np.sqrt(statistics.loc[rooted, ['mean', 'median']].clip(lower=0))
    scores = [c for c in ROUND_SCORE_TEXT if c in set(statistics.score)]
    names = {'score': ('Exact PT allocation score', 'Ha'), 'admission_support_residual_norm': (r'$\sqrt{D_\mathrm{res}}$', 'Ha'),
             'admission_two_state_energy_lowering': (r'$D_\mathrm{2state}$', 'Ha')}
    fig, axes = plots.grid(1, len(scores), panel=(4.4, 3.6))
    for ax, score in zip(axes[0], scores):
        cell = statistics[statistics.score == score]
        for column, ls, marker in (('mean', '-', 'o'), ('median', '--', 's')):
            mean_line(ax, cell, 'round', column, color='#1F51FF', ls=ls, marker=marker, markersize=3.5, hollow=column == 'median')
        if score == 'admission_support_residual_norm' and 'admission_threshold' in group['held']:
            plots.reference_line(ax, float(np.sqrt(group['held']['admission_threshold'])), 'admission threshold', vertical=False)
        short, unit = names[score]
        ax.set(yscale='log', xlabel='Adaptive round', ylabel=f'{short} ({unit})')
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
        ax.set_title(f'{plots.system_title(study, system)}: {short}', fontsize=plots.TITLE_SIZE * .8)
    axes[0, 0].plot([], [], ls='-', marker='o', color='gray', label='mean over the states of the round')
    axes[0, 0].plot([], [], ls='--', marker='s', mfc='none', color='gray', label='median over the states of the round')
    plots.legend_below(fig, axes, columns=2)
    description = (f'{plots.system_title(study, system)}, {group["title"]}: the round scores per adaptive round, the mean (solid) and the median (dashed) '
                   'over the states of the round: ' + '; '.join(ROUND_SCORE_TEXT[s][1] for s in scores) + '. D_res is drawn as its square root (Ha): '
                   'the median exactly, the mean as the square root of the mean D_res; the admission threshold on it is the dotted line. '
                   + (f'A median of {SCORE_SHORT["admission_support_residual_norm"][0]} at or below 1e-8 Ha (D_res at or below 1e-16 Ha$^2$) is a numerical '
                      'zero: more than half the round\'s candidates are symmetry-forbidden couplings. ' if (statistics.loc[rooted, 'median'] <= 1e-8).any() else '')
                   + f'{seeds_mean_text().capitalize()}; a seed stops after its own last round, so a later round is a mean over the seeds still running. '
                   f'Per run and round: {csv_file("round_score_statistics")}.')
    return emit(fig, output, f'diagnostics/{group["name"]}_round_scores_{slug(system)}', description, rows, notes=notes, replicates=replicates,
                result=False)


def setting_score_distribution(study: Study, output: Path, group: Mapping[str, Any], system: str, run_ids: set, rows: pd.DataFrame,
                               notes: tuple[str, ...], replicates: tuple[str, ...]) -> Made | None:
    """The older reports' round-score distribution for one setting: per round score, the fraction of the round's rows (states, pooled over the
    seeds) in each quarter decade, a line per round; D_res as its square root (Ha)."""
    histogram = read(output, 'setting_diagnostics_score_histogram')
    histogram = histogram[(histogram.setting == group['name']) & histogram.run.isin(run_ids)] if len(histogram) else histogram
    if histogram.empty:
        return None
    scores = [c for c in ROUND_SCORE_TEXT if c in set(histogram.score)]
    names = {'score': ('Exact PT allocation score', 'Ha'), 'admission_support_residual_norm': (r'$\sqrt{D_\mathrm{res}}$', 'Ha'),
             'admission_two_state_energy_lowering': (r'$D_\mathrm{2state}$', 'Ha')}
    last = int(histogram['round'].max())
    fig, axes = plots.grid(1, len(scores), panel=(4.4, 3.6))
    hidden = {}
    for ax, score in zip(axes[0], scores):
        cell, factor = histogram[histogram.score == score], .5 if score == 'admission_support_residual_norm' else 1.0
        for r, rounds in cell.groupby('round'):
            pooled = rounds.groupby(['log10_low', 'log10_high'])['count'].sum().reset_index()
            total = pooled['count'].sum()
            binned = np.zeros(len(SCORE_BIN_EDGES) - 1)
            np.add.at(binned, np.rint((pooled.log10_low.to_numpy() - SCORE_BIN_EDGES[0]) / np.diff(SCORE_BIN_EDGES[:2])).astype(int), pooled['count'])
            first = int(np.searchsorted(SCORE_BIN_EDGES, DISPLAY_FLOOR_LOG10 - 1e-9))
            hidden[(score, int(r))] = binned[:first].sum() / total
            shown = np.flatnonzero(binned[first:]) + first
            color = colormaps['plasma'](.85 * (int(r) - 1) / max(last - 1, 1))
            if len(shown):
                ax.stairs(binned[shown[0]:shown[-1] + 1] / total, 10 ** (factor * SCORE_BIN_EDGES[shown[0]:shown[-1] + 2]), color=color, label=f'Round {int(r)}')
        if score == 'admission_support_residual_norm' and 'admission_threshold' in group['held']:
            plots.reference_line(ax, float(np.sqrt(group['held']['admission_threshold'])), 'admission threshold', vertical=True)
        short, unit = names[score]
        ax.set(xscale='log', xlabel=f'{short} ({unit})', ylabel='Fraction of the round\'s states')
        ax.set_title(plots.system_title(study, system), fontsize=plots.TITLE_SIZE * .8)
    plots.legend_below(fig, axes, columns=min(last, 6))
    counted = '; '.join(f'{names[s][0]} round {r}: {share_text(v)}' for (s, r), v in hidden.items() if v)
    description = (f'{plots.system_title(study, system)}, {group["title"]}: the distribution of each round score over the states of each adaptive round '
                   '(the rows of every seed pooled; bins of a quarter decade; a line per round, early rounds dark): '
                   + '; '.join(ROUND_SCORE_TEXT[s][1] for s in scores) + '. D_res as its square root (Ha); the dotted line: the admission threshold on it. '
                   f'Scores at or below 1e-16 (numerical zeros) are not drawn' + (f': {counted}' if counted else '') + '. '
                   f'Counts per run and round: {csv_file("setting_diagnostics_score_histogram")}.')
    return emit(fig, output, f'diagnostics/{group["name"]}_round_score_distribution_{slug(system)}', description, rows, notes=notes,
                replicates=replicates, result=False)


def setting_sector_rounds(study: Study, output: Path, group: Mapping[str, Any], system: str, run_ids: set, rows: pd.DataFrame,
                          notes: tuple[str, ...], replicates: tuple[str, ...]) -> list[Made]:
    """The older reports' sector figures for one setting: per adaptive round and lead seniority, the shots drawn and the new determinants,
    the arithmetic mean over the seeds with one-SD bars; one figure per quantity."""
    sectors = read(output, 'sector_shots')
    sectors = sectors[sectors.run.isin(run_ids)] if len(sectors) else sectors
    if sectors.empty:
        return []
    seniorities = sorted(sectors.lead_sen.dropna().unique())
    made = []
    for column, ylabel, what in (('shots_round', SHOTS_IN_THE_ROUND, 'shots drawn'), ('new_dets_round', 'New determinants in the round', 'new determinants added to the bag')):
        fig, axes = plots.grid(1, 1, panel=(6.0, 4.2))
        ax = axes[0, 0]
        for sen, g in sectors.groupby('lead_sen'):
            mean = g.groupby('round')[column].agg(['mean', 'std'])
            color = seniority_color(sen, seniorities)
            ax.plot(mean.index, mean['mean'], color=color, marker='o', markersize=3.5, label=f'Seniority {int(sen)}')
            plots.error_bars(ax, mean.index, mean['mean'], yerr=mean['std'].fillna(0), color=color)
        ax.set_yscale('symlog', linthresh=1)
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
        ax.set(xlabel='Adaptive round', ylabel=ylabel)
        ax.set_title(plots.system_title(study, system), fontsize=plots.TITLE_SIZE)
        plots.legend_below(fig, axes, columns=min(len(seniorities), 4))
        made.append(emit(fig, output, f'diagnostics/{group["name"]}_sector_{column}_{slug(system)}',
                         f'{plots.system_title(study, system)}, {group["title"]}: per adaptive round and lead seniority sector, the {what}, the arithmetic mean '
                         'over the seeds with one-SD error bars (a seed that stopped earlier is not in the later rounds); symmetric log scale, linear below 1, so '
                         f'a zero is drawn at zero. Per run, round and sector: {csv_file("sector_shots")}.', rows, notes=notes, replicates=replicates, result=False))
    return made


def setting_error_vs_funded(study: Study, output: Path, group: Mapping[str, Any], system: str, run_ids: set, rows: pd.DataFrame,
                            notes: tuple[str, ...], replicates: tuple[str, ...]) -> Made | None:
    """The older reports' error against the funded UCSF states for one setting: per round, the error of the round's intermediate solve (the
    figure mean over the seeds) against the mean number of states funded so far; the final reported error as a star; the spin in the caption."""
    metrics, runs_table, links = read(output, 'round_metrics'), read(output, 'round_runs'), read(output, 'round_run_links')
    metrics = metrics[metrics.run.isin(run_ids)] if len(metrics) else metrics
    if metrics.empty or 'E0' not in metrics:
        return None
    metrics = metrics.merge(runs_table[['run', 'E_ref']], on='run', how='left').assign(round_error=lambda f: (f.E0 - f.E_ref).abs())
    fig, axes = plots.grid(1, 1, panel=(6.4, 4.6))
    ax, color = axes[0, 0], '#1F51FF'
    mean = metrics.groupby('round').agg(funded=('n_funded_cumulative', 'mean'), funded_sd=('n_funded_cumulative', 'std')).join(
        figure_means(metrics, 'round', 'round_error').set_index('round'))
    ax.plot(mean.funded, mean.error_mean, color=color, marker='o', markersize=4, label='Error of the round\'s solve (before the rotation)')
    plots.error_bars(ax, mean.funded, mean.error_mean, ylow=mean.error_low, yhigh=mean.error_high, xerr=mean.funded_sd.fillna(0), color=color)
    final = links[links.run.isin(run_ids)].final_error.dropna() if len(links) else pd.Series(dtype=float)
    if len(final):
        end = stats.figure_error_mean(final.to_numpy(float))
        ax.plot([mean.funded.iloc[-1]], [end['error_mean']], ls='', marker='*', mfc='none', color=color, markersize=9, label='Final reported error (after the rotation)')
        plots.error_bars(ax, [mean.funded.iloc[-1]], [end['error_mean']], ylow=[end['error_low']], yhigh=[end['error_high']], color=color)
    plots.loglog(ax, 'UCSF states funded so far (mean over the seeds)', ERROR, chem=study.chem_acc_ha)
    listed = read(output, 'setting_diagnostics_runs')
    listed = listed[listed.run.isin(run_ids)].states.mean() if len(listed) else np.nan
    if np.isfinite(listed):
        plots.reference_line(ax, float(listed), f'UCSF states the runs list ({listed:,.0f})', vertical=True)
    ax.set_title(plots.system_title(study, system), fontsize=plots.TITLE_SIZE)
    plots.legend_below(fig, axes, columns=1)
    spin = study.systems[system].spin
    target = spin * (spin + 1)          # S(S+1), as sqdlab.diagnose reads the system's spin
    s2 = pd.to_numeric(rows['S2_after'], errors='coerce') if 'S2_after' in rows else pd.Series(dtype=float)
    in_target = int((s2 - target).abs().le(1e-3).sum())
    description = (f'{plots.system_title(study, system)}, {group["title"]}: per adaptive round, the error of the round\'s intermediate diagonalization '
                   f'({stats.figure_error_mean_text()} over the seeds, one-SD error bars) against the arithmetic mean over the seeds of the UCSF states funded so '
                   'far (one-SD bars); open star: the final reported error after the orbital rotation (the same mean); vertical line: the UCSF states the runs '
                   f'list. Spin: {in_target} of {len(s2.dropna())} seeds report <S^2> within 1e-3 of the target after the rotation (the older reports\' spin '
                   'figure, one cell for one setting).')
    return emit(fig, output, f'diagnostics/{group["name"]}_error_vs_funded_ucsf_states_{slug(system)}', description, rows, notes=notes,
                replicates=replicates)


def rounds_decided_during_the_run_setting_diagnostics(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """``[[rounds_decided_during_the_run.setting_diagnostics]]`` (owner, 2026-11-25: "a set of diagnostic plots for these runs as well, like the
    previous sqdlab runs"): for each declared setting and system, the older reports' diagnostics of its runs (round scores and their
    distribution, sector shots and new determinants per round, the error against the funded states with the spin in its caption) as means over
    its seeds, the shots per UCSF state and, with ``remaining_exact_weight``, the remaining exact weight per state; then the FCI and DMRG
    seniority weights, as the older reports draw them (they do not depend on the runs). The older figures keyed by R or by the budget N have no
    such key here: a run of these rounds ends by a threshold."""
    groups = setting_diagnostics.groups(study)
    states_all = read(output, 'setting_diagnostics_states') if groups else pd.DataFrame()
    if states_all.empty:
        return []
    checks_all, links = read(output, 'setting_diagnostics_runs'), read(output, 'round_run_links')
    by_round_all = read(output, 'setting_diagnostics_states_by_round')
    made = []
    for group in groups:
        states, checks = states_all[states_all.setting == group['name']], checks_all[checks_all.setting == group['name']]
        records = links[links.run.isin(set(checks.run))][['jsonl', 'line', 'run']]
        rows = data.merge(records, on=['jsonl', 'line'], how='inner')
        for system in [s for s in study.systems if s in set(states.system.astype(str))]:
            mine = checks[checks.system.astype(str) == system]
            run_ids, here = set(mine.run), rows[rows.system.astype(str) == system]
            notes = (f'Setting: {group["title"]}', CONFIGURATION_STOP_NOTE)
            replicates = (f'Seeds: {mine.seed.nunique()}',)
            ranked = ranked_states(states[states.system.astype(str) == system])
            made.append(setting_shots_per_state(study, output, group, system, ranked, here, notes, replicates))
            if group.get('remaining_exact_weight', False):
                made.append(setting_remaining_weight(study, output, group, system, ranked, here, notes, replicates, mine))
            if group.get('remaining_exact_weight_per_round') and len(by_round_all):
                by_round = by_round_all[(by_round_all.setting == group['name']) & (by_round_all.system.astype(str) == system)]
                draw = (setting_remaining_weight_by_round_heat_map if group['remaining_exact_weight_per_round'] == 'heat_map'
                        else setting_remaining_weight_by_round)
                made.append(draw(study, output, group, system, ranked, by_round, here, notes, replicates))
            for draw in (setting_round_scores, setting_score_distribution, setting_error_vs_funded):
                figure = draw(study, output, group, system, run_ids, here, notes, replicates)
                if figure is not None:
                    made.append(figure)
            made += setting_sector_rounds(study, output, group, system, run_ids, here, notes, replicates)
    return [*made, *seniority_weights(study, output, {})]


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
        # a study of runs whose rounds and shots are decided during the run: its benchmark and diagnostics figures would hold only the stored
        # references at a definite N and R (the fixed-N headline, UCJ-SQD); they are drawn inside its own figures instead (plan
        # docs/unsolved/plan_2026-11-20_analysis_of_the_factorial_grid_of_the_new_loop.md, section 6)
        references_only = () if decided.is_a_study_of_these_runs(study) else (*benchmark(study, data, output), *diagnostics(study, output))
        made = [*references_only, *ablations(study, data, output), *comparisons(study, data, output),
                *rounds_decided_during_the_run(study, data, output), *rounds_decided_during_the_run_trajectories(study, data, output),
                *rounds_decided_during_the_run_smallest_and_largest_b(study, data, output),
                *rounds_decided_during_the_run_decisions(study, data, output),
                *rounds_decided_during_the_run_factor_decisions(study, data, output), *rounds_decided_during_the_run_factor_bars(study, data, output),
                *rounds_decided_during_the_run_scorer_ratios(study, data, output),
                *rounds_decided_during_the_run_policy_decisions(study, data, output),
                *rounds_decided_during_the_run_configurations(study, data, output), *rounds_decided_during_the_run_supporting_measures(study, data, output),
                *rounds_decided_during_the_run_surfaces(study, data, output), *rounds_decided_during_the_run_setting_diagnostics(study, data, output),
                *rounds_decided_during_the_run_benchmark_after_every_round(study, data, output)]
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
