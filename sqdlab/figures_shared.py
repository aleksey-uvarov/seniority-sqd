"""What every figure family uses: :class:`Made` and :func:`emit`, the axis labels, the curve, legend and dimension-line helpers and the
means over replicates. ``figures.run`` sets the module state (``_STUDY``, ``_SPIN_TARGETED``, ``_SECTOR_KINDS``, ``_REPORT_PREFIX``) for one call.
"""
from __future__ import annotations
from collections.abc import Callable, Mapping
import itertools
import re
import textwrap
from pathlib import Path
from typing import Any, NamedTuple
import numpy as np
import pandas as pd
from matplotlib.axes import Axes
from matplotlib.colors import Colormap
from matplotlib.figure import Figure
from matplotlib.legend import Legend
from matplotlib.text import Text
from matplotlib.ticker import MaxNLocator
from matplotlib.transforms import blended_transform_factory
from matplotlib.typing import ColorType
from numpy.typing import ArrayLike
from . import plots
from . import spin_tags
from . import stats
from .analysis import main_subset, sector_kinds, shots_label, summarize_cells
from .benchmark import CURVE, UCJ_SOLVE_COLUMNS, UCJ_SOLVE_SETTINGS, ucj_role, with_ucj_solve_settings
from .config import Study
from . import rounds_decided_during_the_run as decided
from .seniority import dimension_lines as sector_dimension_lines
from .store import read

SHOTS = 'Total shots of the run (N)'      # a run at a declared budget N: its total over the rounds
# which shots a shots axis of the new loop counts: a run's total, those drawn up to and including a round, or a round's own
SHOTS_OF_THE_RUN = 'Total shots of the run'
SHOTS_UP_TO_THE_ROUND = 'Shots drawn up to and including the round'
DIMENSION_OF_THE_ROUND = 'CI dimension after the round'
SHOTS_IN_THE_ROUND = 'Shots drawn in the round'
ERROR = 'Absolute energy error (Ha)'
DIMENSION = 'CI dimension'      # supervisor's draft, 2026-12-15 (was 'Subspace dimension')
RUNTIME = 'Wall time per calculation (s)'
RUNTIME_CAVEAT = ('Wall times are subprocess times as recorded; the load of the machine at the time (other sweep drivers, memory pressure) '
                  'is not recorded, so compare levels measured together rather than read them as an absolute cost.')
# one per seniority set (cycled) when the figure does not colour by set; the Hilbert space is black
DIMENSION_COLORS = ('#cc79a7', '#8c564b', '#17becf', '#7f7f7f')
HCI_MARKERS = plots.HCI_MARKERS      # one per HCI curve of a figure; the star is the energy after the rotation's alone (owner, 2026-11-27)
LEGEND_INSIDE_FOLDERS = ('benchmark', 'ablations', 'hyperparameter_tuning')      # the figures whose legend goes inside a panel when a place is free
COMPLETED_HCI_COLOR = '#7B2CBF'      # owner, 2026-12-11: the HCI curves spin completed every iteration in purple
# owner, 2026-12-11 ([benchmark.figures] dimension_hci_legend_lower_left_others_upper_right): two legends versus dimension
HCI_LOWER_LEFT_OTHERS_UPPER_RIGHT: plots.CornerGroups = (('upper right', lambda label: not label.startswith('HCI')),
                                                         ('lower left', lambda label: label.startswith('HCI')))
ABLATION_X_LABEL_SCALE = 1.05       # owner, 2026-12-09: the ablation-of-the-method figures' x-axis label 5 % larger
ABLATION_REFERENCE_SCALE = 1.1       # and their reference-line names (Chemical accuracy, FCI dimension) 10 % larger
CAPTION_TICK_SCALE = 1.3      # owner, 2026-12-10: tick numbers of the stopping-point and scorer figures 30 % larger (a figure's caption_text_revision)
CAPTION_REFERENCE_NAME_SHARE = .8      # the chemical-accuracy and FCI-dimension names at most this share of the legends (owner, 2026-12-12)
FCI_DIMENSION = 'FCI dimension'      # the name of the line of the Hilbert space's dimension
CAPTION_CHEMICAL_ACCURACY_SCALE = 1.14      # the names of the chemical-accuracy and FCI-dimension lines at least 14 % larger (1.2, then 5 % smaller); larger while they stand clear
ABLATION_TEXT_SCALE = 1.15      # owner, 2026-12-10: then both axis titles, reference names and panel titles 15 % larger, legends about 20 %
SUBSET_KEYS: list[str] = [*CURVE, 'shots']
HATCHES: tuple[str | None, ...] = (None, '//', 'xx', '..')
AXES = {'shots': SHOTS, 'error_mean': ERROR, 'mean_dim': DIMENSION}      # axis labels of the cost-axis views


class Made(NamedTuple):
    """A figure written: ``<family>/<name>``, its description (the first sentence is the short caption), and the rows and selection its
    caption describes (rows None: no data to describe)."""
    name: str
    description: str
    data: pd.DataFrame | None = None
    selection: str = ''
    result: bool = True        # whether the caption summarizes the rows' errors (Provenance.result_text); not for runtimes
    conditions: tuple[str, ...] = ()        # the box's lines, when the study puts them in the caption (fixed_conditions_in_caption)
    replicates: tuple[str, ...] = ()        # the exact replicate (seed) counts, in the box and the caption


FIXED_COLUMNS = ('csf_space', 'ucsf_space', 'senset', 'angles', 'theta_ref', 'orbene', 'pp_rot', 'window', 'beta', 'exploration', 'adaptation',
                 'rounds', 'round1_budget_share', 'initial_sectors', 'sector_expansions', 'sector_step', 'round1_share')
# Module state that figures.run sets for one call and emit reads; tests patch it.
_STUDY: list[Study] = []      # the study being drawn: emit puts its fixed conditions on every figure
_SPIN_TARGETED: dict[str, bool] = {}      # experiment -> whether its solves were spin-targeted (main.py targets the singlet only)
_SECTOR_KINDS: dict[str, frozenset[str]] = {}      # experiment -> fixed and/or expanding sectors (analysis.sector_kind_by_condition)
_REPORT_PREFIX: list[str] = []      # the prefix of the report's own files, its csv/ among them (plots.report_prefix)
# Settings a row without a value does not make vary: such a row is not a QSENSE run (UCJ-SQD, HCI), so the setting can still be fixed
NOT_APPLICABLE_WHEN_MISSING = ('angles',)
# the bandit's knobs, unused by a run whose rounds and shots are decided during the run (main.py requires exploration 0, adaptation 1)
NOT_USED_BY_RUNS_DECIDED_DURING_THE_RUN = ('exploration', 'adaptation')


def drawn(study: Study, figure: str) -> bool:
    """Whether the study draws ``figure``, a switch of ``config.FIGURES_A_STUDY_MAY_LEAVE_OUT`` (drawn unless set false)."""
    return study.sections.get('benchmark', {}).get('figures', {}).get(figure, True)


def inset_variants(study: Study) -> tuple[bool, ...]:
    """The variants of a figure drawn with and without an inset: both, or only the ``_no_inset`` one (``inset_variants = false``)."""
    return (True, False) if drawn(study, 'inset_variants') else (False,)


def _fixed_value(column: str, value: Any) -> str:
    """A held-fixed value as box text; the initial sectors as a set (``{0, 2}``)."""
    if column == 'initial_sectors':      # '0-2' or, read back from a CSV, 0.0
        return '{' + plots.level_label(value).replace('-', ', ') + '}'
    return plots.level_label(value, column)


def fixed_conditions_lines(study: Study | None, data: pd.DataFrame | None) -> list[str]:
    """What a figure holds fixed: the study's declared lines, then each setting with one value in the rows, or one value per system.
    A setting that varies inside a system is drawn (an axis, a curve, a panel), not listed."""
    lines = list(study.fixed_conditions) if study is not None else []
    if data is None or not len(data) or 'system' not in data:
        return lines
    decided_during_the_run = 'rounds_policy' in data and data['rounds_policy'].notna().all()
    for column in FIXED_COLUMNS:
        if column not in data or data[column].dropna().empty or (column == 'round1_share' and set(data[column].dropna()) == {'none'}):
            continue          # a study without sector growth says nothing of it
        if decided_during_the_run and column in NOT_USED_BY_RUNS_DECIDED_DURING_THE_RUN:
            continue
        per_system = _values_per_system(data, column)
        if any(len(v) > 1 for v in per_system.values()):           # varies (or is unset somewhere) inside a system: drawn, not fixed
            describe = VARYING_SETTING_LINES.get(column)
            lines += describe(data, per_system) if describe else []
        else:
            lines.append(_held_fixed_line(study, column, per_system))
    return lines + _spin_targeting_lines(data) + _budget_lines(data)


def _values_per_system(data: pd.DataFrame, column: str) -> dict[str, list[Any]]:
    """System -> the distinct values of ``column`` in its rows; systems with no value at all are left out."""
    # unset counts as a value: a setting present on some rows only (a growth arm against no growth) is not held fixed
    per_system = {str(system): list(pd.unique(g[column].dropna() if column in NOT_APPLICABLE_WHEN_MISSING else g[column]))
                  for system, g in data.groupby('system')}
    per_system = {k: v for k, v in per_system.items() if v}
    return {k: v for k, v in per_system.items() if not (len(v) == 1 and pd.isna(v[0]))}


def _held_fixed_line(study: Study | None, column: str, per_system: Mapping[str, list[Any]]) -> str:
    """The box line of a setting with one value per system: ``title: value``, or each system's value when they differ."""
    values = {k: _fixed_value(column, v[0]) for k, v in per_system.items()}
    title = FIXED_TITLES.get(column, plots.knob_title(column))
    if len(set(values.values())) == 1:
        return f'{title}: {next(iter(values.values()))}'
    return f'{title}: ' + '; '.join(f'{plots.system_title(study, system) if study is not None and system in study.systems else system} '
                                    f'{value}' for system, value in values.items())


def _unnamed_angles_lines(data: pd.DataFrame, per_system: Mapping[str, list[Any]]) -> list[str]:
    """The angle source the legends leave unnamed, when the curves use it beside others."""
    if plots.UNNAMED_ANGLES not in {a for v in per_system.values() for a in v}:
        return []
    return [f'{plots.knob_title("angles")}: {plots.level_label(plots.UNNAMED_ANGLES, "angles")} unless a legend entry names another source']


def _round1_budget_share_lines(data: pd.DataFrame, per_system: Mapping[str, list[Any]]) -> list[str]:
    """The share of the budget in round 1: the even split, or its values per number of rounds when the arms differ in it."""
    rows = data[['rounds', 'round1_budget_share']].dropna().drop_duplicates()
    if all(abs(float(a) - 1 / float(r)) < 1e-3 for a, r in zip(rows.round1_budget_share, rows.rounds)):
        return ['share of the budget in round 1: even split (1/R)']
    per_r = '; '.join(f'R = {int(r)}: ' + ', '.join(f'{v:.3g}' for v in sorted(g.round1_budget_share)) for r, g in rows.groupby('rounds'))
    return [f'share of the budget in round 1 ({per_r})']


# what the box says of a setting that varies inside a system; a setting not listed is drawn and says nothing
VARYING_SETTING_LINES: dict[str, Callable[[pd.DataFrame, Mapping[str, list[Any]]], list[str]]] = {
    'angles': _unnamed_angles_lines, 'round1_budget_share': _round1_budget_share_lines}
# the box's title of a setting whose knob title it does not use
FIXED_TITLES = {'theta_ref': r'$\psi_\mathrm{ref}$ seniority', 'round1_budget_share': 'share of the budget in round 1'}


def _spin_targeting_lines(data: pd.DataFrame) -> list[str]:
    """Spin targeting, once for the figure when every QSENSE curve has it (UCJ-SQD and HCI rows carry no angle source)."""
    qsense = data[data['angles'].notna()] if 'angles' in data else data.iloc[0:0]
    if len(qsense) and 'condition' in qsense and qsense['condition'].map(_SPIN_TARGETED).eq(True).all():
        return ['spin-targeted solves: singlet (S = 0)']
    return []


def _budget_lines(data: pd.DataFrame) -> list[str]:
    """The range of the declared budgets N; a run that ends at a threshold has none (its shots are its cell's median)."""
    given = data[data['rounds_policy'].isna()] if 'rounds_policy' in data else data
    shots = sorted(given.shots.dropna().unique()) if 'shots' in given else []
    return [f'shots: {shots_label(shots[0])} to {shots_label(shots[-1])}'] if len(shots) > 1 else []


def emit(fig: Figure, output: Path, name: str, description: str, data: pd.DataFrame | None = None, selection: str = '', view: str = '',
         result: bool = True, notes: tuple[str, ...] = (), replicates: tuple[str, ...] = (), box: bool = True,
         replaced: Mapping[str, str] | None = None, plain_titles: bool = False) -> Made:
    """Save ``figures/<name>`` (``<family>/<figure>``, given the report prefix, the data's tokens and ``view``) with its box; return its record.
    ``notes``: box lines after the fixed conditions; ``replicates``: exact counts the legend does not carry; ``box`` False: the box lines go
    to the caption; ``replaced``: a study line starting with a key becomes its value; ``plain_titles``: the panel titles keep the system
    name alone, without the sector kinds (owner, 2026-11-26)."""
    study = _STUDY[-1] if _STUDY else None
    kinds = sector_kinds(data, _SECTOR_KINDS) if data is not None else set()
    name = plots.prefixed(plots.tagged(name, data) + view, plots.name_prefix(study, kinds) if study is not None else '')
    if study is not None and not plain_titles:
        plots.mark_sector_kinds(fig, study, kinds)
    fixed = [next((new for start, new in (replaced or {}).items() if line.startswith(start)), line) for line in fixed_conditions_lines(study, data)]
    if study is not None and decided.admission_named_by_its_symbol(study) and mentions(fig, fixed + list(notes), '\\epsilon_2'):
        fixed.append(decided.ADMISSION_DEFINITION)          # the admission symbol is defined once in every box that uses it
    if not any(line.startswith('PT:') for line in [*fixed, *notes]) and any(re.search(r'\bPT\b', text.get_text()) for text in fig.findobj(Text)):
        fixed.append(plots.SHORT_SCORER_NOTE)          # "PT" is named without "exact" and defined once in every box that uses it (owner, 2026-12-06)
    moved =getattr(fig, 'shared_legend_parts', [])
    counts = (*replicates, *count_lines(moved))
    lines = [*fixed, *notes, *shared_lines(moved, fixed), *spin_tags.detail_lines(fig)]
    compact_legend = study is not None and study.fixed_conditions_in_caption and name.split('/')[0] in ('benchmark', 'ablations')
    caption_legends = study.sections.get('benchmark', {}).get('figures', {}).get('caption_legends', {}) if study is not None else {}
    two_legends = (study is not None and name.split('/')[0] == 'benchmark' and '_vs_dimension' in name and
                   study.sections.get('benchmark', {}).get('figures', {}).get('dimension_hci_legend_lower_left_others_upper_right', False))
    corner_groups = HCI_LOWER_LEFT_OTHERS_UPPER_RIGHT if two_legends else None
    if compact_legend:
        from . import figure_legends
        by_shell = name.split('/')[0] == 'benchmark' and '_vs_dimension' in name and caption_legends.get('dimension_hci_seed_named_by_its_shell', False)
        arm_names = 'ablation_of_the_method' in name and caption_legends.get('ablation_of_the_method_arm_names', False)
        lines.extend(figure_legends.compact(fig, hci_seed_named_by_shell=by_shell, ablation_arm_names=arm_names))
    conditions: tuple[str, ...] = ()
    if not box or (study is not None and study.fixed_conditions_in_caption):        # the counts are in the caption already
        conditions = tuple(lines)
    else:
        plots.fixed_box(fig, [*lines, *counts])
    text_scale = (enlarge_hyperparameter_text(fig) if study is not None and study.fixed_conditions_in_caption
                  and name.split('/')[0] == 'hyperparameter_tuning' else 1.0)
    revised = text_scale > 1.0 and getattr(fig, 'caption_text_revision', False)
    if revised:          # the ticks grow before the legend and the reference names are placed: they move the axes
        larger_ticks(fig)
    larger_text = compact_legend and bool(caption_legends.get('ablation_of_the_method_larger_text')) and 'ablation_of_the_method' in name
    # a study's own extra scale of every text of these figures, tick labels included (owner, 2026-12-10: [2Fe-2S] "even bigger everything")
    extra = caption_legends.get('ablation_of_the_method_text_scale', 1.0) if larger_text else 1.0
    if larger_text:          # the axis titles grow before the legend is fitted: the legend's largest size follows the axis labels
        for ax in fig.axes:
            ax.xaxis.label.set_fontsize(ax.xaxis.label.get_fontsize() * ABLATION_X_LABEL_SCALE * ABLATION_TEXT_SCALE * extra)
            ax.yaxis.label.set_fontsize(ax.yaxis.label.get_fontsize() * ABLATION_TEXT_SCALE * extra)
            ax.title.set_fontsize(ax.title.get_fontsize() * ABLATION_TEXT_SCALE * extra)
            for axis, which in itertools.product(('x', 'y'), ('major', 'minor')):
                ticks = getattr(ax, f'{axis}axis').get_major_ticks() if which == 'major' else getattr(ax, f'{axis}axis').get_minor_ticks()
                if extra != 1.0 and ticks:
                    ax.tick_params(axis=axis, which=which, labelsize=ticks[0].label1.get_fontsize() * extra)
    # a study's text scale of its caption benchmark figures, per view: axis titles, panel titles, reference names (owner, 2026-12-10)
    view = ('dimension' if '_vs_dimension' in name else 'shots' if '_vs_shots' in name else None) if name.split('/')[0] == 'benchmark' else None
    benchmark_scale = caption_legends.get('benchmark_text_scale', {}).get(view, 1.0) if compact_legend and view else 1.0
    if benchmark_scale != 1.0:          # before the legend is fitted: the legend's largest size follows the axis labels
        for ax in fig.axes:
            for text in (ax.xaxis.label, ax.yaxis.label, ax.title):
                text.set_fontsize(text.get_fontsize() * benchmark_scale)
    if compact_legend:
        options = caption_legends if name.split('/')[0] == 'benchmark' else {}
        if name.split('/')[0] == 'benchmark' and '_vs_shots' in name and 'shots_legend_share_of_the_axis_labels' in caption_legends:      # owner, 2026-12-12
            fig.legend_share = caption_legends['shots_legend_share_of_the_axis_labels']
        columns = options.get('dimension_columns') if '_vs_dimension' in name else None
        dimension_enlarge = '_vs_dimension' in name and options.get('dimension_enlarge', False)
        figure_legends.grouped(fig, enlarge=options.get('enlarge', False) or dimension_enlarge or larger_text,
                              column_counts=tuple(columns) if columns is not None else None, at_most_the_axis_labels=True,
                              finer_sizes=benchmark_scale != 1.0, corner_groups=corner_groups)
    elif name.split('/')[0] in LEGEND_INSIDE_FOLDERS:
        paired = getattr(fig, 'paired_scorer_comparison', False) and text_scale > 1.0
        legend_scale = text_scale * (1.1 if paired else 1.0)
        if paired:
            for legend in fig.legends:
                for text in legend.get_texts():
                    text.set_fontsize(text.get_fontsize() * 1.1)
        # paired: longer arm names (2026-12-15) take smaller sizes inside a panel rather than a legend below a taller canvas
        sizes = (tuple(np.linspace(plots.INSIDE_LEGEND_SIZES[0] * legend_scale,
                                  plots.INSIDE_LEGEND_SIZES[0] * text_scale * 1.005, 21))
                 + tuple(np.linspace(plots.INSIDE_LEGEND_SIZES[0] * text_scale, plots.INSIDE_LEGEND_SIZES[-1] * text_scale, 31)) if paired
                 else tuple(s * legend_scale for s in plots.INSIDE_LEGEND_SIZES))
        plots.legend_into_a_panel(fig, size_factors=sizes,
                                  width_fractions=(.94, .85, .75, .65, .55, .45, .35, .3, .26, .22) if paired else plots.INSIDE_LEGEND_WIDTHS,
                                  compact_spacing=paired, avoid_error_bars=paired, label_spacing=.1 if paired else None, corner_groups=corner_groups)
    reference_scale = 1.2 * 1.2 if getattr(fig, 'paired_scorer_comparison', False) and text_scale > 1.0 else text_scale
    if larger_text:
        reference_scale *= ABLATION_REFERENCE_SCALE * ABLATION_TEXT_SCALE * extra
    if compact_legend and name.split('/')[0] == 'benchmark' and '_vs_dimension' in name:      # owner, 2026-12-10: [2Fe-2S] versus dimension
        reference_scale *= caption_legends.get('dimension_reference_label_scale', 1.0)
    reference_scale *= benchmark_scale
    stopping_dimension = revised and 'stopping_points' in name and '_vs_dimension' in name      # owner, 2026-12-11: a study's own side for its name
    below = (plots.CHEMICAL_ACCURACY,) if stopping_dimension and caption_legends.get('stopping_points_dimension_chemical_accuracy_below', False) else ()
    if study is not None and study.fixed_conditions_in_caption:      # owner, 2026-12-11/12: the chemical-accuracy name as large as it stands clear, the FCI-dimension name
        base = plots.REFERENCE_SIZE * reference_scale      # at the same factor, at most CAPTION_REFERENCE_NAME_SHARE of the legends and never above the axis titles
        plots.legends_no_larger_than_the_axis_labels(fig)      # the legends' final sizes
        legends = [legend for legend in fig.findobj(Legend) if legend.get_visible()]      # also the ones added to a panel as artists
        named = ([text.get_fontsize() for legend in legends for text in legend.get_texts() if text.get_text()]
                 + [ax.yaxis.label.get_fontsize() for ax in fig.axes if ax.get_label() == '<colorbar>' and ax.yaxis.label.get_text()])      # a colour bar's title names the curves too
        titles = [ax.xaxis.label.get_fontsize() for ax in fig.axes if ax.get_visible() and ax.xaxis.label.get_text()]
        largest = min(CAPTION_REFERENCE_NAME_SHARE * min(named) if named else CAPTION_REFERENCE_NAME_SHARE * min(titles, default=base),
                      min(titles, default=base))
        cap = largest / base
        plots.largest_clean_reference_names(fig, (plots.CHEMICAL_ACCURACY, FCI_DIMENSION), (plots.CHEMICAL_ACCURACY,), fontsize=base, at_most=cap,
                                            at_least=min(CAPTION_CHEMICAL_ACCURACY_SCALE, cap), below=below)
    else:
        plots.name_reference_lines(fig, fontsize=plots.REFERENCE_SIZE * reference_scale)
    plots.legends_no_larger_than_the_axis_labels(fig)
    plots.arrows_where_curves_leave(fig)
    if study is not None and study.fixed_conditions_in_caption:      # owner, 2026-12-11: no [2Fe-2S] subtitle, N2 panels titled by the bond distance alone;
        plots.drop_system_names(fig, study)      # after the legends are fitted: the freed height must not make a legend larger
    plots.save(fig, Path(output) / 'figures' / name)
    return Made(name, description, data, selection, result, conditions, counts)


def enlarge_hyperparameter_text(fig: Figure) -> float:
    """Enlarge text without resizing a canvas or changing numerical frames; return the legend/reference font multiplier."""
    paired = getattr(fig, 'paired_scorer_comparison', False)
    scale = 1.2 * 1.1 if paired else 1.3
    texts = ([axis.label for ax in fig.axes for axis in (ax.xaxis, ax.yaxis)] if paired else fig.findobj(Text))
    if paired:
        texts += [text for legend in fig.legends for text in legend.get_texts()]
    for text in texts:
        text.set_fontsize(text.get_fontsize() * scale)
    if paired:
        for ax in fig.axes:
            ax.title.set_fontsize(ax.title.get_fontsize() * 1.2)
    # Long vertical labels in the three-row grids otherwise trigger the generic
    # overlap fitter, silently undoing part of the requested font increase.
    fig.draw_without_rendering()
    renderer = fig.canvas.get_renderer()
    wrapped = {ERROR: 'Absolute energy\nerror (Ha)', DIMENSION: 'CI\ndimension'}
    for ax in fig.axes:
        label = ax.yaxis.label
        if label.get_text() in wrapped and label.get_window_extent(renderer).height > .9 * ax.get_window_extent(renderer).height:
            label.set_text(wrapped[label.get_text()])
        label = ax.xaxis.label
        if label.get_text().startswith('Error before rotation (Ha), decreasing') and label.get_window_extent(renderer).width > .9 * ax.get_window_extent(renderer).width:
            label.set_text(label.get_text().replace(', decreasing', '\ndecreasing'))
    if any(text.get_gid() == plots.POINT_LABEL for ax in fig.axes for text in ax.texts):
        plots.place_point_labels(fig)
    return scale


def larger_ticks(fig: Figure, scale: float = CAPTION_TICK_SCALE) -> None:
    """Make the tick numbers of every axis, colour bars included, ``scale`` times as large as they are drawn now."""
    fig.draw_without_rendering()
    for ax in fig.axes:
        for axis in ('x', 'y'):
            ticks = [label for label in getattr(ax, f'{axis}axis').get_ticklabels() if label.get_text()]
            if ticks:
                ax.tick_params(axis=axis, which='both', labelsize=ticks[0].get_fontsize() * scale)


def mentions(fig: Figure, lines: list[str], token: str) -> bool:
    """Whether ``token`` occurs in ``lines`` or in any text of the figure (titles, legends, labels, names on lines)."""
    return any(token in line for line in lines) or any(token in text.get_text() for text in fig.findobj(Text))


def shared_lines(moved: list[tuple[str, str, str]], fixed: list[str]) -> list[str]:
    """The parts the legend left out as box lines: those of every curve as they are, the others after their curve's name; a round count
    the box states as R is dropped."""
    rounds_stated = any(re.search(r'\$R\$: \d', line) for line in fixed)
    grouped: dict[str, list[str]] = {}
    for curves, kind, text in moved:
        if not (kind == '# round' and rounds_stated) and kind not in plots.REPLICATE_KINDS:
            grouped.setdefault(curves, []).append(text)
    return [(f'{curves} ({", ".join(texts)})' if ': ' in curves else f'{curves}: {", ".join(texts)}') if curves else ', '.join(texts)
            for curves, texts in grouped.items()]


def count_lines(moved: list[tuple[str, str, str]]) -> list[str]:
    """The replicate and seed counts the legend gave up, one exact line per kind: the most common count, then the curves with another
    (``Replicates: 3; 5 for “UCJ-SQD”``)."""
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
        if others and len(groups[common]) == len(groups[others[0]]):          # no most common count: each with its curves
            lines.append(f'{noun}: {_counts_with_curves(groups, [common, *others])}')
        else:
            lines.append(f'{noun}: {common}' + (f'; {_counts_with_curves(groups, others)}' if others else ''))
    return lines


def _counts_with_curves(groups: Mapping[str, list[str]], counts: list[str]) -> str:
    """Each of ``counts`` with the curves that have it, quoted since legend entries hold commas: ``5 for “UCJ-SQD”; 3 for “PT”``."""
    return '; '.join(f'{count} for ' + ', '.join(f'\u201c{c}\u201d' for c in groups[count]) for count in counts)


def seed_lines(panels: list[tuple[Any, Any, str, pd.DataFrame]], column: str = 'seed', noun: str = 'Seeds') -> list[str]:
    """The exact seed (or run) count of each shot budget of a figure with a panel per system and experiment, as one box line
    (``Seeds: 1e5: 2; 1e8: 2 (N2 1.10 Å), 3 (N2 2.50 Å)``)."""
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
    """``csv/<name>.csv`` as a caption names it: with the report's prefix, which the report adds once the file is written."""
    return f'csv/{plots.prefixed(name, _REPORT_PREFIX[-1] if _REPORT_PREFIX else "")}.csv'


def filter_text(filters: Mapping[str, Any]) -> str:
    """A filter as caption text: ``key = value`` pairs joined by commas."""
    return ', '.join(f'{key} = {value}' for key, value in filters.items())


def stacked(*frames: pd.DataFrame) -> pd.DataFrame:
    """The non-empty frames one under the other (a figure's provenance is that of every curve it draws)."""
    present = [f for f in frames if f is not None and len(f)]
    return pd.concat(present, ignore_index=True, sort=False) if present else pd.DataFrame()


def systems_of(study: Study, frame: pd.DataFrame) -> list[str]:
    """The study's systems that ``frame`` has rows for, in declaration order."""
    return [s for s in study.systems if s in set(frame['system'].astype(str))] if len(frame) else []


def error_bar_note() -> str:
    """The caption sentence that says what a point and its error bars are."""
    spread = ('a factor exp(SD of the log error) either side' if stats.FIGURE_ERROR_MEAN == 'geometric' else 'plus and minus one SD of the error')
    return (f'Each point: the {stats.figure_error_mean_text()} of the error over the independent replicates and the arithmetic mean of the '
            f'dimension; error bars: one standard deviation over the replicates ({spread} on an error axis, of the dimension on a dimension '
            'axis).')


def line_styles(frame: pd.DataFrame) -> dict[Any, int]:
    """An index into ``plots.LINESTYLES`` per round count of ``frame``, ascending; panels that share it draw a count alike in each."""
    return {rounds: i for i, rounds in enumerate(sorted(frame['rounds'].dropna().unique()) if 'rounds' in frame else [])}


def admission_scorers(frame: pd.DataFrame) -> dict[str, str]:
    """Experiment (``condition``) -> its ``--sector_admission_scorer``, for the experiments of ``frame`` that admit sectors."""
    if not {'condition', 'sector_admission_scorer'} <= set(frame):
        return {}
    rows = frame[['condition', 'sector_admission_scorer']].dropna()
    return dict(zip(rows.condition, rows.sector_admission_scorer))


def curve_linestyle(rounds: Any, styles: Mapping[Any, int], admission: Mapping[str, str] | None, condition: Any) -> str:
    """The admission score's line style when the figure holds admission runs (``admission``), else the round count's (``styles``)."""
    if admission:
        return plots.admission_linestyle(admission.get(condition))
    return plots.LINESTYLES[style_index(styles, rounds) % len(plots.LINESTYLES)]


def style_index(styles: Mapping[Any, int], rounds: Any) -> int:
    """The index :func:`line_styles` gives a round count; 0 for a missing or unknown one."""
    return styles.get(None if pd.isna(rounds) else rounds, 0)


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
    """The box lines that define a headline figure's two axes, for the curves it draws: shot allocation across states, draws within a state."""
    return (((plots.UNIFORM_ALLOCATION_NOTE,) if len(uniform) else ())
            + ((plots.UNIFORM_OVER_ACTIVE_STATES_NOTE,) if uniform_active is not None and len(uniform_active) else ())
            + ((plots.DRAW_LAW_NOTE,) if len(flat) else ()))


def seniority_sets(frame: pd.DataFrame) -> list[str]:
    """The seniority sets of ``frame``'s rows, in order of appearance."""
    return list(dict.fromkeys(frame['senset'].dropna().astype(str))) if 'senset' in frame else []


def colored_sets(frame: pd.DataFrame, admission: Mapping[str, str] | None, styles: Mapping[Any, int]) -> list[str]:
    """The seniority sets that colour the curves: two or more, of one scorer at one round count, without admission line styles; else none."""
    sets = seniority_sets(frame)
    return sets if len(sets) > 1 and not admission and len(styles) <= 1 and frame['scorer'].nunique() == 1 else []


def selection_text(condition: Any, senset: Any, frame: pd.DataFrame, experiments: Mapping[str, str],
                   admission: Mapping[str, str] | None) -> str | None:
    """Which states an adaptive curve could fund, the first part of its legend entry: its experiment's label or seniority sectors, or None."""
    if admission and condition in admission:
        return experiments.get(condition, condition)
    # beside an admission curve a fixed-sector curve keeps its experiment's label
    if len(seniority_sets(frame)) > 1 and not admission:
        return f'adaptive sampling over the seniority sectors {plots.seniority_set_text(senset)}'
    return experiments.get(condition, condition) if frame['condition'].nunique() > 1 else None


def scorer_curves(ax: Axes, frame: pd.DataFrame, x: str, y: str, *, experiments: Mapping[str, str] | None = None,
                  styles: Mapping[Any, int] | None = None, headline: bool = False,
                  admission: Mapping[str, str] | None = None, colors_by_set: Mapping[str, str] | None = None,
                  curve_styles: Mapping[tuple[Any, Any], tuple[str, str]] | None = None) -> None:
    """Draw a curve per (experiment, seniority set, scorer, rounds, angle source): the scorer's colour and marker, the round count's line style.
    ``colors_by_set``, the round count under ``admission`` line styles, then ``curve_styles`` override the colour; ``headline``: PT for exact PT."""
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
    """Draw a curve per (experiment, scorer, rounds, angle source) of the variants figure: colour by experiment, marker by scorer, line style
    by rounds; under admission line styles, open markers for every round count but the smallest."""
    keys = [c for c in ('condition', 'scorer', 'rounds', 'angles') if c in frame]
    for key, g in frame.groupby(keys, dropna=False, sort=False):
        row = dict(zip(keys, key))
        label, marker = plots.allocation_label(row['scorer']), plots.scorer_style(row['scorer'])[2]
        ls = curve_linestyle(row.get('rounds'), styles, admission, row.get('condition'))
        name = experiments.get(row['condition'], row['condition']) + (' (headline)' if row['condition'] in headline else '')
        color = colors[row['condition']]
        hollow = bool(admission) and style_index(styles, row.get('rounds')) > 0
        plots.curve(ax, g[x], g[y], **plots.uncertainty(g, x, y), label=plots.curve_label(f'{name}; {label}', g), color=color, ls=ls, marker=marker,
                    hollow=hollow)


def uniform_curve(ax: Axes, frame: pd.DataFrame, x: str, y: str, *, sets: list[str] | None = None,
                  style: tuple[str, str] | None = None) -> None:
    """Draw uniform shot allocation over every state of the seniority set, a curve per set told apart by line style in the order of ``sets``.
    ``style``: colour and marker instead of the uniform scorer's (the headline figures)."""
    color, marker = style or plots.scorer_style('uniform')[1:]
    order = sets or seniority_sets(frame)
    for senset, rows in frame.groupby('senset', sort=False) if 'senset' in frame else [(None, frame)]:
        k = order.index(str(senset)) if str(senset) in order else 0
        plots.curve(ax, rows[x], rows[y], **plots.uncertainty(rows, x, y), color=color, ls=plots.LINESTYLES[k % len(plots.LINESTYLES)],
                    marker=marker, label=plots.curve_label(plots.uniform_label(rows.get('senset')), rows))


def ucj_best(output: Path, study: Study | None = None) -> pd.DataFrame:
    """The best-reps UCJ-SQD rows the benchmark figures draw: one curve per UCJ experiment, in declaration order, else the headline's."""
    ucj = read(output, 'ucj_variants')
    curves = ucj_role(ucj, 'best_by_source')
    if not len(curves):
        return ucj_role(ucj, 'headline_best')
    declared = {name: i for i, name in enumerate(study.experiments)} if study is not None else {}
    return curves.sort_values(['system', 'source', 'shots'], key=lambda c: c.map(declared) if c.name == 'source' else c,
                              kind='stable').reset_index(drop=True)


def ucj_names(best: pd.DataFrame, labels: Mapping[str, str] | None = None) -> dict[Any, str]:
    """The legend entry of each UCJ-SQD experiment (``source``): its fixed configuration or best reps; with several, its label or frame."""
    names = {}
    several = best.source.nunique() > 1
    for source, rows in best.groupby('source', sort=False):
        config = _ucj_configuration(rows)
        base = (f'{labels[source]}, {config}' if several and labels and source in labels else
                f'UCJ-SQD, {rows.frame.iloc[0]} frame, {config}' if several else f'UCJ-SQD, {config}')
        names[source] = plots.curve_label(base, rows)
    return names


def _ucj_configuration(rows: pd.DataFrame) -> str:
    """One UCJ-SQD experiment's configuration as legend text: its reps, split spins and solve settings when fixed, else the best reps."""
    rows = with_ucj_solve_settings(rows)
    fixed = (rows.reps.nunique() == 1 and (rows.split_spins.nunique() == 1 if 'split_spins' in rows else True)
             and all(rows[column].nunique() == 1 for column in UCJ_SOLVE_COLUMNS))
    if not fixed:
        return 'best reps and split spins (reps annotated)'
    return (f'reps = {int(rows.reps.iloc[0])}'
            + (f', split spins {plots.level_label(str(rows.split_spins.iloc[0]) == "True")}' if 'split_spins' in rows else '')
            + ''.join(f', {text}' for s in UCJ_SOLVE_SETTINGS if (text := s.configuration_label(rows[s.column].iloc[0]))))


def ucj_curve(ax: Axes, frame: pd.DataFrame, x: str, y: str, *, label: str, index: int = 0) -> None:
    """Draw one best-reps UCJ-SQD curve (solid; black, then ``plots.UCJ_STYLES``), the winning reps annotated when they vary."""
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
    """How the HCI points are drawn: ``[benchmark.hci] lines`` (false: markers only). The thresholds are in the legend, never on the points."""
    return {'lines': study.sections.get('benchmark', {}).get('hci', {}).get('lines', True)}


def figure_hci(output: Path) -> pd.DataFrame:
    """The HCI points the figures draw: csv/hci.csv (lowest root of any spin) and, under ``[benchmark.hci] singlet`` or
    ``spin_completion_every_iteration``, csv/hci_singlet.csv or csv/hci_completed.csv."""
    any_spin = read(output, 'hci').assign(spin='any')
    every = stacked(any_spin, read(output, 'hci_singlet').assign(spin='singlet'), read(output, 'hci_completed').assign(spin='completed'))
    return every if len(every) else any_spin          # an empty table keeps its columns


def hci_curves(ax: Axes, frame: pd.DataFrame, *, ls: str = ':', hf_color: str = plots.style.CB_PURPLE, lines: bool = True) -> None:
    """Draw an HCI curve per (seed, orbital frame, spin): colour by seed, a marker shape per curve; singlet-enforced curves dashed and hollow,
    curves spin completed every iteration dash-dotted.
    The points carry no labels: the legend entry names the range of the selection thresholds (owner, 2026-11-26). ``lines`` False: markers only."""
    if frame.empty:
        return
    frames = list(dict.fromkeys(frame['frame']))
    spin = frame['spin'] if 'spin' in frame else pd.Series('any', index=frame.index)
    both = spin.nunique() > 1
    curves = list(frame.assign(spin=spin).groupby(['seed', 'frame', 'spin'], sort=False))
    curves.sort(key=lambda item: (item[0][0] != 'hf', frames.index(item[0][1]), item[0][2]))      # HF seed first: its marker is the same in every panel
    for index, ((seed, name, kind), g) in enumerate(curves):
        color, singlet = COMPLETED_HCI_COLOR if kind == 'completed' else hf_color if seed == 'hf' else 'gray', kind == 'singlet'
        which = {'any': ', lowest root of any spin', 'singlet': ', singlet enforced', 'completed': ', spin completed every iteration'}[kind] if both else ''
        thresholds = f'$\\epsilon$ from {eps_text(g["eps"].max())} to {eps_text(g["eps"].min())}' if 'eps' in g else '$\\epsilon$ thresholds'
        plots.curve(ax, g['dim'], g['err'], label=f'HCI ({thresholds}), {seed.upper()} seed, {name} frame{which}', color=color,
                    ls={'any': ls, 'singlet': '--', 'completed': '-.'}[kind] if lines else 'none', hollow=singlet,
                    marker=HCI_MARKERS[index % len(HCI_MARKERS)], gid=plots.REFERENCE)


def point_label(ax: Axes, text: str, xy: tuple[float, float], color: ColorType | np.ndarray) -> None:
    """Writes ``text`` beside the point ``xy``, small, in ``color``, as a point label (plots.place_point_labels moves it off the points)."""
    ax.annotate(text, xy, xytext=(4, 3), textcoords='offset points', color=color, fontsize=0.7 * plots.LEGEND_SIZE, gid=plots.POINT_LABEL)


def ramp_color(ramp: Colormap, index: int, count: int) -> tuple[float, float, float, float]:
    """The colour of the ``index``-th of ``count`` levels on the darker part of a colour ramp (0.45 to 0.95)."""
    return ramp(0.45 + 0.5 * index / max(count - 1, 1))


# a per-round sector quantity: (its sector_shots column, its axis label, the caption's words for it)
SECTOR_SHOTS_DRAWN = ('shots_round', SHOTS_IN_THE_ROUND, 'shots drawn')
SECTOR_NEW_DETERMINANTS = ('new_dets_round', 'New determinants in the round', 'new determinants added to the bag')


def sector_round_axis(ax: Axes, ylabel: str) -> None:
    """Set the axes of a per-round sector panel: integer rounds, and a symmetric log y axis, linear below 1, so a zero is drawn at zero."""
    ax.set_yscale('symlog', linthresh=1)
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax.set(xlabel='Adaptive round', ylabel=ylabel)


def final_error_star(ax: Axes, x: float, final: pd.Series, color: ColorType, **line: Any) -> None:
    """Draw the figure mean of the final reported errors, Ha, as an open star at ``x`` with its one-SD bar; ``line``: more plot options."""
    end = stats.figure_error_mean(final.to_numpy(float))
    ax.plot([x], [end['error_mean']], ls='', marker='*', mfc='none', color=color, **line)
    plots.error_bars(ax, [x], [end['error_mean']], ylow=[end['error_low']], yhigh=[end['error_high']], color=color)


def hilbert_space_dimension(study: Study, system: str) -> int:
    """The number of determinants of a system's Hilbert space."""
    return int(sector_dimension_lines(study, system, [])[0][1])


def dimension_lines(ax: Axes, study: Study, system: str, frame: pd.DataFrame, *, colors: Mapping[str, str] | None = None,
                    vertical: bool = True) -> None:
    """Draw the dimension lines: the Hilbert space (black, dotted) and the full sectors of each seniority set of ``frame`` (dashed).
    ``colors``: a set's colour, else a distinct one; ``vertical`` False: horizontal lines, for the dimension on the y axis."""
    sensets = list(dict.fromkeys(frame['senset'].dropna().astype(str))) if 'senset' in frame else []
    (_, space), *sectors = sector_dimension_lines(study, system, sensets)
    hilbert = FCI_DIMENSION          # short: named on the line (plots.name_reference_lines); owner 2026-11-26, was 'Hilbert space'
    palette = itertools.cycle(DIMENSION_COLORS)
    drawn = []
    for senset, (_, value) in zip(sensets, sectors):
        if value != space:          # a set as large as the Hilbert space shares its line
            drawn.append((value, (colors or {}).get(senset) or next(palette), f'{plots.seniority_set_text([senset])} sectors'))
    plots.reference_line(ax, space, hilbert, vertical=vertical, color='black', ls=':', lw=1.3, zorder=1.5)
    for value, color, label in drawn:
        plots.reference_line(ax, value, label, vertical=vertical, color=color, ls='--', lw=1.3, alpha=.9, zorder=1.5)


def panels(study: Study, systems: list[str], *, rows: int = 1, panel: tuple[float, float] = (4.0, 3.3)) -> tuple[Figure, np.ndarray]:
    """A grid with a column per system, the first row titled by system."""
    fig, axes = plots.grid(rows, len(systems), panel=panel)
    for j, system in enumerate(systems):
        axes[0, j].set_title(plots.system_title(study, system))
    return fig, axes


def experiment_labels(study: Study) -> dict[str, str]:
    """Experiment -> its label."""
    return {name: exp.label for name, exp in study.experiments.items()}


def subset_cells(study: Study, data: pd.DataFrame, free: tuple[str, ...] = ()) -> pd.DataFrame:
    """The main-analysis subset summarized per experiment, scorer, rounds, angle source and budget, never pooled.
    ``free``: knobs of the ``[power]`` filter left unpinned (``('senset',)``: every seniority set)."""
    subset = main_subset(study, data, free)
    if subset.empty:
        return subset
    cells = summarize_cells(subset, SUBSET_KEYS)
    if cells.duplicated([c for c in SUBSET_KEYS if c not in {'frame', 'senset', 'pp_rot'} - set(free)]).any():
        raise ValueError('the [power] filter keeps several frames, seniority sets or rotations of one scorer; pin them, or the figures would '
                         'draw them as one curve')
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
    """``text`` in lower case, every run of other characters than letters and digits as one ``_``."""
    return re.sub(r'[^a-z0-9]+', '_', text.lower()).strip('_')


def statistical_and_sampling_figures(study: Study) -> bool:
    """``[diagnostics] statistical_and_sampling_figures`` (off by default): log-normality, residual Q-Q, shot shares and runtime."""
    return bool(study.sections.get('diagnostics', {}).get('statistical_and_sampling_figures', False))


def headline_text(selection: Mapping[str, Any]) -> str:
    """The selection a headline-scorer figure states; without a declared headline it draws every row."""
    return f'declared headline (benchmark.qsense: {filter_text(selection)})' if selection else 'every row (no benchmark.qsense headline is declared)'


def figure_mean(values: ArrayLike) -> float:
    """The figure mean of the values (stats.figure_error_mean); nan without any, and nan under the geometric mean when one is at or below
    zero, which leaves a gap in the line."""
    return stats.figure_error_mean(pd.to_numeric(pd.Series(values), errors='coerce').dropna())['error_mean']


def figure_means(rows: pd.DataFrame, by: str, y: str) -> pd.DataFrame:
    """Per value of ``by`` in ``rows`` (its seeds): the figure mean of ``y`` and the ends of its one-SD error bar (stats.figure_error_mean)."""
    return pd.DataFrame([{by: key, **stats.figure_error_mean(pd.to_numeric(g[y], errors='coerce').dropna())}
                         for key, g in rows.groupby(by, sort=True)], columns=[by, 'error_mean', 'error_low', 'error_high'])


def mean_line(ax: Axes, rows: pd.DataFrame, x: str, y: str, *, color: ColorType, ls: str = '-', marker: str = 'o', markersize: float = 4,
              hollow: bool = False, shift: float = 0.0) -> None:
    """Draw the figure mean of ``y`` over the seeds at each ``x`` (moved right by ``shift``) with its error bars; ``ls`` 'none': markers only.
    Under the geometric mean a seed at or below zero is a triangle on the bottom axis."""
    means = figure_means(rows, x, y)
    xs = means[x].to_numpy(float) + shift
    ax.plot(xs, means.error_mean, ls=ls, marker=marker, markersize=markersize, mfc='none' if hollow else None, color=color)
    plots.error_bars(ax, xs, means.error_mean, ylow=means.error_low, yhigh=means.error_high, color=color)
    if stats.FIGURE_ERROR_MEAN == 'geometric':
        nonpositive_marks(ax, rows[x].to_numpy(float) + shift, rows[y], color, hollow=hollow)


ERROR_FLOOR_DECADES = 1          # the error axis ends this many decades below the lowest SQuAD or HCI point; a curve below it continues off the frame


ERROR_FLOOR_TEXT = (' The error axis ends a decade below the lowest SQuAD or HCI point: a benchmark curve that falls below it leaves the frame '
                    'at the bottom.')


def error_floor(*errors: ArrayLike) -> float | None:
    """The lower end of an error axis: a power of ten ERROR_FLOOR_DECADES below the lowest positive finite value of ``errors``; None without one."""
    values = np.concatenate([np.atleast_1d(np.asarray(e, float)) for e in errors if len(e)] or [np.empty(0)])
    values = values[np.isfinite(values) & (values > 0)]
    return float(10.0 ** (np.floor(np.log10(values.min())) - ERROR_FLOOR_DECADES)) if len(values) else None


def nonpositive_marks(ax: Axes, x: ArrayLike, values: ArrayLike, color: ColorType, *, hollow: bool = False) -> None:
    """The values at or below zero, which a log axis cannot draw, as triangles on the bottom axis at their x (hollow for a second series)."""
    x, values = np.asarray(x, float), pd.to_numeric(pd.Series(values), errors='coerce').to_numpy()
    low = values <= 0
    if low.any():
        ax.plot(x[low], np.zeros(int(low.sum())), ls='none', marker='v', markersize=5, color=color, mfc='none' if hollow else color, clip_on=False,
                transform=blended_transform_factory(ax.transData, ax.transAxes))


def colour_bar_label(text: str, rows: int) -> str:
    """A heat map's colour-bar label wrapped to the bar's length, which is short in a one-row figure."""
    return textwrap.fill(text, 18 if rows == 1 else 36)


def labels_of(study: Study, design: Mapping[str, Any]) -> str:
    """A design as the legends name it: its experiment's label."""
    return experiment_labels(study).get(design['experiment'], design['name'])
