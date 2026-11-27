"""Benchmark figures of fixed-round studies (``figures/benchmark/``): the headline against UCJ-SQD, HCI and uniform allocation, every
scorer, the variants, UCJ-SQD reps and HCI seeds."""
from __future__ import annotations
from collections.abc import Callable, Mapping
from pathlib import Path
from typing import Any, NamedTuple
import pandas as pd
from matplotlib.axes import Axes
from . import plots
from .analysis import select
from .benchmark import UCJ_SOLVE_COLUMNS, role_curves, ucj_role, ucj_solve_label, with_ucj_solve_settings
from .config import Study
from .store import headline_selection, manifest, read
from .figures_shared import (admission_scorers, allocation_and_draw_notes, colored_sets, DIMENSION, dimension_lines, emit, ERROR, error_bar_note,
                             experiment_labels, figure_hci, filter_text, hci_curves, hci_options, headline_text, line_styles, Made, panels,
                             scorer_curves, seniority_sets, short_scorer_notes, SHOTS, slug, stacked, style_note, subset_cells, subset_selection,
                             systems_of, ucj_best, ucj_draw, ucj_names, uniform_curve, variant_curves)
from .extension_points import figure_family
from . import rounds_decided_during_the_run as decided


class CostAxis(NamedTuple):
    """An axis the error figures are drawn against."""
    column: str
    label: str
    phrase: str          # in the caption: "against <phrase>"
    file_word: str       # in the file name: "error_vs_<file_word>_..."


COST_AXES: tuple[CostAxis, ...] = (CostAxis('shots', SHOTS, 'shots', 'shots'),
                                   CostAxis('mean_dim', DIMENSION, 'the diagonalized dimension', 'dimension'))


def figure_groups(cells: pd.DataFrame, *, by_angles: bool, by_scorer: bool) -> list[tuple[str, str, pd.DataFrame]]:
    """``(file suffix, title, rows)`` of each all-scorers figure: one per angle source and/or scorer family; neither flag gives one."""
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


def headline_curve_styles(headline: pd.DataFrame, fixed: pd.DataFrame, flat: pd.DataFrame | None = None,
                          uniform_active: pd.DataFrame | None = None) -> dict[tuple[Any, Any, Any], tuple[str, str]]:
    """(experiment, scorer, rounds) -> colour and marker of each adaptive headline curve, by role and round count (``plots.HEADLINE_STYLES``).
    flat: the headline with flat draws within each state; uniform_active: its admission with shots uniform over the active states."""
    styles = {}
    for role, frame in (('headline', headline), ('fixed_sectors', fixed), ('flat_draws_within_each_state', flat),
                        ('uniform_shots_over_active_states', uniform_active)):
        if frame is None or frame.empty:
            continue
        palette = plots.HEADLINE_STYLES[role]
        curves = frame[['condition', 'scorer', 'rounds']].drop_duplicates().sort_values('rounds', kind='stable')
        for k, curve in enumerate(curves.itertuples(index=False)):
            styles[tuple(curve)] = palette[k % len(palette)]
    return styles


class BenchmarkCurves(NamedTuple):
    """What every error figure of the benchmark family draws beside its own curves."""
    systems: list[str]
    headline: pd.DataFrame
    fixed: pd.DataFrame              # adaptive allocation over a fixed sector set, beside the headline
    flat: pd.DataFrame               # the headline with flat draws within each state
    uniform_active: pd.DataFrame     # the headline's sector admission with shots uniform over the active states
    uniform: pd.DataFrame
    best: pd.DataFrame               # UCJ-SQD at its best reps, in the frame the QSENSE curves use
    hci: pd.DataFrame
    labels: dict[str, str]           # experiment -> its label
    admission: dict[str, str]        # experiment -> admission score: its line style in every curve figure
    ucj_label: dict[Any, str]


@figure_family(position=10)
def benchmark_of_a_fixed_round_study(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """The benchmark figures; none for a study of runs decided during the run, which draws the stored references in its own figures."""
    return [] if decided.is_a_study_of_these_runs(study) else benchmark(study, data, output)


def benchmark(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """The headline, every-scorer and variant error figures against UCJ-SQD and HCI, the UCJ reps and HCI seeds; none without a headline."""
    cells_table = read(output, 'cells')
    headline, best = role_curves(cells_table, 'headline'), ucj_best(output, study)
    if headline.empty:
        return []
    systems = systems_of(study, headline)
    hci, ucj = figure_hci(output), ucj_role(read(output, 'ucj_variants'), 'declared_frame')
    options = study.sections.get('benchmark', {}).get('figures', {})
    chosen = select(data, options['filter']) if options.get('filter') else data
    cells = subset_cells(study, chosen, free=('rounds',))          # the diagnostic figures: every scorer at every round count
    cells = cells[cells.system.isin(systems)] if len(cells) else cells
    frames = set(cells.frame) | set(headline.frame) if len(cells) else set(headline.frame)
    if not study.sections.get('benchmark', {}).get('ucj', {}).get('every_frame_in_figures', False):
        best = best[best.frame.isin(frames)] if best.frame.isin(frames).any() else best      # UCJ in the frame the QSENSE curves use
    labels = experiment_labels(study)
    curves = BenchmarkCurves(systems=systems, headline=headline, fixed=role_curves(cells_table, 'fixed_sectors'),
                             flat=role_curves(cells_table, 'flat_draws_within_each_state'),
                             uniform_active=role_curves(cells_table, 'uniform_shots_over_active_states'),
                             uniform=role_curves(cells_table, 'uniform'), best=best, hci=hci, labels=labels,
                             admission=admission_scorers(data), ucj_label=ucj_names(best, labels))
    return [*headline_figures(study, output, curves), *all_scorer_figures(study, output, curves, cells, options),
            *variant_figures(study, output, curves, role_curves(cells_table, 'variant')),
            *ucj_reps(study, ucj, systems, output), *hci_seeds(study, hci, systems, output)]


def ucj_spin_lines(best: pd.DataFrame) -> list[str]:
    """The box line of the drawn UCJ-SQD curve's spin (its soft singlet penalty); none without UCJ-SQD rows."""
    from .figures_configurations import baseline_spin_lines
    if not len(best) or 'soft_singlet_penalty' not in best:
        return []
    return baseline_spin_lines(best.assign(baseline='ucj_sqd', S2_max=float('nan'), spin_contaminated_seeds=float('nan')))


def system_rows(frame: pd.DataFrame, system: str) -> pd.DataFrame:
    """The rows of ``system``; an empty frame as it is."""
    return frame[frame.system == system] if len(frame) else frame


def error_figure(study: Study, output: Path, systems: list[str], name: str, description: str, draw: Callable[[Axes, str], None], *,
                 xlabel: str, source: pd.DataFrame, selection: str, wide: bool = False, title: str = '', notes: tuple[str, ...] = (),
                 min_columns: int = 1) -> Made:
    """Draws and emits one error figure, a panel per system; ``draw`` draws one panel's curves."""
    fig, axes = panels(study, systems, panel=(6.0, 5.0) if wide else (4.0, 3.3))
    if title:
        fig.suptitle(title, fontsize=plots.TITLE_SIZE)
    for j, system in enumerate(systems):
        draw(axes[0, j], system)
        plots.loglog(axes[0, j], xlabel, ERROR, chem=study.chem_acc_ha)
    plots.place_point_labels(fig)
    plots.legend_below(fig, axes, columns=2 if wide else 3, min_columns=min_columns)
    return emit(fig, output, name, description, source, selection, notes=notes)


def scorer_panels(study: Study, curves: BenchmarkCurves, x: str, frame: pd.DataFrame, *,
                  with_uniform: bool = False) -> Callable[[Axes, str], None]:
    """The panel drawer of ``frame``'s scorer curves against ``x``; ``with_uniform``: the headline figures' extras."""
    styles = line_styles(frame)
    sets = colored_sets(frame, curves.admission, styles)       # a colour each, the same in every panel and for the set's dimension line
    colors = plots.split_colors(sets, plots.scorer_style(frame['scorer'].iloc[0])[1]) if sets else None
    headline_colors = with_uniform and not sets         # the headline figures: a colour and a marker per curve (plots.HEADLINE_STYLES)
    curve_styles = headline_curve_styles(curves.headline, curves.fixed, curves.flat, curves.uniform_active) if headline_colors else None

    def draw(ax: Axes, system: str) -> None:
        scorer_curves(ax, system_rows(frame, system), x, 'error_mean', experiments=curves.labels, styles=styles, headline=with_uniform,
                      admission=curves.admission, colors_by_set=colors, curve_styles=curve_styles)
        if with_uniform:
            uniform_curve(ax, system_rows(curves.uniform, system), x, 'error_mean', sets=seniority_sets(curves.uniform),
                          style=plots.HEADLINE_STYLES['uniform'][0] if headline_colors else None)
        ucj_draw(ax, system_rows(curves.best, system), x, 'error_mean', curves.ucj_label)
        if x == 'mean_dim':
            # the headline figures label each HCI point with its threshold
            hci_curves(ax, system_rows(curves.hci, system), ls=':', **hci_options(study))
            dimension_lines(ax, study, system, system_rows(frame, system), colors=colors)
    return draw


def headline_figures(study: Study, output: Path, curves: BenchmarkCurves) -> list[Made]:
    """The headline's error against shots and dimension, with UCJ-SQD, HCI and uniform allocation beside it."""
    fixed, flat, uniform_active, uniform, best, hci = (curves.fixed, curves.flat, curves.uniform_active, curves.uniform, curves.best,
                                                       curves.hci)
    drawn = stacked(curves.headline, fixed, flat, uniform_active)
    headline = headline_text(headline_selection(output))
    caption_note = study.sections.get('benchmark', {}).get('headline_caption_note', '')     # what the curves cannot show (Fe2S2: the uniform floor)
    made = []
    for x, axis, what, file_word in COST_AXES:
        description = (
            f'Error of the declared headline scorer and the UCJ-SQD baseline'
            + (' and HCI' if x == 'mean_dim' else '') + ', and uniform shot allocation (non-adaptive: equal shots for every state of '
            'its seniority set)'
            + (', and adaptive shot allocation over a fixed set of sectors (every sector from round 1, '
               'benchmark.fixed_sectors)' if len(fixed) else '')
            + (', and the headline with flat draws within each state (probability 1/n for each determinant a state lists, instead of $|c|^2$; '
               'benchmark.flat_draws_within_each_state)' if len(flat) else '')
            + (', and the headline\'s sector admission with the shots of every round split equally over the active states '
               '(benchmark.uniform_shots_over_active_states)' if len(uniform_active) else '')
            + f', against {what}. {error_bar_note()}' + (f' {caption_note}' if caption_note else ''))
        made.append(error_figure(
            study, output, curves.systems, f'benchmark/error_vs_{file_word}_headline', description,
            scorer_panels(study, curves, x, drawn, with_uniform=True), xlabel=axis,
            source=stacked(drawn, uniform, best, hci if x == 'mean_dim' else None), selection=headline,
            # several headline experiments: longer legend entries, wider panels; other curves never widen them (that shrinks the text)
            wide=curves.headline['condition'].nunique() > 1,
            notes=(*short_scorer_notes(drawn), *allocation_and_draw_notes(uniform, flat, uniform_active), *ucj_spin_lines(best)),
            min_columns=2 if len(curves.systems) > 1 else 1))      # several panels: a two-column legend, its long entries broken
    return made


def all_scorer_figures(study: Study, output: Path, curves: BenchmarkCurves, cells: pd.DataFrame, options: Mapping[str, Any]) -> list[Made]:
    """Every scorer at every round count of the main-analysis subset against shots and dimension, a figure per figure_groups group."""
    admission, best, hci = curves.admission, curves.best, curves.hci
    subset = subset_selection(study)
    split = dict(by_angles=options.get('by_angles', True), by_scorer=options.get('by_scorer', False))
    made = []
    for suffix, title, group in (figure_groups(cells, **split) if len(cells) else []):
        of = f' ({title})' if title else ''
        for x, axis, what, file_word in COST_AXES:
            description = (
                f'Error of every scorer at every round count of the main-analysis subset{of} '
                f'(colour: scorer; {style_note(admission)}), with the UCJ-SQD '
                f'baseline' + (' and HCI (dashed vertical line: the dimension of the full seniority sectors; '
                               'dotted: the FCI dimension)' if x == 'mean_dim' else '')
                + f', against {what}. {error_bar_note()}')
            made.append(error_figure(study, output, curves.systems, f'diagnostics/error_vs_{file_word}_all_scorers{suffix}', description,
                                     scorer_panels(study, curves, x, group), xlabel=axis,
                                     source=stacked(group, best, hci if x == 'mean_dim' else None), selection=subset, wide=True, title=title))
    return made


def variant_panels(study: Study, curves: BenchmarkCurves, variants: pd.DataFrame, colors: dict[str, str], styles: dict[Any, int],
                   x: str) -> Callable[[Axes, str], None]:
    """The panel drawer of the variants' curves against ``x``, with uniform allocation, UCJ-SQD and, on dimension, HCI."""
    def draw(ax: Axes, system: str) -> None:
        variant_curves(ax, system_rows(variants, system), x, 'error_mean', colors=colors, experiments=curves.labels,
                       headline=set(curves.headline.condition), styles=styles, admission=curves.admission)
        uniform_curve(ax, system_rows(curves.uniform, system), x, 'error_mean', sets=seniority_sets(curves.uniform))
        ucj_draw(ax, system_rows(curves.best, system), x, 'error_mean', curves.ucj_label)
        if x == 'mean_dim':
            hci_curves(ax, system_rows(curves.hci, system), ls=':', **hci_options(study))
            dimension_lines(ax, study, system, system_rows(variants, system))
    return draw


def variant_figures(study: Study, output: Path, curves: BenchmarkCurves, variants: pd.DataFrame) -> list[Made]:
    """Every QSENSE configuration [benchmark.variants] keeps, a colour per experiment, against shots and dimension."""
    if not len(variants):
        return []
    labels, admission, uniform, best, hci = curves.labels, curves.admission, curves.uniform, curves.best, curves.hci
    order = {name: i for i, name in enumerate(study.experiments)}
    conditions = sorted(variants.condition.unique(), key=lambda c: order.get(c, len(order)))
    palette = plots.VARIANT_COLORS
    # one colour per legend label: experiments sharing a label (an arm split by system group) are one curve family
    names = list(dict.fromkeys(labels.get(c, c) for c in conditions))
    colors = {c: palette[names.index(labels.get(c, c)) % len(palette)] for c in conditions}
    styles, chosen_text = line_styles(variants), f"benchmark.variants: {filter_text(manifest(output).get('variants_selection', {}))}"
    made = []
    for x, axis, what, file_word in COST_AXES:
        description = (
            f'Error of every QSENSE configuration that [benchmark.variants] keeps, the headline among them (colour: experiment; marker: scorer; '
            f'{style_note(admission)}' + ('; open markers: every round count but the smallest' if admission and len(styles) > 1 else '')
            + '), with the UCJ-SQD baseline' + (' and HCI' if x == 'mean_dim' else '') + f', and uniform shot allocation over every '
            f'state (non-adaptive), against {what}. {error_bar_note()}')
        made.append(error_figure(study, output, curves.systems, f'benchmark/error_vs_{file_word}_variants', description,
                                 variant_panels(study, curves, variants, colors, styles, x), xlabel=axis,
                                 source=stacked(variants, uniform, best, hci if x == 'mean_dim' else None), selection=chosen_text, wide=True))
    return made


def ucj_reps(study: Study, ucj: pd.DataFrame, systems: list[str], output: Path) -> list[Made]:
    """UCJ-SQD error against shots at every reps, rotated against unrotated; a row per spin splitting when it varies."""
    ucj = ucj[ucj.system.isin(systems)] if len(ucj) else ucj
    if ucj.empty:
        return []
    splits = sorted(ucj.split_spins.dropna().unique())
    reps = sorted(ucj.reps.dropna().unique())
    fig, axes = panels(study, systems, rows=len(splits))
    for i, split in enumerate(splits):
        for j, system in enumerate(systems):
            ax = axes[i, j]
            here = with_ucj_solve_settings(ucj[(ucj.system == system) & (ucj.split_spins == split)])      # one curve per solve setting
            for (r, rotation, source, frame, tol, *_), g in here.groupby(['reps', 'pp_rot', 'source', 'frame', 'tol', *UCJ_SOLVE_COLUMNS], sort=True, dropna=False):
                base = (f'reps={int(r)}, {"rotated" if rotation != "none" else "unrotated"}, {frame}, {source}' + ('' if pd.isna(tol) else f', tol {tol:g}')
                        + ucj_solve_label(g.iloc[0]))
                plots.curve(ax, g['shots'], g['error_mean'], **plots.uncertainty(g, 'shots', 'error_mean'), color=plots.CYCLE[reps.index(r) % len(plots.CYCLE)],
                            ls='-' if rotation != 'none' else '--', label=plots.curve_label(base, g))
            plots.loglog(ax, SHOTS, ERROR, chem=study.chem_acc_ha)
            if len(splits) > 1:
                ax.set_title(f'{plots.system_title(study, system)}, spin splitting {plots.level_label(split)}')
    plots.legend_below(fig, axes)
    return [emit(fig, output, 'benchmark/ucj_reps', 'Every UCJ-SQD variant (reps, split spins), with and without the post-sampling rotation. Shaded band: one standard deviation of the log error over the replicates.', ucj, 'UCJ variants eligible under benchmark.ucj')]


def hci_seeds(study: Study, hci: pd.DataFrame, systems: list[str], output: Path) -> list[Made]:
    """HCI error against dimension, a curve per seed and a point per threshold, with the Hilbert-space dimension; none under two seeds."""
    if hci.empty or hci.seed.nunique() < 2:
        return []
    fig, axes = panels(study, systems)
    for j, system in enumerate(systems):
        hci_curves(axes[0, j], hci[hci.system == system], ls='-', **hci_options(study))
        dimension_lines(axes[0, j], study, system, pd.DataFrame())
        plots.loglog(axes[0, j], DIMENSION, ERROR, chem=study.chem_acc_ha)
    plots.legend_below(fig, axes)
    return [emit(fig, output, 'benchmark/hci_seeds', 'HCI error against dimension for each seed and orbital frame; points are the declared thresholds. '
                 'The FCI dimension: dotted.', hci,
                 'declared HCI grid (benchmark.hci)')]
