"""The benchmark figures of a study of runs with a fixed number of rounds (``figures/benchmark/``): the declared headline against UCJ-SQD,
HCI and uniform shot allocation, every scorer of the main-analysis subset, the QSENSE variants, the UCJ-SQD repetitions and the HCI seeds.
"""
from __future__ import annotations
from pathlib import Path
from typing import Any
import pandas as pd
from . import plots
from .analysis import select
from .benchmark import role_curves, ucj_role, with_ucj_pooling
from .config import Study
from .store import headline_selection, manifest, read
from .figures_shared import (admission_scorers, allocation_and_draw_notes, colored_sets, DIMENSION, dimension_lines, emit, ERROR, error_bar_note,
                             experiment_labels, figure_hci, filter_text, hci_curves, hci_options, headline_text, line_styles, Made, panels,
                             scorer_curves, seniority_sets, short_scorer_notes, SHOTS, slug, stacked, style_note, subset_cells, subset_selection,
                             systems_of, ucj_best, ucj_draw, ucj_names, uniform_curve, variant_curves)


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
