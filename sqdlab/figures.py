"""The curated figures of a study: a handful of families, each one function over the run table or the
CSVs the analysis modules wrote, faceted only by the knobs that vary in the data.

    figures/benchmark/     headline scorers and every scorer of the main-analysis subset against UCJ-SQD and HCI (error, dimension, ratio, bars,
                           UCJ reps, HCI seeds)
    figures/convergence/   every scorer and round count of each experiment: error against shots, error against dimension, dimension against shots
    figures/ablations/     one figure per declared ``[[ablation]]`` (one knob switched on/off; ``by_angles`` gives one per angle source), a forest
                           of all of them, effects by shots, residual Q-Q
    figures/diagnostics/   one figure per declared ``[[comparison]]`` (categorical variants of one knob), rounds, seniority shot share,
                           runtime, wrong-spin heatmap, log-normality, seniority weights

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
from scipy.stats import probplot
from . import plots
from .ablate import EFFECT_COLUMNS, LEVEL_UNAVAILABLE, clean_level
from .analysis import (ablation_grid, add_scorer, has_contrast, main_subset, no_data_note, panel_rows, prepare, restrict, select, shots_label,
                       summarize, summarize_cells)
from .benchmark import CURVE
from .dmrg import describe as describe_dmrg
from .config import CONTRAST_FAMILY, Study, contrast_name, contrast_specs
from .load import CCSD_NOT_RECORDED, ccsd_source_kind
from .provenance import Provenance, all_figures_tex, write_figure_tex
from .seniority import dimension_lines as sector_dimension_lines
from .store import headline_selection, read

SHOTS = 'Shots'
ERROR = 'Absolute energy error (Ha)'
DIMENSION = 'Diagonalized dimension'
RUNTIME = 'Wall time per calculation (s)'
RUNTIME_CAVEAT = ('Wall times are subprocess times recorded while several sweep drivers shared a loaded, memory-starved machine, so they are '
                  'inflated and noisy: compare levels with each other, not with an absolute cost.')
DIMENSION_COLORS = ('#cc79a7', '#8c564b', '#17becf', '#7f7f7f')      # one per seniority set (cycled) when the figure does not colour by set; the Hilbert space is black
HCI_MARKERS = '.x+*'                                                  # one per orbital frame
SUBSET_KEYS = [*CURVE, 'shots']
HATCHES = (None, '//', 'xx', '..')
AXES = {'shots': SHOTS, 'geom_mean': ERROR, 'mean_dim': DIMENSION, 'runtime': RUNTIME}      # axis labels of the cost-axis views


class Made(NamedTuple):
    """A figure written: ``<family>/<name>``, its description (the first sentence is the short caption), the rows it was drawn
    from (None when there is no data to describe) and the selection that chose them (for the provenance in its ``.tex``)."""
    name: str
    description: str
    data: pd.DataFrame | None = None
    selection: str = ''


def emit(fig: Figure, output: Path, name: str, description: str, data: pd.DataFrame | None = None, selection: str = '') -> Made:
    """Write ``figures/<name>.pdf`` and ``.png`` (``name`` is ``<family>/<figure>``) and return the record whose ``.tex`` and index entry
    use the same name."""
    plots.save(fig, Path(output) / 'figures' / name)
    return Made(name, description, data, selection)


def filter_text(filters: Mapping[str, Any]) -> str:
    return ', '.join(f'{key} = {value}' for key, value in filters.items())


def stacked(*frames: pd.DataFrame) -> pd.DataFrame:
    """The non-empty frames one under the other (a figure's provenance is that of every curve it draws)."""
    present = [f for f in frames if f is not None and len(f)]
    return pd.concat(present, ignore_index=True, sort=False) if present else pd.DataFrame()


def systems_of(study: Study, frame: pd.DataFrame) -> list[str]:
    """The study's systems that ``frame`` has rows for, in declaration order."""
    return [s for s in study.systems if s in set(frame['system'].astype(str))] if len(frame) else []


def line_styles(frame: pd.DataFrame) -> dict[Any, int]:
    """An index into ``plots.LINESTYLES`` for each round count of ``frame``, ascending: the smallest is solid, the next dashed (the
    convention of every figure; the bars hatch the second round count alike). A figure's panels share it by sharing the mapping. A
    third round count reuses the first style, and a missing one (uniform sampling) is solid."""
    return {rounds: i for i, rounds in enumerate(sorted(frame['rounds'].dropna().unique()) if 'rounds' in frame else [])}


def scorer_curves(ax: Axes, frame: pd.DataFrame, x: str, y: str, *, sem: str | None = 'geom_sem_factor',
                  experiments: Mapping[str, str] | None = None, styles: Mapping[Any, int] | None = None) -> None:
    """One curve per (experiment, scorer, rounds, angle source): the scorer sets colour and marker, the round count the line style
    (:func:`line_styles`). The legend entry states the replicates, angle source and rounds; the experiment is named when the frame holds
    several (``experiments`` maps a condition to its label), and curves that differ only there share colour and line style.
    ``styles`` (from :func:`line_styles` of the whole figure) keeps a line style the same in every panel."""
    keys = [c for c in ('condition', 'scorer', 'rounds', 'angles') if c in frame]
    several = 'condition' in frame and frame['condition'].nunique() > 1
    styles = styles if styles is not None else line_styles(frame)
    for key, g in frame.groupby(keys, dropna=False, sort=False):
        row = dict(zip(keys, key))
        label, color, marker = plots.scorer_style(row['scorer'])
        rounds = None if pd.isna(row.get('rounds')) else row['rounds']
        ls = plots.LINESTYLES[styles.get(rounds, 0) % len(plots.LINESTYLES)]
        text = plots.curve_label(label, g)
        if several and experiments:
            text += f', {experiments.get(row["condition"], row["condition"])}'
        plots.curve(ax, g[x], g[y], sem=g[sem] if sem in g else None, label=text, color=color, ls=ls, marker=marker)


def ccsd_text(ucj: pd.DataFrame) -> str:
    """The CCSD convergence status of the amplitudes behind the UCJ rows, with its source (``JSON`` for the preparation metadata, ``text log`` for
    the run log beside the FCIDUMP): one status when every system agrees, else one per system."""
    if ucj.empty or 'system' not in ucj:
        return ''
    status = ucj['ccsd_status'] if 'ccsd_status' in ucj else pd.Series(CCSD_NOT_RECORDED, index=ucj.index)
    source = ucj['ccsd_status_source'] if 'ccsd_status_source' in ucj else pd.Series('none', index=ucj.index)
    by_system = pd.DataFrame({'system': ucj.system.astype(str), 'status': status.fillna(CCSD_NOT_RECORDED), 'source': source.fillna('none')}
                             ).drop_duplicates().sort_values('system', key=lambda c: pd.to_numeric(c, errors='coerce').fillna(0))
    found = {ccsd_source_kind(text) for text in by_system.source}
    text = ' / '.join(dict.fromkeys(by_system.status)) if by_system.status.nunique() == 1 else '; '.join(f'{r.system}: {r.status}' for r in by_system.itertuples())
    return text + (f', from {"/".join(sorted(found - {None}))}' if found - {None} else '')


def ucj_name(best: pd.DataFrame) -> str:
    """Legend entry of the best-reps UCJ-SQD curve: the reps that won at each shot budget are annotated at the points (they differ with the budget)
    and the CCSD status of its starting amplitudes is stated."""
    return plots.curve_label(f'{plots.UCJ[0]} (reps annotated)', best, angles='CCSD') + (f' [{ccsd_text(best)}]' if len(best) else '')


def ucj_curve(ax: Axes, frame: pd.DataFrame, x: str, y: str, *, label: str | None = None) -> None:
    """The best-reps UCJ-SQD curve (solid black), with the reps that won at each shot budget annotated at its points."""
    if frame.empty:
        return
    _, color, marker = plots.UCJ
    plots.curve(ax, frame[x], frame[y], sem=frame['geom_sem_factor'] if 'geom_sem_factor' in frame else None,
                label=label or ucj_name(frame), color=color, ls='-', marker=marker)
    if 'reps' in frame:
        for xv, yv, reps in zip(frame[x], frame[y], frame['reps']):
            if pd.notna(xv) and pd.notna(yv) and pd.notna(reps) and xv > 0 and yv > 0:
                ax.annotate(f'r={int(reps)}', (xv, yv), textcoords='offset points', xytext=(3, 3), fontsize=6, color=color)


def hci_curves(ax: Axes, frame: pd.DataFrame, *, prefix: str = '', ls: str = ':') -> None:
    """One HCI curve per (seed, orbital frame): the seed sets the colour, the frame the marker; one point per declared threshold."""
    frames = list(dict.fromkeys(frame['frame']))
    for (seed, name), g in frame.groupby(['seed', 'frame'], sort=False):
        plots.curve(ax, g['dim'], g['err'], label=f'{prefix}{seed.upper()} seed, {name} frame',
                    color=plots.style.CB_PURPLE if seed == 'hf' else 'gray', ls=ls, marker=HCI_MARKERS[frames.index(name) % len(HCI_MARKERS)])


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


def subset_cells(study: Study, data: pd.DataFrame) -> pd.DataFrame:
    """The main-analysis subset summarized per experiment, scorer, rounds, angle source and shot budget (never pooled)."""
    subset = main_subset(study, data)
    if subset.empty:
        return subset
    cells = summarize_cells(subset, SUBSET_KEYS)
    if cells.duplicated([c for c in SUBSET_KEYS if c not in ('frame', 'senset', 'pp_rot')]).any():
        raise ValueError('the [power] filter keeps several frames, seniority sets or rotations of one scorer; pin them, or the figures would draw them as one curve')
    return cells


def subset_selection(study: Study) -> str:
    power = study.sections.get('power', {})
    return f'main-analysis subset ([power] filter: {filter_text(power.get("filter", {}))}; rotation preference {power.get("pp_rot", ["none"])})'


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
    q, best = read(output, 'headline_curves'), read(output, 'headline_ucj_best')
    if q.empty:
        return []
    systems = systems_of(study, q)
    hci, ucj = read(output, 'hci'), read(output, 'ucj_variants')
    comparison = read(output, 'headline_comparison')
    options = study.sections.get('benchmark', {}).get('figures', {})
    cells = subset_cells(study, select(data, options['filter']) if options.get('filter') else data)
    cells = cells[cells.system.isin(systems)] if len(cells) else cells
    labels = experiment_labels(study)
    headline = headline_text(headline_selection(output))
    subset = subset_selection(study)
    ucj_label = ucj_name(best)
    made = []

    def one(name, description, draw, *, xlabel, ylabel, source, selection, chem=True, wide=False, title=''):
        fig, axes = panels(study, systems, panel=(6.0, 5.0) if wide else (4.0, 3.3))
        if title:
            fig.suptitle(title, fontsize=10)
        for j, system in enumerate(systems):
            draw(axes[0, j], system)
            plots.loglog(axes[0, j], xlabel, ylabel, chem=study.chem_acc_ha if chem else None)
        plots.legend_below(fig, axes, columns=2 if wide else 3)
        made.append(emit(fig, output, f'benchmark/{name}', description, source, selection))

    def sub(frame, system):
        return frame[frame.system == system] if len(frame) else frame

    def error_vs_shots(frame):
        styles = line_styles(frame)

        def draw(ax, system):
            scorer_curves(ax, sub(frame, system), 'shots', 'geom_mean', experiments=labels, styles=styles)
            ucj_curve(ax, sub(best, system), 'shots', 'geom_mean', label=ucj_label)
        return draw

    def error_vs_dimension(frame):
        styles = line_styles(frame)

        def draw(ax, system):
            g = sub(frame, system)
            scorer_curves(ax, g, 'mean_dim', 'geom_mean', experiments=labels, styles=styles)
            ucj_curve(ax, sub(best, system), 'mean_dim', 'geom_mean', label=ucj_label)
            hci_curves(ax, sub(hci, system), prefix='HCI, ', ls=':')
            dimension_lines(ax, study, system, g, horizontal=False)
        return draw

    def dimension_vs_shots(ax, system):
        g = sub(q, system)
        scorer_curves(ax, g, 'shots', 'mean_dim')
        ucj_curve(ax, sub(best, system), 'shots', 'mean_dim', label=ucj_label)
        dimension_lines(ax, study, system, g, horizontal=True)

    one('error_vs_shots', 'Error of the declared headline scorers and best-reps UCJ-SQD against shots.', error_vs_shots(q),
        xlabel=SHOTS, ylabel=ERROR, source=stacked(q, best), selection=headline)
    for suffix, title, group in (figure_groups(cells, by_angles=options.get('by_angles', True), by_scorer=options.get('by_scorer', False))
                                 if len(cells) else []):
        of = f' ({title})' if title else ''
        one(f'error_vs_shots{suffix}', f'Error of every scorer of the main-analysis subset{of} and best-reps UCJ-SQD against shots.',
            error_vs_shots(group), xlabel=SHOTS, ylabel=ERROR, source=stacked(group, best), selection=subset, wide=True, title=title)
        one(f'error_vs_dimension{suffix}', f'Error of every scorer of the main-analysis subset{of}, best-reps UCJ-SQD and HCI against the '
            'diagonalized dimension, with the Hilbert-space and seniority-sector dimensions.', error_vs_dimension(group), xlabel=DIMENSION,
            ylabel=ERROR, source=stacked(group, best, hci), selection=subset, wide=True, title=title)
        noamp = group[group.scorer == 'en_noamp']
        if len(noamp):
            one(f'error_vs_dimension_exact_pt_no_amplitude_access{suffix if title else ""}', 'Error of exact PT without amplitude access'
                f'{of}, best-reps UCJ-SQD and HCI against the diagonalized dimension, with the Hilbert-space and seniority-sector dimensions.',
                error_vs_dimension(noamp), xlabel=DIMENSION, ylabel=ERROR, source=stacked(noamp, best, hci),
                selection=subset + ', scorer en_noamp', title=title)
        made += bars(study, group, best, systems, output, labels, subset, name=f'error_by_method_bars{suffix if title else ""}', title=title)
    one('dimension_vs_shots', 'Mean diagonalized dimension of the declared headline scorers against shots, with the Hilbert-space and '
        'seniority-sector dimensions.', dimension_vs_shots, xlabel=SHOTS, ylabel=DIMENSION, chem=False, source=stacked(q, best), selection=headline)

    def ratio(ax, system):
        c = sub(comparison, system).rename(columns={'n_qsense': 'n'})
        scorer_curves(ax, c, 'shots', 'error_ratio_ucj_over_qsense', sem=None)
        ax.axhline(1, color='gray', lw=.8)

    if not comparison.empty and comparison.error_ratio_ucj_over_qsense.notna().any():
        one('error_ratio_to_ucj', 'Best-reps UCJ error divided by the scorer error (above 1: the scorer is more accurate).', ratio,
            xlabel=SHOTS, ylabel='UCJ error / scorer error', chem=False, source=comparison, selection=headline)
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
                base = (f'reps={int(r)}, {"rotated" if rotation != "none" else "unrotated"}, {frame}, {source}' + ('' if pd.isna(tol) else f', tol {tol:g}')
                        + f' [{ccsd_text(g)}]')
                plots.curve(ax, g['shots'], g['geom_mean'], sem=g['geom_sem_factor'], color=plots.CYCLE[reps.index(r) % len(plots.CYCLE)],
                            ls='-' if rotation != 'none' else '--', label=plots.curve_label(base, g, angles='CCSD'))
            plots.loglog(ax, SHOTS, ERROR, chem=study.chem_acc_ha)
            if len(splits) > 1:
                ax.set_title(f'{plots.system_title(study, system)}, spin splitting {plots.level_label(split)}')
    plots.legend_below(fig, axes)
    return [emit(fig, output, 'benchmark/ucj_reps', 'Every UCJ-SQD reps, with and without the post-sampling rotation.', ucj, 'UCJ variants eligible under benchmark.ucj')]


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


def bars(study: Study, cells: pd.DataFrame, best: pd.DataFrame, systems: list[str], output: Path, labels: Mapping[str, str],
         selection: str, *, name: str = 'error_by_method_bars', title: str = '') -> list[Made]:
    """Geometric-mean error of every scorer of the main-analysis subset, and of UCJ, at every shot budget (grouped bars; hatched: the
    second round count; an experiment is named when a system has several)."""
    fig, axes = panels(study, systems, panel=(6.5, 3.8))
    if title:
        fig.suptitle(title, fontsize=10)
    budgets = sorted(cells.shots.unique())
    for j, system in enumerate(systems):
        ax = axes[0, j]
        g_system = cells[cells.system == system]
        several = g_system.condition.nunique() > 1
        rounds = sorted(g_system.rounds.dropna().unique())
        entries = []
        for (condition, scorer, r, _), g in g_system.groupby(['condition', 'scorer', 'rounds', 'angles'], dropna=False, sort=False):
            label, color, _ = plots.scorer_style(scorer)
            text = plots.curve_label(label, g) + (f', {labels.get(condition, condition)}' if several else '')
            entries.append((text, color, g, HATCHES[rounds.index(r) % len(HATCHES)] if pd.notna(r) else None))
        b = best[best.system == system]
        if len(b):
            entries.append((ucj_name(best), plots.UCJ[1], b, None))
        width = .8 / max(len(entries), 1)
        for k, (label, color, g, hatch) in enumerate(entries):
            g = g.set_index('shots').reindex(budgets)
            h, s = g.geom_mean.to_numpy(float), g.geom_sem_factor.fillna(1.0).to_numpy(float)
            ax.bar(np.arange(len(budgets)) + k * width, h, width, color=color, label=label, hatch=hatch, edgecolor='white',
                   yerr=[h - h / s, h * s - h], error_kw={'lw': .7})
        ax.set_xticks(np.arange(len(budgets)) + .4 - width / 2, [shots_label(b) for b in budgets])
        ax.set(yscale='log', xlabel=SHOTS, ylabel=ERROR)
        ax.axhline(study.chem_acc_ha, color='dimgray', ls=':', lw=.9, label='Chemical accuracy')
    plots.legend_below(fig, axes, columns=2)
    return [emit(fig, output, f'benchmark/{name}', 'Geometric-mean error of every scorer of the main-analysis subset' + (f' ({title})' if title else '')
                 + ' and of UCJ-SQD at each shot budget.', stacked(cells, best), selection)]


# ── convergence ───────────────────────────────────────────────────────────────────────────────

def convergence(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """Every scorer and round count of each experiment of the main-analysis subset: error against shots, error against the diagonalized
    dimension, and the dimension against shots. One panel per experiment and system (never pooled); best-reps UCJ-SQD is drawn where it exists."""
    cells = subset_cells(study, data)
    if cells.empty:
        return []
    best = read(output, 'headline_ucj_best')
    systems = systems_of(study, cells)
    labels = experiment_labels(study)
    styles = line_styles(cells)
    ucj_label = ucj_name(best)
    declared = list(study.experiments)
    conditions = sorted(set(cells.condition), key=lambda c: declared.index(c) if c in declared else len(declared))
    panels_ = [(c, s) for c in conditions for s in systems if len(cells[(cells.condition == c) & (cells.system == s)])]
    columns = min(max(len(systems), 1), 3) if len(panels_) > 3 else max(len(panels_), 1)
    made = []
    for name, x, y, what in (('error_vs_shots', 'shots', 'geom_mean', 'Error against shots'),
                             ('error_vs_dimension', 'mean_dim', 'geom_mean', 'Error against the diagonalized dimension'),
                             ('dimension_vs_shots', 'shots', 'mean_dim', 'Diagonalized dimension against shots, with the Hilbert-space and seniority-sector dimensions,')):
        fig, axes = plots.grid(-(-len(panels_) // columns), columns)
        for ax, (condition, system) in zip(axes.flat, panels_):
            ax.set_title(f'{labels.get(condition, condition)}, {plots.system_title(study, system)}', fontsize=9)
            g = cells[(cells.condition == condition) & (cells.system == system)]
            scorer_curves(ax, g, x, y, styles=styles)
            if len(best):
                ucj_curve(ax, best[best.system == system], x, y, label=ucj_label)
            if 'mean_dim' in (x, y):
                dimension_lines(ax, study, system, g, horizontal=y == 'mean_dim')
            plots.loglog(ax, AXES[x], AXES[y], chem=study.chem_acc_ha if y == 'geom_mean' else None)
        plots.hide_unused(axes, len(panels_))
        plots.legend_below(fig, axes)
        made.append(emit(fig, output, f'convergence/{name}', f'{what} for every scorer and round '
                         'count of each experiment of the main-analysis subset (one panel per experiment and system; solid: the smaller round count, dashed: the larger).',
                         stacked(cells, best), subset_selection(study)))
    return made


# ── ablations and comparisons ─────────────────────────────────────────────────────────────────


def level_text(level: Any, factor: str, rows: pd.DataFrame, counts: Any) -> str:
    """A level's legend entry: the level, then the angle source and rounds of its rows (unless the level is one of them) and the
    replicate count."""
    base = plots.level_label(level, factor)
    return plots.curve_label(f'R={base}' if factor == 'rounds' else base, angles=None if factor == 'angles' else rows.get('angles'),
                             rounds=None if factor == 'rounds' else rows.get('rounds'), counts=counts)


def contrast_panel(ax: Axes, frame: pd.DataFrame, spec: Mapping[str, Any], study: Study, *, as_bars: bool, x: str = 'shots',
                   y: str = 'geom_mean') -> None:
    """One panel: a curve (or a group of bars) per level of the factor, ``y`` (error, mean dimension or ``runtime``) against ``x`` (shots or mean
    dimension), with the dimension lines on a dimension axis. A level without a recorded runtime (the unrotated copy of a rotation ablation) has
    no curve in a runtime view."""
    factor = spec['factor']
    levels = [level for level in spec['levels'] if level in set(frame[factor])]
    if not levels:
        return
    scorer_factor = factor in ('method', 'scorer')
    budgets = sorted(frame.shots.unique())
    level_colors = {}
    runtime = y == 'runtime'
    for k, level in enumerate(levels):
        rows = frame[frame[factor] == level]
        summary = summarize(rows, ['shots'], 't_end_to_end' if runtime else 'err').set_index('shots').reindex(budgets)
        if runtime and not summary.geom_mean.notna().any():
            continue
        label = level_text(level, factor, rows, summary.n)
        color = plots.scorer_style(level)[1] if scorer_factor and level in plots.SCORERS else plots.CYCLE[k % len(plots.CYCLE)]
        level_colors[str(level)] = color
        if as_bars:
            width = .8 / len(levels)
            h, s = summary.geom_mean.to_numpy(float), summary.geom_sem_factor.fillna(1.0).to_numpy(float)
            ax.bar(np.arange(len(budgets)) + k * width, h, width, color=color, label=label, yerr=[h - h / s, h * s - h],
                   error_kw={'lw': .7})
        else:
            xs = summary.index if x == 'shots' else summary[x]
            plots.curve(ax, xs, summary['geom_mean' if runtime else y], sem=summary.geom_sem_factor if y in ('geom_mean', 'runtime') else None, color=color, label=label,
                        marker=plots.SCORERS[level][2] if scorer_factor and level in plots.SCORERS else 'o')
    if as_bars:
        ax.set_xticks(np.arange(len(budgets)) + .4 - .4 / len(levels), [shots_label(b) for b in budgets])
        ax.set(yscale='log', xlabel=SHOTS, ylabel=ERROR)
        ax.axhline(study.chem_acc_ha, color='dimgray', ls=':', lw=.9)
    else:
        if 'mean_dim' in (x, y):
            dimension_lines(ax, study, str(frame.system.iloc[0]), frame, horizontal=y == 'mean_dim',
                            colors=level_colors if factor == 'senset' else None)
        plots.loglog(ax, AXES[x], AXES[y], chem=study.chem_acc_ha if y == 'geom_mean' else None)


def draw_contrast(study: Study, spec: Mapping[str, Any], frame: pd.DataFrame, combos: list[dict[str, Any]], systems: list[str], *,
                  x: str = 'shots', y: str = 'geom_mean') -> Figure:
    """The declaration's panel grid: systems are columns; a single system wraps its panel rows into a grid instead of a thin strip."""
    cells = [(combo, system) for combo in combos for system in systems]
    columns = len(systems) if len(systems) > 1 else min(len(combos), 4)
    fig, axes = plots.grid(-(-len(cells) // columns), columns, panel=(4.4, 3.5))
    for ax, (combo, system) in zip(axes.flat, cells):
        panel = panel_rows(frame[frame.system == system], combo)
        ax.set_title(', '.join([plots.system_title(study, system), *(f'{plots.knob_title(c)} {plots.level_label(v, c)}' for c, v in combo.items())]),
                     fontsize=10)
        if panel.empty:
            ax.set_visible(False)
        else:
            contrast_panel(ax, panel, spec, study, as_bars=bool(spec.get('bars')), x=x, y=y)
    plots.hide_unused(axes, len(cells))
    scorers = list(dict.fromkeys(frame.scorer.dropna())) if 'scorer' in frame else []
    fixed = f'; scorer: {plots.scorer_style(scorers[0])[0]}' if len(scorers) == 1 and spec['factor'] not in ('method', 'scorer') and 'scorer' not in {c for combo in combos for c in combo} else ''
    plots.legend_below(fig, axes, columns=2, title=plots.knob_title(spec['factor']) + fixed)
    return fig


def contrast_figures(study: Study, section: str, data: pd.DataFrame, output: Path) -> list[Made]:
    """One figure per declaration of ``section`` (``ablation``: one knob switched on and off; ``comparison``: categorical variants of a
    knob), with its two cost-axis companions when declared. Written to ``figures/<family>/<section>_<name>``."""
    family, made = CONTRAST_FAMILY[section], []
    for spec in contrast_specs(study, section):
        frame, combos = ablation_grid(spec, data)
        name = contrast_name(section, spec)
        systems = systems_of(study, frame)
        if not systems or not has_contrast(frame, spec):
            print(no_data_note(name, frame, spec))
            continue
        description = spec.get('description', f"Error against shots for each level of {spec['factor']}.")
        selection = f'{section} {spec["name"]}: {filter_text(spec.get("filter", {}))}'
        views = [('', description, {})]
        if spec.get('dimension') and not spec.get('bars'):
            views += [('_vs_dimension', description + ' Error against the diagonalized dimension.', {'x': 'mean_dim'}),
                      ('_dimension', description + ' Diagonalized dimension against shots.', {'y': 'mean_dim'})]
        if spec.get('runtime') and not spec.get('bars') and 't_end_to_end' in frame and frame.t_end_to_end.notna().any():         # a bar figure of errors has no runtime companion
            views += [('_runtime', description + ' Wall time (sample plus processing, geometric mean over replicates) against shots. ' + RUNTIME_CAVEAT,
                       {'y': 'runtime'})]
        for suffix, text, view in views:
            made.append(emit(draw_contrast(study, spec, frame, combos, systems, **view), output, f'{family}/{name}{suffix}', text, frame, selection))
    return made


def ablations(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """One figure per declared ablation (with its cost-axis companions when declared), then the effect sizes of all of
    them and the residual Q-Q plots."""
    return [*contrast_figures(study, 'ablation', data, output), *effects_forest(study, output), *forest(read(output, 'ablation_tests'), output),
            *residual_qq(output)]


def comparisons(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """One figure per declared comparison (categorical variants of one knob: scorers, angle sources, frames, ...), in the diagnostics."""
    return contrast_figures(study, 'comparison', data, output)


def effects_forest(study: Study, output: Path) -> list[Made]:
    """Fold change of every declared level against its reference at each shot budget (and row knob), by system, with the 95%
    interval over independent replicates: one panel per ablation."""
    effects = read(output, 'ablation_by_shots')
    if effects.empty:
        return []
    names = list(dict.fromkeys(effects.ablation))
    columns = min(3, len(names))
    rows = -(-len(names) // columns)
    tallest = max((effects[effects.ablation == n].drop_duplicates([c for c in effects if c not in EFFECT_COLUMNS] + ['shots']).shape[0]
                   for n in names), default=4)
    fig, axes = plots.grid(rows, columns, panel=(4.6, max(3.0, .3 * tallest + 1.0)))
    systems = [s for s in study.systems if s in set(effects.system.astype(str))]
    for ax, name in zip(axes.flat, names):
        g = effects[effects.ablation == name]
        factor, reference = g.factor.iloc[0], g.reference.iloc[0]
        facets = [c for c in g if c not in EFFECT_COLUMNS and g[c].notna().any()]      # the row knobs of this ablation only
        keys = g[facets + ['shots']].drop_duplicates().sort_values(facets + ['shots']).to_records(index=False).tolist()
        levels = list(dict.fromkeys(g.level))
        for i, key in enumerate(keys):
            for si, system in enumerate(systems):
                for li, level in enumerate(levels):
                    match = panel_rows(g[(g.system.astype(str) == system) & (g.level == level)], dict(zip([*facets, 'shots'], key)))
                    if match.empty:
                        continue
                    r = match.iloc[0]
                    y = i + .22 * (si * len(levels) + li - (len(systems) * len(levels) - 1) / 2) / max(len(systems) * len(levels), 1)
                    color = plots.CYCLE[si % len(plots.CYCLE)]
                    ax.plot(r.fold, y, marker='osD^'[li % 4], color=color, ms=4, ls='none',
                            label=plots.system_title(study, system) if li == 0 else None)
                    if pd.notna(r.fold_low):
                        ax.plot([r.fold_low, r.fold_high], [y, y], color=color, lw=.9)
        for li, level in enumerate(levels):
            ax.plot([], [], marker='osD^'[li % 4], color='gray', ms=4, ls='none',
                    label=f'{name}: {plots.level_label(level, factor)} vs {plots.level_label(reference, factor)} (marker: fold = error of the level / error of the reference)')
        ax.set_yticks(range(len(keys)), [', '.join([*(plots.level_label(v, c) for c, v in zip(facets, key[:-1])), shots_label(key[-1])]) for key in keys], fontsize=7)
        ax.invert_yaxis()
        ax.axvline(1, color='gray', ls='--', lw=.8)
        ax.set(xlabel=f'Fold, level / {plots.level_label(reference, factor)} (< 1: level better)')
        ax.xaxis.label.set_fontsize(8)
        plots.fold_axis(ax)
        ax.set_title(name, fontsize=10)
    ax.plot([], [], color='gray', lw=.9, label='line: 95% t-interval of the fold over independent replicates (needs more than 2)')
    ax.plot([], [], color='gray', ls='--', lw=.8, label='dashed vertical line: fold = 1, no effect')
    plots.hide_unused(axes, len(names))
    plots.legend_below(fig, axes, columns=1)
    return [emit(fig, output, 'ablations/effects_by_shots', 'Fold change of the error of every declared ablation level against its reference, at each shot budget and row '
                 'setting, by system (colour), with the 95% interval over independent replicates. Fold < 1: the level has the smaller error than the reference; '
                 'win rate and runtime fold are in the effects table.', effects, 'every declared ablation')]


def forest(tests: pd.DataFrame, output: Path) -> list[Made]:
    """Fold change of every declared ablation level against its reference, with intervals where inference is possible."""
    if tests.empty:
        return []
    tests = tests[tests.fold.gt(0) & np.isfinite(tests.fold) & (tests.level != LEVEL_UNAVAILABLE)].copy()
    tests['level'] = tests.level.map(clean_level)
    if tests.empty:
        return []
    tests = tests.sort_values(['ablation', 'test'], kind='stable', ignore_index=True)
    fig, axes = plots.grid(1, 1, panel=(7.0, max(3.0, .3 * len(tests) + 1.4)))
    ax = axes[0, 0]
    for pos, row in tests.iterrows():
        ols = row.test == 'ols'
        ax.plot(row.fold, pos, 'o' if ols else 's', color=plots.style.CB_BLUE if ols else 'gray', mfc=plots.style.CB_BLUE if ols else 'none')
        if pd.notna(row.get('ci_low')) and pd.notna(row.get('ci_high')):
            ax.plot([row.ci_low, row.ci_high], [pos, pos], '-', color=plots.style.CB_BLUE, lw=1)
        if pd.notna(row.get('q')):
            ax.text(1.02, pos, f'q={row.q:.2g}', transform=ax.get_yaxis_transform(), va='center', fontsize=7)
    ax.set_yticks(range(len(tests)), [f'{r.ablation}: {r.level} vs {plots.level_label(r.reference, r.factor)} ({"OLS" if r.test == "ols" else "paired"})'
                                      for r in tests.itertuples()], fontsize=7)
    ax.invert_yaxis()
    ax.axvline(1, color='gray', ls='--', lw=.8)
    ax.set(xlabel='Error fold, level / reference (< 1: the level has the smaller error)')
    plots.fold_axis(ax)
    ax.tick_params(axis='y', which='minor', left=False)
    ax.plot([], [], 'o', color=plots.style.CB_BLUE, label='filled circle: OLS fold of the level (log-error model with the declared blocks)')
    ax.plot([], [], '-', color=plots.style.CB_BLUE, lw=1, label='blue line: cluster-robust 95% interval (clusters = system x seed; drawn only with at least 10 clusters)')
    ax.plot([], [], 's', color='gray', mfc='none', label='open square: paired fold (geometric mean over clusters of the paired level / reference errors); no interval')
    ax.plot([], [], ' ', label='q (right of each row): BH-adjusted p of the OLS coefficient or of the paired Wilcoxon test')
    ax.plot([], [], '--', color='gray', lw=.8, label='dashed vertical line: fold = 1, no effect')
    plots.legend_below(fig, axes, columns=1)
    return [emit(fig, output, 'ablations/forest', 'Every declared ablation: fold change of the error of each level against its reference (OLS with replicate-clustered intervals, '
                 'and paired estimates). Fold < 1: the level has the smaller error than the reference; win rate and runtime fold are in the effects table.',
                 tests, 'every declared ablation')]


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
        ax.set_title(f'{name}\n' + textwrap.fill(residual_label(rows), 44), fontsize=6)
        ax.set_ylabel('Log-error residual')
    plots.hide_unused(axes, len(names))
    return [emit(fig, output, 'ablations/residual_qq', 'Normal Q-Q plots of each ablation OLS residuals; each panel states the angle sources, rounds, scorers, systems and '
                 'seniority sets whose residuals it pools.', residuals, 'every declared ablation')]


# ── diagnostics ───────────────────────────────────────────────────────────────────────────────

def diagnostics(study: Study, output: Path) -> list[Made]:
    selection = headline_selection(output)
    made = []
    for draw in (round_shares, seniority_shares, runtime, rotation_runtime, spin, lognormality, seniority_weights):
        made += draw(study, output, selection)
    return made


def headline_text(selection: Mapping[str, Any]) -> str:
    return f'declared headline (benchmark.qsense: {filter_text(selection)})'


def largest_budget(frame: pd.DataFrame) -> pd.DataFrame:
    """Each system's rows at its own largest shot budget."""
    return frame[frame.shots == frame.groupby('system').shots.transform('max')] if len(frame) else frame


def round_shares(study: Study, output: Path, selection: Mapping[str, Any]) -> list[Made]:
    """Zero-score states and funded states without new determinants, per adaptive round, at the largest budget."""
    metrics = largest_budget(restrict(read(output, 'round_metrics'), selection))
    if metrics.empty:
        return []
    metrics = add_scorer(metrics)
    systems = systems_of(study, metrics)
    quantities = [('zero_score_share', 'Zero-score fraction of states'), ('funded_zero_new_share', 'Funded states without new determinants'),
                  ('score_max', 'Largest score in the round')]
    fig, axes = plots.grid(len(quantities), len(systems))
    for j, system in enumerate(systems):
        axes[0, j].set_title(f'{plots.system_title(study, system)}, {shots_label(metrics[metrics.system == system].shots.iloc[0])} shots', fontsize=10)
        for i, (column, ylabel) in enumerate(quantities):
            ax = axes[i, j]
            per_replicate = metrics[metrics.system == system].groupby(['scorer', 'rounds', 'replicate', 'round'])[column].mean()
            mean = per_replicate.groupby(['scorer', 'rounds', 'round']).mean().reset_index()
            rounds = sorted(mean.rounds.unique())
            for (scorer, r), g in mean.groupby(['scorer', 'rounds'], sort=False):
                label, color, marker = plots.scorer_style(scorer)
                rows = metrics[(metrics.system == system) & (metrics.scorer == scorer) & (metrics.rounds == r)]
                ax.plot(g['round'], g[column], color=color, marker=marker, markersize=3, ls=plots.LINESTYLES[rounds.index(r) % len(plots.LINESTYLES)],
                        label=plots.curve_label(label, rows, counts=[rows.replicate.nunique()]))
            ax.set(xlabel='Adaptive round', ylabel=ylabel)
            if column == 'score_max':
                ax.set_yscale('log')
            else:
                ax.set_ylim(0, 1)
    plots.legend_below(fig, axes, columns=2)
    return [emit(fig, output, 'diagnostics/round_shares', 'Per adaptive round: zero-score states and funded states that add no determinants (headline scorers).',
                 metrics, headline_text(selection))]


def rotation_runtime(study: Study, output: Path, selection: Mapping[str, Any]) -> list[Made]:
    """Wall time of the processing stage against shots for each post-sampling rotation."""
    runtime = read(output, 'runtime_by_rotation')
    if runtime.empty:
        return []
    systems = systems_of(study, runtime)
    fig, axes = panels(study, systems)
    rotations = list(dict.fromkeys(runtime.pp_rot))
    for j, system in enumerate(systems):
        for k, rotation in enumerate(rotations):
            g = runtime[(runtime.system == system) & (runtime.pp_rot == rotation)]
            plots.curve(axes[0, j], g.shots, g.mean_s, color=plots.CYCLE[k % len(plots.CYCLE)], label=rotation)
        plots.loglog(axes[0, j], SHOTS, 'Processing time per calculation (s)')
    plots.legend_below(fig, axes, title='Post-sampling rotation')
    return [emit(fig, output, 'diagnostics/rotation_runtime', 'Mean processing time per diagonalization against shots for each post-sampling rotation (pooled over scorers, rounds and experiments).',
                 runtime, 'every processed row')]


def seniority_shares(study: Study, output: Path, selection: Mapping[str, Any]) -> list[Made]:
    """Share of the final shots each seniority sector received, against the uniform-over-states share."""
    shares = largest_budget(restrict(read(output, 'sector_shots_summary'), selection))
    if shares.empty:
        return []
    shares = add_scorer(shares)
    systems = systems_of(study, shares)
    fig, axes = panels(study, systems)
    for j, system in enumerate(systems):
        ax = axes[0, j]
        g = shares[shares.system == system]
        sectors = sorted(g.lead_sen.dropna().unique())
        uniform = g.groupby('lead_sen').uniform_share.mean().reindex(sectors)
        entries = [('Uniform over states', '#bbbbbb', uniform, None)]
        rounds = sorted(shares.rounds.dropna().unique())
        for (scorer, r), s in g.groupby(['scorer', 'rounds'], sort=False):
            label, color, _ = plots.scorer_style(scorer)
            entries.append((plots.curve_label(label, s, counts=s.n_replicates), color, s.groupby('lead_sen').cumulative_share.mean().reindex(sectors),
                            HATCHES[rounds.index(r) % len(HATCHES)] if pd.notna(r) else None))
        width = .8 / len(entries)
        for k, (label, color, values, hatch) in enumerate(entries):
            ax.bar(np.arange(len(sectors)) + k * width, values, width, color=color, label=label, hatch=hatch, edgecolor='white')
        ax.set_xticks(np.arange(len(sectors)) + .4 - width / 2, [str(int(s)) for s in sectors])
        ax.set(xlabel='Seniority', ylabel='Share of shots')
    plots.legend_below(fig, axes, columns=2)
    return [emit(fig, output, 'diagnostics/seniority_shot_share', 'Share of the final cumulative shots per seniority sector, against uniform-over-states.',
                 shares, headline_text(selection))]


def runtime(study: Study, output: Path, selection: Mapping[str, Any]) -> list[Made]:
    """Wall time of a sample plus its processing against shots: the declared headline scorers, then every scorer of the main-analysis subset
    in the groups of the benchmark figures (one per angle source by default)."""
    times = read(output, 'runtime_summary')
    times = times[times.metric == 't_end_to_end'] if len(times) else times
    times = times[times.geom_mean.notna()] if len(times) else times
    if times.empty:
        return []
    times, made = add_scorer(times), []

    def draw(name, frame, description, chosen, title=''):
        systems = systems_of(study, frame)
        fig, axes = panels(study, systems)
        if title:
            fig.suptitle(title, fontsize=10)
        styles = line_styles(frame)
        for j, system in enumerate(systems):
            scorer_curves(axes[0, j], frame[frame.system == system], 'shots', 'geom_mean', styles=styles)
            plots.loglog(axes[0, j], SHOTS, RUNTIME)
        plots.legend_below(fig, axes)
        made.append(emit(fig, output, f'diagnostics/{name}', f'{description} {RUNTIME_CAVEAT}', frame, chosen))

    headline = restrict(times, selection)
    if len(headline):
        draw('runtime_vs_shots', headline, 'Wall time of a sample plus its processing against shots (headline scorers).', headline_text(selection))
    options = study.sections.get('benchmark', {}).get('figures', {})
    subset = main_subset(study, select(times, options['filter']) if options.get('filter') else times)
    for suffix, title, group in (figure_groups(subset, by_angles=options.get('by_angles', True), by_scorer=options.get('by_scorer', False)) if len(subset) else []):
        draw(f'runtime_vs_shots{suffix}', group, 'Wall time of a sample plus its processing against shots for every scorer of the main-analysis subset'
             + (f' ({title})' if title else '') + '.', subset_selection(study), title)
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
    several = cells.groupby(['system', 'angles', 'scorer', 'rounds'], dropna=False).condition.nunique().gt(1).any()
    labels = experiment_labels(study)
    fig, axes = plots.grid(1, len(systems), panel=(5.6, .3 * cells.groupby('system').apply(lambda g: len(g[['condition', 'angles', 'scorer', 'rounds']].drop_duplicates()),
                                                                                         include_groups=False).max() + 1.6))
    image = None
    for j, system in enumerate(systems):
        ax, g = axes[0, j], cells[cells.system == system]
        ax.set_title(plots.system_title(study, system), fontsize=10)
        keys = g[['condition', 'angles', 'scorer', 'rounds']].drop_duplicates()
        keys = keys.assign(rank=keys.scorer.map(lambda scorer: order.get(scorer, len(order)))).sort_values(['angles', 'rank', 'rounds'], kind='stable', na_position='first')
        budgets = sorted(g.shots.unique())
        grid = np.full((len(keys), len(budgets)), np.nan)
        for r, key in enumerate(keys.itertuples()):
            row = g[(g.condition == key.condition) & (g.scorer == key.scorer) & (g.angles == key.angles) & (g.rounds.eq(key.rounds) | (g.rounds.isna() & pd.isna(key.rounds)))]
            for c, shots in enumerate(budgets):
                cell = row[row.shots == shots]
                if len(cell):
                    grid[r, c] = cell.fraction.iloc[0]
                    ax.text(c, r, f'{int(cell.n_target.iloc[0])}/{int(cell.n.iloc[0])}', ha='center', va='center', fontsize=7)
        image = ax.imshow(grid, aspect='auto', cmap='RdYlGn', vmin=0, vmax=1)
        ax.set_xticks(range(len(budgets)), [shots_label(b) for b in budgets])
        ax.set_yticks(range(len(keys)), [plots.curve_label(plots.scorer_style(k.scorer)[0], angles=k.angles, rounds=None if pd.isna(k.rounds) else k.rounds)
                                         + (f', {labels.get(k.condition, k.condition)}' if several else '') for k in keys.itertuples()], fontsize=7)
        ax.set(xlabel=SHOTS)
        ax.tick_params(length=0)
    fig.colorbar(image, ax=axes.ravel().tolist(), shrink=.8, label='Fraction of replicates in the target spin state')
    return [emit(fig, output, 'diagnostics/spin', 'Replicates whose reported energy is in the target spin state, per scorer, round count and angle source: colour is the fraction, '
                 'each cell reads k/n (k replicates of n with a known spin whose <S^2> is within 1e-3 of S(S+1); a replicate with any wrong-spin run counts as wrong).',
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
            axes[i, j].set_title(f'{plots.system_title(study, system)}: {scale} error', fontsize=10)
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
    made = [*benchmark(study, data, output), *convergence(study, data, output), *ablations(study, data, output),
            *comparisons(study, data, output), *diagnostics(study, output)]
    provenance = provenance or Provenance.build(study, {})
    (output / 'figures').mkdir(parents=True, exist_ok=True)
    (output / 'csv').mkdir(parents=True, exist_ok=True)
    for entry in made:
        write_figure_tex(output / 'figures' / entry.name, entry.description, provenance.caption(entry.data, entry.selection))
    (output / 'figures' / 'all_figures.tex').write_text(all_figures_tex([entry.name for entry in made]))
    index = pd.DataFrame([(entry.name, entry.description) for entry in made], columns=['figure', 'description'])
    index.to_csv(output / 'csv' / 'figures_index.csv', index=False)
    return index
