"""The curated figures of a study: a handful of families, each one function over the run table or the
CSVs the analysis modules wrote, faceted only by the knobs that vary in the data.

    figures/benchmark/     headline scorers and every scorer of the main-analysis subset against UCJ-SQD and HCI (error, dimension, ratio, bars,
                           UCJ reps, HCI seeds)
    figures/convergence/   every scorer and round count of each experiment, on both cost axes
    figures/ablations/     one figure per declared ``[[ablation]]`` (one knob switched on/off), a forest of all of them, residual Q-Q
    figures/diagnostics/   one figure per declared ``[[comparison]]`` (categorical variants of one knob), rounds, per-state allocation, seniority
                           shot share, theta tiers, runtime, spin, log-normality, seniority weights

Most figures have systems as columns; each is written as PDF and PNG, with a ``.tex`` next to it (``sqdlab.provenance``). Curves are
geometric means over independent replicates with a multiplicative-SEM band; every legend entry states the replicate count, the
pair-amplitude (angle) source and the adaptive rounds. Every dimension plot draws dotted lines for the Hilbert-space dimension
and the dimension of the full seniority sectors of the set in use. Nothing is pooled across settings: a setting that varies inside
a panel is an error in the declaration, not something the figure averages over.
"""
from __future__ import annotations
from collections.abc import Mapping
import itertools
from pathlib import Path
from typing import Any, NamedTuple
import numpy as np
import pandas as pd
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from scipy.stats import probplot
from . import plots
from .ablate import EFFECT_COLUMNS, LEVEL_UNAVAILABLE, clean_level
from .analysis import (ablation_grid, add_scorer, main_subset, panel_rows, prepare, restrict, shots_label, summarize,
                       summarize_cells)
from .columns import THETA_COLUMNS
from .benchmark import CURVE
from .config import CONTRAST_FAMILY, Study, contrast_name
from .provenance import Provenance, all_figures_tex, write_figure_tex
from .seniority import dimension_lines as sector_dimension_lines
from .store import headline_selection, read

SHOTS = 'Shots'
ERROR = 'Absolute energy error (Ha)'
DIMENSION = 'Diagonalized dimension'
DIMENSION_COLORS = ('#8c8c8c', '#222222', '#5f5f5f', '#b0b0b0')      # the Hilbert space, then one per seniority set (cycled)
HCI_MARKERS = '.x+*'                                                  # one per orbital frame
SUBSET_KEYS = [*CURVE, 'shots']
HATCHES = (None, '//', 'xx', '..')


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


def line_styles(frame: pd.DataFrame) -> dict[tuple[Any, Any], int]:
    """An index into ``plots.LINESTYLES`` for each (experiment, rounds) of ``frame``, so that a figure's panels draw them alike."""
    pairs = frame[[c for c in ('condition', 'rounds') if c in frame]].drop_duplicates().to_dict('records')
    return {(pair.get('condition'), None if pd.isna(pair.get('rounds')) else pair['rounds']): i for i, pair in enumerate(pairs)}


def scorer_curves(ax: Axes, frame: pd.DataFrame, x: str, y: str, *, sem: str | None = 'geom_sem_factor',
                  experiments: Mapping[str, str] | None = None, styles: Mapping[tuple[Any, Any], int] | None = None) -> None:
    """One curve per (experiment, scorer, rounds, angle source): the scorer sets colour and marker, each experiment and round count
    its line style. The legend entry states the replicates, angle source and rounds; the experiment is named when the frame holds
    several (``experiments`` maps a condition to its label). ``styles`` (from :func:`line_styles` of the whole figure) keeps a line style
    the same in every panel; more than six (experiment, rounds) pairs reuse styles, and then the legend tells the curves apart."""
    keys = [c for c in ('condition', 'scorer', 'rounds', 'angles') if c in frame]
    several = 'condition' in frame and frame['condition'].nunique() > 1
    styles = styles if styles is not None else line_styles(frame)
    for key, g in frame.groupby(keys, dropna=False, sort=False):
        row = dict(zip(keys, key))
        label, color, marker = plots.scorer_style(row['scorer'])
        rounds = None if pd.isna(row.get('rounds')) else row['rounds']
        ls = plots.LINESTYLES[styles.get((row.get('condition'), rounds), 0) % len(plots.LINESTYLES)]
        text = plots.curve_label(label, g)
        if several and experiments:
            text += f', {experiments.get(row["condition"], row["condition"])}'
        plots.curve(ax, g[x], g[y], sem=g[sem] if sem in g else None, label=text, color=color, ls=ls, marker=marker)


def ucj_curve(ax: Axes, frame: pd.DataFrame, x: str, y: str) -> None:
    if frame.empty:
        return
    label, color, marker = plots.UCJ
    plots.curve(ax, frame[x], frame[y], sem=frame['geom_sem_factor'] if 'geom_sem_factor' in frame else None,
                label=plots.curve_label(label, frame, angles='CCSD'), color=color, ls='-.', marker=marker)


def hci_curves(ax: Axes, frame: pd.DataFrame, *, prefix: str = '', ls: str = ':') -> None:
    """One HCI curve per (seed, orbital frame): the seed sets the colour, the frame the marker; one point per declared threshold."""
    frames = list(dict.fromkeys(frame['frame']))
    for (seed, name), g in frame.groupby(['seed', 'frame'], sort=False):
        plots.curve(ax, g['dim'], g['err'], label=f'{prefix}{seed.upper()} seed, {name} frame',
                    color=plots.style.CB_PURPLE if seed == 'hf' else 'gray', ls=ls, marker=HCI_MARKERS[frames.index(name) % len(HCI_MARKERS)])


def dimension_lines(ax: Axes, study: Study, system: str, frame: pd.DataFrame, *, horizontal: bool) -> None:
    """The dotted dimension lines of a dimension plot: the Hilbert space, and the full seniority sectors of the set the drawn rows use
    (one line per set when they use several); vertical for a dimension axis at the bottom, horizontal for one at the side."""
    sensets = frame['senset'].dropna().astype(str) if 'senset' in frame else []
    for (label, value), color in zip(sector_dimension_lines(study, system, sensets), itertools.cycle(DIMENSION_COLORS)):
        (ax.axhline if horizontal else ax.axvline)(value, color=color, ls=':', lw=1.1, label=label)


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

def benchmark(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """Headline scorers and every scorer of the main-analysis subset against UCJ-SQD (best reps) and HCI; nothing is drawn without a
    declared headline."""
    q, best = read(output, 'headline_curves'), read(output, 'headline_ucj_best')
    if q.empty:
        return []
    systems = systems_of(study, q)
    hci, ucj = read(output, 'hci'), read(output, 'ucj_variants')
    comparison = read(output, 'headline_comparison')
    cells = subset_cells(study, data)
    cells = cells[cells.system.isin(systems)] if len(cells) else cells
    labels = experiment_labels(study)
    headline = headline_text(headline_selection(output))
    subset = subset_selection(study)
    made = []

    def one(name, description, draw, *, xlabel, ylabel, source, selection, chem=True, wide=False):
        fig, axes = panels(study, systems, panel=(6.0, 5.0) if wide else (4.0, 3.3))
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
            ucj_curve(ax, sub(best, system), 'shots', 'geom_mean')
        return draw

    def error_vs_dimension(frame):
        styles = line_styles(frame)

        def draw(ax, system):
            g = sub(frame, system)
            scorer_curves(ax, g, 'mean_dim', 'geom_mean', experiments=labels, styles=styles)
            ucj_curve(ax, sub(best, system), 'mean_dim', 'geom_mean')
            hci_curves(ax, sub(hci, system), prefix='HCI, ', ls=':')
            dimension_lines(ax, study, system, g, horizontal=False)
        return draw

    def dimension_vs_shots(ax, system):
        g = sub(q, system)
        scorer_curves(ax, g, 'shots', 'mean_dim')
        ucj_curve(ax, sub(best, system), 'shots', 'mean_dim')
        dimension_lines(ax, study, system, g, horizontal=True)

    one('error_vs_shots', 'Error of the declared headline scorers and best-reps UCJ-SQD against shots.', error_vs_shots(q),
        xlabel=SHOTS, ylabel=ERROR, source=stacked(q, best), selection=headline)
    if len(cells):
        one('error_vs_shots_all_scorers', 'Error of every scorer of the main-analysis subset and best-reps UCJ-SQD against shots.',
            error_vs_shots(cells), xlabel=SHOTS, ylabel=ERROR, source=stacked(cells, best), selection=subset, wide=True)
        one('error_vs_dimension_all_scorers', 'Error of every scorer of the main-analysis subset, best-reps UCJ-SQD and HCI against the '
            'diagonalized dimension, with the Hilbert-space and seniority-sector dimensions.', error_vs_dimension(cells), xlabel=DIMENSION,
            ylabel=ERROR, source=stacked(cells, best, hci), selection=subset, wide=True)
        noamp = cells[cells.scorer == 'en_noamp']
        if len(noamp):
            one('error_vs_dimension_exact_pt_no_amplitude_access', 'Error of exact PT without amplitude access, best-reps UCJ-SQD and HCI against '
                'the diagonalized dimension, with the Hilbert-space and seniority-sector dimensions.', error_vs_dimension(noamp),
                xlabel=DIMENSION, ylabel=ERROR, source=stacked(noamp, best, hci), selection=subset + ', scorer en_noamp')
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
    if len(cells):
        made += bars(study, cells, best, systems, output, labels, subset)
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
                base = f'reps={int(r)}, {"rotated" if rotation != "none" else "unrotated"}, {frame}, {source}' + ('' if pd.isna(tol) else f', tol {tol:g}')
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
         selection: str) -> list[Made]:
    """Geometric-mean error of every scorer of the main-analysis subset, and of UCJ, at every shot budget (grouped bars; hatched: the
    second round count; an experiment is named when a system has several)."""
    fig, axes = panels(study, systems, panel=(6.5, 3.8))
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
            entries.append((plots.curve_label(plots.UCJ[0], b, angles='CCSD'), plots.UCJ[1], b, None))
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
    return [emit(fig, output, 'benchmark/error_by_method_bars', 'Geometric-mean error of every scorer of the main-analysis subset and of UCJ-SQD at each shot budget.',
                 stacked(cells, best), selection)]


# ── convergence ───────────────────────────────────────────────────────────────────────────────

def convergence(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """Every scorer and round count of each experiment of the main-analysis subset, error against shots and against the
    diagonalized dimension. Rows are experiments (never pooled), columns systems; best-reps UCJ-SQD is drawn where it exists."""
    cells = subset_cells(study, data)
    if cells.empty:
        return []
    best = read(output, 'headline_ucj_best')
    systems = systems_of(study, cells)
    labels = experiment_labels(study)
    styles = line_styles(cells)
    declared = list(study.experiments)
    conditions = sorted(set(cells.condition), key=lambda c: declared.index(c) if c in declared else len(declared))
    panels_ = [(c, s) for c in conditions for s in systems if len(cells[(cells.condition == c) & (cells.system == s)])]
    columns = min(max(len(systems), 1), 3) if len(panels_) > 3 else max(len(panels_), 1)
    made = []
    for name, x, label in (('error_vs_shots', 'shots', SHOTS), ('error_vs_dimension', 'mean_dim', DIMENSION)):
        fig, axes = plots.grid(-(-len(panels_) // columns), columns)
        for ax, (condition, system) in zip(axes.flat, panels_):
            ax.set_title(f'{labels.get(condition, condition)}, {plots.system_title(study, system)}', fontsize=9)
            g = cells[(cells.condition == condition) & (cells.system == system)]
            scorer_curves(ax, g, x, 'geom_mean', styles=styles)
            if len(best):
                ucj_curve(ax, best[best.system == system], x, 'geom_mean')
            if x == 'mean_dim':
                dimension_lines(ax, study, system, g, horizontal=False)
            plots.loglog(ax, label, ERROR, chem=study.chem_acc_ha)
        plots.hide_unused(axes, len(panels_))
        plots.legend_below(fig, axes)
        made.append(emit(fig, output, f'convergence/{name}', f'Error against {"shots" if x == "shots" else "the diagonalized dimension"} for every scorer and round '
                         'count of each experiment of the main-analysis subset (one panel per experiment and system).', stacked(cells, best),
                         subset_selection(study)))
    return made


# ── ablations and comparisons ─────────────────────────────────────────────────────────────────

AXES = {'shots': SHOTS, 'geom_mean': ERROR, 'mean_dim': DIMENSION}


def level_text(level: Any, factor: str, rows: pd.DataFrame, counts: Any) -> str:
    """A level's legend entry: the level, then the angle source and rounds of its rows (unless the level is one of them) and the
    replicate count."""
    base = plots.level_label(level, factor)
    return plots.curve_label(f'R={base}' if factor == 'rounds' else base, angles=None if factor == 'angles' else rows.get('angles'),
                             rounds=None if factor == 'rounds' else rows.get('rounds'), counts=counts)


def contrast_panel(ax: Axes, frame: pd.DataFrame, spec: Mapping[str, Any], study: Study, *, as_bars: bool, x: str = 'shots',
                   y: str = 'geom_mean') -> None:
    """One panel: a curve (or a group of bars) per level of the factor, ``y`` against ``x`` (shots or mean dimension), with the two
    dimension lines on a dimension axis."""
    factor = spec['factor']
    levels = [level for level in spec['levels'] if level in set(frame[factor])]
    if not levels:
        return
    scorer_factor = factor in ('method', 'scorer')
    budgets = sorted(frame.shots.unique())
    for k, level in enumerate(levels):
        rows = frame[frame[factor] == level]
        summary = summarize(rows, ['shots']).set_index('shots').reindex(budgets)
        label = level_text(level, factor, rows, summary.n)
        color = plots.scorer_style(level)[1] if scorer_factor and level in plots.SCORERS else plots.CYCLE[k % len(plots.CYCLE)]
        if as_bars:
            width = .8 / len(levels)
            h, s = summary.geom_mean.to_numpy(float), summary.geom_sem_factor.fillna(1.0).to_numpy(float)
            ax.bar(np.arange(len(budgets)) + k * width, h, width, color=color, label=label, yerr=[h - h / s, h * s - h],
                   error_kw={'lw': .7})
        else:
            xs = summary.index if x == 'shots' else summary[x]
            plots.curve(ax, xs, summary[y], sem=summary.geom_sem_factor if y == 'geom_mean' else None, color=color, label=label,
                        marker=plots.SCORERS[level][2] if scorer_factor and level in plots.SCORERS else 'o')
    if as_bars:
        ax.set_xticks(np.arange(len(budgets)) + .4 - .4 / len(levels), [shots_label(b) for b in budgets])
        ax.set(yscale='log', xlabel=SHOTS, ylabel=ERROR)
        ax.axhline(study.chem_acc_ha, color='dimgray', ls=':', lw=.9)
    else:
        if 'mean_dim' in (x, y):
            dimension_lines(ax, study, str(frame.system.iloc[0]), frame, horizontal=y == 'mean_dim')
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
    plots.legend_below(fig, axes, columns=2, title=plots.knob_title(spec['factor']))
    return fig


def contrast_figures(study: Study, section: str, data: pd.DataFrame, output: Path) -> list[Made]:
    """One figure per declaration of ``section`` (``ablation``: one knob switched on and off; ``comparison``: categorical variants of a
    knob), with its two cost-axis companions when declared. Written to ``figures/<family>/<section>_<name>``."""
    family, made = CONTRAST_FAMILY[section], []
    for spec in study.sections.get(section, []):
        frame, combos = ablation_grid(spec, data)
        systems = systems_of(study, frame)
        if not systems:
            continue
        name = contrast_name(section, spec)
        description = spec.get('description', f"Error against shots for each level of {spec['factor']}.")
        selection = f'{section} {spec["name"]}: {filter_text(spec.get("filter", {}))}'
        views = [('', description, {})]
        if spec.get('dimension') and not spec.get('bars'):
            views += [('_vs_dimension', description + ' Error against the diagonalized dimension.', {'x': 'mean_dim'}),
                      ('_dimension', description + ' Diagonalized dimension against shots.', {'y': 'mean_dim'})]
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
                    label=f'{name}: {plots.level_label(level, factor)}, fold against {plots.level_label(reference, factor)}')
        ax.set_yticks(range(len(keys)), [', '.join([*(plots.level_label(v, c) for c, v in zip(facets, key[:-1])), shots_label(key[-1])]) for key in keys], fontsize=7)
        ax.invert_yaxis()
        ax.axvline(1, color='gray', ls='--', lw=.8)
        ax.set(xscale='log', xlabel='Error fold change against the reference')
        ax.xaxis.set_minor_formatter(plots.NullFormatter())
        ax.set_title(name, fontsize=10)
    plots.hide_unused(axes, len(names))
    plots.legend_below(fig, axes, columns=2)
    return [emit(fig, output, 'ablations/effects_by_shots', 'Fold change of the error of every declared ablation level against its reference, at each shot budget and row '
                 'setting, by system, with the 95% interval over independent replicates.', effects, 'every declared ablation')]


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
    ax.set_yticks(range(len(tests)), [f'{r.ablation}: {r.level} ({"OLS" if r.test == "ols" else "paired"})' for r in tests.itertuples()],
                  fontsize=7)
    ax.invert_yaxis()
    ax.axvline(1, color='gray', ls='--', lw=.8)
    ax.set(xscale='log', xlabel='Error fold change against the declared reference (below 1: lower error)')
    ax.xaxis.set_minor_formatter(plots.NullFormatter())
    ax.tick_params(axis='y', which='minor', left=False)
    ax.plot([], [], 'o', color=plots.style.CB_BLUE, label='OLS, replicate-clustered 95% interval')
    ax.plot([], [], 's', color='gray', mfc='none', label='Paired estimate')
    for name, g in tests.groupby('ablation', sort=False):
        factor, reference = g.factor.iloc[0], g.reference.iloc[0]
        ax.plot([], [], ' ', label=f'{name}: fold against {plots.level_label(reference, factor)}')
    plots.legend_below(fig, axes, columns=2)
    return [emit(fig, output, 'ablations/forest', 'Every declared ablation: fold change of the error, OLS with replicate-clustered intervals and paired estimates.',
                 tests, 'every declared ablation')]


def residual_qq(output: Path) -> list[Made]:
    residuals = read(output, 'ablation_residuals')
    if residuals.empty:
        return []
    names = list(dict.fromkeys(residuals.ablation))
    cols = min(4, len(names))
    fig, axes = plots.grid(-(-len(names) // cols), cols, panel=(3.2, 3.0))
    for ax, name in zip(axes.flat, names):
        probplot(residuals[residuals.ablation == name].residual, dist='norm', plot=ax)
        ax.set_title(name, fontsize=9)
        ax.set_ylabel('Log-error residual')
    plots.hide_unused(axes, len(names))
    return [emit(fig, output, 'ablations/residual_qq', 'Normal Q-Q plots of each ablation OLS residuals.', None, 'every declared ablation')]


# ── diagnostics ───────────────────────────────────────────────────────────────────────────────

def diagnostics(study: Study, output: Path) -> list[Made]:
    selection = headline_selection(output)
    made = []
    for draw in (round_shares, state_allocation, seniority_shares, theta_tiers, runtime, rotation_runtime, spin, lognormality, seniority_weights):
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


def state_allocation(study: Study, output: Path, selection: Mapping[str, Any]) -> list[Made]:
    """Score and cumulative shots of every state at the final round of the largest budget, states ranked, against the uniform share."""
    states = read(output, 'state_allocation')
    if states.empty:
        return []
    states = add_scorer(states)
    systems = systems_of(study, states)
    fig, axes = plots.grid(2, len(systems))
    for j, system in enumerate(systems):
        g = states[states.system == system]
        axes[0, j].set_title(f'{plots.system_title(study, system)}, {shots_label(g.shots.iloc[0])} shots', fontsize=10)
        rounds = sorted(g.rounds.dropna().unique())
        for (scorer, r), s in g.groupby(['scorer', 'rounds'], sort=False):
            label, color, _ = plots.scorer_style(scorer)
            ls = plots.LINESTYLES[rounds.index(r) % len(plots.LINESTYLES)] if pd.notna(r) else '-'
            text = plots.curve_label(label, s, counts=s.n_replicates)
            for ax, column in zip(axes[:, j], ('geometric_score', 'mean_shots')):
                values = np.sort(s[column].clip(lower=1e-30).to_numpy())[::-1]
                ax.plot(np.arange(1, len(values) + 1), values, color=color, ls=ls, lw=1.2, label=text)
        uniform = g.uniform_shots.iloc[0]
        axes[1, j].axhline(uniform, color='gray', ls=':', lw=.9, label='Uniform over states')
        for ax, ylabel in zip(axes[:, j], ('Geometric-mean score', 'Cumulative shots')):
            ax.set(xscale='log', yscale='log', xlabel='State rank', ylabel=ylabel)
    plots.legend_below(fig, axes, columns=2)
    return [emit(fig, output, 'diagnostics/state_allocation', 'Score and cumulative shots of each state after the last round of the largest budget (states ranked, '
                 'geometric mean / mean over replicates), against the uniform share.', states, headline_text(selection))]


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


def theta_tiers(study: Study, output: Path, selection: Mapping[str, Any]) -> list[Made]:
    """How each experiment's EN-CSF angles were assigned: direct, donor, pool, or discarded."""
    theta = read(output, 'theta_tiers')
    tiers = [c for c in THETA_COLUMNS if c in theta]
    if theta.empty or not tiers or not theta[tiers].notna().any().any():
        return []
    theta = theta[theta[tiers].notna().any(axis=1)].groupby(['condition', 'system'], sort=False)[tiers].mean().reset_index()
    fig, axes = plots.grid(1, 1, panel=(7.0, max(2.5, .35 * len(theta) + 1.2)))
    ax = axes[0, 0]
    left = np.zeros(len(theta))
    for tier, color in zip(tiers, plots.CYCLE):
        values = theta[tier].fillna(0).to_numpy(float)
        ax.barh(np.arange(len(theta)), values, left=left, color=color, label=tier.removeprefix('theta_'))
        left += values
    ax.set_yticks(np.arange(len(theta)), [f'{c}, {plots.system_title(study, s)}' for c, s in zip(theta.condition, theta.system)], fontsize=7)
    ax.invert_yaxis()
    ax.set(xlabel='Angle assignments per sample (mean)')
    plots.legend_below(fig, axes, columns=4)
    return [emit(fig, output, 'diagnostics/theta_tiers', 'EN-CSF angle assignments by tier (direct, donor, pool, discarded) per experiment.', theta, 'every sampled experiment')]


def runtime(study: Study, output: Path, selection: Mapping[str, Any]) -> list[Made]:
    times = restrict(read(output, 'runtime_summary'), selection)
    times = times[times.metric == 't_end_to_end'] if len(times) else times
    if times.empty or not times.geom_mean.notna().any():
        return []
    times = add_scorer(times)
    systems = systems_of(study, times)
    fig, axes = panels(study, systems)
    for j, system in enumerate(systems):
        scorer_curves(axes[0, j], times[times.system == system], 'shots', 'geom_mean')
        plots.loglog(axes[0, j], SHOTS, 'Wall time per calculation (s)')
    plots.legend_below(fig, axes)
    return [emit(fig, output, 'diagnostics/runtime_vs_shots', 'Wall time of a sample plus its processing against shots (headline scorers).', times,
                 headline_text(selection))]


def spin(study: Study, output: Path, selection: Mapping[str, Any]) -> list[Made]:
    """<S^2> of the reported energy against shots; hollow markers flag budgets with a wrong-spin energy."""
    spins = restrict(read(output, 'spin'), selection)
    if spins.empty or not spins.S2_headline.notna().any():
        return []
    systems = systems_of(study, spins)
    fig, axes = panels(study, systems)
    for j, system in enumerate(systems):
        ax = axes[0, j]
        target = study.systems[system].spin * (study.systems[system].spin + 1)
        rounds = sorted(spins[spins.system == system].rounds.dropna().unique())
        for (scorer, r), g in spins[spins.system == system].groupby(['scorer', 'rounds'], sort=False, dropna=False):
            label, color, marker = plots.scorer_style(scorer)
            by = g.groupby('shots').agg(S2=('S2_headline', 'mean'), wrong=('spin_mismatch', 'any'))
            per_shot = g.groupby('shots').replicate.nunique()
            ax.plot(by.index, by.S2, color=color, ls=plots.LINESTYLES[rounds.index(r) % len(plots.LINESTYLES)] if pd.notna(r) else '-', lw=1,
                    label=plots.curve_label(label, g, counts=per_shot))
            ax.plot(by.index[~by.wrong], by.S2[~by.wrong], color=color, marker=marker, ls='none', markersize=4)
            ax.plot(by.index[by.wrong], by.S2[by.wrong], color=color, marker=marker, ls='none', markersize=6, mfc='none')
        ax.axhline(target, color='gray', ls='--', lw=.8, label='Target <S$^2$>')
        ax.set(xscale='log', xlabel=SHOTS, ylabel=r'$\langle S^2\rangle$ of the reported energy')
    plots.legend_below(fig, axes)
    return [emit(fig, output, 'diagnostics/spin', 'Mean <S^2> of the reported energy against shots; hollow markers: some replicate has the wrong spin.', spins,
                 headline_text(selection))]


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
    return [emit(fig, output, 'diagnostics/seniority_weights', 'Probability weight in each seniority sector of the FCI ground state and of the DMRG ground states at low bond '
                 'dimension, per orbital frame (bars; linear scale above, logarithmic below).', weights,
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
