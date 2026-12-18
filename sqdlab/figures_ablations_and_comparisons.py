"""One figure per declared ``[[ablation]]`` (``figures/ablations/``) and ``[[comparison]]`` (``figures/diagnostics/``), and the
ablations' residual Q-Q plots."""
from __future__ import annotations
from collections.abc import Mapping
import textwrap
from pathlib import Path
from typing import Any
import numpy as np
import pandas as pd
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from scipy.stats import probplot
from . import plots
from .analysis import ablation_grid, contrast_rows, has_contrast, no_data_note, panel_rows, shots_label, summarize
from .config import CONTRAST_FAMILY, Study, contrast_name, contrast_specs
from .provenance import contrast_text
from .store import read
from .figures_shared import (AXES, curve_linestyle, dimension_lines, emit, ERROR, error_bar_note, filter_text, HATCHES, line_styles, Made, SHOTS,
                             slug, statistical_and_sampling_figures, systems_of)
from .extension_points import figure_family


def level_text(level: Any, factor: str, rows: pd.DataFrame, counts: pd.Series) -> str:
    """A level's legend entry: the level, then its rows' angle source and rounds (unless the factor) and the replicate count."""
    base = plots.uniform_label(rows.get('senset')) if factor in ('method', 'scorer') and level == 'uniform' else plots.level_label(level, factor)
    return plots.curve_label(f'{base} rounds' if factor == 'rounds' else base, angles=None if factor == 'angles' else rows.get('angles'),
                             rounds=None if factor == 'rounds' else rows.get('rounds'), counts=counts)


def contrast_panel(ax: Axes, frame: pd.DataFrame, spec: Mapping[str, Any], study: Study, *, as_bars: bool, x: str = 'shots',
                   reference: pd.DataFrame | None = None) -> None:
    """Draws one panel: a curve (or bar group) per factor level and ``curves_by`` value, the error against ``x`` (shots or mean dimension).
    reference: uniform sampling of the panel's system, drawn when the panel has one angle source, seniority set and rotation."""
    factor = spec['factor']
    levels = [level for level in spec['levels'] if level in set(frame[factor])]
    if not levels:
        return
    scorer_factor = factor in ('method', 'scorer')
    budgets = sorted(frame.shots.unique())
    by = spec.get('curves_by')          # e.g. the scorer: one colour per value, the levels told apart by line style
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
        if by == 'sector_selection':      # line style: the selection's admission score; marker: the level (a scorer)
            label = f'{plots.level_label(value, by)}, {label}'
            color = plots.CYCLE[g % len(plots.CYCLE)]
            ls, marker = admission_ls, plots.SCORERS[level][2] if level in plots.SCORERS else 'osD^v'[k % 5]
        elif by and factor == 'senset':      # colour: the seniority set; line style: the curve group (e.g. the angle source)
            label = f'{plots.level_label(value, by)}, {label}'
            color = plots.CYCLE[k % len(plots.CYCLE)]
            ls, marker = plots.LINESTYLES[g % len(plots.LINESTYLES)], plots.SCORERS[value][2] if value in plots.SCORERS else 'o'
        elif by == 'rounds':      # colour: the level; line style: the round count (ascending: solid, dashed)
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
        uniform_reference_curve(ax, frame, reference, study, x)
    if as_bars:
        ax.set_xticks(np.arange(len(budgets)) + .4 - .4 / max(len(curves), 1), [shots_label(b) for b in budgets])
        ax.set(yscale='log', xlabel=SHOTS, ylabel=ERROR)
        plots.reference_line(ax, study.chem_acc_ha, plots.CHEMICAL_ACCURACY, vertical=False)
    else:
        if x == 'mean_dim':
            dimension_lines(ax, study, str(frame.system.iloc[0]), frame, colors=level_colors if factor == 'senset' else None)
        plots.loglog(ax, AXES[x], ERROR, chem=study.chem_acc_ha)


def uniform_reference_curve(ax: Axes, frame: pd.DataFrame, reference: pd.DataFrame, study: Study, x: str) -> None:
    """Draws uniform sampling (``reference``) beside a panel's curves when they share one angle source, seniority set and rotation."""
    same = [frame[c].dropna().unique() for c in ('angles', 'senset', 'pp_rot')]
    if not all(len(v) == 1 for v in same):
        return
    uniform_set = study.sections.get('benchmark', {}).get('uniform_senset', same[1][0])
    rows = reference[(reference.angles == same[0][0]) & (reference.senset == uniform_set) & (reference.pp_rot == same[2][0])]
    spin = frame['enforce_spin_symmetry'].dropna().unique() if 'enforce_spin_symmetry' in frame else []
    if len(spin) == 1 and 'enforce_spin_symmetry' in rows:      # uniform solved as the drawn runs (spin-targeted or not), when the study has it
        matching = rows[rows.enforce_spin_symmetry.fillna(False).astype(bool) == bool(spin[0])]
        rows = matching if len(matching) else rows
    if not len(rows):
        return
    summary = summarize(rows, ['shots']).sort_values('shots')
    _, color, marker = plots.scorer_style('uniform')
    plots.curve(ax, summary['shots'] if x == 'shots' else summary[x], summary.error_mean, **plots.uncertainty(summary, x, 'error_mean'),
                color=color, marker=marker, label=plots.curve_label(f'{plots.uniform_label(rows.get("senset"))}, reference',
                                                                    angles=rows.get('angles'), counts=summary.n))


def knob_value_text(column: str, value: Any) -> str:
    """A panel title's knob and value: ``knob = value`` for a number, ``knob value`` otherwise."""
    is_number = isinstance(value, (int, float, np.number)) and not isinstance(value, bool)
    knob, level = plots.knob_title(column), plots.level_label(value, column)
    return f'{knob} = {level}' if is_number else f'{knob} {level}'


def draw_contrast(study: Study, spec: Mapping[str, Any], frame: pd.DataFrame, combos: list[dict[str, Any]], systems: list[str], *,
                  x: str = 'shots', reference: pd.DataFrame | None = None) -> Figure:
    """The declaration's panel grid, systems as columns; a single system wraps its panel rows into a grid."""
    cells = [(combo, system) for combo in combos for system in systems]
    columns = len(systems) if len(systems) > 1 else min(len(combos), 4)
    fig, axes = plots.grid(-(-len(cells) // columns), columns, panel=(4.4, 3.5))
    for ax, (combo, system) in zip(axes.flat, cells):
        panel = panel_rows(frame[frame.system == system], combo)
        ax.set_title(', '.join([plots.system_title(study, system), *(knob_value_text(c, v) for c, v in combo.items())]), fontsize=plots.TITLE_SIZE)
        if panel.empty:
            ax.set_visible(False)
        else:
            contrast_panel(ax, panel, spec, study, as_bars=bool(spec.get('bars')), x=x,
                           reference=None if reference is None else reference[reference.system == system])
    plots.hide_unused(axes, len(cells))
    scorers = list(dict.fromkeys(frame.scorer.dropna())) if 'scorer' in frame else []
    scorer_is_a_panel_knob = 'scorer' in {c for combo in combos for c in combo}
    one_scorer_throughout = len(scorers) == 1 and spec['factor'] not in ('method', 'scorer') and not scorer_is_a_panel_knob
    fixed = f'; shot allocation scorer: {plots.scorer_style(scorers[0])[0]}' if one_scorer_throughout else ''
    plots.legend_below(fig, axes, columns=2, title=plots.knob_title(spec['factor']) + fixed)
    return fig


MAX_PANELS = 6          # a contrast figure with more panels is drawn once per system


def contrast_figures(study: Study, section: str, data: pd.DataFrame, output: Path) -> list[Made]:
    """One figure per declaration of ``section`` (``ablation`` or ``comparison``), and its dimension view when declared."""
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
        # more than MAX_PANELS panels: a figure per system; the facts above still pool every system
        parts = [[system] for system in systems] if len(systems) > 1 and len(systems) * len(combos) > MAX_PANELS else [systems]
        for suffix, text, view in views:
            for part in parts:
                rows, token = frame[frame.system.isin(part)], f'_{slug(part[0])}' if len(parts) > 1 else ''
                made.append(emit(draw_contrast(study, spec, rows, combos, part, reference=uniform, **view), output, f'{folder}/{name}{token}',
                                 text + (f' This figure: {plots.system_title(study, part[0])} (a figure per system).' if token else ''), rows, selection,
                                 view=suffix))
    return made


@figure_family(position=40)
def ablations(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """One figure per declared ablation, then the residual Q-Q plots when asked for (effect sizes: ``tables/ablation_tests``)."""
    return [*contrast_figures(study, 'ablation', data, output), *(residual_qq(output) if statistical_and_sampling_figures(study) else [])]


@figure_family(position=50)
def comparisons(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """One figure per declared comparison (categorical variants of one knob), in the diagnostics."""
    return contrast_figures(study, 'comparison', data, output)


def residual_label(rows: pd.DataFrame) -> str:
    """What one ablation's OLS residuals pool: its angle sources, rounds, scorers, systems and seniority sets."""
    parts = [(prefix, plots.values_text(rows[column], factor)) for column, prefix, factor in
             (('angles', '', 'angles'), ('rounds', 'R=', None), ('scorer', 'scorer ', 'scorer'), ('system', 'system ', None), ('senset', 'set ', None)) if column in rows]
    return '; '.join(f'{prefix}{value}' for prefix, value in parts if value)


def residual_qq(output: Path) -> list[Made]:
    """Normal Q-Q plots of each ablation's OLS residuals, a panel per ablation."""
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
