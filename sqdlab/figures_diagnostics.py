"""The diagnostics figures of the declared headline (``figures/diagnostics/``): round shares, the error against the funded UCSF states,
the shots and new determinants per round and seniority sector, the seniority shot shares, the runtime, the wrong-spin heat map, the
log-normality check and the seniority weights of the FCI and DMRG states. ``figures.diagnostics`` draws them with the figures of the
subspace states and round scores.
"""
from __future__ import annotations
from collections.abc import Mapping
import os
import textwrap
from pathlib import Path
from typing import Any
import numpy as np
import pandas as pd
from matplotlib import colormaps
from matplotlib.ticker import MaxNLocator
from scipy.stats import probplot
from . import plots
from . import stats
from .analysis import add_scorer, panel_rows, restrict, separating_knobs, shots_label
from .diagnose import SPIN_CELL
from .dmrg import describe as describe_dmrg
from .config import Study
from .rounds import sector_share_summary
from .store import read, read_rounds
from .figures_shared import (admission_scorers, curve_linestyle, emit, ERROR, experiment_labels, figure_means, HATCHES, headline_text, line_styles,
                             Made, RUNTIME, RUNTIME_CAVEAT, scorer_curves, SHOTS, SHOTS_IN_THE_ROUND, slug, subset_selection, systems_of)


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
