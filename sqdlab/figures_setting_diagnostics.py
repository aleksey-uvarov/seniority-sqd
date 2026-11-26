"""The diagnostics of one setting of a grid of runs whose rounds and shots are decided during the run (owner, 2026-11-25;
sqdlab.setting_diagnostics): the shots and the remaining exact weight per UCSF state, the round scores and their distribution, the shots
and new determinants per round and sector, and the error against the funded states.
"""
from __future__ import annotations
from collections.abc import Mapping
from pathlib import Path
from typing import Any
import numpy as np
import pandas as pd
from matplotlib.axes import Axes
from matplotlib import colormaps, rcParams
from matplotlib.ticker import MaxNLocator
from matplotlib.transforms import blended_transform_factory
from . import setting_diagnostics
from . import plots
from . import stats
from .config import Study
from .rounds import SCORE_BIN_EDGES
from .store import read
from .figures_shared import csv_file, emit, ERROR, figure_means, Made, mean_line, SHOTS_IN_THE_ROUND, slug
from .figures_diagnostics import seniority_weights
from .figures_subspace_states_and_round_scores import DISPLAY_FLOOR_LOG10, ROUND_SCORE_TEXT, SCORE_SHORT, seeds_mean_text, share_text
from .figures_configurations import CONFIGURATION_STOP_NOTE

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
