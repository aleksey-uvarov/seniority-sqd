"""The diagnostics of one setting of a grid: shots and remaining exact weight per UCSF state, round scores, sector shots and new
determinants per round, and the error against the funded states.
"""
from __future__ import annotations
from collections.abc import Callable, Mapping
from pathlib import Path
from typing import Any, NamedTuple
import numpy as np
import pandas as pd
from numpy.typing import ArrayLike
from matplotlib.axes import Axes
from matplotlib import colormaps, rcParams
from matplotlib.ticker import MaxNLocator
from matplotlib.transforms import blended_transform_factory
from matplotlib.typing import ColorType
from . import setting_diagnostics
from . import plots
from . import stats
from .config import Study
from .rounds import SCORE_BIN_EDGES
from .store import read
from .figures_shared import (csv_file, emit, eps_text, ERROR, figure_means, final_error_star, hci_curves, hci_options, Made, mean_line,
                             SECTOR_NEW_DETERMINANTS, sector_round_axis, SECTOR_SHOTS_DRAWN, slug, systems_of)
from .figures_diagnostics import seniority_weights
from .figures_subspace_states_and_round_scores import (binned_score_counts, DISPLAY_FLOOR_LOG10, ROUND_SCORE_TEXT, seeds_mean_text,
                                                       share_text)
from .figures_configurations import CONFIGURATION_STOP_NOTE
from .extension_points import figure_family

SENIORITY_COLORS = 'viridis'        # a state's or sector's lead seniority, as the sector figures colour it
STATE_RANK = 'UCSF state, ranked by its exact weight (largest first)'


class RoundScoreView(NamedTuple):
    """How the round-score figures draw one round score."""
    name: str                   # as the axes name it
    unit: str
    square_root: bool           # drawn as its square root, the admission threshold on it


class SystemRuns(NamedTuple):
    """One system's runs of a setting: a panel (column) of the figures that draw every system together."""
    system: str
    run_ids: set[int]
    rows: pd.DataFrame


def systems_token(systems: list[SystemRuns]) -> str:
    """The file-name suffix of a figure of ``systems``: the system's slug for one, nothing for several (they share the figure)."""
    return f'_{slug(systems[0].system)}' if len(systems) == 1 else ''


def systems_title(study: Study, systems: list[SystemRuns]) -> str:
    """The systems of a figure as plain text, for its caption."""
    return ', '.join(plots.system_title(study, s.system) for s in systems)


def seed_counts(systems: list[SystemRuns], seeds: Mapping[str, int]) -> tuple[str, ...]:
    """The box line of the seed counts: one number when the systems agree, else a count per system."""
    counts = {s.system: seeds[s.system] for s in systems}
    if len(set(counts.values())) == 1:
        return (f'Seeds: {next(iter(counts.values()))}',)
    return ('Seeds: ' + ', '.join(f'{system} {n}' for system, n in counts.items()),)


ROUND_SCORE_VIEWS: dict[str, RoundScoreView] = {
    'score': RoundScoreView('PT allocation score', 'Ha', False),
    'admission_support_residual_norm': RoundScoreView(r'$\sqrt{D_\mathrm{res}}$', 'Ha', True),
    'admission_two_state_energy_lowering': RoundScoreView(r'$D_\mathrm{2state}$', 'Ha', False)}
# the sector figures: the sector_shots column, its axis label and the caption's words for it
SECTOR_QUANTITIES: tuple[tuple[str, str, str], ...] = (SECTOR_SHOTS_DRAWN, SECTOR_NEW_DETERMINANTS)


def seniority_color(sen: float, seniorities: list[float]) -> np.ndarray:
    """The RGBA colour of a lead seniority, the same in every figure: viridis over the even seniorities 0 to max(10, ``seniorities``)."""
    scale = list(range(0, int(max([10, *seniorities])) + 1, 2))
    return colormaps[SENIORITY_COLORS](np.linspace(0, .9, len(scale)))[scale.index(int(sen))]


ZERO_BAND = .05          # the bottom share of a log axis kept for the zeros of a per-state figure


def at_the_bottom(ax: Axes, x: ArrayLike, *, marker: str, color: ColorType, label: str | None = None, hollow: bool = False) -> None:
    """Draw zeros (or values below precision) at ``x`` in the band :func:`zero_band` keeps: a log axis cannot draw them."""
    x = np.asarray(x, float)
    ax.plot(x, np.full(len(x), ZERO_BAND / 2), ls='none', marker=marker, markersize=4.5, color=color, mfc='none' if hollow else color,
            clip_on=False, transform=blended_transform_factory(ax.transData, ax.transAxes), label=label, zorder=4)


def zero_band(ax: Axes, smallest: float | None = None) -> None:
    """Keep the bottom :data:`ZERO_BAND` of a log y axis for zeros: the lower limit moved below the data, a dotted line, a tick 0.

    ``smallest``: the lowest value the panel may draw (else its data's)."""
    low, high = np.log10(ax.get_ylim())
    lowest = np.log10(smallest) if smallest else np.log10(max(ax.dataLim.y0, 10 ** low))
    room = 1.6 * ZERO_BAND
    ax.set_ylim(bottom=10 ** min(low, (lowest - room * high) / (1 - room)))
    ax.plot([0, 1], [ZERO_BAND, ZERO_BAND], transform=ax.transAxes, color='lightgray', ls=':', lw=.8)
    ax.text(-.008, ZERO_BAND / 2, '0', transform=ax.transAxes, ha='right', va='center', fontsize=rcParams['ytick.labelsize'])


def ranked_states(states: pd.DataFrame) -> pd.DataFrame:
    """Per UCSF state over the seeds: exact weight, lead seniority, rank (1: largest weight), shot and missing-weight means and SDs, counts."""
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


def states_by_seniority(ax: Axes, ranked: pd.DataFrame, shown: pd.Series, column: str, label: str) -> None:
    """Draw ``column`` against the rank, with its one-SD bar ``<column>_sd``, for the states where ``shown``, coloured by lead seniority.

    ``label``: the legend entry, followed by the seniority."""
    seniorities = sorted(ranked.lead_sen.unique())
    for sen, g in ranked[shown].groupby('lead_sen'):
        color = seniority_color(sen, seniorities)
        ax.plot(g['rank'], g[column], ls='none', marker='o', markersize=4, color=color, label=f'{label} {int(sen)}')
        plots.error_bars(ax, g['rank'], g[column], yerr=g[f'{column}_sd'].fillna(0), color=color)


def setting_shots_per_state(study: Study, output: Path, group: Mapping[str, Any], system: str, ranked: pd.DataFrame, rows: pd.DataFrame,
                            notes: tuple[str, ...], replicates: tuple[str, ...]) -> Made:
    """The figure of each UCSF state's total shots in a run (mean over the seeds, one-SD bars) against its exact-weight rank."""
    fig, axes = plots.grid(1, 1, panel=(9.0, 4.6))
    ax = axes[0, 0]
    states_by_seniority(ax, ranked, ranked.shots > 0, 'shots', 'Seniority')
    none = ranked[ranked.shots == 0]
    if len(none):
        at_the_bottom(ax, none['rank'], marker='x', color='dimgray', label='No shots in any seed (in the band labelled 0)')
    floor_line(ax, ranked)
    ax.set(xscale='log', yscale='log', xlabel=STATE_RANK, ylabel='Shots to the state in the run')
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
    """The figure of each UCSF state's exact weight and the part the runs never diagonalized (mean over the seeds), against its rank."""
    floor = setting_diagnostics.EXACT_WEIGHT_FLOOR
    fig, axes = plots.grid(1, 1, panel=(9.0, 4.6))
    ax = axes[0, 0]
    shown = ranked[ranked.exact_weight >= floor]
    ax.plot(shown['rank'], shown.exact_weight, color='dimgray', lw=1.0, marker='.', markersize=3, label='Exact weight of the state (FCI ground state)')
    states_by_seniority(ax, ranked, ranked.missing >= floor, 'missing', 'Missing: seniority')
    nothing = ranked[ranked.missing == 0]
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
    """Per state and round, over every seed: the mean, SD and zero count of the missing exact weight; and the seeds running per round.

    A seed that has ended keeps the space of its last round."""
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


def round_color(number: int, last: int) -> tuple[float, float, float, float]:
    """A round's colour, early rounds dark (plasma, as the round-score distributions)."""
    return colormaps['plasma'](.85 * (number - 1) / max(last - 1, 1))


def running_text(running: pd.Series) -> str:
    """The seeds still running in each round, exact (``round 1: 7; ...; round 7: 2``)."""
    return '; '.join(f'round {int(r)}: {int(n)}' for r, n in running.items())


def rounds_without_an_export_text(by_round: pd.DataFrame) -> str:
    """The rounds missing from the runs' round_psi0 files (no state funded: the space before carries on), with their seed counts."""
    absent = by_round[by_round.space_of_round != by_round['round']].groupby('round').run.nunique()
    return ('Rounds without an export (the run funded no state; its space is the round before\'s): '
            + '; '.join(f'round {int(r)} in {int(n)} seeds' for r, n in absent.items()) + '. ') if len(absent) else ''


def setting_remaining_weight_by_round(study: Study, output: Path, group: Mapping[str, Any], system: str, ranked: pd.DataFrame,
                                      by_round: pd.DataFrame, rows: pd.DataFrame, notes: tuple[str, ...], replicates: tuple[str, ...]) -> Made:
    """The figure of the exact weight each UCSF state still misses after every round: means over every seed, one colour per round."""
    floor = setting_diagnostics.EXACT_WEIGHT_FLOOR
    means, running = missing_by_round(by_round, ranked)
    last = int(running.index.max())
    fig, axes = plots.grid(1, 1, panel=(9.0, 5.0))
    ax = axes[0, 0]
    shown = ranked[ranked.exact_weight >= floor]
    ax.plot(shown['rank'], shown.exact_weight, color='dimgray', lw=1.0, label='Exact weight of the state (FCI ground state)', zorder=1)
    # a state goes in the zero band once, at the first round after which (almost) nothing of it is missing;
    # a state whose exact weight is below the floor has nothing to miss: not drawn
    first_without = means[(means.missing < floor) & (means.exact_weight >= floor)].groupby('open_shell_orbitals')['round'].min()
    rises = int((means.sort_values('round').groupby('open_shell_orbitals').missing.diff() > setting_diagnostics.CHECK_TOLERANCE).sum())
    drawn = []
    for number, g in means.groupby('round'):
        color = round_color(int(number), last)
        # a state's rounds side by side within its rank, only where some of it is diagonalized
        dodge = .8 * (int(number) - (last + 1) / 2) / max(last, 1)
        g = g.assign(x=g['rank'] + dodge)
        left = g[(g.missing >= floor) & (g.missing < g.exact_weight * (1 - 1e-9))]
        nothing = g[g.open_shell_orbitals.map(first_without) == number]
        if left.empty and nothing.empty:
            continue                                                         # a round that changes nothing: no legend entry
        drawn.append(int(number))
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
    """The means of :func:`setting_remaining_weight_by_round` as a heat map: a column per state, a row per round, log10 of the missing share."""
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


def setting_round_scores(study: Study, output: Path, group: Mapping[str, Any], systems: list[SystemRuns], rows: pd.DataFrame,
                         notes: tuple[str, ...], replicates: tuple[str, ...]) -> Made | None:
    """Each round score per adaptive round: its mean and median over the states, a figure mean over the seeds; D_res as its root (Ha).
    A row per score, a column per system."""
    statistics = read(output, 'round_score_statistics')
    statistics = statistics[statistics.run.isin(set().union(*(s.run_ids for s in systems)))] if len(statistics) else statistics
    if statistics.empty:
        return None
    statistics = statistics.copy()
    rooted = statistics.score.isin([score for score, view in ROUND_SCORE_VIEWS.items() if view.square_root])
    statistics.loc[rooted, ['mean', 'median']] = np.sqrt(statistics.loc[rooted, ['mean', 'median']].clip(lower=0))
    scores = [c for c in ROUND_SCORE_TEXT if c in set(statistics.score)]
    fig, axes = plots.grid(len(scores), len(systems), panel=(4.4, 3.6), sharey='row')
    for column, here in enumerate(systems):
        mine = statistics[statistics.run.isin(here.run_ids)]
        for row, score in enumerate(scores):
            ax, cell = axes[row, column], mine[mine.score == score]
            for name, ls, marker in (('mean', '-', 'o'), ('median', '--', 's')):
                if len(cell):
                    mean_line(ax, cell, 'round', name, color='#1F51FF', ls=ls, marker=marker, markersize=3.5, hollow=name == 'median')
            short, unit, square_root = ROUND_SCORE_VIEWS[score]
            if square_root and 'admission_threshold' in group['held']:
                plots.reference_line(ax, float(np.sqrt(group['held']['admission_threshold'])), 'admission threshold', vertical=False)
            ax.set(yscale='log', xlabel='Adaptive round', ylabel=f'{short} ({unit})' if column == 0 else '')
            ax.xaxis.set_major_locator(MaxNLocator(integer=True))
            if row == 0:
                ax.set_title(plots.system_title(study, here.system), fontsize=plots.TITLE_SIZE)
    axes[0, 0].plot([], [], ls='-', marker='o', color='gray', label='mean over the states of the round')
    axes[0, 0].plot([], [], ls='--', marker='s', mfc='none', color='gray', label='median over the states of the round')
    plots.legend_below(fig, axes, columns=2)
    description = (f'{systems_title(study, systems)}, {group["title"]}: the round scores per adaptive round, the mean (solid) and the median (dashed) '
                   'over the states of the round, a column per system: ' + '; '.join(ROUND_SCORE_TEXT[s].description for s in scores)
                   + '. D_res is drawn as its square root (Ha): '
                   'the median exactly, the mean as the square root of the mean D_res; the admission threshold on it is the dotted line. '
                   + (f'A median of {ROUND_SCORE_TEXT["admission_support_residual_norm"].short} at or below 1e-8 Ha '
                      '(D_res at or below 1e-16 Ha$^2$) is a numerical '
                      'zero: more than half the round\'s candidates are symmetry-forbidden couplings. ' if (statistics.loc[rooted, 'median'] <= 1e-8).any() else '')
                   + f'{seeds_mean_text().capitalize()}; a seed stops after its own last round, so a later round is a mean over the seeds still running. '
                   f'Per run and round: {csv_file("round_score_statistics")}.')
    return emit(fig, output, f'diagnostics/{group["name"]}_round_scores{systems_token(systems)}', description, rows, notes=notes,
                replicates=replicates, result=False)


def setting_score_distribution(study: Study, output: Path, group: Mapping[str, Any], systems: list[SystemRuns], rows: pd.DataFrame,
                               notes: tuple[str, ...], replicates: tuple[str, ...]) -> Made | None:
    """Per round score, the share of each round's states (seeds pooled) in each quarter decade, a line per round; D_res as its root.
    A row per score, a column per system."""
    histogram = read(output, 'setting_diagnostics_score_histogram')
    histogram = histogram[(histogram.setting == group['name']) & histogram.run.isin(set().union(*(s.run_ids for s in systems)))] if len(histogram) else histogram
    if histogram.empty:
        return None
    scores = [c for c in ROUND_SCORE_TEXT if c in set(histogram.score)]
    last = int(histogram['round'].max())
    first = int(np.searchsorted(SCORE_BIN_EDGES, DISPLAY_FLOOR_LOG10 - 1e-9))          # the first bin drawn
    fig, axes = plots.grid(len(scores), len(systems), panel=(4.4, 3.6))
    hidden = {}
    for column, here in enumerate(systems):
        mine = histogram[histogram.run.isin(here.run_ids)]
        for row, score in enumerate(scores):
            ax = axes[row, column]
            short, unit, square_root = ROUND_SCORE_VIEWS[score]
            cell, factor = mine[mine.score == score], .5 if square_root else 1.0
            for r, rounds in cell.groupby('round'):
                binned, total = binned_score_counts(rounds)
                hidden[(here.system, score, int(r))] = binned[:first].sum() / total
                shown = np.flatnonzero(binned[first:]) + first
                color = round_color(int(r), last)
                if len(shown):
                    ax.stairs(binned[shown[0]:shown[-1] + 1] / total, 10 ** (factor * SCORE_BIN_EDGES[shown[0]:shown[-1] + 2]), color=color, label=f'Round {int(r)}')
            if square_root and 'admission_threshold' in group['held']:
                plots.reference_line(ax, float(np.sqrt(group['held']['admission_threshold'])), 'admission threshold', vertical=True)
            ax.set(xscale='log', xlabel=f'{short} ({unit})', ylabel='Fraction of the round\'s states' if column == 0 else '')
            if row == 0:
                ax.set_title(plots.system_title(study, here.system), fontsize=plots.TITLE_SIZE)
    plots.legend_below(fig, axes, columns=min(last, 6))
    counted = '; '.join(f'{plots.system_title(study, system)} {ROUND_SCORE_VIEWS[s].name} round {r}: {share_text(v)}'
                        for (system, s, r), v in hidden.items() if v)
    description = (f'{systems_title(study, systems)}, {group["title"]}: the distribution of each round score over the states of each adaptive round, a column per system '
                   '(the rows of every seed pooled; bins of a quarter decade; a line per round, early rounds dark): '
                   + '; '.join(ROUND_SCORE_TEXT[s].description for s in scores)
                   + '. D_res as its square root (Ha); the dotted line: the admission threshold on it. '
                   f'Scores at or below 1e-16 (numerical zeros) are not drawn' + (f': {counted}' if counted else '') + '. '
                   f'Counts per run and round: {csv_file("setting_diagnostics_score_histogram")}.')
    return emit(fig, output, f'diagnostics/{group["name"]}_round_score_distribution{systems_token(systems)}', description, rows, notes=notes,
                replicates=replicates, result=False)


def setting_sector_rounds(study: Study, output: Path, group: Mapping[str, Any], systems: list[SystemRuns], rows: pd.DataFrame,
                          notes: tuple[str, ...], replicates: tuple[str, ...]) -> list[Made]:
    """Two figures: the shots drawn and the new determinants per adaptive round and lead seniority (mean over the seeds, one-SD bars); a panel per system."""
    sectors = read(output, 'sector_shots')
    sectors = sectors[sectors.run.isin(set().union(*(s.run_ids for s in systems)))] if len(sectors) else sectors
    if sectors.empty:
        return []
    seniorities = sorted(sectors.lead_sen.dropna().unique())
    made = []
    for column, ylabel, what in SECTOR_QUANTITIES:
        fig, axes = plots.grid(1, len(systems), panel=(6.0, 4.2), sharey=True)
        for ax, here in zip(axes[0], systems):
            for sen, g in sectors[sectors.run.isin(here.run_ids)].groupby('lead_sen'):
                mean = g.groupby('round')[column].agg(['mean', 'std'])
                color = seniority_color(sen, seniorities)
                ax.plot(mean.index, mean['mean'], color=color, marker='o', markersize=3.5, label=f'Seniority {int(sen)}')
                plots.error_bars(ax, mean.index, mean['mean'], yerr=mean['std'].fillna(0), color=color)
            sector_round_axis(ax, ylabel if ax is axes[0, 0] else '')
            ax.set_title(plots.system_title(study, here.system), fontsize=plots.TITLE_SIZE)
        plots.legend_below(fig, axes, columns=min(len(seniorities), 4))
        made.append(emit(fig, output, f'diagnostics/{group["name"]}_sector_{column}{systems_token(systems)}',
                         f'{systems_title(study, systems)}, {group["title"]}: per adaptive round and lead seniority sector, the {what}, the arithmetic mean '
                         'over the seeds with one-SD error bars (a seed that stopped earlier is not in the later rounds), a panel per system; symmetric log scale, linear below 1, so '
                         f'a zero is drawn at zero. Per run, round and sector: {csv_file("sector_shots")}.', rows, notes=notes, replicates=replicates, result=False))
    return made


FUNDED_STATES_AXIS = 'UCSF states funded so far'
# the x axis once HCI is drawn: HCI funds no state, its space reaches some (owner, 2026-12-10; UCJ-SQD dropped: "misleading")
FUNDED_OR_REACHED_STATES_AXIS = 'UCSF states funded so far\n(HCI: with a determinant in its space)'
HCI_SEED_COLOURS = {'hf': 'pink', 'af': 'grey'}        # figures_shared.hci_curves' colours, as a caption names them


def hci_against_ucsf_states_text(study: Study, systems: list[SystemRuns], hci: pd.DataFrame, total_states: Mapping[str, int]) -> str:
    """The caption's sentences on the HCI curves of :func:`setting_error_vs_funded`; empty when none is drawn."""
    if hci.empty:
        return ''
    colours = '; '.join(f'{HCI_SEED_COLOURS.get(seed, seed)}: {seed.upper()} seed' for seed in dict.fromkeys(hci.seed))
    text = ('HCI funds no state: its UCSF states are the open-shell patterns (alpha XOR beta string) among the determinants of its final '
            f'variational space, SQuAD\'s those it gave shots to. HCI (as in the benchmark figures; {colours}), one point per selection '
            f'threshold of {csv_file("hci")} (lowest root of any spin): its error against those UCSF states, each state rebuilt by the same '
            'PyCI calculation and checked against the dimension and energy (1e-8 Ha) of its row. ')
    ranges = []
    for here in systems:
        mine = hci[hci.system.astype(str) == here.system]
        parts = [f'{seed.upper()} seed {g.ucsf_states.min():.0f} to {g.ucsf_states.max():.0f} ($\\epsilon$ {eps_text(g.eps.max())} to '
                 f'{eps_text(g.eps.min())})' for seed, g in mine.groupby('seed', sort=False)]
        if parts:
            ranges.append(f'{plots.system_title(study, here.system)} (of {total_states.get(here.system, 0):,} UCSF states): ' + ', '.join(parts))
    return text + 'HCI\'s UCSF states: ' + '; '.join(ranges) + '. '



def setting_error_vs_funded(study: Study, output: Path, group: Mapping[str, Any], systems: list[SystemRuns], rows: pd.DataFrame,
                            notes: tuple[str, ...], replicates: tuple[str, ...]) -> Made | None:
    """Per round, the error of the round's solve (figure mean over the seeds) against the mean UCSF states funded; the final error a star.
    Beside it, HCI against the UCSF states of its variational space. A panel per system."""
    metrics, runs_table, links = read(output, 'round_metrics'), read(output, 'round_runs'), read(output, 'round_run_links')
    every_run = set().union(*(s.run_ids for s in systems))
    metrics = metrics[metrics.run.isin(every_run)] if len(metrics) else metrics
    if metrics.empty or 'E0' not in metrics:
        return None
    metrics = metrics.merge(runs_table[['run', 'E_ref']], on='run', how='left')
    metrics = metrics.assign(round_error=(metrics.E0 - metrics.E_ref).abs())
    listed_all = read(output, 'setting_diagnostics_runs')
    names = [s.system for s in systems]
    hci = setting_diagnostics.hci_ucsf_states(study, output)
    hci = hci[hci.system.astype(str).isin(names)] if len(hci) else hci
    states_all = read(output, 'setting_diagnostics_states')
    total_states = (states_all.assign(open_shell_orbitals=states_all.open_shell_orbitals.fillna('')).groupby(states_all.system.astype(str))
                    .open_shell_orbitals.nunique().to_dict() if len(states_all) else {})
    fig, axes = plots.grid(1, len(systems), panel=(6.0, 4.6), sharey=True)
    color, in_target, seeds, targets = '#1F51FF', 0, 0, []
    for ax, here in zip(axes[0], systems):
        mine = metrics[metrics.run.isin(here.run_ids)]
        if mine.empty:
            continue
        mean = mine.groupby('round').agg(funded=('n_funded_cumulative', 'mean'), funded_sd=('n_funded_cumulative', 'std')).join(
            figure_means(mine, 'round', 'round_error').set_index('round'))
        ax.plot(mean.funded, mean.error_mean, color=color, marker='o', markersize=4, label='SQuAD: error of the round\'s solve (before the rotation)')
        plots.error_bars(ax, mean.funded, mean.error_mean, ylow=mean.error_low, yhigh=mean.error_high, xerr=mean.funded_sd.fillna(0), color=color)
        final = links[links.run.isin(here.run_ids)].final_error.dropna() if len(links) else pd.Series(dtype=float)
        if len(final):
            final_error_star(ax, mean.funded.iloc[-1], final, color, markersize=9, label='SQuAD: final reported error (after the rotation)')
        mine_hci = hci[hci.system.astype(str) == here.system] if len(hci) else hci
        hci_curves(ax, mine_hci.assign(dim=mine_hci.ucsf_states), ls=':', **hci_options(study))
        axis = FUNDED_OR_REACHED_STATES_AXIS if len(hci) else FUNDED_STATES_AXIS
        plots.loglog(ax, axis, ERROR if ax is axes[0, 0] else '', chem=study.chem_acc_ha)
        listed = listed_all[listed_all.run.isin(here.run_ids)].states.mean() if len(listed_all) else np.nan
        if np.isfinite(listed):
            plots.reference_line(ax, float(listed), f'UCSF states the runs list ({listed:,.0f})', vertical=True)
        ax.set_title(plots.system_title(study, here.system), fontsize=plots.TITLE_SIZE)
        spin = study.systems[here.system].spin
        s2 = pd.to_numeric(here.rows['S2_after'], errors='coerce').dropna() if 'S2_after' in here.rows else pd.Series(dtype=float)
        in_target += int((s2 - spin * (spin + 1)).abs().le(1e-3).sum())         # S(S+1), as sqdlab.diagnose reads the system's spin
        seeds += len(s2)
    plots.legend_below(fig, axes, columns=2 if len(hci) else 1)
    description = (f'{systems_title(study, systems)}, {group["title"]}: per adaptive round, the error of the round\'s intermediate diagonalization '
                   f'({stats.figure_error_mean_text()} over the seeds, one-SD error bars) against the arithmetic mean over the seeds of the UCSF states funded so '
                   'far (one-SD bars), a panel per system; open star: the final reported error after the orbital rotation (the same mean); vertical line: the UCSF states the runs '
                   f'list. {hci_against_ucsf_states_text(study, systems, hci, total_states)}'
                   f'Spin: {in_target} of {seeds} seeds report <S^2> within 1e-3 of the target after the rotation (the older reports\' spin '
                   'figure, one cell for one setting).')
    return emit(fig, output, f'diagnostics/{group["name"]}_error_vs_funded_ucsf_states{systems_token(systems)}', description, rows, notes=notes,
                replicates=replicates)


# a figure of one setting and system from its states and their ranks
SettingStatesFigure = Callable[[Study, Path, Mapping[str, Any], str, pd.DataFrame, pd.DataFrame, pd.DataFrame, tuple[str, ...],
                                tuple[str, ...]], Made]
# a figure of one setting, every system a panel, from its runs' round tables; None without data
SettingRoundsFigure = Callable[[Study, Path, Mapping[str, Any], list[SystemRuns], pd.DataFrame, tuple[str, ...], tuple[str, ...]], Made | None]
# the figure by the setting's remaining_exact_weight_per_round (any other true value: points)
REMAINING_WEIGHT_PER_ROUND_FIGURES: dict[str, SettingStatesFigure] = {'points': setting_remaining_weight_by_round,
                                                                    'heat_map': setting_remaining_weight_by_round_heat_map}
SETTING_ROUNDS_FIGURES: tuple[SettingRoundsFigure, ...] = (setting_round_scores, setting_score_distribution, setting_error_vs_funded)


@figure_family(position=170)
def rounds_decided_during_the_run_setting_diagnostics(study: Study, data: pd.DataFrame, output: Path) -> list[Made]:
    """Per declared setting and system, the diagnostics of its runs as means over its seeds; then the FCI and DMRG seniority weights."""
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
        # the figures per UCSF state ranked by its exact weight: left out by figures_ranked_by_exact_weight = false
        for system in systems_of(study, states) if group.get('figures_ranked_by_exact_weight', True) else []:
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
                draw = REMAINING_WEIGHT_PER_ROUND_FIGURES.get(group['remaining_exact_weight_per_round'], setting_remaining_weight_by_round)
                made.append(draw(study, output, group, system, ranked, by_round, here, notes, replicates))
        every = [SystemRuns(system, set(checks[checks.system.astype(str) == system].run), rows[rows.system.astype(str) == system])
                 for system in systems_of(study, states)]
        notes = (f'Setting: {group["title"]}', CONFIGURATION_STOP_NOTE)
        replicates = seed_counts(every, {system: checks[checks.system.astype(str) == system].seed.nunique() for system, _, _ in every})
        for draw in SETTING_ROUNDS_FIGURES:
            figure = draw(study, output, group, every, rows, notes, replicates)
            if figure is not None:
                made.append(figure)
        made += setting_sector_rounds(study, output, group, every, rows, notes, replicates)
    return [*made, *seniority_weights(study, output, {})]
