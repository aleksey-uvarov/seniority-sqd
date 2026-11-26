"""The figures of the subspace states by round (sqdlab.round_states, sqdlab.baseline_states, sqdlab.preparation_states) and of the round
scores (``figures/diagnostics/``): the infidelity and the expected subspace energy by round, one against the other, and the statistics and
distribution of the allocation and admission scores per round.
"""
from __future__ import annotations
from collections.abc import Mapping
import re
import textwrap
from pathlib import Path
from typing import Any
import numpy as np
import pandas as pd
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib import colormaps
from matplotlib.ticker import MaxNLocator
from matplotlib.transforms import offset_copy
from . import plots
from . import stats
from .analysis import add_scorer, restrict, shots_label
from .config import Study
from .rounds import SCORE_BIN_EDGES
from .store import read, read_rounds
from .figures_shared import (csv_file, emit, experiment_labels, figure_means, headline_text, Made, mean_line, nonpositive_marks, seed_lines, slug,
                             systems_of)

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
