"""Spin completion of HCI: how spin-complete each set is, HCI completed after the run against plain HCI and SQuAD, and completion inside the loop.

Spin completion adds, for every spatial configuration (closed and open orbitals) a set holds, every M_S = 0 spin assignment of its open shells.
Post hoc: the converged HCI set is completed once. In loop: completed after every pyci.add_hci, so the selection sees the completed set.
Errors are energy errors (mHa) against the exact energy; "any spin" means PyCI's lowest root, "singlet" the lowest root of H + S^2.
"""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path
from typing import TYPE_CHECKING

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from numpy.typing import ArrayLike

from but_why import systems
from but_why.determinant_sets import (MILLIHARTREE, hci_error_at, hci_sets_nearest_in_size, plain_hci_table_extended, report_hci_table, spatial_patterns,
                                      spin_completeness, spin_completion, squad_runs_and_hci_table)
from but_why.systems import System
from sqdlab.baselines import run_options
from sqdlab.figures_shared import CAPTION_REFERENCE_NAME_SHARE, DIMENSION
from sqdlab.plots import CHEMICAL_ACCURACY

if TYPE_CHECKING:
    from but_why.selection_scores import FciSpace

IN_LOOP_VARIANTS = ('in_loop', 'singlet')
SCORE_TEST_SCORES = ('largest_term', 'summed_coupling')          # max_i |H_ai c_i| (HCI's) and |sum_i H_ai c_i|, thresholded alike
SCORE_TEST_CIPSI_RUN = 'af_pair_seed_whole_configurations_singlet'   # spin-adapted CIPSI of cipsi.RECORDED_RUNS
SCORE_TEST_PLAIN_CIPSI_RUN = 'af_pair_seed_single_determinants_lowest_root'
EXTRA_THRESHOLDS = {'fe2s2': (6e-5, 4e-5, 3e-5, 2.5e-5, 2e-5, 1.5e-5, 1e-5)}      # Ha, beyond the study's thresholds: curves down to 1e-5
FIXED_DIMENSIONS = (300, 1000, 3000, 6000, 10000, 20000, 30000, 45000)
SMALLEST_THRESHOLD_IN_LOOP_FIGURE = 5e-5      # Ha: the HCI curves of the in-loop figure stop here
CHEMICAL_ACCURACY_MILLIHARTREE = 1.6
SQUAD_COLOUR, PLAIN_COLOUR, POST_HOC_COLOUR, IN_LOOP_COLOUR, SUMMED_COUPLING_COLOUR = '#1F51FF', '#7f7f7f', '#CC79A7', '#00838F', '#D55E00'
ONE_PANEL_TEXT_SIZES = (14, 12, 12.3)      # pt: axis labels, tick labels, legend (legend at most .9 of the axis labels)
FIGURE_TITLES = {'n2_1.10': 'N$_2$ (10o,10e), 1.10 Å', 'n2_1.50': 'N$_2$ (10o,10e), 1.50 Å', 'n2_2.50': 'N$_2$ (10o,10e), 2.50 Å', 'fe2s2': '[2Fe-2S] (10e,10o)'}


# ── thresholds and the SQuAD curve ───────────────────────────────────────────────────────────────────────────────────────────────


def comparison_seed(system: System) -> str:
    """The HCI seed drawn: the antiferromagnetic determinant where the study has one ([2Fe-2S]), else Hartree-Fock."""
    return 'af' if 'af' in system.hci_seeds else 'hf'


def comparison_thresholds(system: System) -> list[float]:
    """The study's thresholds of the drawn seed plus the extra ones of ``EXTRA_THRESHOLDS``, loosest first (Ha)."""
    seed = comparison_seed(system)
    return sorted(set(systems.hci_thresholds(system, seed)) | set(EXTRA_THRESHOLDS.get(system.name, ())), reverse=True)


def reference_energy(system: System) -> float:
    """The exact energy (Ha) the SQuAD runs of the system record."""
    return float(systems.squad_headline_runs(system).E_ref.iloc[0])


def squad_error_by_round(system: System) -> pd.DataFrame:
    """Per round every replicate reached: mean dimension, mean and SD (over replicates) of the error before rotation, mHa."""
    runs = systems.squad_headline_runs(system).set_index('run')
    metrics = pd.read_csv(next((system.report_dir / 'csv').glob('*round_metrics.csv')))
    frame = metrics[metrics.run.isin(runs.index)].copy()
    frame['error'] = (frame.E0 - frame.run.map(runs.E_ref)) * MILLIHARTREE
    reached = frame.groupby('round').run.nunique()
    frame = frame[frame['round'].isin(reached[reached == len(runs)].index)]
    return frame.groupby('round').agg(dimension=('cumulative_unique_dets', 'mean'), error_mHa=('error', 'mean'), sd_mHa=('error', 'std')).reset_index()


# ── spin completeness of each method's set ───────────────────────────────────────────────────────────────────────────────────────


def spin_completeness_rows(system: System, hci_sets: list[dict]) -> pd.DataFrame:
    """One row per (SQuAD replicate, HCI set): completeness and open shells of both sets, their overlap and exclusive parts."""
    runs = systems.squad_headline_runs(system)
    exact = systems.exact_state(system)
    rows = []
    for _, run in runs.iterrows():
        if run.round_psi0_file is None:
            raise FileNotFoundError(f'{system.name} replicate {run.replicate}: round_psi0 file missing')
        bag, _, _ = systems.squad_bag(run.round_psi0_file)
        for chosen in hci_sets:
            hci_keys = chosen['keys']
            only_squad, only_hci, common = np.setdiff1d(bag, hci_keys), np.setdiff1d(hci_keys, bag), np.intersect1d(bag, hci_keys)
            row = dict(system=system.name, replicate=int(run.replicate), hci=f'{chosen["seed"]} eps={chosen["eps"]:.4g}')
            for label, keys in (('squad', bag), ('hci', hci_keys), ('common', common), ('only_squad', only_squad), ('only_hci', only_hci)):
                row[f'{label}_spin_complete_share'], row[f'{label}_open_shells'] = spin_completeness(keys)
            row['only_squad_in_a_pattern_hci_has'] = float(np.isin(spatial_patterns(only_squad)[0], np.unique(spatial_patterns(hci_keys)[0])).mean())
            row['median_abs_c_only_squad'] = float(np.median(np.abs(exact['coefficients'][np.searchsorted(exact['keys'], only_squad)])))
            row['median_abs_c_only_hci'] = float(np.median(np.abs(exact['coefficients'][np.searchsorted(exact['keys'], only_hci)])))
            rows.append(row)
    return pd.DataFrame(rows)


def spin_completeness_table(system: System, hci_sets: list[dict] | None = None) -> pd.DataFrame:
    """Per replicate: spin completeness of the SQuAD bag, the HCI set nearest its size, and their common and exclusive parts.

    ``hci_sets``: dicts of hci_set plus seed, eps (cached only for the default).
    """
    def default_sets() -> list[dict]:
        return hci_sets_nearest_in_size(system, float(squad_runs_and_hci_table(system)['runs'].dimension.mean()))

    if hci_sets is not None:
        return spin_completeness_rows(system, hci_sets)
    return systems.cached_frame(f'spin_completeness_{system.name}', lambda: spin_completeness_rows(system, default_sets()), string_columns=('system', 'hci'))


def spin_completeness_means(table: pd.DataFrame) -> pd.DataFrame:
    """Mean over the SQuAD replicates of every column of ``spin_completeness_table``, one row per system and HCI set."""
    return table.drop(columns='replicate').groupby(['system', 'hci'], sort=False).mean(numeric_only=True)


# ── HCI completed after the run, against plain HCI and SQuAD at equal dimension ─────────────────────────────────────────────────


def post_hoc_completion_rows(system: System, hci_sets: list[dict]) -> pd.DataFrame:
    """One row per HCI set: plain and completed dimension and error, plain HCI's error at the completed dimension, SQuAD mean and SD."""
    both = squad_runs_and_hci_table(system)
    runs, report = both['runs'], both['hci_table']
    energy_exact = float(runs.E_ref.iloc[0])
    rows = []
    for chosen in hci_sets:
        completed = spin_completion(chosen['keys'])
        plain_table = plain_hci_table_extended(system, chosen['seed'], report[report.seed == chosen['seed']], len(completed), energy_exact)
        rows.append(dict(system=system.name, hci_seed=chosen['seed'], hci_threshold=chosen['eps'], hci_dimension=len(chosen['keys']),
                         hci_error_mHa=(systems.span_energy(system, chosen['keys']) - energy_exact) * MILLIHARTREE,
                         completed_dimension=len(completed), completed_error_mHa=(systems.span_energy(system, completed) - energy_exact) * MILLIHARTREE,
                         added_determinants=len(completed) - len(chosen['keys']),
                         plain_hci_error_at_completed_dimension_mHa=hci_error_at(plain_table, len(completed)),
                         squad_replicates=len(runs), squad_dimension_mean=runs.dimension.mean(), squad_dimension_sd=runs.dimension.std(),
                         squad_error_mHa_mean=runs.error_before_rotation_mHa.mean(), squad_error_mHa_sd=runs.error_before_rotation_mHa.std()))
    return pd.DataFrame(rows)


def post_hoc_completion_table(system: System, hci_sets: list[dict] | None = None) -> pd.DataFrame:
    """HCI set nearest SQuAD's size, completed after the run, with plain HCI at the completed dimension and SQuAD's error before rotation.

    ``hci_sets``: as in spin_completeness_table.
    """
    def default_sets() -> list[dict]:
        return hci_sets_nearest_in_size(system, float(squad_runs_and_hci_table(system)['runs'].dimension.mean()))

    if hci_sets is not None:
        return post_hoc_completion_rows(system, hci_sets)
    return systems.cached_frame(f'spin_completion_post_hoc_{system.name}', lambda: post_hoc_completion_rows(system, default_sets()), string_columns=('system', 'hci_seed'))


# ── plain, post hoc and in-loop curves over thresholds ───────────────────────────────────────────────────────────────────────────


def post_hoc_curve_table(system: System) -> pd.DataFrame:
    """Per threshold of the drawn seed: plain HCI and the same set completed afterwards, dimension and error (mHa); cached."""
    def compute() -> pd.DataFrame:
        seed, energy_exact = comparison_seed(system), reference_energy(system)
        rows = []
        for eps in comparison_thresholds(system):
            keys = systems.hci_set(system, seed, eps)['keys']
            completed = spin_completion(keys)
            rows.append(dict(system=system.name, eps=eps, plain_dimension=len(keys), plain_error_mHa=(systems.span_energy(system, keys) - energy_exact) * MILLIHARTREE,
                             post_hoc_dimension=len(completed), post_hoc_error_mHa=(systems.span_energy(system, completed) - energy_exact) * MILLIHARTREE))
        return pd.DataFrame(rows)

    return systems.cached_frame(f'spin_completion_post_hoc_curve_{system.name}', compute, string_columns=('system',))


def grown_with_completion(system: System, seed: str, threshold: float, variant: str) -> dict:
    """keys, dimension and energy (Ha) of one HCI run completed after every iteration; cached. variant: 'in_loop' (any spin) or 'singlet'."""
    from experiments.fe2s2_hci_seed_comparison import grow_pyci_hci_singlet, grow_pyci_hci_spin_completed
    assert variant in IN_LOOP_VARIANTS, variant
    grow = grow_pyci_hci_spin_completed if variant == 'in_loop' else grow_pyci_hci_singlet

    def run() -> dict[str, np.ndarray]:
        options = run_options(systems.study_system(system), systems.hci_settings(system), seed)
        trajectory, wfn, _ = grow(str(system.fcidump), system.nelec, threshold, **options)
        dets = wfn.to_det_array()[:, :, 0]
        return dict(keys=systems.to_keys(dets[:, 0], dets[:, 1]), dimension=np.int64(len(wfn)), energy=np.float64(trajectory.energy.iloc[-1]))

    data = systems.cached_arrays(f'spin_completion_runs/{variant}_{system.fcidump.stem}_{seed}_eps{threshold:.10g}', run)
    return dict(keys=data['keys'], dimension=int(data['dimension']), energy=float(data['energy']))


def sqdlab_in_loop_curve(system: System) -> pd.DataFrame:
    """The report's spin-completed-every-iteration HCI points (csv/*_hci_completed.csv) of the drawn seed: eps, dim, E; empty if the report has none."""
    files = list((system.report_dir / 'csv').glob('*_hci_completed.csv'))
    if not files:
        return pd.DataFrame(columns=['eps', 'dim', 'E'])
    table = pd.read_csv(files[0])
    table = table[(table.system.map(systems.geometry_label) == systems.geometry_label(system.geometry)) & (table.frame == system.frame) & (table.seed == comparison_seed(system))]
    return table[['eps', 'dim', 'E']].reset_index(drop=True)


def in_loop_curve_table(system: System) -> pd.DataFrame:
    """Per threshold: dimension and error (mHa) of HCI completed every iteration (any spin); the report's value where it has one, else grown here; cached."""
    def compute() -> pd.DataFrame:
        seed, energy_exact, reported = comparison_seed(system), reference_energy(system), sqdlab_in_loop_curve(system)
        rows = []
        for eps in comparison_thresholds(system):
            match = reported[np.isclose(reported.eps.astype(float), eps, rtol=1e-9, atol=0)]
            if len(match):
                dimension, energy, source = int(match.dim.iloc[0]), float(match.E.iloc[0]), 'sqdlab report'
            else:
                grown = grown_with_completion(system, seed, eps, 'in_loop')
                dimension, energy, source = grown['dimension'], grown['energy'], 'grown here'
            rows.append(dict(system=system.name, eps=eps, dimension=dimension, error_mHa=(energy - energy_exact) * MILLIHARTREE, source=source))
        return pd.DataFrame(rows)

    return systems.cached_frame(f'spin_completion_in_loop_curve_{system.name}', compute, string_columns=('system', 'source'))


def in_loop_against_sqdlab(system: System) -> pd.DataFrame:
    """Where the report holds the same run: dimension and energy grown here and in the report, per threshold (empty without a report curve)."""
    seed, reported = comparison_seed(system), sqdlab_in_loop_curve(system)
    rows = []
    for _, point in reported.iterrows():
        grown = grown_with_completion(system, seed, float(point.eps), 'in_loop')
        rows.append(dict(system=system.name, eps=point.eps, dimension_here=grown['dimension'], dimension_report=int(point.dim), energy_here=grown['energy'],
                         energy_report=float(point.E), energy_difference_hartree=grown['energy'] - float(point.E)))
    return pd.DataFrame(rows)


def in_loop_check_table(system: System) -> pd.DataFrame:
    """Per threshold: plain, post hoc, in-loop and singlet dimension and error (mHa), and the overlap of in-loop and post hoc sets; cached.

    ``singlet_set_lowest_root_error_mHa``: any-spin lowest root in the singlet run's set.
    """
    def compute() -> pd.DataFrame:
        seed, energy_exact = comparison_seed(system), reference_energy(system)
        curve = post_hoc_curve_table(system).set_index('eps')
        rows = []
        for eps in comparison_thresholds(system):
            post_hoc = spin_completion(systems.hci_set(system, seed, eps)['keys'])
            loop, singlet = grown_with_completion(system, seed, eps, 'in_loop'), grown_with_completion(system, seed, eps, 'singlet')
            shared = len(np.intersect1d(loop['keys'], post_hoc))
            rows.append(dict(system=system.name, eps=eps, plain_dimension=curve.at[eps, 'plain_dimension'], plain_error_mHa=curve.at[eps, 'plain_error_mHa'],
                             post_hoc_dimension=len(post_hoc), post_hoc_error_mHa=curve.at[eps, 'post_hoc_error_mHa'],
                             in_loop_dimension=loop['dimension'], in_loop_error_mHa=(loop['energy'] - energy_exact) * MILLIHARTREE,
                             singlet_dimension=singlet['dimension'], singlet_error_mHa=(singlet['energy'] - energy_exact) * MILLIHARTREE,
                             singlet_set_lowest_root_error_mHa=(systems.span_energy(system, singlet['keys']) - energy_exact) * MILLIHARTREE,
                             in_loop_share_in_post_hoc=shared / len(loop['keys']), post_hoc_share_in_in_loop=shared / len(post_hoc)))
        return pd.DataFrame(rows)

    return systems.cached_frame(f'spin_completion_in_loop_check_{system.name}', compute, string_columns=('system',))


def error_at(dimensions: ArrayLike, errors: ArrayLike, target: float) -> float:
    """Error of a curve at ``target`` determinants by log-log interpolation; nan outside the curve."""
    dimensions, errors = np.asarray(dimensions, float), np.asarray(errors, float)
    order = np.argsort(dimensions)
    dimensions, errors = dimensions[order], errors[order]
    return float(np.exp(np.interp(np.log(target), np.log(dimensions), np.log(errors)))) if dimensions[0] <= target <= dimensions[-1] else float('nan')


def error_at_fixed_dimension(check_table: pd.DataFrame) -> pd.DataFrame:
    """Error (mHa) of the four curves of ``in_loop_check_table`` at fixed dimensions by log-log interpolation (nan outside a curve)."""
    def at(prefix: str, target: float) -> float:
        return error_at(check_table[f'{prefix}_dimension'], check_table[f'{prefix}_error_mHa'], target)

    largest = max(check_table.plain_dimension.max(), check_table.post_hoc_dimension.max())
    return pd.DataFrame([dict(dimension=target, **{prefix: at(prefix, target) for prefix in ('plain', 'post_hoc', 'in_loop', 'singlet')})
                         for target in FIXED_DIMENSIONS if target <= largest])


# ── the score test: singlet HCI thresholded on the summed coupling ──────────────────────────────────────────────────────────────


@lru_cache(maxsize=None)
def fci_space(system: System) -> 'FciSpace':
    """The FCI space of selection_scores for the system's FCIDUMP (31-38 s for [2Fe-2S]); its FCI singlet must be the runs' exact energy."""
    from but_why.selection_scores import ENERGY_CHECK_HA, build_fci_space
    space = build_fci_space(str(system.fcidump))
    assert abs(space.fci_energy - reference_energy(system)) < ENERGY_CHECK_HA, f'{system.name}: FCI singlet {space.fci_energy} vs E_ref {reference_energy(system)}'
    return space


def singlet_growth_by_score(system: System, threshold: float, score: str) -> dict:
    """keys, dimension, energy (Ha) and iterations of singlet HCI from the drawn seed, thresholded on ``score``; cached.

    Singlet HCI: whole configurations after every pick, lowest root of H + SPIN_PENALTY_HA S^2, selection from that vector.
    """
    from but_why import selection_scores
    choosers = {'largest_term': selection_scores.hci_chooser, 'summed_coupling': selection_scores.summed_coupling_chooser}
    seed = comparison_seed(system)

    def run() -> dict[str, np.ndarray]:
        space = fci_space(system)
        trajectory = selection_scores.grow(space, f'singlet HCI {seed} {score}', selection_scores.seed_indices(space, seed), choosers[score](threshold), complete=True)
        final = trajectory.states[-1]
        assert len(trajectory.states) <= 200, f'{score} eps={threshold}: grow stopped at its 200 steps before converging'
        return dict(keys=systems.to_keys(space.alpha[final.indices], space.beta[final.indices]), dimension=np.int64(len(final.indices)),
                    energy=np.float64(final.energy), iterations=np.int64(len(trajectory.states) - 1))

    data = systems.cached_arrays(f'spin_completion_runs/singlet_{score}_{system.fcidump.stem}_{seed}_eps{threshold:.10g}', run)
    return dict(keys=data['keys'], dimension=int(data['dimension']), energy=float(data['energy']), iterations=int(data['iterations']))


def score_test_table(system: System) -> pd.DataFrame:
    """Per score and comparison threshold: dimension, error (mHa) and iterations of singlet HCI; cached.

    The largest-term rows (the control) must reproduce in_loop_check_table's singlet column.
    """
    def compute() -> pd.DataFrame:
        from but_why.selection_scores import ENERGY_CHECK_HA
        energy_exact = reference_energy(system)
        control = in_loop_check_table(system)
        rows = []
        for score in SCORE_TEST_SCORES:
            for eps in comparison_thresholds(system):
                grown = singlet_growth_by_score(system, eps, score)
                rows.append(dict(system=system.name, score=score, eps=eps, dimension=grown['dimension'], error_mHa=(grown['energy'] - energy_exact) * MILLIHARTREE,
                                 iterations=grown['iterations']))
        table = pd.DataFrame(rows)
        largest_term = table[table.score == 'largest_term'].reset_index(drop=True)
        assert np.allclose(largest_term.eps, control.eps, rtol=1e-12, atol=0) and (largest_term.dimension == control.singlet_dimension).all(), \
            f'{system.name}: largest-term dimensions {largest_term.dimension.tolist()} vs singlet {control.singlet_dimension.tolist()}'
        gap = np.max(np.abs(largest_term.error_mHa - control.singlet_error_mHa)) / MILLIHARTREE
        assert gap < ENERGY_CHECK_HA, f'{system.name}: largest-term energies differ from the singlet column by {gap:.2e} Ha'
        return table

    return systems.cached_frame(f'spin_completion_score_test_{system.name}', compute, string_columns=('system', 'score'))


def cipsi_curve(name: str) -> pd.DataFrame:
    """[2Fe-2S] CIPSI run ``name`` of cipsi.RECORDED_RUNS: dimension and error (mHa) per iteration."""
    from but_why import cipsi
    result = cipsi.cipsi_trajectory(name)
    energy_exact = reference_energy(systems.SYSTEMS['fe2s2'])
    return pd.DataFrame(dict(dimension=[i.determinants for i in result.iterations],
                             error_mHa=[(i.variational_energy_hartree - energy_exact) * MILLIHARTREE for i in result.iterations]))


def score_test_error_at_dimensions(system: System) -> pd.DataFrame:
    """Error (mHa) at SQuAD's mean dimension (first row) and at FIXED_DIMENSIONS: plain HCI, singlet HCI with either score, post hoc completion,
    plain and spin-adapted CIPSI ([2Fe-2S] only, AF pair) and SQuAD (mean before rotation, first row only); log-log interpolation, nan outside a curve."""
    scores, check = score_test_table(system), in_loop_check_table(system)
    runs = squad_runs_and_hci_table(system)['runs']
    curves = {'plain': (check.plain_dimension, check.plain_error_mHa)}
    curves.update({score: (scores[scores.score == score].dimension, scores[scores.score == score].error_mHa) for score in SCORE_TEST_SCORES})
    curves['post_hoc'] = (check.post_hoc_dimension, check.post_hoc_error_mHa)
    if system.name == 'fe2s2':
        for column, name in (('plain_cipsi', SCORE_TEST_PLAIN_CIPSI_RUN), ('spin_adapted_cipsi', SCORE_TEST_CIPSI_RUN)):
            curve = cipsi_curve(name)
            curves[column] = (curve.dimension, curve.error_mHa)
    rows = [dict(at='SQuAD mean dimension', dimension=runs.dimension.mean(), squad=runs.error_before_rotation_mHa.mean())]
    rows += [dict(at='fixed', dimension=float(target), squad=float('nan')) for target in FIXED_DIMENSIONS]
    for row in rows:
        row.update({name: error_at(*curve, row['dimension']) for name, curve in curves.items()})
    return pd.DataFrame(rows)[['at', 'dimension', *curves, 'squad']]


# ── figures ──────────────────────────────────────────────────────────────────────────────────────────────────────────────────────


def power_of_ten(value: float) -> str:
    """1e-12 as 10^-12 (mathtext), 6e-5 as 6×10^-5."""
    mantissa, exponent = f'{value:.0e}'.split('e')
    return (f'{mantissa}×' if mantissa != '1' else '') + f'10$^{{{int(exponent)}}}$'


def squad_label(system: System, break_before: str) -> str:
    """The SQuAD legend entry: the loop's settings (the replicate count goes in the caption); ``break_before`` starts the second line."""
    admission_threshold_hartree = system.headline_sector_admission_threshold_squared_residual ** 0.5
    first = (f'SQuAD: PT, b = {power_of_ten(system.headline_shots_per_round)}, ε$_1$ = {power_of_ten(system.headline_energy_lowering_threshold_hartree)} Ha,')
    second = f'ε$_2$ = {power_of_ten(admission_threshold_hartree)} Ha;'
    mean = 'mean ± 1 SD, before rotation'
    return {'epsilon_2': f'{first} {second}\n    {mean}', 'epsilon_1_end': f'{first}\n    {second} {mean}'}[break_before]


def draw_squad_curve(ax: Axes, system: System, label: str) -> None:
    """SQuAD's mean error before rotation per round with ±1 SD bars (clipped to stay on the log axis)."""
    squad = squad_error_by_round(system)
    ax.errorbar(squad.dimension, squad.error_mHa, yerr=np.minimum(squad.sd_mHa, squad.error_mHa * 0.999), color=SQUAD_COLOUR, marker='o', ms=6, lw=1.4, elinewidth=1.2,
                capsize=0, ecolor=SQUAD_COLOUR + '8c', label=label)


def finish_panel(ax: Axes, title: str, sizes: tuple[float, float, float]) -> None:
    """Log axes, chemical-accuracy line (its name at most CAPTION_REFERENCE_NAME_SHARE of the legend), grid and legend; ``sizes``: axis label,
    tick label and legend font sizes."""
    axis_label, tick, legend = sizes
    ax.axhline(CHEMICAL_ACCURACY_MILLIHARTREE, color='k', lw=0.8, ls=':')
    ax.text(0.99, CHEMICAL_ACCURACY_MILLIHARTREE * 1.12, CHEMICAL_ACCURACY, transform=ax.get_yaxis_transform(), ha='right', va='bottom',
            fontsize=CAPTION_REFERENCE_NAME_SHARE * legend)
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_title(title, fontsize=axis_label + 1)
    ax.tick_params(labelsize=tick)
    ax.grid(alpha=0.25, which='both', lw=0.4)
    ax.legend(fontsize=legend, loc='lower left', framealpha=0.9, handlelength=1.8)


def seed_name(system: System) -> str:
    """The seed's name in a legend."""
    return 'antiferromagnetic (AF)' if comparison_seed(system) == 'af' else 'Hartree–Fock (HF)'


def figure_hci_with_and_without_spin_completion_vs_squad() -> Figure:
    """Error against dimension, four panels: SQuAD (mean ± 1 SD per round), plain HCI, and HCI completed after the run (post hoc)."""
    with plt.rc_context(matplotlib.rcParamsDefault):
        fig, axes = plt.subplots(2, 2, figsize=(14, 11))
        for ax, key in zip(axes.flat, ('n2_1.10', 'n2_1.50', 'n2_2.50', 'fe2s2')):
            system = systems.SYSTEMS[key]
            curve = post_hoc_curve_table(system)
            draw_squad_curve(ax, system, squad_label(system, 'epsilon_2'))
            ax.plot(curve.plain_dimension, curve.plain_error_mHa, color=PLAIN_COLOUR, marker='P', ms=7, lw=1.4,
                    label=f'HCI, {seed_name(system)} seed, ε ∈ [{power_of_ten(curve.eps.min())}, {power_of_ten(curve.eps.max())}] Ha')
            ax.plot(curve.post_hoc_dimension, curve.post_hoc_error_mHa, color=POST_HOC_COLOUR, marker='X', ms=7, lw=1.4,
                    label='HCI + spin completion, same sets and ε\n    (all M$_S$=0 spin assignments of every spatial pattern)')
            finish_panel(ax, FIGURE_TITLES[key], (13, 11, 11.5))
        for ax in axes[1]:
            ax.set_xlabel(DIMENSION, fontsize=13)
        for ax in axes[:, 0]:
            ax.set_ylabel('Energy error (mHa)', fontsize=13)
        fig.tight_layout()
    return fig


def figure_fe2s2_in_loop_vs_squad(smallest_threshold: float = SMALLEST_THRESHOLD_IN_LOOP_FIGURE, with_post_hoc: bool = False) -> Figure:
    """[2Fe-2S] error against dimension: SQuAD, plain HCI (AF seed), HCI completed in the loop; ``with_post_hoc`` adds the post hoc curve.

    Defaults stop at 5e-5 Ha without the post hoc curve; ``smallest_threshold=0`` draws every threshold.
    """
    system = systems.SYSTEMS['fe2s2']
    plain, loop = post_hoc_curve_table(system), in_loop_curve_table(system)
    keep = plain.eps >= smallest_threshold
    plain, loop = plain[keep], loop[loop.eps >= smallest_threshold]
    with plt.rc_context(matplotlib.rcParamsDefault):
        fig, ax = plt.subplots(figsize=(8.5, 7))
        draw_squad_curve(ax, system, squad_label(system, 'epsilon_1_end'))
        ax.plot(plain.plain_dimension, plain.plain_error_mHa, color=PLAIN_COLOUR, marker='P', ms=7, lw=1.4,
                label=f'HCI, AF seed, ε ∈ [{power_of_ten(plain.eps.min())}, {power_of_ten(plain.eps.max())}] Ha')
        if with_post_hoc:
            ax.plot(plain.post_hoc_dimension, plain.post_hoc_error_mHa, color=POST_HOC_COLOUR, marker='X', ms=7, lw=1.4,
                    label='HCI + spin completion after the run (post hoc),\n    same sets and ε')
        ax.plot(loop.dimension, loop.error_mHa, color=IN_LOOP_COLOUR, marker='s', ms=6, lw=1.4,
                label=('HCI + spin completion after every iteration (in loop),\n    same seed and ε; lowest root of any spin' if with_post_hoc
                       else 'HCI + spin completion after every iteration,\n    same seed and ε, lowest root of any spin'))
        finish_panel(ax, FIGURE_TITLES['fe2s2'], ONE_PANEL_TEXT_SIZES)
        ax.set_xlabel(DIMENSION, fontsize=ONE_PANEL_TEXT_SIZES[0])
        ax.set_ylabel('Energy error (mHa)', fontsize=ONE_PANEL_TEXT_SIZES[0])
        fig.tight_layout()
    return fig


def figure_fe2s2_post_hoc_vs_in_loop_vs_squad() -> Figure:
    """[2Fe-2S] error against dimension: SQuAD, plain HCI, HCI completed after the run and HCI completed in the loop, every threshold."""
    return figure_fe2s2_in_loop_vs_squad(smallest_threshold=0.0, with_post_hoc=True)


def figure_fe2s2_score_test() -> Figure:
    """[2Fe-2S] error against dimension: SQuAD, plain HCI, and singlet HCI thresholded on the largest term or on the summed coupling.

    Singlet HCI (whole configurations after every pick, lowest root of H + SPIN_PENALTY_HA S^2) is defined in the caption, not the legend.
    """
    system = systems.SYSTEMS['fe2s2']
    plain, scores = in_loop_check_table(system), score_test_table(system)
    squad_dimension = squad_runs_and_hci_table(system)['runs'].dimension.mean()
    with plt.rc_context(matplotlib.rcParamsDefault):
        fig, ax = plt.subplots(figsize=(8.5, 7))
        draw_squad_curve(ax, system, squad_label(system, 'epsilon_1_end'))
        ax.plot(plain.plain_dimension, plain.plain_error_mHa, color=PLAIN_COLOUR, marker='P', ms=7, lw=1.4,
                label=f'HCI, AF seed, ε ∈ [{power_of_ten(plain.eps.min())}, {power_of_ten(plain.eps.max())}] Ha')
        for score, colour, marker, name in (('largest_term', IN_LOOP_COLOUR, 's', 'largest term max$_i$ |H$_{ai}$c$_i$|'),
                                            ('summed_coupling', SUMMED_COUPLING_COLOUR, 'D', 'summed coupling |Σ$_i$ H$_{ai}$c$_i$|')):
            curve = scores[scores.score == score]
            ax.plot(curve.dimension, curve.error_mHa, color=colour, marker=marker, ms=6, lw=1.4, label=f'Singlet HCI, {name},\n    same seed and ε')
        ax.axvline(squad_dimension, color='k', lw=0.8, ls='--')
        ax.text(squad_dimension * 0.95, 0.97, f'SQuAD mean dimension,\n{squad_dimension:,.0f} determinants', transform=ax.get_xaxis_transform(),
                ha='right', va='top', fontsize=CAPTION_REFERENCE_NAME_SHARE * ONE_PANEL_TEXT_SIZES[2])
        finish_panel(ax, FIGURE_TITLES['fe2s2'], ONE_PANEL_TEXT_SIZES)
        ax.set_xlabel(DIMENSION, fontsize=ONE_PANEL_TEXT_SIZES[0])
        ax.set_ylabel('Energy error (mHa)', fontsize=ONE_PANEL_TEXT_SIZES[0])
        fig.tight_layout()
    return fig


def save_figure(fig: Figure, name: str, folder: Path | None = None) -> Path:
    """Write ``<name>.png`` (160 dpi) under ``folder`` (default ``systems.CACHE / 'figures'``) and return its path."""
    folder = systems.CACHE / 'figures' if folder is None else folder
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / f'{name}.png'
    with plt.rc_context(matplotlib.rcParamsDefault):      # the project style would crop the page (savefig.bbox)
        fig.savefig(path, dpi=160)
    return path
