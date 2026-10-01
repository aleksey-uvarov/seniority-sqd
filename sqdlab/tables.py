"""The curated tables of a study, one LaTeX file each (the numbers are in ``csv/``), in the manuscript's conventions:
errors in mHa with the multiplicative SEM as ``(x1.10)``, entries at or below chemical accuracy underlined, dimensions as
mean +- standard deviation over replicates, folds against UCJ-SQD as UCJ error / adaptive error (accuracy gain) and
adaptive dimension / UCJ dimension (cost).

    benchmark        the headline scorers against UCJ-SQD on both cost axes
    configurations   every scorer of the main-analysis subset; best configuration per seniority set; rankings;
                     shots and dimension needed for chemical accuracy; dimension growth
    ablations        one table per declared ablation (a column group per level, ratios to the reference), the tests
    comparisons      one table per declared comparison (categorical variants of a knob; no tests)
    baselines        UCJ-SQD by reps; dimension at chemical accuracy
    diagnostics      FCI seniority weights, shot shares, spin, rotation runtime, rotation logs, software

Tables that list configurations read the *main-analysis subset*: the rows the study's ``[power]`` filter selects (one
frame, one seniority set, W=1, completion off, the preferred rotation). ``all_tables.tex`` collects them by family.
"""
from __future__ import annotations
import importlib.metadata
import platform
from collections.abc import Iterable, Mapping
from pathlib import Path
from typing import Any
import numpy as np
import pandas as pd
from . import logs, plots
from .ablate import EFFECT_COLUMNS, clean_level
from .analysis import (ablation_grid, main_subset, panel_rows, prepare, restrict, shots_label, summarize,
                       summarize_cells, varying)
from .columns import CELL, THETA_COLUMNS
from .config import Study, contrast_name, contrast_specs
from .store import headline_selection, read
from .latex import escape, write_table

CONFIG = ['scorer', *(c for c in CELL if c not in ('condition', 'system', 'frame', 'group', 'shots', 'method', 'amp_access', 'senset'))]
SCORER_ORDER = list(plots.SCORERS)


# ── cells ─────────────────────────────────────────────────────────────────────────────────────

def sig(value: float, digits: int = 3) -> str:
    """``value`` to ``digits`` significant figures, with thin-space thousands separators above that."""
    if pd.isna(value):
        return '--'
    text = f'{value:.{digits}g}'
    return f'{value:,.0f}'.replace(',', r'\,') if 'e+' in text or abs(value) >= 10 ** digits else text


def error_cell(geom_mean: float, sem: float, chem_acc: float, *, bold: bool = False) -> str:
    """An error in Ha as ``6.73 (x1.10)`` mHa, underlined at or below chemical accuracy."""
    if pd.isna(geom_mean):
        return '--'
    text = sig(1000 * geom_mean)
    if pd.notna(sem):
        text += rf'\,($\times${sem:.2f})'
    text = rf'\underline{{{text}}}' if geom_mean <= chem_acc else text
    return rf'\textbf{{{text}}}' if bold else text


def dim_cell(mean: float, std: float) -> str:
    if pd.isna(mean):
        return '--'
    return sig(mean, 4) + (rf' $\pm$ {sig(std)}' if pd.notna(std) else '')


def scorer_name(scorer: str) -> str:
    return escape(plots.scorer_style(scorer)[0])


def system_label(study: Study, system: str) -> str:
    """A system's label as LaTeX (the TOML labels are written for it)."""
    return '{' + study.systems[system].label.replace('--', '{-}') + '}'


def config_keys(frame: pd.DataFrame) -> list[str]:
    """The configuration columns to show: the scorer, and every other knob that takes several values."""
    return ['scorer', *[c for c in varying(frame, CONFIG, count_missing=False) if c != 'scorer']]


def labelled(frame: pd.DataFrame, study: Study) -> pd.DataFrame:
    """``condition`` (an experiment's directory name) replaced by the experiment's label."""
    out = frame.copy()
    out.insert(1, 'experiment', out.pop('condition').map(lambda c: study.experiments[c].label if c in study.experiments else c))
    return out


def write(out: Path, name: str, frame: pd.DataFrame, caption: str, *, long: bool = True, raw: bool = False) -> list[str]:
    if len(frame):
        write_table(frame, out / f'{name}.tex', caption, long=long, raw=raw)
        return [name]
    (out / f'{name}.tex').unlink(missing_ok=True)
    return []


def ordered_index(scorer: str) -> int:
    return SCORER_ORDER.index(scorer) if scorer in SCORER_ORDER else len(SCORER_ORDER)


def ordered(scorers: Iterable[str]) -> list[str]:
    return sorted(scorers, key=ordered_index)


# ── benchmark and configurations ─────────────────────────────────────────────────────────────

def headline(comparison: pd.DataFrame, study: Study, out: Path) -> list[str]:
    """Adaptive scorers against best-reps UCJ on both cost axes, with both folds."""
    if comparison.empty:
        return []
    rows = []
    for _, r in comparison.iterrows():
        rows.append({'System': system_label(study, r.system), 'Scorer': scorer_name(r.scorer),
                     'R': '--' if pd.isna(r.rounds) else plots.level_label(r.rounds), '$N$': shots_label(r.shots),
                     r'Adaptive $|\Delta E|$ (mHa)': error_cell(r.geom_mean_qsense, r.geom_sem_factor_qsense, study.chem_acc_ha),
                     'Adaptive $D$': dim_cell(r.mean_dim_qsense, r.std_dim_qsense),
                     r'UCJ $|\Delta E|$ (mHa)': error_cell(r.geom_mean_ucj, r.geom_sem_factor_ucj, study.chem_acc_ha),
                     'UCJ $D$': dim_cell(r.mean_dim_ucj, r.std_dim_ucj),
                     r'Fold$_E$': sig(r.error_ratio_ucj_over_qsense, 2), r'Fold$_D$': sig(r.dimension_ratio_qsense_over_ucj, 2),
                     '_key': (list(study.systems).index(r.system), ordered_index(r.scorer),
                              r.rounds if pd.notna(r.rounds) else 0, r.shots)})
    table = pd.DataFrame(rows).sort_values('_key').drop(columns='_key')
    return write(out, 'headline', table, 'Declared headline scorers against the best-reps UCJ-SQD on both cost axes. Error: geometric mean in mHa '
                 'with the multiplicative SEM; underlined: at or below chemical accuracy. $D$: mean $\\pm$ standard deviation of the diagonalized '
                 'dimension. Fold$_E$ = UCJ error / adaptive error (above 1: adaptive more accurate); Fold$_D$ = adaptive $D$ / UCJ $D$ '
                 '(above 1: adaptive diagonalizes more determinants). UCJ has no spin completion; -- means no matched baseline.',
                 raw=True)


def scorer_comparison(subset: pd.DataFrame, best: pd.DataFrame, study: Study, out: Path) -> list[str]:
    """Every scorer of the main subset side by side, per experiment, round count and shot budget: the errors with UCJ-SQD,
    and (a companion table) the diagonalized dimensions."""
    if subset.empty:
        return []
    cells = summarize_cells(subset, ['system', 'condition', 'scorer', 'rounds', 'shots'])
    scorers = ordered(cells.scorer.unique())
    uniform = cells[cells.scorer == 'uniform']
    adaptive = cells[cells.scorer != 'uniform']
    groups = adaptive.groupby(['system', 'condition', 'rounds'], dropna=False, sort=False) if len(adaptive) else []
    errors, dims = [], []

    def add(system, condition, rounds, shots, found):
        best_error = min((r.geom_mean for r in found.values() if pd.notna(r.geom_mean)), default=np.nan)
        head = {'System': system_label(study, system), 'Experiment': escape(study.experiments[condition].label),
                'R': '--' if pd.isna(rounds) else plots.level_label(rounds), '$N$': shots_label(shots)}
        error_row, dim_row = dict(head), dict(head)
        for s in scorers:
            r = found.get(s)
            error_row[scorer_name(s)] = error_cell(r.geom_mean, r.geom_sem_factor, study.chem_acc_ha,
                                                   bold=r.geom_mean == best_error) if r is not None else '--'
            dim_row[scorer_name(s)] = dim_cell(r.mean_dim, r.std_dim) if r is not None else '--'
        u = best[(best.system == system) & (best.shots == shots)] if len(best) else best
        error_row['UCJ-SQD'] = error_cell(u.geom_mean.iloc[0], u.geom_sem_factor.iloc[0], study.chem_acc_ha) if len(u) else '--'
        dim_row['UCJ-SQD'] = dim_cell(u.mean_dim.iloc[0], u.std_dim.iloc[0]) if len(u) else '--'
        errors.append(error_row)
        dims.append(dim_row)

    seen = set()
    for (system, condition, rounds), g in groups:
        seen.add((system, condition))
        for shots in sorted(g.shots.unique()):
            found = {r.scorer: r for r in g[g.shots == shots].itertuples()}
            for r in uniform[(uniform.system == system) & (uniform.condition == condition) & (uniform.shots == shots)].itertuples():
                found['uniform'] = r
            add(system, condition, rounds, shots, found)
    for (system, condition), g in uniform.groupby(['system', 'condition']):
        if (system, condition) not in seen:
            for r in g.itertuples():
                add(system, condition, np.nan, r.shots, {'uniform': r})
    note = ('Every scorer of the main-analysis subset at each shot budget, per experiment and round count; the last column is the best-reps '
            'UCJ-SQD of the headline. ')
    made = write(out, 'scorers', pd.DataFrame(errors), note + 'Absolute energy error: geometric mean in mHa with the multiplicative SEM '
                 '(bold: best scorer in the row; underlined: at or below chemical accuracy).', raw=True)
    return made + write(out, 'scorer_dimensions', pd.DataFrame(dims), note + 'Diagonalized dimension: mean $\\pm$ standard deviation over replicates. '
                        'Companion to the error table.', raw=True)


def top_configurations(subset: pd.DataFrame, study: Study, out: Path, k: int = 5) -> list[str]:
    if subset.empty:
        return []
    cells = summarize_cells(subset, ['system', 'condition', *CONFIG, 'shots'])
    keep = config_keys(cells)
    cells['rank'] = cells.groupby(['system', 'shots']).geom_mean.rank(method='min')
    top = labelled(cells[cells['rank'] <= k].sort_values(['system', 'shots', 'rank']), study)
    top = top[['system', 'experiment', 'shots', 'rank', *keep, 'geom_mean', 'geom_sem_factor', 'n', 'mean_dim']]
    return write(out, 'top_configurations', top, f'The {k} lowest-error configurations of the main-analysis subset at each shot budget. '
                 'A descriptive ranking; it never selects a new headline.')


def per_seniority_best(data: pd.DataFrame, best: pd.DataFrame, study: Study, out: Path) -> list[str]:
    """The lowest-error configuration for each seniority set and shot budget, against UCJ-SQD (everything else at the
    main-analysis defaults)."""
    settings = study.sections.get('power')
    if not settings or 'senset' not in settings['filter']:
        return []
    rows = main_subset(study, data, free=('senset',))
    if rows.empty or rows.senset.nunique() < 2:
        return []
    cells = summarize_cells(rows, ['system', 'condition', 'senset', *CONFIG, 'shots']).dropna(subset=['geom_mean'])
    winners = cells.loc[cells.groupby(['system', 'senset', 'shots']).geom_mean.idxmin()].sort_values(['system', 'senset', 'shots'])
    out_rows = []
    for r in winners.itertuples():
        u = best[(best.system == r.system) & (best.shots == r.shots)] if len(best) else best
        config = ', '.join(f'{plots.knob_title(c)} {escape(plots.level_label(getattr(r, c), c))}' for c in config_keys(winners) if c != 'scorer')
        out_rows.append({'System': system_label(study, r.system), r'$\Omega$ set': escape(r.senset), '$N$': shots_label(r.shots),
                         'Experiment': escape(study.experiments[r.condition].label) if r.condition in study.experiments else escape(r.condition),
                         'Best configuration': scorer_name(r.scorer) + (', ' + config if config else ''),
                         r'Adaptive $|\Delta E|$ (mHa)': error_cell(r.geom_mean, r.geom_sem_factor, study.chem_acc_ha),
                         'Adaptive $D$': dim_cell(r.mean_dim, r.std_dim),
                         r'UCJ $|\Delta E|$ (mHa)': error_cell(u.geom_mean.iloc[0], u.geom_sem_factor.iloc[0], study.chem_acc_ha) if len(u) else '--',
                         r'Fold$_E$': sig(u.geom_mean.iloc[0] / r.geom_mean, 2) if len(u) else '--',
                         r'Fold$_D$': sig(r.mean_dim / u.mean_dim.iloc[0], 2) if len(u) else '--'})
    return write(out, 'per_seniority_best', pd.DataFrame(out_rows), 'Lowest-error configuration for each seniority set and shot budget, against the '
                 'best-reps UCJ-SQD (Fold$_E$ = UCJ / adaptive error; Fold$_D$ = adaptive / UCJ dimension). Everything else at the main-analysis defaults.',
                 raw=True)


def accuracy_tables(subset: pd.DataFrame, study: Study, out: Path) -> list[str]:
    """First observed shot budget at chemical accuracy (never interpolated), and the dimension growth between budgets."""
    if subset.empty:
        return []
    cells = summarize_cells(subset, ['system', 'condition', *CONFIG, 'shots'])
    keep = ['system', 'condition', *config_keys(cells)]
    reached, growth = [], []
    for key, g in cells.groupby(keep, dropna=False, sort=False):
        g = g.sort_values('shots')
        hit = g[g.geom_mean <= study.chem_acc_ha]
        identity = dict(zip(keep, key))
        reached.append({**identity, 'first_shots': hit.shots.min() if len(hit) else np.nan,
                        'final_error': g.geom_mean.iloc[-1], 'max_shots': g.shots.max()})
        for (_, a), (_, b) in zip(g.iloc[:-1].iterrows(), g.iloc[1:].iterrows()):
            growth.append({**identity, 'from_shots': a.shots, 'to_shots': b.shots, 'dimension_growth': b.mean_dim / a.mean_dim,
                           'exponent': np.log(b.mean_dim / a.mean_dim) / np.log(b.shots / a.shots)})
    reached = pd.DataFrame(reached)
    reached['rank'] = reached.groupby('system').first_shots.rank(method='min')
    reached = labelled(reached.sort_values(['system', 'rank', 'final_error']), study)
    made = write(out, 'shots_to_accuracy', reached, 'First observed shot budget at which each configuration of the main-analysis '
                 'subset reaches chemical accuracy (blank: not reached), ranked; the final error is at the largest budget.')
    return made + write(out, 'dimension_growth', labelled(pd.DataFrame(growth), study) if growth else pd.DataFrame(), 'Growth of the mean diagonalized dimension between '
                        'adjacent shot budgets, and its exponent d log(dim) / d log(shots).')


# ── ablations ─────────────────────────────────────────────────────────────────────────────────

def ablation_table(study: Study, spec: Mapping[str, Any], data: pd.DataFrame, out: Path, section: str = 'ablation') -> list[str]:
    """One table per declared ablation or comparison (``section``): for every panel (system, and the row knobs that vary) and shot budget, a column group
    per level (error and dimension) and, for every level but the reference, the ratios of error and of dimension to it."""
    frame, combos = ablation_grid(spec, data)
    factor, reference = spec['factor'], spec['reference']
    levels = [level for level in spec['levels'] if level in set(frame[factor])]
    if len(levels) < 2:
        return []
    name = lambda level: escape(plots.level_label(level, factor))          # noqa: E731
    rows = []
    for system in [s for s in study.systems if s in set(frame.system)]:
        for combo in combos:
            panel = panel_rows(frame[frame.system == system], combo)
            if panel.empty:
                continue
            summary = {level: summarize(panel[panel[factor] == level], ['shots']).set_index('shots') for level in levels}
            for shots in sorted(panel.shots.unique()):
                row = {'System': system_label(study, system),
                       **{plots.knob_title(c): escape(plots.level_label(v, c)) for c, v in combo.items()}, '$N$': shots_label(shots)}
                base = summary[reference].loc[shots] if reference in summary and shots in summary[reference].index else None
                for level in levels:
                    r = summary[level].loc[shots] if shots in summary[level].index else None
                    row[f'{name(level)} $|\\Delta E|$'] = error_cell(r.geom_mean, r.geom_sem_factor, study.chem_acc_ha) if r is not None else '--'
                    row[f'{name(level)} $D$'] = dim_cell(r.mean_dim, r.std_dim) if r is not None else '--'
                for level in levels:
                    if level == reference:
                        continue
                    r = summary[level].loc[shots] if shots in summary[level].index else None
                    ok = base is not None and r is not None
                    row[f'{name(level)} / {name(reference)}: $|\\Delta E|$'] = sig(r.geom_mean / base.geom_mean, 2) if ok else '--'
                    row[f'{name(level)} / {name(reference)}: $D$'] = sig(r.mean_dim / base.mean_dim, 2) if ok else '--'
                rows.append(row)
    caption = (f"{escape(spec.get('description', section.capitalize() + '.'))} Error: geometric mean in mHa with the multiplicative SEM (underlined: at or below chemical "
               f"accuracy); $D$: mean $\\pm$ standard deviation of the diagonalized dimension. Ratio columns are the level over the reference "
               f"({escape(plots.level_label(reference, factor))}); below 1 the level has the lower error or dimension.")
    return write(out, contrast_name(section, spec), pd.DataFrame(rows), caption, raw=True)


def comparison_tables(study: Study, data: pd.DataFrame, out: Path) -> list[str]:
    return [name for spec in contrast_specs(study, 'comparison') for name in ablation_table(study, spec, data, out, 'comparison')]


def ablation_tables(study: Study, data: pd.DataFrame, tests: pd.DataFrame, by_shots: pd.DataFrame, out: Path) -> list[str]:
    made = [name for spec in contrast_specs(study, 'ablation') for name in ablation_table(study, spec, data, out)]
    if len(tests):
        shown = tests.reindex(columns=['ablation', 'test', 'level', 'fold', 'ci_low', 'ci_high', 'n', 'p', 'q', 'r_squared'])
        shown['level'] = shown.level.map(clean_level)
        made += write(out, 'ablation_tests', shown, 'Declared ablations. fold = exp(gamma): the geometric-mean error of the level over '
                      'the reference (paired: the mean over independent replicates of the paired log differences; OLS: the level coefficient '
                      'with replicate-clustered 95% interval, r_squared of the model). BH correction covers all reported tests of the study.')
    if len(by_shots):
        row_knobs = [c for c in by_shots if c not in EFFECT_COLUMNS and by_shots[c].notna().any()]
        shown = by_shots[['ablation', 'level', 'reference', 'system', *row_knobs, 'shots', 'n_pairs', 'fold', 'fold_low', 'fold_high', 'win_rate', 'runtime_fold']]
        made += write(out, 'ablation_effects_by_shots', shown, 'Effect of each declared level against its reference at each system and shot budget: '
                      'geometric-mean error fold (below 1: lower error), fraction of pairs the level wins, and runtime fold.')
    return made


# ── baselines and diagnostics ─────────────────────────────────────────────────────────────────

def baseline_tables(ucj: pd.DataFrame, accuracy: pd.DataFrame, study: Study, out: Path) -> list[str]:
    made = []
    if len(ucj):
        rows = []
        columns = sorted(ucj.reps.dropna().unique())
        for (system, frame, source, rotation, split, tol, shots), g in ucj.groupby(['system', 'frame', 'source', 'pp_rot', 'split_spins', 'tol', 'shots'], sort=True, dropna=False):
            row = {'System': system_label(study, system), 'Frame': escape(str(frame)), 'Source': escape(str(source)), 'Rotation': escape(str(rotation)),
                   'Split spins': plots.level_label(split), 'Tolerance': plots.level_label(tol), '$N$': shots_label(shots)}
            for reps in columns:
                r = g[g.reps == reps]
                row[f'reps = {int(reps)}'] = error_cell(r.geom_mean.iloc[0], r.geom_sem_factor.iloc[0], study.chem_acc_ha) if len(r) else '--'
            rows.append(row)
        made += write(out, 'ucj_reps', pd.DataFrame(rows), 'UCJ-SQD absolute energy error (mHa, geometric mean with the multiplicative SEM; underlined: '
                      'at or below chemical accuracy) against the number of UCJ repetition layers. Legacy data are included only if the study '
                      'declares them.', raw=True)
    if len(accuracy):
        table = accuracy[['system', 'method', 'label', 'dimension', 'status']].sort_values(['system', 'method', 'dimension'])
        made += write(out, 'dimension_at_accuracy', table, 'Diagonalized dimension at chemical accuracy for the main-analysis subset, '
                      'UCJ-SQD and HCI: log-log interpolated between bracketing observations, an upper bound if already accurate at the '
                      'smallest dimension, never extrapolated.')
    return made


def software(out: Path) -> list[str]:
    """Versions of the packages on the computational path, in the environment that generated the report."""
    def version(*names):
        for name in names:
            try:
                return importlib.metadata.version(name)
            except importlib.metadata.PackageNotFoundError:
                continue
        try:
            module = __import__(names[0])
            return str(getattr(module, '__version__', 'unknown'))
        except ImportError:
            return 'not installed'
    rows = [('Python', platform.python_version(), 'Everything'), ('PySCF', version('pyscf'), 'Integrals, RHF/CASCI/CASSCF, FCI reference states'),
            ('ffsim', version('ffsim'), 'UCJ benchmark circuits; orbital rotations; CI linear operators'),
            ('PyCI', version('pyci', 'PyCI'), 'Subspace diagonalization; exact reference solves'),
            ('NumPy', version('numpy'), 'Sampling RNG (default\\_rng)'), ('SciPy', version('scipy'), 'L-BFGS-B; sparse eigensolver; statistics'),
            ('pandas', version('pandas'), 'Analysis tables'), ('OpenFermion', version('openfermion'), 'Fermionic operator algebra in the rotation driver'),
            ('statsmodels', version('statsmodels'), 'OLS models'), ('Matplotlib', version('matplotlib'), 'Figures')]
    frame = pd.DataFrame([(escape(a), escape(b), c) for a, b, c in rows], columns=['Package', 'Version', 'Role'])
    return write(out, 'software', frame, 'Software versions of the environment that generated this report.', long=False, raw=True)


def diagnostic_tables(study: Study, output: Path, selection: Mapping[str, Any], out: Path) -> list[str]:
    made = []
    weights = read(output, 'seniority_weights')
    if len(weights):
        wide = weights.pivot_table(index=['system', 'seniority'], columns=['source', 'frame'], values='weight', sort=False)
        wide.columns = [f'{source}, {frame}' for source, frame in wide.columns]
        dimensions = weights.drop_duplicates(['system', 'seniority'])[['system', 'seniority', 'dimension']]
        made += write(out, 'seniority_weights', wide.reset_index().merge(dimensions, on=['system', 'seniority']),
                      'Probability weight of each seniority sector of the FCI ground state and of the DMRG ground states at the declared bond '
                      'dimensions (spin-adapted MPS: multiplets), in each declared orbital frame, and the determinant count of the sector.')
    sectors = read(output, 'sector_shots_summary')
    if len(sectors):
        final = restrict(sectors, selection)
        cols = ['system', 'method', 'rounds', 'shots', 'lead_sen', 'cumulative_share', 'uniform_share', 'n_replicates']
        made += write(out, 'sector_shots', final[[c for c in cols if c in final]], 'Final-round cumulative shot share per leading seniority; '
                      'the uniform share counts UCSF states, not determinants.')
    spin = read(output, 'spin')
    if len(spin):
        summary = spin.groupby(['system', 'scorer', 'shots']).agg(rows=('spin_unknown', 'size'), unknown=('spin_unknown', 'sum'),
                                                                     wrong=('spin_mismatch', 'sum')).reset_index()
        summary['scorer'] = summary.scorer.map(scorer_name)
        made += write(out, 'spin', summary, r'Reported energies per scorer and budget with unknown $\langle S^2\rangle$ and with a recorded spin mismatch.', raw=True)
    theta = read(output, 'theta_tiers')
    tiers = [c for c in THETA_COLUMNS if c in theta]
    if len(theta) and tiers and theta[tiers].notna().any().any():
        summary = theta.groupby(['condition', 'system'], sort=False)[tiers].mean().dropna(how='all').reset_index()
        made += write(out, 'theta_tiers', labelled(summary, study), 'Mean number of EN-CSF angle assignments per sample by tier '
                      '(direct, donor, pool, discarded).')
    rotation = read(output, 'runtime_by_rotation')
    if len(rotation):
        made += write(out, 'runtime_by_rotation', rotation, 'Wall time of the processing stage by post-sampling rotation: mean and median seconds per '
                      'diagonalization, and the mean relative to no rotation, for experiments that ran several rotations.')
    made += write(out, 'rotation_logs', logs.rotation_logs(study), 'DMRG-based orbital-rotation optimization of the declared frames, from the result file of '
                  'the last attempt of each chain: bond dimensions, cost function before and after, iterations. The earlier attempts of a '
                  'chain are not on disk, so chain totals cannot be reported.')
    return made


def power_table(output: Path, out: Path) -> list[str]:
    """The compact form of the pilot power analysis, when ``--only power`` has been run for the study."""
    path = Path(output) / 'power' / 'power_table.csv'
    if not path.exists():
        return []
    try:
        table = pd.read_csv(path)
    except pd.errors.EmptyDataError:
        return []
    table = table[(table.sigma_variant == 'ucl80') & table.test.isin(['paired_t_rho_zero', 'wilcoxon_rho_zero', 'ols_three_factor'])]
    table['replicates'] = table.replicates_per_cell.map(lambda v: '--' if pd.isna(v) else f'{int(v)}')
    wide = table.pivot_table(index=['effect', 'test'], columns='shots', values='replicates', aggfunc='first', sort=False)
    wide.columns = [f'{int(c):.0e}' for c in wide.columns]
    return write(out, 'power', wide.reset_index(), 'Replicates per cell for 80% power at alpha = 0.05 (pilot data, conservative sigma, rho = 0): '
                 'paired t, Wilcoxon signed-rank, and the three-factor OLS contrast. `--`: not applicable or beyond the grid.')


def run(study: Study, runs: pd.DataFrame, *, output_dir: str | Path | None = None) -> dict[str, list[str]]:
    """Write every table to ``tables/`` and ``tables/all_tables.tex``; returns the names written, by family."""
    output = Path(output_dir or study.output_dir)
    out = output / 'tables'
    out.mkdir(parents=True, exist_ok=True)
    data = prepare(runs, study)
    subset = main_subset(study, data)
    cells = read(output, 'cells')
    selection = headline_selection(output)
    best = read(output, 'headline_ucj_best')
    accuracy = read(output, 'dimension_at_accuracy')
    if len(accuracy) and len(cells) and 'power' in study.sections:
        main_ids = set(main_subset(study, cells).curve_id)
        accuracy = accuracy[(accuracy.method != 'QSENSE') | accuracy.curve_id.isin(main_ids)]
    made = {
        'benchmark': headline(read(output, 'headline_comparison'), study, out),
        'configurations': [*scorer_comparison(subset, best, study, out), *top_configurations(subset, study, out),
                           *per_seniority_best(data, best, study, out), *accuracy_tables(subset, study, out)],
        'ablations': ablation_tables(study, data, read(output, 'ablation_tests'), read(output, 'ablation_by_shots'), out),
        'comparisons': comparison_tables(study, data, out),
        'baselines': baseline_tables(read(output, 'ucj_variants'), accuracy, study, out),
        'diagnostics': [*diagnostic_tables(study, output, selection, out), *software(out)],
        'power': power_table(output, out),
    }
    (out / 'all_tables.tex').write_text(all_tables(made))
    return made


TITLES = {'benchmark': 'Benchmark', 'configurations': 'Configurations (main-analysis subset)', 'ablations': 'Ablations', 'comparisons': 'Comparisons',
          'baselines': 'Baselines', 'diagnostics': 'Diagnostics', 'power': 'Pilot power analysis'}


def all_tables(made: Mapping[str, list[str]]) -> str:
    text = ('\\documentclass{article}\n\\usepackage[margin=1.5cm,landscape]{geometry}\n\\usepackage{booktabs}\n\\usepackage{longtable}\n'
            '\\usepackage[T1]{fontenc}\n\\begin{document}\n\\scriptsize\n\\setlength{\\tabcolsep}{3pt}\n')
    for family, names in made.items():
        if names:
            text += f'\\section*{{{TITLES[family]}}}\n' + '\n\\clearpage\n'.join(f'\\input{{{n}.tex}}' for n in names) + '\n\\clearpage\n'
    return text + '\\end{document}\n'
