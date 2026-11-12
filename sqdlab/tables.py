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
frame, one seniority set, W=1, completion off, the preferred rotation). ``<prefix>_all_tables.tex`` collects them by family.
"""
from __future__ import annotations
import importlib.metadata
from dataclasses import dataclass
import platform
from collections.abc import Iterable, Mapping
from pathlib import Path
from typing import Any
import numpy as np
import pandas as pd
from . import dimension_comparison, logs, plots
from .benchmark import ucj_role
from .ablate import clean_level
from .analysis import (ablation_grid, contrast_rows, main_subset, panel_rows, prepare, restrict, shots_label, summarize,
                       summarize_cells, varying)
from .columns import CELL
from .config import Study, contrast_name, contrast_specs
from .provenance import Provenance, contrast_text
from .store import headline_selection, read
from .latex import escape, escape_outside_math, write_table

CONFIG = ['scorer', *(c for c in CELL if c not in ('condition', 'system', 'frame', 'group', 'shots', 'method', 'amp_access', 'senset'))]
SCORER_ORDER = list(plots.SCORERS)


# ── cells ─────────────────────────────────────────────────────────────────────────────────────

def sig(value: float, digits: int = 3) -> str:
    """``value`` to ``digits`` significant figures, with thin-space thousands separators above that."""
    if pd.isna(value):
        return '--'
    text = f'{value:.{digits}g}'
    return f'{value:,.0f}'.replace(',', r'\,') if 'e+' in text or abs(value) >= 10 ** digits else text


def error_cell(geom_mean: float, sem: float, chem_acc: float, *, bold: bool = False, floor: float = np.nan) -> str:
    """An error in Ha as ``6.73 (x1.10)`` mHa, underlined at or below chemical accuracy; at the error ``floor`` (the eigensolver tolerance)
    it reads ``<= 1e-05``: no digits below the solver's precision."""
    if pd.isna(geom_mean):
        return '--'
    if pd.notna(floor) and geom_mean <= floor * (1 + 1e-6):
        text = rf'$\le${sig(1000 * floor)}'
    else:
        text = sig(1000 * geom_mean) + (rf'\,($\times${sem:.2f})' if pd.notna(sem) else '')
    text = rf'\underline{{{text}}}' if geom_mean <= chem_acc else text
    return rf'\textbf{{{text}}}' if bold else text


def dim_cell(mean: float, std: float) -> str:
    if pd.isna(mean):
        return '--'
    return sig(mean, 4) + (rf' $\pm$ {sig(std)}' if pd.notna(std) else '')


def scorer_name(scorer: str) -> str:
    return escape_outside_math(plots.scorer_style(scorer)[0])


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


@dataclass(frozen=True)
class TableDir:
    """Where the tables go (``path``), what every caption states about its data (``provenance``) and how every file name starts
    (``prefix``: the report's, ``plots.report_prefix``)."""
    path: Path
    provenance: Provenance | None = None
    prefix: str = ''


def write(out: TableDir, name: str, frame: pd.DataFrame, caption: str, *, long: bool = True, raw: bool = False,
          source: pd.DataFrame | None = None, result: bool = True) -> list[str]:
    """Write ``tables/<prefix>_<name>.tex``, the name extended by the angle sources and bandit windows (``plots.tagged``) of ``source``, the rows
    the table was built from (default: the table itself). The caption ends with the provenance of ``source`` (date, commit, experiments, data, code
    regimes, reference energies), as a figure's does, and, with ``result`` (a table of errors), what the errors show."""
    source = frame if source is None else source
    if len(frame):
        name = plots.prefixed(plots.tagged(name, source), out.prefix)          # a ``folder/name`` is written under tables/folder/
        origin = out.provenance.caption(source, result=result) if out.provenance else ''
        write_table(frame, out.path / f'{name}.tex', f'{caption} {escape_outside_math(origin) if raw else origin}'.rstrip(), long=long, raw=raw)
        return [name]
    (out.path / f'{plots.prefixed(name, out.prefix)}.tex').unlink(missing_ok=True)
    return []


def ordered_index(scorer: str) -> int:
    return SCORER_ORDER.index(scorer) if scorer in SCORER_ORDER else len(SCORER_ORDER)


def ordered(scorers: Iterable[str]) -> list[str]:
    return sorted(scorers, key=ordered_index)


# ── benchmark and configurations ─────────────────────────────────────────────────────────────

def headline(comparison: pd.DataFrame, study: Study, out: TableDir) -> list[str]:
    """Adaptive scorers against best-reps UCJ on both cost axes, with both folds; with the seniority set when the headline spans several."""
    if comparison.empty:
        return []
    sets = list(dict.fromkeys(comparison['senset'].dropna().astype(str))) if 'senset' in comparison else []
    rows = []
    for _, r in comparison.iterrows():
        rows.append({'System': system_label(study, r.system), **({r'$\Omega$ set': escape(str(r.senset))} if len(sets) > 1 else {}), 'Scorer': scorer_name(r.scorer),
                     'R': '--' if pd.isna(r.rounds) else plots.level_label(r.rounds), '$N$': shots_label(r.shots),
                     r'Adaptive $|\Delta E|$ (mHa)': error_cell(r.geom_mean_qsense, r.geom_sem_factor_qsense, study.chem_acc_ha),
                     'Adaptive $D$': dim_cell(r.mean_dim_qsense, r.std_dim_qsense),
                     r'UCJ $|\Delta E|$ (mHa)': error_cell(r.geom_mean_ucj, r.geom_sem_factor_ucj, study.chem_acc_ha),
                     'UCJ $D$': dim_cell(r.mean_dim_ucj, r.std_dim_ucj),
                     r'Fold$_E$': sig(r.error_ratio_ucj_over_qsense, 2), r'Fold$_D$': sig(r.dimension_ratio_qsense_over_ucj, 2),
                     '_key': (list(study.systems).index(r.system), sets.index(str(r.senset)) if len(sets) > 1 else 0, ordered_index(r.scorer),
                              r.rounds if pd.notna(r.rounds) else 0, r.shots)})
    table = pd.DataFrame(rows).sort_values('_key').drop(columns='_key')
    frames = comparison[['frame', 'frame_ucj']].dropna().drop_duplicates() if {'frame', 'frame_ucj'} <= set(comparison) else pd.DataFrame()
    across = '; '.join(f'UCJ-SQD in the {escape(str(u))} frame, the adaptive runs in the {escape(str(f))} frame' for f, u in frames.itertuples(index=False) if f != u)
    return write(out, 'headline', table, source=comparison, caption='Declared headline scorers against the best-reps UCJ-SQD on both cost axes. Error: geometric mean in mHa '
                 'with the multiplicative SEM; underlined: at or below chemical accuracy. $D$: mean $\\pm$ standard deviation of the diagonalized '
                 'dimension. Fold$_E$ = UCJ error / adaptive error (above 1: adaptive more accurate); Fold$_D$ = adaptive $D$ / UCJ $D$ '
                 '(above 1: adaptive diagonalizes more determinants). UCJ has no spin completion; -- means no matched baseline.'
                 + (f' Orbital frames differ ({across}): both are scored against the one FCI energy of the system.' if across else ''),
                 raw=True)


def scorer_comparison(subset: pd.DataFrame, best: pd.DataFrame, study: Study, out: TableDir) -> list[str]:
    """Every scorer of the main subset side by side, per experiment, round count and shot budget: the errors with UCJ-SQD."""
    if subset.empty:
        return []
    cells = summarize_cells(subset, ['system', 'condition', 'scorer', 'rounds', 'shots'])
    scorers = ordered(cells.scorer.unique())
    uniform = cells[cells.scorer == 'uniform']
    adaptive = cells[cells.scorer != 'uniform']
    groups = adaptive.groupby(['system', 'condition', 'rounds'], dropna=False, sort=False) if len(adaptive) else []
    errors = []

    def add(system, condition, rounds, shots, found):
        best_error = min((r.geom_mean for r in found.values() if pd.notna(r.geom_mean)), default=np.nan)
        head = {'System': system_label(study, system), 'Experiment': escape_outside_math(study.experiments[condition].label),
                'R': '--' if pd.isna(rounds) else plots.level_label(rounds), '$N$': shots_label(shots)}
        error_row = dict(head)
        for s in scorers:
            r = found.get(s)
            error_row[scorer_name(s)] = error_cell(r.geom_mean, r.geom_sem_factor, study.chem_acc_ha, floor=getattr(r, 'err_floor', np.nan),
                                                   bold=r.geom_mean == best_error) if r is not None else '--'
        u = best[(best.system == system) & (best.shots == shots)] if len(best) else best
        error_row['UCJ-SQD'] = error_cell(u.geom_mean.iloc[0], u.geom_sem_factor.iloc[0], study.chem_acc_ha) if len(u) else '--'
        errors.append(error_row)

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
    return write(out, 'scorers', pd.DataFrame(errors), source=subset, caption=note + 'Absolute energy error: geometric mean in mHa with the multiplicative SEM '
                 '(bold: best scorer in the row; underlined: at or below chemical accuracy).', raw=True)


def per_seniority_best(data: pd.DataFrame, best: pd.DataFrame, study: Study, out: TableDir) -> list[str]:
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
        config = ', '.join(f'{plots.knob_title(c)} {escape_outside_math(plots.level_label(getattr(r, c), c))}' for c in config_keys(winners) if c != 'scorer')
        out_rows.append({'System': system_label(study, r.system), r'$\Omega$ set': escape(r.senset), '$N$': shots_label(r.shots),
                         'Experiment': escape_outside_math(study.experiments[r.condition].label) if r.condition in study.experiments else escape(r.condition),
                         'Best configuration': scorer_name(r.scorer) + (', ' + config if config else ''),
                         r'Adaptive $|\Delta E|$ (mHa)': error_cell(r.geom_mean, r.geom_sem_factor, study.chem_acc_ha, floor=getattr(r, 'err_floor', np.nan)),
                         'Adaptive $D$': dim_cell(r.mean_dim, r.std_dim),
                         r'UCJ $|\Delta E|$ (mHa)': error_cell(u.geom_mean.iloc[0], u.geom_sem_factor.iloc[0], study.chem_acc_ha) if len(u) else '--',
                         r'Fold$_E$': sig(u.geom_mean.iloc[0] / r.geom_mean, 2) if len(u) else '--',
                         r'Fold$_D$': sig(r.mean_dim / u.mean_dim.iloc[0], 2) if len(u) else '--'})
    return write(out, 'per_seniority_best', pd.DataFrame(out_rows), source=rows, caption='Lowest-error configuration for each seniority set and shot budget, against the '
                 'best-reps UCJ-SQD (Fold$_E$ = UCJ / adaptive error; Fold$_D$ = adaptive / UCJ dimension). Everything else at the main-analysis defaults.',
                 raw=True)


def accuracy_tables(subset: pd.DataFrame, study: Study, out: TableDir) -> list[str]:
    """First observed shot budget at chemical accuracy (never interpolated)."""
    if subset.empty:
        return []
    cells = summarize_cells(subset, ['system', 'condition', *CONFIG, 'shots'])
    keep = ['system', 'condition', *config_keys(cells)]
    reached = []
    for key, g in cells.groupby(keep, dropna=False, sort=False):
        g = g.sort_values('shots')
        hit = g[g.geom_mean <= study.chem_acc_ha]
        identity = dict(zip(keep, key))
        reached.append({**identity, 'first_shots': hit.shots.min() if len(hit) else np.nan,
                        'final_error': g.geom_mean.iloc[-1], 'max_shots': g.shots.max()})
    reached = pd.DataFrame(reached)
    reached['rank'] = reached.groupby('system').first_shots.rank(method='min')
    reached = labelled(reached.sort_values(['system', 'rank', 'final_error']), study)
    return write(out, 'shots_to_accuracy', reached, source=subset, caption='First observed shot budget at which each configuration of the main-analysis '
                 'subset reaches chemical accuracy (blank: not reached), ranked; the final error is at the largest budget.')


# ── ablations ─────────────────────────────────────────────────────────────────────────────────

def ablation_table(study: Study, spec: Mapping[str, Any], data: pd.DataFrame, out: TableDir, section: str = 'ablation',
                   effects: pd.DataFrame | None = None, tests: pd.DataFrame | None = None) -> list[str]:
    """One table per declared ablation or comparison (``section``): for every panel (system, and the row knobs that vary) and shot budget, a column group
    per level (error and dimension) and, for every level but the reference, the ratios of error and of dimension to it. An ablation reads only
    the replicates present at every level of each cell (``analysis.matched_units``), so its error ratio is the paired fold (``csv/ablation_by_shots.csv``)."""
    paired = section == 'ablation'
    frame, combos = ablation_grid(spec, data, paired=paired)
    if by := spec.get('curves_by'):          # its values share a figure panel, and get their own rows here
        combos = [{**combo, by: value} for combo in combos for value in pd.unique(frame[by])]
    factor, reference = spec['factor'], spec['reference']
    levels = [level for level in spec['levels'] if level in set(frame[factor])]
    if len(levels) < 2:
        return []
    name = lambda level: escape_outside_math(plots.level_label(level, factor))          # noqa: E731
    rows = []
    for system in [s for s in study.systems if s in set(frame.system)]:
        for combo in combos:
            panel = panel_rows(frame[frame.system == system], combo)
            if panel.empty:
                continue
            summary = {level: summarize(panel[panel[factor] == level], ['shots']).set_index('shots') for level in levels}
            for shots in sorted(panel.shots.unique()):
                row = {'System': system_label(study, system),
                       **{plots.knob_title(c): escape_outside_math(plots.level_label(v, c)) for c, v in combo.items()}, '$N$': shots_label(shots)}
                base = summary[reference].loc[shots] if reference in summary and shots in summary[reference].index else None
                for level in levels:
                    r = summary[level].loc[shots] if shots in summary[level].index else None
                    row[f'{name(level)} $|\\Delta E|$'] = error_cell(r.geom_mean, r.geom_sem_factor, study.chem_acc_ha, floor=r.get('err_floor', np.nan)) if r is not None else '--'
                    row[f'{name(level)} $D$'] = dim_cell(r.mean_dim, r.std_dim) if r is not None else '--'
                for level in levels:
                    if level == reference:
                        continue
                    r = summary[level].loc[shots] if shots in summary[level].index else None
                    ok = base is not None and r is not None
                    row[f'{name(level)} / {name(reference)}: $|\\Delta E|$'] = sig(r.geom_mean / base.geom_mean, 2) if ok else '--'
                    row[f'{name(level)} / {name(reference)}: $D$'] = sig(r.mean_dim / base.mean_dim, 2) if ok else '--'
                rows.append(row)
    facts = contrast_text(study, spec, frame, contrast_rows(spec, data) if paired else None, effects, tests, warn=True)      # the figure stays quiet
    caption = (f"{escape_outside_math(spec.get('description', section.capitalize() + '.'))} {escape_outside_math(facts)} Error: geometric mean in mHa with the multiplicative SEM (underlined: at or below chemical "
               f"accuracy); $D$: mean $\\pm$ standard deviation of the diagonalized dimension. Ratio columns are the level over the reference "
               f"({escape_outside_math(plots.level_label(reference, factor))}); below 1 the level has the lower error or dimension.")
    name = contrast_name(section, spec)
    return write(out, f"{spec['folder']}/{name}" if 'folder' in spec else name, pd.DataFrame(rows), caption, raw=True, source=frame)


def comparison_tables(study: Study, data: pd.DataFrame, out: TableDir) -> list[str]:
    return [name for spec in contrast_specs(study, 'comparison') for name in ablation_table(study, spec, data, out, 'comparison')]


def ablation_tables(study: Study, data: pd.DataFrame, tests: pd.DataFrame, by_shots: pd.DataFrame, out: TableDir) -> list[str]:
    made = [name for spec in contrast_specs(study, 'ablation') for name in ablation_table(study, spec, data, out, 'ablation', by_shots, tests)]
    if len(tests):
        tested_apart = [c for c in ('scorer', 'angles', 'rounds') if c in tests and tests[c].notna().any()]       # curves_by values, each tested on its own
        shown = tests.reindex(columns=['ablation', *tested_apart, 'test', 'level', 'fold', 'ci_low', 'ci_high', 'n', 'p', 'q', 'r_squared'])
        shown['level'] = shown.level.map(clean_level)
        made += write(out, 'ablation_tests', shown, 'Declared ablations. fold = exp(gamma). Paired: the geometric-mean error of the level over '
                      'the reference, i.e. exp of the mean over independent replicates of the paired log differences. OLS: the level coefficient with '
                      'its replicate-clustered 95% interval (only with at least 10 replicate clusters) and the model r_squared; in a model with an '
                      'interaction knob, a level row is the fold at the reference value of that knob and a level:value row is the ratio of the fold '
                      'at that value to it. BH correction covers all reported tests of the study.', source=shown.drop(columns=['angles'], errors='ignore'))      # one name
    return made


# ── baselines and diagnostics ─────────────────────────────────────────────────────────────────

def baseline_tables(ucj: pd.DataFrame, accuracy: pd.DataFrame, study: Study, out: TableDir) -> list[str]:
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


def matched_dimension_table(study: Study, output: Path, cells: pd.DataFrame, out: TableDir) -> list[str]:
    """HCI against the headline QSENSE curves at equal diagonalized dimension (dimension_comparison.compare): at each HCI point, the QSENSE error
    log-log interpolated at that dimension and the ratio of the two errors (owner, 2026-10-26: a table, no CSV)."""
    _, matched = dimension_comparison.compare(study, output)
    headline = set(cells.loc[cells['headline'].astype(bool), 'curve_id']) if 'headline' in cells else set()
    matched = matched[matched.curve_id.isin(headline)] if len(matched) else matched
    if matched.empty:
        return write(out, 'hci_matched_dimension', pd.DataFrame(), '')
    mha = lambda v: '--' if pd.isna(v) else f'{1e3 * v:.3g}'
    curves = cells.drop_duplicates('curve_id').set_index('curve_id')
    several_sets = curves.loc[list(headline), 'senset'].nunique() > 1

    def curve_name(curve_id: str) -> str:          # what tells the headline curves apart: the shot allocation scorer, R, the seniority set
        row = curves.loc[curve_id]
        parts = [plots.scorer_style(row.scorer)[0], *([f'R = {int(row.rounds)}'] if pd.notna(row.rounds) else []),
                 *([f'$\\Omega$ = {row.senset}'] if several_sets else [])]
        return escape_outside_math(', '.join(parts))
    table = pd.DataFrame({'System': [system_label(study, s) for s in matched.system], 'QSENSE curve': [curve_name(c) for c in matched.curve_id],
                          'HCI seed': [escape(str(s).upper()) for s in matched.hci_seed], '$\\epsilon$': [f'{e:g}' for e in matched.hci_eps],
                          'Dimension': [f'{d:,.0f}' for d in matched.dimension], 'QSENSE (mHa)': [mha(v) for v in matched.qsense_error_interpolated],
                          'HCI (mHa)': [mha(v) for v in matched.hci_error],
                          'HCI / QSENSE': ['--' if pd.isna(v) else f'{v:.3g}' for v in matched.error_ratio_hci_over_qsense]})
    return write(out, 'hci_matched_dimension', table, 'HCI against the headline QSENSE curves at equal diagonalized dimension: at each HCI '
                 'selection threshold, the QSENSE error log-log interpolated at the HCI point\'s dimension (never extrapolated: -- outside the QSENSE '
                 'range), and the ratio of the two errors (below 1: HCI more accurate). The other QSENSE curves: ' + escape('sqdlab.dimension_comparison.compare.'),
                 raw=True, source=matched)


def infidelity_cell(value: float) -> str:
    """An infidelity 1 - F to two significant figures, below 0.01 as $m\\times10^{e}$."""
    if pd.isna(value):
        return '--'
    if value >= .01:
        return f'{value:.2g}'
    mantissa, exponent = f'{value:.1e}'.split('e')
    return rf'${mantissa}\times10^{{{int(exponent)}}}$'


def final_state_table(study: Study, output: Path, out: TableDir) -> list[str]:
    """1 - F with the FCI ground state of the final states of the headline experiment (every R it ran) and of the baselines, a row per
    system, R and shot budget: the states the per-round infidelity figure draws at R (owner, 2026-10-27), each the geometric mean over its
    seeds; from csv round_state_fidelity, preparation_state_fidelity and baseline_state_fidelity."""
    from .figures import baseline_seed_lines, geometric, nearest_hci        # the figure's matching and means, so table and figure agree
    selection = {k: v for k, v in headline_selection(output).items() if k != 'rounds'}
    states = read(output, 'round_state_fidelity')
    if 'condition' not in selection or states.empty:
        return write(out, 'final_state_fidelity', pd.DataFrame(), '')
    states = restrict(states, selection)
    preparations, baselines = read(output, 'preparation_state_fidelity'), read(output, 'baseline_state_fidelity')
    mine = lambda state, system: baselines[(baselines.state == state) & (baselines.system == system)] if len(baselines) else baselines   # noqa: E731
    seeds = [s for s in ('hf', 'af') if len(baselines) and s in set(baselines.hci_seed.dropna())]
    rows = []
    for (system, rounds, shots), runs in states.groupby(['system', 'rounds', 'shots']):
        final = runs[runs['round'].isna()]
        last = runs[(runs.state == 'round_psi0') & (runs['round'] == rounds)]
        whole = preparations[(preparations.scope == 'through_round') & (preparations['round'] == rounds)
                             & preparations.history_file.isin(set(last.history_file))] if len(preparations) else preparations
        circuit, ucj = mine('ucj_circuit', system), mine('ucj_sqd', system)
        ucj = ucj[ucj.shots == shots] if len(ucj) else ucj
        hci = nearest_hci(baselines, system, last.frame.iloc[0], last.bag_size.median()) if len(baselines) else baselines
        row = {'System': system_label(study, system), '$R$': f'{int(rounds)}', '$N$': escape_outside_math(shots_label(shots)), 'Seeds': f'{last.seed.nunique()}',
               'UCJ circuit': infidelity_cell(circuit.infidelity.iloc[0]) if len(circuit) else '--',
               'QSENSE preparations, whole run': infidelity_cell(geometric(1 - whole.preparation_fidelity)
                                                                 if len(whole) == len(last) and whole.preparation_fidelity.notna().all() else np.nan),
               r'$\psi_0$ of round $R$': infidelity_cell(geometric(final[final.state == 'final_before_rotation'].infidelity)),
               'After the rotation': infidelity_cell(geometric(final[final.state == 'final_after_rotation'].infidelity)),
               'UCJ-SQD final': infidelity_cell(geometric(ucj.infidelity)) if len(ucj) else '--'}
        for seed in seeds:
            match = hci[hci.hci_seed == seed] if len(hci) else hci
            row[f'HCI, {seed.upper()} seed'] = (rf'{infidelity_cell(match.infidelity.iloc[0])} ($\times${match.bag_size.iloc[0] / last.bag_size.median():.2g})'
                                                if len(match) else '--')
        row['_key'] = (list(study.systems).index(system), rounds, shots)
        rows.append(row)
    table = pd.DataFrame(rows).sort_values('_key', kind='stable').drop(columns='_key')
    condition = selection['condition'][0]
    label = study.experiments[condition].label if condition in study.experiments else condition
    ucj_seeds = ''.join(f' {line.removeprefix("UCJ-SQD seeds: ")}' for line in baseline_seed_lines(study, baselines, list(states.system.unique())))
    caption = (f'Infidelity 1 - F with the FCI ground state of the final states, per system, number of rounds $R$ and shot budget $N$: the headline '
               f'experiment ({label}) against the baselines; each entry the geometric mean over the seeds (Seeds: ours; UCJ-SQD{ucj_seeds}). '
               'UCJ circuit: the UCJ state UCJ-SQD samples (CCSD-initialized, not optimized), one per system. QSENSE preparations, whole run: '
               r'1 - F$_\mathrm{prep}$ with F$_\mathrm{prep} = \sum_j w_j |\langle\Psi_\mathrm{FCI}|\phi_j\rangle|^2$ over the UCSF states $\phi_j$ '
               'the run funded, $w_j$ their shares of all its shots (the average fidelity of one shot\'s prepared state; -- where a state could not be '
               r'rebuilt). $\psi_0$ of round $R$: the final subspace ground state before the orbital rotation; after the rotation: the reported state, '
               'compared in the FCIDUMP orbitals. UCJ-SQD final: the lowest root of any spin of its subspace at the same $N$ (a state of another spin '
               'than the singlet has F = 0). HCI: the converged state of the benchmark grid nearest in size to our round-$R$ subspace (the median '
               'over the seeds), its size over ours in brackets. Values per run in csv round_state_fidelity, preparation_state_fidelity and '
               'baseline_state_fidelity.')
    return write(out, 'final_state_fidelity', table, escape_outside_math(caption), long=False, raw=True, source=states, result=False)


def software(out: TableDir) -> list[str]:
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


def diagnostic_tables(study: Study, output: Path, out: TableDir) -> list[str]:
    made = []
    weights = read(output, 'seniority_weights')
    if len(weights):
        wide = weights.pivot_table(index=['system', 'seniority'], columns=['source', 'frame'], values='weight', sort=False)
        wide.columns = [f'{source}, {frame}' for source, frame in wide.columns]
        dimensions = weights.drop_duplicates(['system', 'seniority'])[['system', 'seniority', 'dimension']]
        made += write(out, 'seniority_weights', wide.reset_index().merge(dimensions, on=['system', 'seniority']),
                      'Probability weight of each seniority sector of the FCI ground state and of the DMRG ground states at the declared bond '
                      'dimensions (spin-adapted MPS: multiplets), in each declared orbital frame, and the determinant count of the sector.')
    made += write(out, 'rotation_logs', logs.rotation_logs(study), 'DMRG-based orbital-rotation optimization of the declared frames, from the result file of '
                  'the last attempt of each chain: bond dimensions, cost function before and after, iterations. The earlier attempts of a '
                  'chain are not on disk, so chain totals cannot be reported.')
    return made


def power_table(output: Path, out: TableDir) -> list[str]:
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


def run(study: Study, runs: pd.DataFrame, *, output_dir: str | Path | None = None, provenance: Provenance | None = None,
        prefix: str | None = None) -> dict[str, list[str]]:
    """Write every table to ``tables/`` and ``tables/<prefix>_all_tables.tex``; returns the names written, by family. ``provenance`` (built by
    the report) states the data's origin in every caption; ``prefix``: the report's file prefix (``plots.report_prefix``, computed here when
    not given)."""
    output = Path(output_dir or study.output_dir)
    data = prepare(runs, study)
    out = TableDir(output / 'tables', provenance or Provenance.build(study, {}), prefix or plots.report_prefix(study, data, output))
    out.path.mkdir(parents=True, exist_ok=True)
    subset = main_subset(study, data)
    cells = read(output, 'cells')
    best = ucj_role(read(output, 'ucj_variants'), 'headline_best')
    accuracy = read(output, 'dimension_at_accuracy')
    if len(accuracy) and len(cells) and 'power' in study.sections:
        main_ids = set(main_subset(study, cells).curve_id)
        accuracy = accuracy[(accuracy.method != 'QSENSE') | accuracy.curve_id.isin(main_ids)]
    made = {
        'benchmark': headline(read(output, 'headline_comparison'), study, out),
        'configurations': [*scorer_comparison(subset, best, study, out),
                           *per_seniority_best(data, best, study, out), *accuracy_tables(subset, study, out)],
        'ablations': ablation_tables(study, data, read(output, 'ablation_tests'), read(output, 'ablation_by_shots'), out),
        'comparisons': comparison_tables(study, data, out),
        'baselines': [*baseline_tables(ucj_role(read(output, 'ucj_variants'), 'declared_frame'), accuracy, study, out),
                      *matched_dimension_table(study, output, cells, out)],
        'diagnostics': [*diagnostic_tables(study, output, out), *final_state_table(study, output, out), *software(out)],
        'power': power_table(output, out),
    }
    (out.path / f'{all_tables_name(out.prefix)}.tex').write_text(all_tables(made))
    return made


TITLES = {'benchmark': 'Benchmark', 'configurations': 'Configurations (main-analysis subset)', 'ablations': 'Ablations', 'comparisons': 'Comparisons',
          'baselines': 'Baselines', 'diagnostics': 'Diagnostics', 'power': 'Pilot power analysis'}


def all_tables_name(prefix: str) -> str:
    """The LaTeX document that collects a report's tables, without its extension: ``<prefix>_all_tables`` (``plots.report_prefix``)."""
    return plots.prefixed('all_tables', prefix)


def all_tables(made: Mapping[str, list[str]]) -> str:
    text = ('\\documentclass{article}\n\\usepackage[margin=1.5cm,landscape]{geometry}\n\\usepackage{booktabs}\n\\usepackage{longtable}\n'
            '\\usepackage[T1]{fontenc}\n\\begin{document}\n\\scriptsize\n\\setlength{\\tabcolsep}{3pt}\n')
    for family, names in made.items():
        if names:
            text += f'\\section*{{{TITLES[family]}}}\n' + '\n\\clearpage\n'.join(f'\\input{{{n}.tex}}' for n in names) + '\n\\clearpage\n'
    return text + '\\end{document}\n'
