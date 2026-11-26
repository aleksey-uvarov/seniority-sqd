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
from . import benchmark_curves, dimension_comparison, logs, plots, stats
from . import rounds_decided_during_the_run as decided
from .benchmark import ucj_role, with_ucj_pooling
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
    # (symbol, sentence): a table whose caption or columns use the symbol defines it once at the end of its caption (owner, 2026-11-25:
    # epsilon_2 named in Ha, sqdlab.rounds_decided_during_the_run.ADMISSION_DEFINITION)
    definitions: tuple[tuple[str, str], ...] = ()


def write(out: TableDir, name: str, frame: pd.DataFrame, caption: str, *, long: bool = True, raw: bool = False,
          source: pd.DataFrame | None = None, result: bool = True) -> list[str]:
    """Write ``tables/<prefix>_<name>.tex``, the name extended by the angle sources and bandit windows (``plots.tagged``) of ``source``, the rows
    the table was built from (default: the table itself). The caption ends with the provenance of ``source`` (date, commit, experiments, data, code
    regimes, reference energies), as a figure's does, and, with ``result`` (a table of errors), what the errors show."""
    source = frame if source is None else source
    if len(frame):
        name = plots.prefixed(plots.tagged(name, source), out.prefix)          # a ``folder/name`` is written under tables/folder/
        origin = out.provenance.caption(source, result=result) if out.provenance else ''
        text = ' '.join([caption, origin, *map(str, frame.columns)]) + ' ' + frame.astype(str).to_string()
        caption += ''.join(f' {sentence}.' for symbol, sentence in out.definitions if symbol in text)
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
        ucj = with_ucj_pooling(ucj)        # pooled (U x U) and A x B rows: separate rows, a column only when some are pooled
        any_pooled = bool(ucj['pool_alpha_and_beta_strings'].any())
        for (system, frame, source, rotation, split, pooled, tol, shots), g in ucj.groupby(['system', 'frame', 'source', 'pp_rot', 'split_spins',
                                                                                         'pool_alpha_and_beta_strings', 'tol', 'shots'], sort=True, dropna=False):
            row = {'System': system_label(study, system), 'Frame': escape(str(frame)), 'Source': escape(str(source)), 'Rotation': escape(str(rotation)),
                   'Split spins': plots.level_label(split), **({'Strings pooled': plots.level_label(bool(pooled))} if any_pooled else {}),
                   'Tolerance': plots.level_label(tol), '$N$': shots_label(shots)}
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
    from .figures import baseline_seed_lines, figure_mean, nearest_hci        # the figure's matching and means, so table and figure agree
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
        hci = nearest_hci(baselines, system, last.frame.iloc[0], last.bag_size.mean()) if len(baselines) else baselines
        row = {'System': system_label(study, system), '$R$': f'{int(rounds)}', '$N$': escape_outside_math(shots_label(shots)), 'Seeds': f'{last.seed.nunique()}',
               'UCJ circuit': infidelity_cell(circuit.infidelity.iloc[0]) if len(circuit) else '--',
               'QSENSE preparations, whole run': infidelity_cell(figure_mean(1 - whole.preparation_fidelity)
                                                                 if len(whole) == len(last) and whole.preparation_fidelity.notna().all() else np.nan),
               r'$\psi_0$ of round $R$': infidelity_cell(figure_mean(final[final.state == 'final_before_rotation'].infidelity)),
               'After the rotation': infidelity_cell(figure_mean(final[final.state == 'final_after_rotation'].infidelity)),
               'UCJ-SQD final': infidelity_cell(figure_mean(ucj.infidelity)) if len(ucj) else '--'}
        for seed in seeds:
            match = hci[hci.hci_seed == seed] if len(hci) else hci
            row[f'HCI, {seed.upper()} seed'] = (rf'{infidelity_cell(match.infidelity.iloc[0])} ($\times${match.bag_size.iloc[0] / last.bag_size.mean():.2g})'
                                                if len(match) else '--')
        row['_key'] = (list(study.systems).index(system), rounds, shots)
        rows.append(row)
    table = pd.DataFrame(rows).sort_values('_key', kind='stable').drop(columns='_key')
    condition = selection['condition'][0]
    label = study.experiments[condition].label if condition in study.experiments else condition
    ucj_seeds = ''.join(f' {line.removeprefix("UCJ-SQD seeds: ")}' for line in baseline_seed_lines(study, baselines, list(states.system.unique())))
    caption = (f'Infidelity 1 - F with the FCI ground state of the final states, per system, number of rounds $R$ and shot budget $N$: the headline '
               f'experiment ({label}) against the baselines; each entry the {stats.figure_error_mean_text()} over the seeds, as the figure draws it (Seeds: ours; UCJ-SQD{ucj_seeds}). '
               'UCJ circuit: the UCJ state UCJ-SQD samples (CCSD-initialized, not optimized), one per system. QSENSE preparations, whole run: '
               r'1 - F$_\mathrm{prep}$ with F$_\mathrm{prep} = \sum_j w_j |\langle\Psi_\mathrm{FCI}|\phi_j\rangle|^2$ over the UCSF states $\phi_j$ '
               'the run funded, $w_j$ their shares of all its shots (the average fidelity of one shot\'s prepared state; -- where a state could not be '
               r'rebuilt). $\psi_0$ of round $R$: the final subspace ground state before the orbital rotation; after the rotation: the reported state, '
               'compared in the FCIDUMP orbitals. UCJ-SQD final: the lowest root of any spin of its subspace at the same $N$ (a state of another spin '
               'than the singlet has F = 0). HCI: the converged state of the benchmark grid nearest in size to our round-$R$ subspace (the arithmetic '
               'mean over the seeds), its size over ours (HCI / ours) in brackets. Values per run in csv round_state_fidelity, preparation_state_fidelity and '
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
    out = TableDir(output / 'tables', provenance or Provenance.build(study, {}), prefix or plots.report_prefix(study, data, output),
                   definitions=(('\\epsilon_2', decided.ADMISSION_DEFINITION),) if decided.admission_named_by_its_symbol(study) else ())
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
        'rounds_decided_during_the_run': [*rounds_decided_during_the_run_tables(study, data, output, out),
                                          *rounds_decided_during_the_run_factor_tables(study, output, out),
                                          *rounds_decided_during_the_run_factor_extension_tables(study, output, out),
                                          *rounds_decided_during_the_run_policy_tables(study, output, out),
                                          *rounds_decided_during_the_run_arm_tables(study, output, out),
                                          *rounds_decided_during_the_run_configuration_tables(study, output, out),
                                          *rounds_decided_during_the_run_every_setting_table(study, output, out),
                                          *rounds_decided_during_the_run_supporting_tables(study, output, out)],
    }
    (out.path / f'{all_tables_name(out.prefix)}.tex').write_text(all_tables(made))
    return made


def rounds_decided_during_the_run_tables(study: Study, data: pd.DataFrame, output: Path, out: TableDir) -> list[str]:
    """``[rounds_decided_during_the_run]``: one row per system and level of each experiment the figure groups name (sqdlab.rounds_decided_during_the_run):
    replicates, the medians over them of the rounds used and the sectors admitted (the last round's), the means of the shots used and the
    determinants diagonalized, the geometric means of the errors before and after the rotation, and the stop reasons with their counts."""
    groups = decided.figure_groups(study)
    if not groups:
        return []
    conditions = list(dict.fromkeys(c for group in groups for c in group['conditions']))
    rows = data[data.condition.isin(conditions)].copy()
    if rows.empty:
        return []
    round_runs, metrics = read(output, 'round_runs'), read(output, 'round_metrics')
    levels = [k for k in decided.LEVEL_KNOBS if k in rows]
    if len(round_runs) and len(metrics):
        last = metrics.sort_values('round').groupby('run').tail(1)[['run', 'n_admitted']]
        keys = [c for c in ('condition', 'system', 'replicate', 'seed', 'method', *levels) if c in round_runs]
        admitted = round_runs.merge(last, on='run')[[*keys, 'n_admitted']]
        rows = rows.merge(admitted.astype({k: rows[k].dtype for k in keys if k in rows}), on=keys, how='left')
    labels = {name: exp.label for name, exp in study.experiments.items()}
    table = []
    for (system, condition, scorer, *level), g in rows.groupby(['system', 'condition', 'scorer', *levels], dropna=False, sort=False):
        varying = decided.varying_levels(rows[(rows.condition == condition) & (rows.scorer == scorer)], ['system'])
        stops = g['stop_reason'].fillna('none').value_counts()
        # braced: a row that starts with "[" ([2Fe--2S]) would be read as the optional length of the row break before it
        table.append({'System': '{' + (study.systems[system].label if system in study.systems else escape(system)) + '}', 'Experiment': escape_outside_math(labels.get(condition, condition)),
                      'Shot allocation scorer': escape(plots.scorer_style(scorer)[0]),
                      'Levels': decided.level_text(dict(zip(levels, level)), varying) or '--', 'Replicates': len(g),
                      'Rounds used (median)': g['rounds_used'].median(), 'Shots used (mean)': g['shots_used'].mean(),
                      'Sectors admitted, last round (median)': g['n_admitted'].median() if 'n_admitted' in g else np.nan,
                      'Determinants diagonalized (mean)': g['dim'].mean(),
                      'Error before rotation, geometric mean (mHa)': 1e3 * float(np.exp(np.log(g['err_before'].clip(lower=1e-12)).mean())),
                      'Error after rotation, geometric mean (mHa)': 1e3 * float(np.exp(np.log(g['err_after'].clip(lower=1e-12)).mean())),
                      'Stop reasons (runs)': escape(', '.join(f'{reason} ({n})' for reason, n in stops.items()))})
    frame = pd.DataFrame(table)
    return write(out, 'rounds_decided_during_the_run', frame, escape_outside_math(
                 'Runs whose number of rounds and shots per round are decided during the run: per system and level of b or $\\epsilon_1$ '
                 '(the levels an experiment lists), the replicates, the medians over them of the rounds used and of the sectors admitted by the '
                 'last round, the means over them of the shots used and of the determinants diagonalized, and the geometric means over them of the error against the reference '
                 'energy before and after the orbital rotation (mHa). A run ends after the first round that lowers $E_0$ by less than '
                 '$\\epsilon_1$ (energy_lowering_below_threshold) or before a round that funds no state (no_score_left).'),
                 raw=True, source=rows)


# the owner's rule from the verdicts to a pick (plan 3.5), as every picks table states it
PICK_RULE = ('1, the energy separates the two options (energy for the shots and for the dimension, against each HCI curve the study has; '
             'opposite directions do not); 2, else the cost does (shots used and the wall time with every state rebuild charged, '
             'likewise); 3, else the least work or new '
             'formalism. The pick is the option the rule prefers to every other one.')


def system_cell(study: Study, r: Any) -> str:
    """A system as the decision tables write it: its label, or ``pooled (21 seeds)`` for the line over the study's systems."""
    system = (f'pooled ({int(r.units)} seeds)' if r.system == decided.POOLED else
              study.systems[r.system].label if r.system in study.systems else str(r.system))
    return '{' + system + '}'


def effect_cells(r: Any) -> dict[str, Any]:
    """The cells of one paired effect (sqdlab.rounds_decided_during_the_run.paired_effect_of_levels) in a decision table: the effect A / B
    with its 95 % interval, the verdict and whether it is within 10 %, the exact sign-flip p with its floor and adjusted within the
    decision, the matched pairs where A is lower, equal, higher, the pairs left out, the spread over the matched combinations, the seeds."""
    computable = np.isfinite(r.effect)
    return {'Effect A / B, 95 \\% interval (ratio)': f'{r.effect:.3f} [{r.low:.3f}, {r.high:.3f}]' if computable else '--',
            'Verdict': r.verdict + (', within 10 \\%' if r.within_ten_percent else ''),
            'p, exact sign flip (its floor; BH within the decision)': f'{r.p:.3g} ({r.p_floor:.3g}; {r.p_bh:.3g})' if computable else '--',
            'Matched pairs: A lower / equal / higher (pairs)': f'{r.a_lower} / {r.equal} / {r.a_higher}',
            'Pairs not scored / combinations missing a run (pairs)': f'{r.pairs_not_scored} / {r.missing_combinations}',
            '10th--90th percentile over the combinations (ratio)': f'{r.spread_p10:.3f}--{r.spread_p90:.3f}' if computable else '--',
            'Seeds': int(r.units)}


def p_floors(rows: pd.DataFrame) -> str:
    """The smallest p the sign-flip test of a decision table's rows can give, per system and pooled (2 / 2^seeds)."""
    seeds = rows[rows.system != decided.POOLED].units.max()
    pooled = rows[rows.system == decided.POOLED].units.max()
    return f'{decided.smallest_p(seeds):.3g} per system' + (f', {decided.smallest_p(pooled):.2g} pooled' if np.isfinite(pooled) else '')


def rounds_decided_during_the_run_factor_tables(study: Study, output: Path, out: TableDir) -> list[str]:
    """``[[rounds_decided_during_the_run.decision]]`` of kind factor (plan section 5): one table per decision from
    ``csv/factorial_decision_effects.csv``, a row per design, criterion, two levels A / B and system (then pooled over the systems): the
    effect A / B with its 95 % interval, the verdict (plan 3.3) and whether the effect is within 10 %, the exact sign-flip p with its floor
    and adjusted within the decision, the matched pairs where A is lower, equal, higher, the pairs left out, the 10th to 90th percentile
    over the matched combinations, and the seeds."""
    effects = read(output, 'factorial_decision_effects')
    if effects.empty:
        return []
    declared, labels = decided.factors(study), {name: exp.label for name, exp in study.experiments.items()}
    designs = {d['name']: labels.get(d['experiment'], d['name']) for d in decided.designs(study)}
    criteria = list(decided.CRITERIA)
    written = []
    for decision in decided.factor_decisions(study):
        factor = declared[decision['factor']]
        rows = effects[(effects.decision == decision['name']) & effects.split_factor.isna()].copy()
        if rows.empty:
            continue

        def level(value):
            return decided.level_label(factor, next(v for v in factor['levels'] if decided.is_level(pd.Series([value]), v)[0]))

        rows['order'] = rows.criterion.map(criteria.index)
        rows = rows.sort_values(['design', 'order'], kind='stable')
        table = []
        for _, r in rows.iterrows():
            table.append({'Shots-per-round rule': escape_outside_math(designs.get(r.design, r.design)),
                          'Criterion': escape_outside_math(decided.CRITERIA[r.criterion][1]),
                          'A / B': escape_outside_math(f'{level(r.level_a)} / {level(r.level_b)}'), 'System': system_cell(study, r),
                          **effect_cells(r)})
        floors = p_floors(rows)
        written += write(out, f'rounds_decided_during_the_run/factor_decision_{decision["name"]}', pd.DataFrame(table), escape_outside_math(
            f'{decision["title"]}. A run ends after the first round that lowers $E_0$ by less than $\\epsilon_1$; its shots are an outcome. '
            'Two runs pair when they share the seed and the level of every other factor of their design. Per seed, d = the mean over its '
            'matched combinations of log(A) - log(B); effect A / B = exp(mean d) over the seeds, the 95 % interval by Student t over the '
            f'seeds; seeds: {decided.seeds_text(read(output, "factorial_runs"), study)}, the smallest p the sign-flip test can give: {floors}. '
            'Verdict: "A better" when the interval lies below 1, "B better" above 1, else "not separated"; "within 10 %": the effect lies '
            'between 0.9 and 1.11. Every criterion is lower-is-better. A pair whose run lies outside the reference curve\'s stored points '
            '(the fixed-$N$ headline: its stored budgets or dimensions; HCI: its stored dimensions) is not scored on that criterion and is '
            'counted. Equal: the two values agree to 1e-9 relative (the same run).'), raw=True, result=False)
        # the pick by the owner's rule (plan 3.5) per design and system, and where each level beats the stored headline
        picks = decided.picks(effects, study, decision)
        beats = decided.beats_the_headline(decided.level_curves(read(output, 'factorial_runs'), study, decision))
        table = []
        for _, p in picks.iterrows():
            here = beats[(beats.design == p.design) & (beats.system.astype(str) == str(p.system))]
            table.append({'Shots-per-round rule': escape_outside_math(designs.get(p.design, p.design)),
                          'System': '{' + (study.systems[p.system].label if p.system in study.systems else str(p.system)) + '}',
                          'Pick (plan 3.5)': escape_outside_math(level(p.pick)) if p.pick is not None and not pd.isna(p.pick)
                          else 'none preferred to every other',
                          'Every two levels: the rule\'s choice (its step)': escape_outside_math(p.pairwise)
                          if decided.factors(study)[decision['factor']].get('symbol_names_the_square_root') else escape(p.pairwise),
                          'Beats the stored headline (per level, over b)': escape_outside_math('; '.join(
                              f'{level(b.level)}: {b.beats_the_headline}' + (f' (not compared: {b.not_compared})' if b.not_compared else '')
                              for b in here.itertuples()))})
        written += write(out, f'rounds_decided_during_the_run/factor_decision_{decision["name"]}_picks', pd.DataFrame(table), escape_outside_math(
            f'{decision["title"]}: the pick per shot policy and system by the owner\'s rule (plan 3.5): {PICK_RULE} Against the stored '
            f'headline: per level, the points of its curve (one per b, the geometric mean over the seeds ({decided.seeds_text(read(output, "factorial_runs"), study)}) and the other factors\' '
            'combinations) whose error lies below the headline\'s at their own shots used, the 95 % interval of the seeds below 1; a point '
            'without runs inside the headline\'s stored budgets is not compared.'), raw=True, result=False)
    return written


def rounds_decided_during_the_run_factor_extension_tables(study: Study, output: Path, out: TableDir) -> list[str]:
    """The decisions of a factor with extension levels (owner, 2026-11-24) on the pairs that hold a run of the grid's extension: one table per
    decision from ``csv/factorial_extension_decision_effects.csv``, its rows as :func:`rounds_decided_during_the_run_factor_tables` writes
    them (unsplit), apart from the complete grid's table."""
    effects = read(output, 'factorial_extension_decision_effects')
    if effects.empty:
        return []
    declared = {name: decided.with_extension_levels(f) for name, f in decided.factors(study).items()}
    labels = {name: exp.label for name, exp in study.experiments.items()}
    designs = {d['name']: labels.get(d['experiment'], d['name']) for d in decided.designs(study)}
    extension, criteria = read(output, 'factorial_extension_runs'), list(decided.CRITERIA)
    written = []
    for decision in decided.factor_decisions(study):
        factor = declared[decision['factor']]
        rows = effects[(effects.decision == decision['name']) & effects.split_factor.isna()].copy()
        if rows.empty:
            continue

        def level(value):
            label = decided.level_label(factor, next(v for v in factor['levels'] if decided.is_level(pd.Series([value]), v)[0]))
            return label + (' (extension)' if any(decided.is_level(pd.Series([value]), v)[0] for v in factor['extension_levels']) else '')

        rows['order'] = rows.criterion.map(criteria.index)
        rows = rows.sort_values(['design', 'order'], kind='stable')
        table = [{'Shots-per-round rule': escape_outside_math(designs.get(r.design, r.design)),
                  'Criterion': escape_outside_math(decided.CRITERIA[r.criterion][1]),
                  'A / B': escape_outside_math(f'{level(r.level_a)} / {level(r.level_b)}'), 'System': system_cell(study, r),
                  **effect_cells(r)} for _, r in rows.iterrows()]
        scorers = ' and '.join(plots.scorer_style(s)[0] for s in dict.fromkeys(extension.scorer)) if len(extension) else 'none'
        written += write(out, f'rounds_decided_during_the_run/factor_decision_{decision["name"]}_extension', pd.DataFrame(table), escape_outside_math(
            f'{decision["title"]}, on the extension of the grid (2026-11-24): the pairs at least one of whose runs is at a level only the '
            f'extension has ({", ".join(decided.level_label(f, v) for f in declared.values() for v in f.get("extension_levels", []))}), its '
            f'shot allocation scorers {scorers} only, its seeds {decided.seeds_text(extension, study)}. The pairs of the complete grid are '
            'in the decision\'s own table, not here. Two runs pair when they share the seed and the level of every other factor of their '
            'design; per seed, d = the mean over its matched combinations of log(A) - log(B), effect A / B = exp(mean d) over the seeds with '
            'the 95 % interval by Student t over them: with one seed per system there is no interval ("one seed"), the pooled line is over '
            'the systems. Benjamini-Hochberg within these rows. Equal: the two values agree to 1e-9 relative (the same run, which stopped '
            'alike at both levels).'), raw=True, result=False)
    return written


def rounds_decided_during_the_run_policy_tables(study: Study, output: Path, out: TableDir) -> list[str]:
    """``[[rounds_decided_during_the_run.decision]]`` of kind policy (D3): the effects of the first policy against the second at each level of
    its ``each_level_of`` factor, over every b and at each policy's best b, a row per comparison, criterion and system; then the pick by
    the owner's rule per system and level, at the best b."""
    effects = read(output, 'factorial_decision_effects')
    if effects.empty or 'comparison' not in effects:
        return []
    labels = {name: exp.label for name, exp in study.experiments.items()}
    names = {d['name']: labels.get(d['experiment'], d['name']) for d in decided.designs(study)}
    seeds = decided.seeds_text(read(output, 'factorial_runs'), study)

    def option(text):
        return next((text.replace(name, label, 1) for name, label in names.items() if text.startswith(name)), text)

    written = []
    for decision in decided.policy_decisions(study):
        rows = effects[effects.decision == decision['name']].copy()
        if rows.empty:
            continue
        rows['order'] = rows.criterion.map(list(decided.CRITERIA).index)
        rows = rows.sort_values(['comparison', 'level_b', 'order'], kind='stable')
        table = [{'Comparison of b': r.comparison, 'A / B': escape_outside_math(f'{option(r.level_a)} / {option(r.level_b)}'),
                  'Criterion': escape_outside_math(decided.CRITERIA[r.criterion][1]), 'System': system_cell(study, r), **effect_cells(r)}
                 for _, r in rows.iterrows()]
        written += write(out, f'rounds_decided_during_the_run/policy_decision_{decision["name"]}', pd.DataFrame(table), escape_outside_math(
            f'{decision["title"]}. The two policies share no b. Every b: each b of one policy against each b of the other, at the same seed '
            'and the same levels of the factors both vary (the allocation scorer, epsilon_1, epsilon_2); only the reference scales put two '
            'runs of different b on one scale, so only they are compared. Best b: each policy at its b with the lowest median over the seeds '
            'of the criterion, per system and combination of those factors (the shots used and the wall time at the b of the energy for the '
            'shots); a combination with no b scored is counted as missing. Per seed, d = the mean over its matched pairs of log(A) - log(B); '
            f'effect A / B = exp(mean d), the 95 % interval by Student t over the seeds ({seeds}); the smallest p the sign-flip test can give: '
            f'{p_floors(rows)}. Verdict: "A better" when the interval lies below 1, "B better" above 1, else "not separated". Every '
            'criterion is lower-is-better.'), raw=True, result=False)
        picks = decided.policy_picks(effects, decision)
        table = [{'System': '{' + (study.systems[p.system].label if p.system in study.systems else str(p.system)) + '}',
                  'A / B': escape_outside_math(f'{option(decision["designs"][0])} / {option(p.level_b)}'),
                  'Pick (plan 3.5), at the best b': escape_outside_math(option(p.pick)), 'Step': int(p.step)} for p in picks.itertuples()]
        written += write(out, f'rounds_decided_during_the_run/policy_decision_{decision["name"]}_picks', pd.DataFrame(table), escape_outside_math(
            f'{decision["title"]}: the pick per system and score floor by the owner\'s rule (plan 3.5), at each policy\'s best b (over every b '
            f'the cost is not compared): {PICK_RULE} Step 3 between the two policies: the highest-scored one adds one parameter (b), the '
            'lowest-scored one b and a score floor.'), raw=True, result=False)
    return written


def rounds_decided_during_the_run_arm_tables(study: Study, output: Path, out: TableDir) -> list[str]:
    """The first runs' paired decisions read by the plan's rule on their arms (D2, D5 "none", D10): per decision, every two levels of each
    series, criterion and system (then pooled), the effect with its verdict; with one seed per system (N2 (10e,14o)), the ratio and its
    direction only, and no pooled test (plan D10: one replicate, no test). Then D2: whether the two arms sampled the same determinants."""
    effects = read(output, 'arm_decision_effects')
    written = []
    if len(effects):
        one_seed = effects[effects.system != decided.POOLED].units.max() <= 1
        for decision in [d for d in decided.decisions(study) if d['kind'] == 'paired']:
            rows = effects[effects.decision == decision['name']].copy()
            if one_seed:
                rows = rows[rows.system != decided.POOLED]
            if rows.empty:
                continue
            rows['order'] = rows.criterion.map(list(decided.CRITERIA).index)
            rows = rows.sort_values(['series', 'level_b', 'level_a', 'order'], kind='stable')
            table = []
            for _, r in rows.iterrows():
                row = {'Series': escape_outside_math(r.series), 'A / B': escape_outside_math(f'{r.level_a} ({r.arm_a}) / {r.level_b} ({r.arm_b})'),
                       'Criterion': escape_outside_math(decided.CRITERIA[r.criterion][1]), 'System': system_cell(study, r)}
                if one_seed:
                    row.update({'A / B, one seed (ratio)': f'{r.effect:.3f}' if np.isfinite(r.effect) else '--', 'Direction': r.direction or '--'})
                else:
                    row.update(effect_cells(r))
                table.append(row)
            seeds = rows[rows.system != decided.POOLED].units.max()
            test = ('One seed per system: the ratio of the two runs and its direction (A lower, equal, higher) only; no interval, no test, '
                    'no line pooled over the geometries.' if one_seed else
                    f'Per seed, the log ratio of the two arms\' runs (the first runs\' seeds are the grid\'s replicates 1 to {int(seeds)}); effect '
                    f'A / B = exp(mean), the 95 % interval by Student t over the seeds ({int(seeds)} per system); the smallest p the sign-flip test '
                    f'can give: {p_floors(rows)}. Verdict: "A better" when the interval lies below 1, "B better" above 1, else "not separated".')
            written += write(out, f'rounds_decided_during_the_run/arm_decision_{decision["name"]}', pd.DataFrame(table), escape_outside_math(
                f'{decision["title"]}: the declared arms compared by the analysis plan\'s rule (A: the later declared level, B: the earlier). '
                f'{test} Every criterion is lower-is-better; a run outside the reference curve\'s stored points is not scored on that '
                'criterion.'), raw=True, result=False)
    same = read(output, 'arm_decision_same_samples')
    for decision in [d for d in decided.decisions(study) if d.get('same_samples')]:
        rows = same[same.decision == decision['name']] if len(same) else same
        if rows.empty:
            continue
        table = []
        for (series, arm_a, arm_b, system), g in rows.groupby(['series', 'arm_a', 'arm_b', 'system'], sort=False):
            found = g[g.present.astype(bool)]
            table.append({'Series': escape_outside_math(series), 'Arms A / B': f'{arm_a} / {arm_b}',
                          'System': '{' + (study.systems[str(system)].label if str(system) in study.systems else str(system)) + '}',
                          'Seeds (both runs and files found)': f'{len(found)} of {len(g)}',
                          'Identical files (seeds)': int(found.identical_files.astype(bool).sum()),
                          'Same determinants (seeds)': int(found.same_determinants.astype(bool).sum()),
                          'Determinants sampled, A (median)': found.determinants_a.median(),
                          'Determinants of one arm only, A / B (most over the seeds)': f'{int(found.only_in_a.max())} / {int(found.only_in_b.max())}'})
        written += write(out, f'rounds_decided_during_the_run/arm_decision_{decision["name"]}_same_samples', pd.DataFrame(table), escape_outside_math(
            f'{decision["title"]}: whether the two arms sampled the same determinants, read from their sampled-determinant files (one '
            'determinant per line), per system over the seeds both ran: byte-identical files, the same set of determinants, the median number '
            'sampled, and the most determinants one arm sampled and the other did not. Identical samples mean identical subspaces, energies and '
            'shots: the two scorers are one rule at these thresholds.'), raw=True, result=False)
    return written


def configuration_label(study: Study, row: Any) -> str:
    """A configuration as the tables write it: its policy's experiment label, then each factor's level (``$b = 10^{4}$``, ``low score
    floor``, ``Exact PT, no amplitude access``)."""
    declared = decided.factors(study)
    design = next(d for d in decided.designs(study) if d['name'] == row['design'])
    label = {name: exp.label for name, exp in study.experiments.items()}.get(design['experiment'], design['name'])
    return escape_outside_math(f'{label}: ' + ', '.join(decided.level_label(declared[f], row[f]) for f in design['factors']))


def rounds_decided_during_the_run_configuration_tables(study: Study, output: Path, out: TableDir) -> list[str]:
    """D8 (which configuration for a target error) and D9 (the fronts against the stored headline and HCI), from every configuration of the
    grid (sqdlab.rounds_decided_during_the_run.configurations)."""
    runs = read(output, 'factorial_runs')
    if runs.empty:
        return []
    configs = decided.configurations(runs, study)
    seeds = decided.seeds_text(runs, study)

    def system(name):
        return '{' + (study.systems[str(name)].label if str(name) in study.systems else str(name)) + '}'

    table = []
    for target in decided.TARGET_ERRORS_HA:
        reached = decided.target_configurations(configs, target)
        counts = configs[decided.reaches(configs, target)].groupby('system').size()
        for _, r in reached.iterrows():
            table.append({'Target error after rotation (mHa)': f'{1e3 * target:g}', 'System': system(r.system),
                          'Configurations reaching it (of the grid\'s)': f'{int(counts.get(r.system, 0))} of {int((configs.system == r.system).sum())}',
                          'Ranked by': 'fewest mean shots used' if r.ranked_by == 'shots' else 'smallest mean dimension',
                          'Configuration': configuration_label(study, r),
                          'Seeds reaching the target (of the seeds)': f'{int(r[f"seeds_reaching_{target:g}_ha"])} of {int(r.seeds)}',
                          'Shots used (mean)': f'{r.mean_shots_used:.3g}', 'Determinants diagonalized (mean)': f'{r.mean_dimension:.4g}',
                          'Rounds run (median)': f'{r.median_rounds_run:g}'})
    written = write(out, 'rounds_decided_during_the_run/configurations_for_a_target_error', pd.DataFrame(table), escape_outside_math(
        'D8, which configuration for a target error: per target and system, the configurations of the grid whose seeds reach the target '
        f'after rotation in all but at most one ({seeds}); among them the five with the fewest mean shots used and the five with the '
        'smallest mean dimension. A system with no row reaches the target in no configuration. The configurations that serve every system '
        'are on the results page (they join the N2 and [2Fe-2S] studies).'), raw=True, result=False)
    front = decided.fronts(configs)
    verdicts = decided.front_verdicts(front)
    labels = {f'{r.configuration}': configuration_label(study, r) for _, r in configs.iterrows()}
    table = [{'System': system(v.system), 'Front against': 'shots used' if v.axis == 'shots' else 'dimension',
              'Reference scale': escape_outside_math(decided.CRITERIA[v.criterion][1]), 'Configurations on the front': int(v.front),
              'Compared (some seed inside the reference)': int(v.compared), 'Below 1 (configurations)': int(v.below_one),
              'Interval below 1 (configurations)': int(v.interval_below_one),
              'Smallest, 95 \\% interval over the seeds (ratio)': f'{v.smallest:.3f} [{v.smallest_low:.3f}, {v.smallest_high:.3f}]'
              if np.isfinite(v.smallest) else '--',
              'Its configuration': labels.get(v.smallest_configuration, '--') if v.smallest_configuration else '--'} for v in verdicts.itertuples()]
    written += write(out, 'rounds_decided_during_the_run/fronts_against_the_references', pd.DataFrame(table), escape_outside_math(
        'D9, is the new loop better than the stored fixed-N loop: per system, the configurations on the front of the geometric-mean error '
        'after rotation against the mean shots used (no other configuration has both fewer shots and a lower error), and against the '
        'mean dimension, each put on the scale of a reference at its own shots or dimension (the geometric mean over the seeds the '
        f'reference scores, {seeds}, with its 95 % interval by Student t). Below 1: more accurate than the reference there. A configuration '
        'with no seed inside the reference\'s stored points is not compared.'), raw=True, result=False)
    return written


# the reference scales of the table of every setting, as its columns name them (the run column -> the heading); the stored headline's two
# are in the csv file only (the table is wide enough with the baselines)
EVERY_SETTING_RATIOS = {'error_over_hci_error_at_the_same_dimension': 'HCI (HF), dim.',
                        'error_over_af_seeded_hci_error_at_the_same_dimension': 'HCI (AF), dim.'}


def rounds_decided_during_the_run_every_setting_table(study: Study, output: Path, out: TableDir) -> list[str]:
    """``[rounds_decided_during_the_run] every_setting_table`` (2026-11-25): csv/factorial_every_setting.csv as one table, a row per system,
    allocation scorer, sqrt(epsilon_2), b and epsilon_1 of each design without a score floor (sqdlab.rounds_decided_during_the_run.every_setting):
    the seeds (at chemical accuracy), the errors in mHa (figure mean and its one-SD bar), the dimension, shots and rounds (mean and SD), and
    the geometric-mean ratios to HCI and to each benchmark curve at the same dimension and shots, with the seeds scored where fewer than all."""
    table = read(output, 'factorial_every_setting')
    if table.empty:
        return []
    labels = {name: exp.label for name, exp in study.experiments.items()}
    designs = {d['name']: labels.get(d['experiment'], d['name']) for d in decided.designs(study)}
    ratios = {c: h for c, h in EVERY_SETTING_RATIOS.items() if c in table}
    for baseline in benchmark_curves.drawn(study):          # the curves the figures draw; the others' ratios are in the csv file
        for axis, short in (('dimension', 'dim.'), ('shots', 'shots')):
            if benchmark_curves.column(baseline, axis) in table:
                ratios[benchmark_curves.column(baseline, axis)] = f'{benchmark_curves.SHORT_NAMES.get(baseline, baseline)}, {short}'

    def millihartree(r, name):
        if not np.isfinite(r[name]):
            return '--'
        return f'{1e3 * r[name]:.3g} [{1e3 * r[f"{name}_low"]:.3g}, {1e3 * r[f"{name}_high"]:.3g}]'

    def spread(r, name, digits):
        sd = r[f'{name}_sd']
        return f'{r[name]:.{digits}g}' + (f' $\\pm$ {sd:.2g}' if np.isfinite(sd) else '')

    def ratio(r, column):
        value, seeds = r[column], r[f'{column}_seeds']
        if not np.isfinite(value):
            return '--'
        return f'{value:.3g}' + (f' ({int(seeds)})' if seeds < r.seeds else '')

    rows = []
    for _, r in table.iterrows():
        rows.append({'System': '{' + (study.systems[str(r.system)].label if str(r.system) in study.systems else str(r.system)) + '}',
                     'Scorer': escape_outside_math(plots.scorer_style(r.scorer)[0].replace(', no amplitude access', '')),
                     f'{decided.admission_symbol(study)} (Ha)': escape_outside_math(f'${decided.square_root(r.epsilon_2_ha2)}$'),
                     '$b$': escape_outside_math(f'${decided.power_of_ten(float(r.b))}$'),
                     '$\\epsilon_1$ (Ha)': escape_outside_math(f'${decided.power_of_ten(float(r.epsilon_1_ha))}$' + ('$^*$' if r.extension else '')),
                     'Seeds (chem.\\ acc.)': f'{int(r.seeds)} ({int(r.seeds_at_chemical_accuracy)})',
                     'After rot.\\ (mHa)': millihartree(r, 'error_after_rotation'),
                     'Before rot.\\ (mHa)': millihartree(r, 'error_before_rotation'),
                     'Dimension': spread(r, 'dimension', 4), 'Shots': spread(r, 'shots_used', 3), 'Rounds': spread(r, 'rounds_run', 3),
                     **{h: ratio(r, c) for c, h in ratios.items()}})
    policies = ', '.join(dict.fromkeys(designs.get(d, d) for d in table.design))
    declared = benchmark_curves.drawn(study)
    in_the_csv_only = [benchmark_curves.name(b) for b in benchmark_curves.declared(study) if b not in declared]
    drawn = [benchmark_curves.name(b) for b in declared
             if benchmark_curves.column(b, 'dimension') in table and table[[benchmark_curves.column(b, a) for a in ('dimension', 'shots')
                                                                             if benchmark_curves.column(b, a) in table]].notna().any().any()]
    missing = [benchmark_curves.name(b) for b in declared if benchmark_curves.name(b) not in drawn]
    seeds = (f'{int(table.seeds.iloc[0])} per setting' if table.seeds.nunique() == 1 else
             f'{int(table.seeds.min())} to {int(table.seeds.max())} per setting')
    caption = (f'Every setting of the shot policy without a score floor ({policies}): a row per system, shot allocation scorer (without '
               f'amplitude access), admission threshold {decided.admission_symbol(study)}, $b$ and $\\epsilon_1$, the complete grid and its extension '
               f'together (an asterisk on $\\epsilon_1$: a setting of the extension), over the setting\'s seeds ({seeds}; in brackets those at '
               f'chemical accuracy, an error after rotation of at most {1e3 * study.chem_acc_ha:g} mHa). After rot., Before rot.: the error after '
               f'and before the orbital rotation, the {stats.figure_error_mean_text()} over the seeds with the ends of its one-SD bar, in mHa; '
               'the dimension (determinants diagonalized), the shots used and the rounds run: arithmetic mean $\\pm$ SD. The last columns, '
               'HCI and each benchmark curve against the dimension (dim.) or the shots: the error after rotation over the reference\'s at the run\'s own dimension or '
               'shots (interpolated in log-log between the reference\'s stored points), the geometric mean over the seeds it scores, their '
               'number in brackets when fewer than all (a run outside the reference\'s stored points is not scored); below 1: more accurate '
               'than the reference there. HCI: no orbital rotation.'
               + (f' Benchmark curves: {"; ".join(drawn)} (sqdlab.benchmark_curves; their points in csv/benchmark_curves.csv).' if drawn else '')
               + (f' Not scored (no data yet): {", ".join(missing)}.' if missing else '')
               + (f' The ratios to {", ".join(in_the_csv_only)} are in csv/factorial_every_setting.csv only.' if in_the_csv_only else '')
               + ' The stored fixed-$N$ headline\'s ratios and the counts behind every ratio are in csv/factorial_every_setting.csv. The '
               'settings with a score floor (the other shot policy) are not listed.')
    return write(out, 'rounds_decided_during_the_run/every_setting', pd.DataFrame(rows), escape_outside_math(caption), raw=True, result=False)


def rounds_decided_during_the_run_supporting_tables(study: Study, output: Path, out: TableDir) -> list[str]:
    """Plan section 4: the shares of the total sum of squares per term (which factor moves an outcome most), and the rounds run and the
    endings per epsilon_1 and epsilon_2."""
    runs = read(output, 'factorial_runs')
    if runs.empty:
        return []
    declared = decided.factors(study)
    labels = {name: exp.label for name, exp in study.experiments.items()}
    designs = {d['name']: labels.get(d['experiment'], d['name']) for d in decided.designs(study)}
    seeds = decided.seeds_text(runs, study)

    def system(name):
        return '{' + (study.systems[str(name)].label if str(name) in study.systems else str(name)) + '}'

    def term(name):
        return ' x '.join(declared[p]['label'] if p in declared else p for p in str(name).split(' x '))

    shares = decided.variance_shares(runs, study)
    table = []
    for (design, sys_, name), g in shares[shares.term.notna()].groupby(['design', 'system', 'term'], sort=False):
        table.append({'Shots-per-round rule': escape_outside_math(designs.get(design, design)), 'System': system(sys_),
                      'Term': escape_outside_math(term(name)),
                      **{f'{decided.CRITERIA[o][1].split(" (")[0]}, log$_{{10}}$ (share, \\%)': f'{100 * float(g.loc[g.outcome == o, "share"].sum()):.1f}'
                         for o in decided.VARIANCE_OUTCOMES}})
    missing = shares.groupby(['design', 'system']).cells_not_one_run.first()
    written = write(out, 'rounds_decided_during_the_run/variance_shares', pd.DataFrame(table), escape_outside_math(
        'Which factor moves an outcome most (plan section 4; it explains the verdicts and is not one): per shot policy, system and term, the '
        'share of the total sum of squares of log10 of each outcome, from least squares with the seed as a block, every main effect and every '
        'two-factor interaction; "rest": the higher interactions and the scatter. '
        + ('Every cell of every design holds one run (balanced), so the shares do not depend on the order of the terms. ' if not missing.any()
           else f'Cells without exactly one run: {int(missing.sum())}; the shares then depend on the order of the terms. ')
        + f'Seeds: {seeds}. No p-values.'), raw=True, result=False)
    endings = decided.rounds_and_endings(runs, study)
    table = [{'Shots-per-round rule': escape_outside_math(designs.get(r.design, r.design)), 'System': system(r.system),
              '$\\epsilon_1$ (Ha)': escape_outside_math(f'${decided.power_of_ten(float(r.energy_lowering_threshold))}$'),
              **({'$\\epsilon_2$ (Ha)': escape_outside_math(f'${decided.square_root(float(r.admission_threshold))}$')}
                 if decided.admission_named_by_its_symbol(study) else
                 {'$\\epsilon_2$ (Ha$^2$)': escape_outside_math(f'${decided.power_of_ten(float(r.admission_threshold))}$')}), 'Runs': int(r.runs),
              'Rounds run, median (10th--90th percentile)': f'{r.median_rounds_run:g} ({r.rounds_run_p10:g}--{r.rounds_run_p90:g})',
              'Stop reasons (runs)': escape(r.stop_reasons), 'Ended by no\\_score\\_left (\\%)': f'{100 * r.share_no_score_left:.1f}',
              'Wall time, every state rebuild charged, median (s)': f'{r.median_wall_time:.3g}'} for r in endings.itertuples()]
    written += write(out, 'rounds_decided_during_the_run/rounds_and_endings', pd.DataFrame(table), escape_outside_math(
        'Rounds and endings (plan section 4): per shot policy, system, $\\epsilon_1$ and $\\epsilon_2$, over the runs of every other setting, '
        'the rounds run, the stop reasons (energy_lowering_below_threshold: a round lowered $E_0$ by less than $\\epsilon_1$; no_score_left: '
        'no state was left to fund), and the median wall time of sampling and processing (measured under a changing load: five grid '
        f'processes and others at once). Seeds: {seeds}.'), raw=True, result=False)
    return written


TITLES = {'benchmark': 'Benchmark', 'configurations': 'Configurations (main-analysis subset)', 'ablations': 'Ablations', 'comparisons': 'Comparisons',
          'baselines': 'Baselines', 'diagnostics': 'Diagnostics', 'power': 'Pilot power analysis',
          'rounds_decided_during_the_run': 'Rounds and shots per round decided during the run'}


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
