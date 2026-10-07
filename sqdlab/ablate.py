"""Declared knob comparisons with explicit pairs and replicate-aware inference.

Each ``[[ablation]]`` names a factor, its levels and the reference level. A ``pp_rot`` ablation compares each rotated run's
``err_before`` with its ``err_after`` (analysis.rotation_before_after). Only the replicates present at every level are read,
in each cell (analysis.matched_units; ``unpaired_runs`` counts the runs left out). Cells that agree on every other knob form pairs (shared seed), and one
number per independent replicate enters a paired Wilcoxon test and, with the declared ``blocks``, a log-error OLS with replicate-clustered errors.
Writes ``csv/ablation_tests.csv``, ``ablation_by_shots.csv`` (fold, win rate and runtime fold at each
shot budget), ``ablation_pairs.csv`` and ``ablation_residuals.csv`` (each fitted row's system, angle source, rounds, scorer, seniority set and shots).
An ablation with nothing to compare (no rows, or the reference or a second level missing) is reported on stdout; without any rows it is skipped.
"""
from __future__ import annotations
import re
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any
import argparse
import numpy as np
import pandas as pd
from scipy import stats
from .analysis import contrast_rows, contrasted, has_contrast, no_data_note, pairing_keys, panel_rows, prepare
from .config import Study, contrast_name, contrast_specs
from .stats import paired_effect, bh_adjust


EFFECT_COLUMNS = ('ablation', 'factor', 'reference', 'level', 'system', 'shots', 'n_pairs', 'n_units', 'fold', 'fold_low', 'fold_high',
                  'win_rate', 'runtime_fold')          # what ``effects_by_shots`` writes; any other column of the table is a row knob
RESIDUAL_COLUMNS = ('system', 'angles', 'rounds', 'scorer', 'senset', 'shots')     # what ``ablation_residuals.csv`` records of each fitted row
LEVEL_UNAVAILABLE = 'unavailable'
LEVEL_TERM = re.compile(r"C\(Q\('.*?'\).*?\)\[T\.(.*?)\]")


def clean_level(term: str) -> str:
    """The level of an OLS coefficient name (``C(Q('rounds'), Treatment(...))[T.9]`` -> ``9``)."""
    level = LEVEL_TERM.sub(r'\1', str(term))
    return level[:-2] if re.fullmatch(r'-?\d+\.0', level) else level       # a numeric level reads 3, as in the paired rows


def factor_terms(exog_names: list[str], factor: str) -> list[int]:
    """Positions of the coefficients that belong to ``factor``: its own ``C(Q('<factor>'), ...)``
    term and interactions with it. A substring test on the bare name would also take another
    factor that contains it (``rounds`` in ``enrich_between_rounds``)."""
    marker = f'C(Q({factor!r})'
    return [i for i, name in enumerate(exog_names) if marker in name]


def paired_cells(frame: pd.DataFrame, factor: str, reference: Any, level: Any, keys: list[str]) -> tuple[pd.DataFrame, int, int]:
    """Cells at ``reference`` and ``level`` of ``factor`` that agree on ``keys``. A replicate folder
    number does not establish a random pair, so only rows with a recorded seed pair; duplicate rows
    inside a cell never become extra pairs. Errors that differ by no more than the eigensolver tolerance (``err_floor``) are a tie."""
    seeded = frame[frame.seed.notna()]
    columns = {'err': ('err', 'mean'), **({'floor': ('err_floor', 'max')} if 'err_floor' in frame else {})}
    if 't_end_to_end' in frame:
        columns['t'] = ('t_end_to_end', 'mean')
    a = seeded[seeded[factor] == reference].groupby(keys, dropna=False).agg(**columns, unit=('unit', 'first')).reset_index()
    b = seeded[seeded[factor] == level].groupby(keys, dropna=False).agg(**columns).reset_index()
    pairs = a.merge(b, on=keys, suffixes=('_reference', '_level'))
    pairs = pairs[(pairs.err_reference > 0) & (pairs.err_level > 0)].copy()
    pairs['log_difference'] = np.log(pairs.err_level) - np.log(pairs.err_reference)
    if 'floor_reference' in pairs:          # errors that agree within the eigensolver tolerance are a tie, not a difference
        tied = (pairs.err_level - pairs.err_reference).abs() <= pairs[['floor_reference', 'floor_level']].max(axis=1)
        pairs.loc[tied, 'log_difference'] = 0.0
    return pairs, len(a), len(b)


def effects_by_shots(pairs: pd.DataFrame, facets: Sequence[str] = ()) -> list[dict]:
    """Fold (geometric mean of level/reference errors) with its 95% interval over independent replicates, win rate and
    runtime fold at each system, shot budget and row knob (``facets``) of the declaration."""
    rows = []
    for key, group in pairs.groupby(['system', 'shots', *facets], dropna=False):
        per_unit = group.groupby('unit').log_difference.mean()
        half = stats.t.ppf(.975, len(per_unit) - 1) * per_unit.std(ddof=1) / np.sqrt(len(per_unit)) if len(per_unit) > 2 else np.nan
        row = {**dict(zip(['system', 'shots', *facets], key)), 'n_pairs': len(group), 'n_units': len(per_unit),
               'fold': float(np.exp(per_unit.mean())), 'fold_low': float(np.exp(per_unit.mean() - half)), 'fold_high': float(np.exp(per_unit.mean() + half)),
               'win_rate': float((group.log_difference < 0).mean()), 'runtime_fold': np.nan}
        if 't_reference' in group:
            timed = group[(group.t_reference > 0) & (group.t_level > 0)]
            if len(timed):
                row['runtime_fold'] = float(np.exp((np.log(timed.t_level) - np.log(timed.t_reference)).mean()))
        rows.append(row)
    return rows


def fit_ols(frame: pd.DataFrame, spec: Mapping[str, Any]) -> tuple[tuple[Any, bool, str] | None, pd.DataFrame]:
    """``((fit, infer, formula), rows)`` of the log-error OLS of one declaration; ``(None, rows)`` when the reference or a second
    level is missing. ``infer`` is whether there are enough independent clusters for inferential (clustered) output."""
    import statsmodels.formula.api as smf
    factor, reference, blocks = spec['factor'], spec['reference'], spec.get('blocks', [])
    positive = frame[(frame.err > 0) & np.isfinite(frame.err) & (frame.shots > 0)].copy()
    columns = [factor, *blocks, *([spec['interaction']] if spec.get('interaction') else [])]
    for column in columns:
        if column not in positive:
            raise ValueError(f"{spec['name']}: unknown model column {column}")
    positive = positive.dropna(subset=columns)
    if reference not in positive[factor].unique() or positive[factor].nunique() < 2:
        return None, positive
    positive['log_error'] = np.log(positive.err)
    positive['log_shots'] = np.log(positive.shots)
    term = f'C(Q({factor!r}), Treatment(reference={reference!r}))'
    if spec.get('interaction'):
        term += f' * C(Q({spec["interaction"]!r}))'
    formula = 'log_error ~ ' + term + ' + log_shots' + ''.join(f' + C(Q({c!r}))' for c in blocks)
    fit = smf.ols(formula, positive).fit()
    infer = positive.unit.nunique() >= 10 and fit.df_resid > 0
    if infer:
        fit = fit.get_robustcov_results(cov_type='cluster', groups=positive.unit, use_correction=True)
    return (fit, infer, formula), positive


def contrast_tests(spec: Mapping[str, Any], frame: pd.DataFrame, every: pd.DataFrame, tagged: Mapping[str, Any], tests: list, pairs_all: list,
                   by_shots: list, residuals: list) -> None:
    """The paired Wilcoxon per level, the per-budget effects and the OLS of one declaration (or of one ``curves_by`` value of it, ``tagged``
    onto every row it adds), appended to the four lists."""
    factor, name, reference = spec['factor'], spec['name'], spec['reference']
    model = {**spec, 'blocks': [b for b in spec.get('blocks', []) if b not in tagged]}       # a knob held at one value is no block
    unpaired = len(every) - len(frame)          # runs whose replicate lacks a level of their cell: left out of everything
    keys = [*pairing_keys(spec, frame), 'replicate', 'seed']
    for level in spec['levels']:
        if level == reference:
            continue
        pairs, n_reference, n_level = paired_cells(frame, factor, reference, level, keys)
        independent = pairs.groupby('unit').log_difference.mean()
        result = paired_effect(np.ones(len(independent)), np.exp(independent.to_numpy()))
        tests.append({'ablation': name, **tagged, 'factor': factor, 'reference': reference, 'level': level,
                      'test': 'paired_wilcoxon', **result, 'matched_cells': len(pairs),
                      'rows_missing_pair_seed': int(frame.seed.isna().sum()),
                      'unmatched_reference_cells': n_reference - len(pairs), 'unmatched_level_cells': n_level - len(pairs),
                      'unpaired_runs': unpaired})
        pairs_all.append(pairs.assign(ablation=name, level=level, **tagged))
        facets = [c for c in dict.fromkeys([*model.get('blocks', []), *([spec['interaction']] if spec.get('interaction') else [])])
                  if c not in ('system', factor) and c in pairs and pairs[c].nunique(dropna=False) > 1]
        by_shots += [{'ablation': name, **tagged, 'factor': factor, 'reference': reference, 'level': level, **row}
                     for row in effects_by_shots(pairs, facets)]
    # A pooled OLS point estimate is allowed; inferential output needs enough independent clusters.
    fitted, positive = fit_ols(contrasted(frame, spec), model)          # single-level cells add clusters without information
    if fitted is None:
        tests.append({'ablation': name, **tagged, 'test': 'ols', 'factor': factor, 'level': LEVEL_UNAVAILABLE, 'reference': reference,
                      'fold': np.nan, 'p': np.nan, 'n': positive.unit.nunique(),
                      'warning': 'OLS unavailable: need the reference and at least one other declared level with complete model inputs.'})
        return
    fit, infer, formula = fitted
    names, conf = fit.model.exog_names, np.asarray(fit.conf_int())
    for i in factor_terms(names, factor):
        tests.append({'ablation': name, **tagged, 'test': 'ols', 'factor': factor, 'level': names[i], 'reference': reference,
                      'fold': float(np.exp(np.asarray(fit.params)[i])),
                      'ci_low': float(np.exp(conf[i, 0])) if infer else np.nan,
                      'ci_high': float(np.exp(conf[i, 1])) if infer else np.nan,
                      'p': float(np.asarray(fit.pvalues)[i]) if infer else np.nan, 'n': positive.unit.nunique(),
                      'r_squared': float(fit.rsquared) if positive.log_error.var() > 1e-12 else np.nan,      # constant errors: no R^2
                      'warning': '' if infer else 'Fewer than 10 independent clusters or no residual degrees of freedom: descriptive OLS only.',
                      'formula': formula, 'unpaired_runs': unpaired})
    where = positive[[c for c in RESIDUAL_COLUMNS if c in positive]].reset_index(drop=True)      # the fitted rows, in the order of the residuals
    residuals.append(where.assign(ablation=name, residual=np.asarray(fit.resid), **tagged))


def run(study: Study, runs: pd.DataFrame, *, output_dir: str | Path | None = None) -> pd.DataFrame:
    output = Path(output_dir or study.output_dir)
    csv = output / 'csv'
    csv.mkdir(parents=True, exist_ok=True)
    data = prepare(runs, study)
    tests, pairs_all, by_shots, residuals = [], [], [], []
    for spec in contrast_specs(study, 'ablation'):
        every = contrast_rows(spec, data)
        frame = contrast_rows(spec, data, paired=True)          # the paired test, the OLS, the tables and the figures read the same replicates
        if not has_contrast(frame, spec):          # nothing to compare: say so (the tests table records an unavailable OLS unless there are no rows at all)
            print(no_data_note(contrast_name('ablation', spec), frame, spec))
        if frame.empty:
            continue
        by = spec.get('curves_by')          # e.g. the scorer: one figure and one table, but every value tested on its own
        parts = [(value, panel_rows(frame, {by: value}), panel_rows(every, {by: value})) for value in pd.unique(frame[by])] if by else [(None, frame, every)]
        for value, frame, every in parts:
            tagged = {by: value} if by else {}
            contrast_tests(spec, frame, every, tagged, tests, pairs_all, by_shots, residuals)
    table = pd.DataFrame(tests)
    if len(table):
        table['q'] = bh_adjust(table.p)          # one family: every reported test of the study
    table.to_csv(csv / 'ablation_tests.csv', index=False)
    pd.DataFrame(by_shots).to_csv(csv / 'ablation_by_shots.csv', index=False)
    (pd.concat(pairs_all, ignore_index=True) if pairs_all else pd.DataFrame()).to_csv(csv / 'ablation_pairs.csv', index=False)
    (pd.concat(residuals, ignore_index=True) if residuals else pd.DataFrame(columns=['ablation', 'residual'])
     ).to_csv(csv / 'ablation_residuals.csv', index=False)
    return table


def main(argv: list[str] | None = None) -> None:
    from .config import load_study
    from .layout import report_lock
    from .load import load_runs
    from .references import attach_errors, study_references
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('study')
    parser.add_argument('--output-dir')
    args = parser.parse_args(argv)
    study = load_study(args.study)
    with report_lock(Path(args.output_dir or study.output_dir)):
        runs, _, _ = load_runs(study)
        run(study, attach_errors(runs, study_references(study)), output_dir=args.output_dir)


if __name__ == '__main__':
    main()
