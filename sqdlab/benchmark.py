"""Declared QSENSE headline against best-reps UCJ and HCI, and the per-configuration summaries.

Existing UCJ data is legacy. -f explicitly regenerates the declared UCJ recipes
through the original UCJ sweep wrapper before producing the report.

The headline (``[benchmark.qsense]``) is declared before the data: it selects one experiment's
rows, in which only the scorer (``method``, ``amp_access``) and ``rounds`` may still differ; every other
setting must be single-valued, so no curve is chosen after the fact.
"""
from __future__ import annotations
import argparse
import json
from collections.abc import Mapping
from pathlib import Path
from typing import Any
import warnings
import pandas as pd
from .analysis import add_scorer, exact_pt_filter, prepare, replicate_points, select, summarize, unpooled_knobs, unrotated_rows
from .baselines import hci
from .columns import CELL
from .config import Study, load_study
from .load import load_runs, load_ucj
from .plots import identity_name
from .registry import KNOBS
from .references import attach_errors, study_references
from .store import MANIFEST

HEADLINE_VARIES = ('method', 'amp_access', 'rounds')      # what a headline may span; everything else is fixed
CURVE = ['system', 'condition', 'frame', 'senset', 'scorer', 'rounds', 'angles', 'pp_rot']
UCJ_VARIANT = ['system', 'frame', 'source', 'reps', 'split_spins', 'pp_rot', 'tol']
UCJ_SUMMARY = [*UCJ_VARIANT, 'shots']
CCSD_COLUMNS = ['ccsd_status', 'ccsd_status_source']


def with_ccsd_status(summary: pd.DataFrame, rows: pd.DataFrame) -> pd.DataFrame:
    """``summary`` with the CCSD status of its (system, source): an attribute of the amplitudes, so it never splits a variant's replicates."""
    status = rows.drop_duplicates(['system', 'source']).reindex(columns=['system', 'source', *CCSD_COLUMNS])
    return summary.merge(status, on=['system', 'source'], how='left')


def regenerate_ucj(study: Study, *, dry_run: bool = False) -> None:
    from .sweep import plan, execute
    recipes = [e for e in study.experiments.values() if e.generate and e.driver == 'ucj']
    if not recipes:
        raise ValueError('No UCJ generation recipes declared')
    for exp in recipes:
        execute(study, exp, plan(study, exp), dry_run=dry_run, force=True)


def experiments_as_conditions(study: Study, settings: Mapping[str, Any]) -> dict[str, Any]:
    """``settings`` with ``experiment`` (one experiment name, or a list of them: e.g. one per group of systems when each group ran its own
    experiment) replaced by the ``condition`` column it selects."""
    selection = dict(settings)
    if 'experiment' in selection:
        names = selection.pop('experiment')
        selection['condition'] = study.experiment(names).name if isinstance(names, str) else [study.experiment(n).name for n in names]
    return selection


def headline_rows(study: Study, settings: Mapping[str, Any], data: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, Any]]:
    """The declared headline's rows, checked to differ only in the scorer and the rounds. Exact PT is limited to the variant that
    ``[benchmark] exact_pt_amplitude_access`` names; the returned selection records it."""
    selection = experiments_as_conditions(study, settings)
    selection.update(exact_pt_filter(study))       # exact PT without (default) or with amplitude access, or both: [benchmark] exact_pt_amplitude_access
    q = select(data, selection)
    if q.empty:
        return q, selection
    fixed = [c for c in CELL if c not in ('shots', 'system', 'condition', 'group', *HEADLINE_VARIES)]
    for system, group in q.groupby('system'):
        # the values a knob takes across scorers must agree (missing: the scorer has no such knob), and each scorer must be
        # single-valued in its own
        shared = [c for c in fixed if group[c].dropna().nunique() > 1]
        own = [c for c in fixed if any(g[c].nunique(dropna=False) > 1 for _, g in group.groupby('scorer'))]
        if shared or own or group['condition'].nunique() > 1:
            raise ValueError(f'Headline for {system} selects multiple configurations ({sorted({*shared, *own})}); declare remaining knobs')
    if (q['dE'] < -1e-8).any():
        raise ValueError('Headline contains energies below the system reference by more than 1e-8 Ha')
    return q, selection


def uniform_rows(data: pd.DataFrame, q: pd.DataFrame) -> pd.DataFrame:
    """Non-adaptive uniform sampling (method ``uniform``: every state of the seniority set, no rounds, no sector growth) at each headline system's
    settings: every knob the headline fixes takes the headline's value, or does not apply to uniform sampling (the registry says so: rounds, window,
    sector growth; or the value is missing), so a sector-growth headline gets the uniform runs of its no-growth experiment. The headline's own experiment
    is preferred when several experiments ran it; a system without such rows has no uniform curve."""
    uniform = data[data['method'].eq('uniform') & data['system'].isin(q['system'])]
    fixed = [c for c in CELL if c not in ('shots', 'system', 'condition', 'group', *HEADLINE_VARIES) and c in data
             and (c not in KNOBS or KNOBS[c].applies({'method': 'uniform'}))]
    kept = []
    for system, headline in q.groupby('system'):
        rows = uniform[uniform['system'] == system]
        for c in fixed:
            value = headline[c].dropna().unique()
            if len(value):
                rows = rows[rows[c].isna() | (rows[c] == value[0])]
        if rows['condition'].nunique() > 1:
            own = rows[rows['condition'].isin(headline['condition'])]
            if own.empty:
                raise ValueError(f'Uniform sampling at the headline settings of {system} comes from several experiments {sorted(rows.condition.unique())}')
            rows = own
        kept.append(rows)
    return pd.concat(kept) if kept else uniform.iloc[0:0]


def variant_rows(study: Study, settings: Mapping[str, Any], data: pd.DataFrame, q: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Rows of the variants figure (``[benchmark.variants]``): every QSENSE configuration on the headline's systems and frame, at the headline's
    rotation and exact-PT variant, the headline among them; uniform sampling is left to its own curve (:func:`uniform_rows`). ``knobs_held_at_headline`` keeps only the headline's value of each knob it names (a row
    the knob does not apply to passes, as in :func:`analysis.select`); ``excluded_values`` drops the listed values of a knob. Further keys would
    narrow the same selection. Every remaining knob must be single-valued within a curve (system, experiment, scorer, rounds, angles)."""
    held = ['pp_rot', *settings.get('knobs_held_at_headline', [])]
    excluded = dict(settings.get('excluded_values', {}))
    rows = select(data[data['system'].isin(q['system']) & data['frame'].isin(q['frame']) & ~data['method'].eq('uniform')], exact_pt_filter(study))
    for knob in held:
        values = q[knob].dropna().unique().tolist()
        rows = select(rows, {knob: values}) if values else rows
    for knob, values in excluded.items():
        rows = rows[~rows[knob].isin(values if isinstance(values, list) else [values])]
    pooled = unpooled_knobs(rows, [*CURVE, 'shots'])
    if pooled:
        raise ValueError(f'benchmark.variants: {pooled} take several values within one curve; hold them at the headline or exclude values')
    return rows, {'knobs_held_at_headline': held, 'excluded_values': excluded}


def run(study: Study, *, runs: pd.DataFrame | None = None, refs: Mapping[str, Any] | None = None, output_dir: str | Path | None = None,
        force: bool = False, dry_run: bool = False, energy: str = "after") -> None:
    if force:
        regenerate_ucj(study, dry_run=dry_run)
        if dry_run:
            return None
    output = Path(output_dir or study.output_dir)
    csv, tables = output / 'csv', output / 'tables'
    csv.mkdir(parents=True, exist_ok=True)
    tables.mkdir(parents=True, exist_ok=True)
    # These outputs are optional. Never leave a previous headline looking current
    # after its declaration is removed or its new results are unavailable.
    for name in ('headline_curves', 'headline_ucj_best', 'ucj_best_by_source', 'ucj_replicates', 'headline_comparison', 'ucj_variants',
                 'variants_curves', 'variants_replicates', 'uniform_curves', 'uniform_replicates'):
        (csv / f'{name}.csv').unlink(missing_ok=True)
    refs = refs or study_references(study)
    if runs is None:
        runs, _, _ = load_runs(study)
        runs = attach_errors(runs, refs, energy)
    data = prepare(runs, study)
    cells = add_scorer(summarize(data, list(CELL)))
    cells.insert(0, 'curve_id', [identity_name({c: row[c] for c in CELL if c != 'shots'}) for _, row in cells.iterrows()])
    cells.to_csv(csv / 'cells.csv', index=False)
    ucj = prepare(attach_errors(load_ucj(study), refs), study)
    settings = study.sections.get('benchmark', {})
    hci_variants = hci(study, settings.get('hci'), refs, output)
    hci_variants.to_csv(csv / 'hci.csv', index=False)
    hci_best = hci_variants.sort_values('err').drop_duplicates(['system', 'frame', 'eps'])
    hci_best.to_csv(csv / 'hci_best.csv', index=False)
    manifest = {'energy_reported': energy, 'ucj_energy_reported': 'after' if settings.get('ucj', {}).get('rotated', False) else 'before',
                'ucj_spin_completion': False, 'ucj_legacy_rows': int(ucj.legacy.sum()),
                'reference_energies': {k: v.energy for k, v in refs.items()}, 'warnings': [],
                'hci_selection': hci_best.to_dict(orient='records')}
    if hci_variants.empty:
        manifest['warnings'].append('No HCI grid declared or eligible cached/generated curves.')
    ucj_settings = dict(settings.get('ucj', {}))
    include_legacy = ucj_settings.pop('include_legacy', False)
    ucj_rotated = ucj_settings.pop('rotated', False)
    curve_filter = ucj_settings.pop('curve', {})      # fixes the configuration of the benchmark curve; every variant stays in ucj_variants.csv
    ucj_settings.pop('every_frame_in_figures', None)      # a figure option (figures.benchmark_figures), not a row filter
    if ucj_rotated:
        ucj_settings.setdefault('pp_rot', 'none')      # a study that wants rotated UCJ pins the rotation (pp_rot) it means
        source = ucj
    else:                                            # UCJ reports its energy before rotation: the rotated runs record it too
        source = unrotated_rows(ucj, [*(c for c in UCJ_VARIANT if c != 'pp_rot'), 'replicate', 'seed', 'shots', 'legacy'])
    def eligible(settings: Mapping[str, Any]) -> pd.DataFrame:
        rows = select(source, settings)
        return rows if include_legacy else rows[~rows.legacy.astype(bool)]

    candidates = eligible(ucj_settings)
    every_frame = eligible({k: v for k, v in ucj_settings.items() if k != 'frame'})      # the benchmark figures draw every frame's UCJ, the headline one frame's
    with_ccsd_status(summarize(candidates, UCJ_SUMMARY), candidates).to_csv(csv / 'ucj_variants.csv', index=False)
    if not settings.get('qsense'):
        message = 'No benchmark.qsense headline declared; all-configuration summaries written, headline comparison omitted.'
        manifest['warnings'].append(message)
        warnings.warn(message, stacklevel=2)
    else:
        q, selection = headline_rows(study, settings['qsense'], data)
        if q.empty:
            manifest['warnings'].append('Declared QSENSE headline has no processed results yet.')
        else:
            qs = summarize(q, [*CURVE, 'shots'])
            qs.to_csv(csv / 'headline_curves.csv', index=False)
            uniform = uniform_rows(data, q)      # drawn in every benchmark error figure
            summarize(uniform, [*CURVE, 'shots']).to_csv(csv / 'uniform_curves.csv', index=False)
            replicate_points(uniform, [*CURVE, 'shots']).to_csv(csv / 'uniform_replicates.csv', index=False)
            manifest['uniform_conditions'] = sorted(uniform['condition'].unique())
            if 'variants' in settings:
                rows, manifest['variants_selection'] = variant_rows(study, settings['variants'], data, q)
                summarize(rows, [*CURVE, 'shots']).to_csv(csv / 'variants_curves.csv', index=False)
                replicate_points(rows, [*CURVE, 'shots']).to_csv(csv / 'variants_replicates.csv', index=False)
            # UCJ is not given the headline's rotation: its best ``reps`` at each budget, reported before rotation unless
            # ``[benchmark.ucj] rotated = true`` (then the rotation ``pp_rot`` pins); recorded in the comparison as ``pp_rot_ucj``.
            variants = with_ccsd_status(summarize(candidates[candidates.system.isin(q.system)], UCJ_SUMMARY), candidates)
            best = select(variants, curve_filter).sort_values('geom_mean').drop_duplicates(['system', 'shots'])
            best.to_csv(csv / 'headline_ucj_best.csv', index=False)
            replicate_points(every_frame[every_frame.system.isin(q.system)], UCJ_SUMMARY).to_csv(csv / 'ucj_replicates.csv', index=False)      # the points behind the curves
            per_source = with_ccsd_status(summarize(every_frame[every_frame.system.isin(q.system)], UCJ_SUMMARY), every_frame)
            declared = {name: i for i, name in enumerate(study.experiments)}      # curves in declaration order, so each experiment keeps its style
            per_source = select(per_source, curve_filter).sort_values('geom_mean').drop_duplicates(['system', 'source', 'shots'])
            per_source.sort_values(['system', 'source', 'shots'], key=lambda c: c.map(declared) if c.name == 'source' else c, kind='stable'
                                   ).to_csv(csv / 'ucj_best_by_source.csv', index=False)
            comparison = qs.merge(best.rename(columns={'frame': 'frame_ucj', 'pp_rot': 'pp_rot_ucj'}), on=['system', 'shots'], how='left',
                                  suffixes=('_qsense', '_ucj'))
            comparison['error_ratio_ucj_over_qsense'] = comparison.geom_mean_ucj / comparison.geom_mean_qsense
            comparison['dimension_ratio_qsense_over_ucj'] = comparison.mean_dim_qsense / comparison.mean_dim_ucj
            comparison.to_csv(csv / 'headline_comparison.csv', index=False)
            manifest['qsense_selection'] = selection
            manifest['ucj_selection'] = best.to_dict(orient='records')
            manifest['warnings'].append(f"QSENSE: {int(q.S2_headline.isna().sum())} selected rows have unknown spin for the reported energy.")
            if len(best) and not set(best.frame).issubset(set(q.frame)):
                manifest['warnings'].append('QSENSE and UCJ use different orbital frames; both are compared against the one reference energy of the system.')
            if len(comparison) and (comparison.n_qsense != comparison.n_ucj).any():
                manifest['warnings'].append('Baseline coverage or replicate counts differ from QSENSE.')
            if variants.empty:
                manifest['warnings'].append('No UCJ baseline matches the declared eligibility. Regenerate the recipes with -f on the rerun study.')
    (output / MANIFEST).write_text(json.dumps(manifest, indent=2, default=str) + '\n')
    return cells


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('study')
    parser.add_argument('-f', '--force', action='store_true', help='Regenerate UCJ baseline results')
    parser.add_argument('--dry-run', action='store_true', help='Print UCJ regeneration commands with -f')
    parser.add_argument('--output-dir')
    args = parser.parse_args(argv)
    if args.dry_run and not args.force:
        parser.error('--dry-run is for -f regeneration')
    from .layout import report_lock
    study = load_study(args.study)
    with report_lock(Path(args.output_dir or study.output_dir)):
        run(study, output_dir=args.output_dir, force=args.force, dry_run=args.dry_run)


if __name__ == '__main__':
    main()
