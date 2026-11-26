"""Declared QSENSE headline against best-reps UCJ and HCI, and the per-configuration summaries.

Existing UCJ data is legacy. -f explicitly regenerates the declared UCJ recipes
through the original UCJ sweep wrapper before producing the report.

The headline (``[benchmark.qsense]``) is declared before the data: it selects one experiment's
rows, in which only the scorer (``method``, ``amp_access``) and ``rounds`` may still differ; every other
setting must be single-valued, so no curve is chosen after the fact. A headline may also list several
seniority sets (``senset``, e.g. the full set and 6-8-10 of Fe2S2, owner 2026-10-25), from one experiment
or one each: one configuration per set.

``[benchmark.fixed_sectors]`` (optional, the same keys) declares the same way an adaptive curve over a fixed set of sectors: every
sector of the seniority set from round 1, adaptive shot allocation only (owner, 2026-10-26); the headline figures draw it beside the
headline. Absent: no such curve.

``[benchmark.flat_draws_within_each_state]`` (optional, the same keys) declares the same way the headline with flat draws within each state:
each state's shots drawn with probability 1/n over the n determinants it lists instead of |c|^2 (``main.py --flat_sampling_within_each_state``),
drawn in the headline figures beside the headline (owner, 2026-11-10). Absent: no such curve.

``[benchmark.uniform_shots_over_active_states]`` (optional, the same keys) declares the same way the headline's sector admission with
the shots of every round split equally over the active states (``method = "uniform_sectors"``), drawn in the headline figures beside the
headline (owner, 2026-11-12). Absent: no such curve.
"""
from __future__ import annotations
import argparse
import json
from collections.abc import Mapping
from pathlib import Path
from typing import Any
import warnings
import pandas as pd
from .analysis import add_scorer, exact_pt_filter, prepare, replicate_points, sector_kinds, select, summarize, unpooled_knobs, unrotated_rows
from .baselines import hci
from .columns import CELL
from .config import Study, load_study
from .load import load_runs, load_ucj
from .plots import identity_name
from .registry import KNOBS
from .references import attach_errors, study_references
from .store import MANIFEST
from .extension_points import ReportInputs, analysis_step

HEADLINE_VARIES = ('method', 'amp_access', 'rounds')      # what a headline may span; everything else is fixed
HEADLINE_SETS = 'senset'      # a headline may also span the seniority sets it lists, one configuration each
CURVE = ['system', 'condition', 'frame', 'senset', 'scorer', 'rounds', 'angles', 'pp_rot']
UCJ_VARIANT = ['system', 'frame', 'source', 'reps', 'split_spins', 'pool_alpha_and_beta_strings', 'pp_rot', 'tol']      # pooled (U x U) and A x B rows never share a curve
UCJ_SUMMARY = [*UCJ_VARIANT, 'shots']
SUMMARY_STATS = ['n', 'geom_mean', 'geom_sem_factor', 'geom_sd_factor', 'error_mean', 'error_low', 'error_high', 'mean_dim', 'std_dim', 'n_spin_unknown', 'err_floor']     # analysis.summarize
# The QSENSE curves a benchmark figure draws are rows of csv/cells.csv marked by role (owner, 2026-10-26: no CSV that another one holds): the
# declared headline, non-adaptive uniform shot allocation at its settings, the [benchmark.variants], adaptive sampling over a fixed set of
# sectors ([benchmark.fixed_sectors]), the headline with flat draws within each state ([benchmark.flat_draws_within_each_state]) and the
# headline's sector admission with shots uniform over the active states ([benchmark.uniform_shots_over_active_states]); their replicates
# are rows of csv/replicates.csv
CURVE_ROLES = ('headline', 'uniform', 'variant', 'fixed_sectors', 'flat_draws_within_each_state', 'uniform_shots_over_active_states')
# The UCJ-SQD rows are csv/ucj_variants.csv: every orbital frame, marked as in the declared frame ([benchmark.ucj] frame: the tables and the
# dimension comparison), the headline's best reps at each budget, and each UCJ experiment's best (the benchmark figures)
UCJ_ROLES = ('declared_frame', 'headline_best', 'best_by_source')


def role_curves(cells: pd.DataFrame, role: str) -> pd.DataFrame:
    """The curve points of a role (CURVE_ROLES), as summarize(rows, [*CURVE, 'shots']) gives them."""
    if cells.empty or role not in cells:
        return pd.DataFrame(columns=[*CURVE, 'shots', *SUMMARY_STATS])
    return cells[cells[role].astype(bool)][[*CURVE, 'shots', *SUMMARY_STATS]].reset_index(drop=True)


POOLED = 'pool_alpha_and_beta_strings'       # UCJ_VARIANT's column for the U x U solve (2026-11-25); a table written before it has no such column


def with_ucj_pooling(ucj: pd.DataFrame) -> pd.DataFrame:
    """A UCJ-SQD table (csv/ucj_variants.csv, the ucj points of csv/replicates.csv) with :data:`POOLED`: a report written before the
    column existed holds A x B rows only, so the column reads False there (``--only figures_and_tables`` on such a folder)."""
    if ucj.empty and not len(ucj.columns):
        return ucj
    if POOLED not in ucj:
        ucj = ucj.copy()
        ucj.insert(list(ucj.columns).index('split_spins') + 1 if 'split_spins' in ucj else len(ucj.columns), POOLED, False)
    else:
        ucj = ucj.assign(**{POOLED: ucj[POOLED].map(lambda v: str(v).strip().lower() in ('true', '1', '1.0')).astype(bool)})
    return ucj


def ucj_curve_name(row: Mapping[str, Any]) -> str:
    """A UCJ-SQD curve's name (plots.identity_name over UCJ_VARIANT): the pooling only when on, as the token ``poolalphaandbetastrings``
    of its experiment name after the spin splitting, so that no A x B curve's name changes."""
    from .plots import identity_name
    before = [c for c in UCJ_VARIANT[:UCJ_VARIANT.index(POOLED)]]
    after = [c for c in UCJ_VARIANT[UCJ_VARIANT.index(POOLED) + 1:]]
    parts = [identity_name({c: row[c] for c in before}), 'poolalphaandbetastrings' if bool(row.get(POOLED, False)) else '',
             identity_name({c: row[c] for c in after})]
    return '_'.join(p for p in parts if p)


def pooling_pinned(name: str, ucj: pd.DataFrame, selection: Mapping[str, Any]) -> None:
    """The U x U and the A x B solve of the same samples are two curves: a study whose UCJ experiments (``ucj``, its eligible rows) hold
    both must name the one it draws in ``[benchmark.ucj.curve]`` (or ``[benchmark.ucj]``; ``selection``), or the report stops here."""
    if POOLED in ucj and ucj[POOLED].astype(bool).nunique() > 1 and POOLED not in selection:
        raise ValueError(f'{name}: the UCJ-SQD experiments hold runs with the alpha and beta strings pooled (U x U) and without (A x B); '
                         f'pin one in [benchmark.ucj.curve] ({POOLED} = [true] or [false])')


def role_points(points: pd.DataFrame, curves: str) -> pd.DataFrame:
    """The replicates behind the ``curves`` (``uniform``, ``variant``, ``ucj``), as replicate_points gives them."""
    keys = UCJ_SUMMARY if curves == 'ucj' else [*CURVE, 'shots']
    if points.empty or 'curves' not in points:
        return pd.DataFrame(columns=[*keys, 'err', 'dim'])
    rows = points[points.curves == curves]
    rows = with_ucj_pooling(rows) if curves == 'ucj' else rows
    return rows[[*keys, 'err', 'dim']].reset_index(drop=True)


def ucj_role(ucj: pd.DataFrame, role: str) -> pd.DataFrame:
    """The UCJ-SQD rows of a role (UCJ_ROLES), without the role columns; :data:`POOLED` read as False where the table predates it."""
    if ucj.empty or role not in ucj:
        return with_ucj_pooling(ucj.iloc[0:0])
    ucj = with_ucj_pooling(ucj)
    return ucj[ucj[role].astype(bool)].drop(columns=[c for c in UCJ_ROLES if c in ucj]).reset_index(drop=True)


def mark(table: pd.DataFrame, rows: pd.DataFrame, keys: list[str], role: str) -> pd.DataFrame:
    """``table`` with a boolean column ``role``: true on the rows ``rows`` holds (by ``keys``), each of which must be one row of ``table`` with
    the same replicate count ``n`` (a role is whole cells: a selection that keeps some replicates of a cell would be drawn as the whole cell)."""
    table = table.copy()
    if rows.empty:
        table[role] = False
        return table
    counted = ['n'] if 'n' in rows and 'n' in table else []
    wanted = rows[[*keys, *counted]].drop_duplicates(keys)
    matched = table[[*keys, *counted]].reset_index().merge(wanted, on=keys, how='inner', suffixes=('', '_role'))
    if len(matched) != len(wanted):
        raise ValueError(f'{role}: {len(wanted)} curve points but {len(matched)} matching rows: a point pools several cells or matches none')
    if counted and (matched['n'] != matched['n_role']).any():
        raise ValueError(f'{role}: a curve point keeps only some replicates of its cell (a selection inside a cell, e.g. by replicate)')
    table[role] = table.index.isin(matched['index'])
    return table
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


def headline_rows(study: Study, settings: Mapping[str, Any], data: pd.DataFrame, *, what: str = 'Headline') -> tuple[pd.DataFrame, dict[str, Any]]:
    """The declared headline's rows, checked to differ only in the scorer and the rounds within each seniority set it lists. Exact PT is
    limited to the variant that ``[benchmark] exact_pt_amplitude_access`` names; the returned selection records it. ``what`` names the
    declaration in the errors."""
    selection = experiments_as_conditions(study, settings)
    selection.update(exact_pt_filter(study))       # exact PT without (default) or with amplitude access, or both: [benchmark] exact_pt_amplitude_access
    q = select(data, selection)
    if q.empty:
        return q, selection
    spans = [HEADLINE_SETS] if isinstance(settings.get(HEADLINE_SETS), list) and len(settings[HEADLINE_SETS]) > 1 else []
    fixed = [c for c in CELL if c not in ('shots', 'system', 'condition', 'group', *HEADLINE_VARIES, *spans)]
    for system, group in q.groupby(['system', *spans]):
        # the values a knob takes across scorers must agree (missing: the scorer has no such knob), and each scorer must be
        # single-valued in its own
        shared = [c for c in fixed if group[c].dropna().nunique() > 1]
        own = [c for c in fixed if any(g[c].nunique(dropna=False) > 1 for _, g in group.groupby('scorer'))]
        if shared or own or group['condition'].nunique() > 1:
            raise ValueError(f'{what} for {system} selects multiple configurations ({sorted({*shared, *own})}); declare remaining knobs')
    if (q['dE'] < -1e-8).any():
        raise ValueError(f'{what} contains energies below the system reference by more than 1e-8 Ha')
    return q, selection


def fixed_sector_rows(study: Study, settings: Mapping[str, Any], data: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, Any]]:
    """The rows of ``[benchmark.fixed_sectors]``: adaptive sampling over a fixed set of sectors (every sector of the seniority set from round 1,
    no sector growth or admission), selected and checked as the headline is (:func:`headline_rows`)."""
    rows, selection = headline_rows(study, settings, data, what='benchmark.fixed_sectors')
    if len(rows) and sector_kinds(rows) != {'fixed'}:
        raise ValueError(f'benchmark.fixed_sectors selects runs that grow or admit sectors ({sorted(rows.condition.unique())}); '
                         'declare an experiment that funds every sector of its seniority set from round 1')
    return rows, selection


def flat_draw_rows(study: Study, settings: Mapping[str, Any], data: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, Any]]:
    """The rows of ``[benchmark.flat_draws_within_each_state]``: runs whose states drew each listed determinant with probability 1/n instead
    of |c|^2 (``flat_sampling_within_each_state``), selected and checked as the headline is (:func:`headline_rows`)."""
    rows, selection = headline_rows(study, settings, data, what='benchmark.flat_draws_within_each_state')
    if len(rows) and not rows.get('flat_sampling_within_each_state', pd.Series(False, index=rows.index)).eq(True).all():
        raise ValueError(f'benchmark.flat_draws_within_each_state selects runs with |c|^2 draws ({sorted(rows.condition.unique())}); '
                         'declare an experiment run with flat_sampling_within_each_state = true')
    return rows, selection


def uniform_over_active_state_rows(study: Study, settings: Mapping[str, Any], data: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, Any]]:
    """The rows of ``[benchmark.uniform_shots_over_active_states]``: adaptive runs whose shots each round are split equally over the active
    states (``method`` ``uniform_sectors``), selected and checked as the headline is (:func:`headline_rows`)."""
    rows, selection = headline_rows(study, settings, data, what='benchmark.uniform_shots_over_active_states')
    if len(rows) and not rows['method'].eq('uniform_sectors').all():
        raise ValueError(f'benchmark.uniform_shots_over_active_states selects runs of {sorted(rows.method.unique())}; '
                         'declare method = ["uniform_sectors"]')
    return rows, selection


def uniform_rows(data: pd.DataFrame, q: pd.DataFrame, senset: str | None = None) -> pd.DataFrame:
    """Non-adaptive uniform sampling (method ``uniform``: every state of the seniority set, no rounds, no sector growth) at each headline system's
    settings: every knob the headline fixes takes the headline's value, or does not apply to uniform sampling (the registry says so: rounds, window,
    sector growth; or the value is missing), so a sector-growth headline gets the uniform runs of its no-growth experiment. The headline's own experiment
    is preferred when several experiments ran it; a system without such rows has no uniform curve. ``senset`` (``[benchmark] uniform_senset``; owner, 2026-10-31):
    the uniform curve's seniority set, when it is not the headline's."""
    uniform = data[data['method'].eq('uniform') & data['system'].isin(q['system'])]
    fixed = [c for c in CELL if c not in ('shots', 'system', 'condition', 'group', *HEADLINE_VARIES) and c in data
             and (c not in KNOBS or KNOBS[c].applies({'method': 'uniform'}))]
    kept = []
    for system, headline in q.groupby('system'):
        rows = uniform[uniform['system'] == system]
        for c in fixed:
            values = [senset] if c == 'senset' and senset else headline[c].dropna().unique()      # several only for the seniority sets a headline lists
            if len(values):
                rows = rows[rows[c].isna() | rows[c].isin(values)]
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
    for name in ('headline_comparison', 'ucj_variants', 'replicates'):
        (csv / f'{name}.csv').unlink(missing_ok=True)
    refs = refs or study_references(study)
    if runs is None:
        runs, _, _ = load_runs(study)
        runs = attach_errors(runs, refs, energy)
    data = prepare(runs, study)
    cells = add_scorer(summarize(data, list(CELL)))
    cells.insert(0, 'curve_id', [identity_name({c: row[c] for c in CELL if c != 'shots'}) for _, row in cells.iterrows()])
    for role in CURVE_ROLES:
        cells[role] = False
    points = []         # the replicates behind the uniform, variant and UCJ-SQD curves (the headline's: the figures take them from the runs)
    ucj = prepare(attach_errors(load_ucj(study), refs), study)
    settings = study.sections.get('benchmark', {})
    hci_variants = hci(study, settings.get('hci'), refs, output)
    hci_variants.to_csv(csv / 'hci.csv', index=False)
    # [benchmark.hci] singlet = true: the same grid with the singlet enforced, drawn beside it (an option, off by default and in every
    # study: owner, 2026-11-23); a table of its own, so every comparison with HCI (criteria, matched dimension, baseline states) still
    # reads hci.csv
    (csv / 'hci_singlet.csv').unlink(missing_ok=True)
    if (settings.get('hci') or {}).get('singlet', False):
        hci(study, settings['hci'], refs, output, singlet=True).to_csv(csv / 'hci_singlet.csv', index=False)
    hci_best = hci_variants.sort_values('err').drop_duplicates(['system', 'frame', 'eps'])         # recorded in the manifest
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
    pooling_pinned(study.name, every_frame, {**ucj_settings, **curve_filter})
    ucj_table = with_ccsd_status(summarize(every_frame, UCJ_SUMMARY), every_frame)
    ucj_table = mark(ucj_table, summarize(candidates, UCJ_SUMMARY), UCJ_SUMMARY, 'declared_frame')
    ucj_table['headline_best'] = ucj_table['best_by_source'] = False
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
            cells = mark(cells, qs, [*CURVE, 'shots'], 'headline')
            uniform = uniform_rows(data, q, settings.get('uniform_senset'))      # drawn in every benchmark error figure
            cells = mark(cells, summarize(uniform, [*CURVE, 'shots']), [*CURVE, 'shots'], 'uniform')
            points.append(replicate_points(uniform, [*CURVE, 'shots']).assign(curves='uniform'))
            manifest['uniform_conditions'] = sorted(uniform['condition'].unique())
            if 'variants' in settings:
                rows, manifest['variants_selection'] = variant_rows(study, settings['variants'], data, q)
                cells = mark(cells, summarize(rows, [*CURVE, 'shots']), [*CURVE, 'shots'], 'variant')
                points.append(replicate_points(rows, [*CURVE, 'shots']).assign(curves='variant'))
            if 'fixed_sectors' in settings:          # drawn in the headline figures beside the headline
                rows, manifest['fixed_sectors_selection'] = fixed_sector_rows(study, settings['fixed_sectors'], data)
                if rows.empty:
                    manifest['warnings'].append('Declared benchmark.fixed_sectors curve has no processed results yet.')
                cells = mark(cells, summarize(rows, [*CURVE, 'shots']), [*CURVE, 'shots'], 'fixed_sectors')
                points.append(replicate_points(rows, [*CURVE, 'shots']).assign(curves='fixed_sectors'))
            if 'flat_draws_within_each_state' in settings:          # drawn in the headline figures beside the headline
                rows, manifest['flat_draws_within_each_state_selection'] = flat_draw_rows(study, settings['flat_draws_within_each_state'], data)
                if rows.empty:
                    manifest['warnings'].append('Declared benchmark.flat_draws_within_each_state curve has no processed results yet.')
                cells = mark(cells, summarize(rows, [*CURVE, 'shots']), [*CURVE, 'shots'], 'flat_draws_within_each_state')
                points.append(replicate_points(rows, [*CURVE, 'shots']).assign(curves='flat_draws_within_each_state'))
            if 'uniform_shots_over_active_states' in settings:          # drawn in the headline figures beside the headline
                rows, manifest['uniform_shots_over_active_states_selection'] = uniform_over_active_state_rows(
                    study, settings['uniform_shots_over_active_states'], data)
                if rows.empty:
                    manifest['warnings'].append('Declared benchmark.uniform_shots_over_active_states curve has no processed results yet.')
                cells = mark(cells, summarize(rows, [*CURVE, 'shots']), [*CURVE, 'shots'], 'uniform_shots_over_active_states')
                points.append(replicate_points(rows, [*CURVE, 'shots']).assign(curves='uniform_shots_over_active_states'))
            # UCJ is not given the headline's rotation: its best ``reps`` at each budget, reported before rotation unless
            # ``[benchmark.ucj] rotated = true`` (then the rotation ``pp_rot`` pins); recorded in the comparison as ``pp_rot_ucj``.
            variants = with_ccsd_status(summarize(candidates[candidates.system.isin(q.system)], UCJ_SUMMARY), candidates)
            best = select(variants, curve_filter).sort_values('geom_mean').drop_duplicates(['system', 'shots'])
            ucj_table = mark(ucj_table, best, UCJ_SUMMARY, 'headline_best')
            points.append(replicate_points(every_frame[every_frame.system.isin(q.system)], UCJ_SUMMARY).assign(curves='ucj'))      # the points behind the curves
            per_source = with_ccsd_status(summarize(every_frame[every_frame.system.isin(q.system)], UCJ_SUMMARY), every_frame)
            per_source = select(per_source, curve_filter).sort_values('geom_mean').drop_duplicates(['system', 'source', 'shots'])
            ucj_table = mark(ucj_table, per_source, UCJ_SUMMARY, 'best_by_source')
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
    cells.to_csv(csv / 'cells.csv', index=False)
    ucj_table.to_csv(csv / 'ucj_variants.csv', index=False)
    (pd.concat(points, ignore_index=True) if points else pd.DataFrame(columns=['curves'])).to_csv(csv / 'replicates.csv', index=False)
    (output / MANIFEST).write_text(json.dumps(manifest, indent=2, default=str) + '\n')
    return cells


@analysis_step(position=10)
def step_of_a_report(inputs: ReportInputs) -> None:
    """The benchmark tables: cells, headline comparison, UCJ-SQD and HCI."""
    run(inputs.study, runs=inputs.runs, refs=inputs.references, output_dir=inputs.output, energy=inputs.energy)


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
