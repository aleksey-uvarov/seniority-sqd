"""Adaptive-round diagnostics joined to sampling records without pooling settings.

Round filenames omit the RNG seed and some scientific knobs. Ambiguous matches
are reported and skipped, rather than inventing a seed or attaching the wrong run.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any, NamedTuple
import warnings
import numpy as np
import pandas as pd
from .columns import KNOB_COLUMNS
from .analysis import restrict
from .benchmark import experiments_as_conditions
from .config import Study
from .layout import REPO_ROOT, ROUND_FILE, display_path, parse_round_file
from .registry import KNOBS, growth_step_beyond_sector_admission, parse_senset
from .store import _cached, file_hash
from .extension_points import ReportInputs, analysis_step

SCORE_FLOOR = 1e-30       # scores are often exactly 0 (the absorbing-state failure mode); their logs need a floor
# The per-round scores of round_history ("gradients"): the shot allocation score of every active state (rounds 2..R) and the two
# sector admission scores of every candidate (each scored against psi_0 of the previous round). D_res = sum over the candidate's
# determinants d outside the bag of <d|H|psi_0>^2 (Ha^2), a quarter of the squared energy gradient over its support; D_2state is
# the two-state energy lowering (Ha).
ROUND_SCORES = {'score': 'shot allocation score', 'admission_support_residual_norm': 'D_res',
                'admission_two_state_energy_lowering': 'D_2state'}
SCORE_BIN_EDGES = np.arange(-30.5, 1.0 + 1e-9, 0.25)       # log10 bins of the round-score histograms (exact zeros at the floor)
PROCESSING = tuple(name for name, knob in KNOBS.items() if knob.stage == 'processing')     # ordered: a set's order changes between processes (column order of round_run_links.csv)
SAMPLE_KEYS = ['condition', 'system', 'frame', 'group', 'replicate', 'seed',
               *[name for name in KNOB_COLUMNS if name not in PROCESSING]]


def _same(a: Any, b: Any) -> bool:
    if pd.isna(a) or pd.isna(b):
        return pd.isna(a) and pd.isna(b)
    return a == b


NOT_COMPARED = object()     # a knob of the file name that match_file does not compare


def _key(value: Any) -> Any:
    """A value as a dict key that matches as :func:`_same` compares: every missing value is one key (None)."""
    return None if pd.isna(value) else value


class Candidates:
    """The candidate runs of one folder, indexed by their values of the knobs a round file's name compares (:func:`match_file`), one index
    per set of knobs, each built once: a lookup per file instead of a scan of every candidate for each knob (owner, 2026-11-24: the report's
    speed; the pairwise scan took 81 s of the N2 grid's report)."""

    def __init__(self, frame: pd.DataFrame):
        self.frame = frame
        self.indexes: dict[tuple[str, ...], dict[tuple, list[int]]] = {}

    def equal_to(self, values: dict[str, Any]) -> pd.DataFrame:
        """The candidates whose every column in ``values`` equals its value (missing equals missing), in their order."""
        if not values:
            return self.frame
        keys = tuple(values)
        if keys not in self.indexes:
            index: dict[tuple, list[int]] = {}
            for position, row in enumerate(zip(*(self.frame[key].tolist() for key in keys))):
                index.setdefault(tuple(map(_key, row)), []).append(position)
            self.indexes[keys] = index
        return self.frame.iloc[self.indexes[keys].get(tuple(map(_key, values.values())), [])]


def match_file(path: Path, candidates: pd.DataFrame | Candidates) -> pd.DataFrame:
    candidates = candidates if isinstance(candidates, Candidates) else Candidates(candidates)
    parsed = parse_round_file(path.name)
    if parsed is None:
        return candidates.frame.iloc[:0]
    # not compared: a knob that is not in the name for this run (a run that ends by a threshold has no N, which the report fills with its
    # cell's median shots)
    compared = {key: value for key, value in parsed.items() if key not in ('kind', 'sen_tag') and key in candidates.frame
                and not (key in KNOBS and not KNOBS[key].applies(parsed))}
    step = compared.pop('sector_step', NOT_COMPARED)
    matched = candidates.equal_to(compared)
    if step is not NOT_COMPARED and len(matched):
        # the name holds the step as given; the table holds none where sector admission alone decided (registry), which
        # depends on the run's seniorities
        same = [_same(run_step, growth_step_beyond_sector_admission(step, parsed.get('initial_sectors'), parse_senset(senset),
                                                                    parsed.get('sector_admission_scorer')))
                for run_step, senset in zip(matched['sector_step'], matched['senset'])]
        matched = matched.loc[same]
    if matched.empty:
        return matched
    tag = parsed['sen_tag']
    allowed = {tag} if '-' in tag else {tag, '-'.join(map(str, range(0, int(tag) + 1, 2)))}
    matched = matched[matched.senset.isin(allowed)]
    molecule = ROUND_FILE.match(path.name)['mol']
    return matched.loc[matched.fcidump.map(lambda p: Path(p).stem == molecule).astype(bool)]


def history_metrics(history: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """One row per round and per (round, seniority), with missing old fields retained."""
    required = {'round', 'uid', 'score', 'shots_adapt', 'shots_round_total', 'shots_cumulative'}
    if not required <= set(history):
        raise ValueError(f'Missing round-history columns: {sorted(required - set(history))}')
    if history.duplicated(['round', 'uid']).any():
        raise ValueError('Duplicate state in a round')
    rows, sectors = [], []
    for number, group in history.groupby('round', sort=True):
        scores = pd.to_numeric(group.score, errors='coerce').dropna()
        if (scores < 0).any():
            raise ValueError('Negative allocation score')
        funded = group[group.shots_round_total > 0]
        row = dict(round=int(number), n_states=len(group), n_scored=len(scores), n_active=len(funded),
                   score_max=float(scores.max()) if len(scores) else np.nan,
                   zero_score_share=float((scores == 0).mean()) if len(scores) else np.nan,
                   funded_zero_new_share=float((funded.new_dets_this_round.dropna() == 0).mean())
                       if 'new_dets_this_round' in funded and funded.new_dets_this_round.notna().any() else np.nan,
                   shots_round=float(group.shots_round_total.sum()),
                   shots_cumulative=float(group.shots_cumulative.sum()),
                   n_funded_cumulative=int((group.shots_cumulative > 0).sum()))
        rows.append(row)
        tagged = group.assign(lead_sen=pd.to_numeric(group.uid.astype(str).str.extract(r'lead_sen=(\d+)', expand=False)))
        for sen, sector in tagged.groupby('lead_sen', dropna=False):
            sectors.append(dict(round=int(number), lead_sen=sen, n_states=len(sector),
                                n_funded_states=int((sector.shots_round_total > 0).sum()),
                                shots_round=float(sector.shots_round_total.sum()),
                                new_dets_round=float(sector.new_dets_this_round.sum()) if 'new_dets_this_round' in sector else np.nan,
                                uniform_share=len(sector) / len(group),
                                shots_cumulative=float(sector.shots_cumulative.sum()),
                                cumulative_share=float(sector.shots_cumulative.sum() / row['shots_cumulative'])
                                    if row['shots_cumulative'] > 0 else np.nan))
    return pd.DataFrame(rows), pd.DataFrame(sectors)


def score_statistics(history: pd.DataFrame) -> pd.DataFrame:
    """Per round and per score (ROUND_SCORES; the rows that have one): count, exact zeros, mean, standard deviation over the
    states (ddof = 1), minimum, quartiles, median and maximum."""
    rows = []
    for number, group in history.groupby('round', sort=True):
        for column in ROUND_SCORES:
            values = pd.to_numeric(group[column], errors='coerce').dropna() if column in group else pd.Series(dtype=float)
            if values.empty:
                continue
            rows.append(dict(round=int(number), score=column, n_states=len(values), n_zero=int((values == 0).sum()), mean=values.mean(),
                             std=values.std(ddof=1), min=values.min(), q25=values.quantile(.25), median=values.median(),
                             q75=values.quantile(.75), max=values.max()))
    return pd.DataFrame(rows)


def score_histogram(history: pd.DataFrame) -> pd.DataFrame:
    """Per round and score (ROUND_SCORES): the counts in SCORE_BIN_EDGES of log10 max(score, SCORE_FLOOR), non-empty bins only."""
    rows = []
    for number, group in history.groupby('round', sort=True):
        for column in ROUND_SCORES:
            values = pd.to_numeric(group[column], errors='coerce').dropna() if column in group else pd.Series(dtype=float)
            if values.empty:
                continue
            counts, _ = np.histogram(np.log10(values.clip(lower=SCORE_FLOOR)), bins=SCORE_BIN_EDGES)
            rows += [dict(round=int(number), score=column, log10_low=SCORE_BIN_EDGES[k], log10_high=SCORE_BIN_EDGES[k + 1], count=int(c))
                     for k, c in enumerate(counts) if c]
    return pd.DataFrame(rows)


class RoundTables(NamedTuple):
    """The round tables of a report: one row per round history matched to a run (``runs``: its id ``run``, file and settings, written once as
    csv/round_runs.csv) and tables that carry only that id and their own columns (owner, 2026-10-26: no settings repeated on every row)."""
    runs: pd.DataFrame
    metrics: pd.DataFrame
    sectors: pd.DataFrame
    links: pd.DataFrame
    issues: pd.DataFrame
    score_statistics: pd.DataFrame
    score_histogram: pd.DataFrame


class MatchedHistory(NamedTuple):
    """A round_history file and the one run (sample and its post-processings, ``found``) it belongs to."""
    path: Path
    found: pd.DataFrame
    identity: dict


def round_sources(study: Study, runs: pd.DataFrame, samples: pd.DataFrame | None = None) -> pd.DataFrame:
    """The adaptive rows (diagonalized and sample-only) at or above the study's minimum shots or ending by a threshold, with the folder of
    their round files."""
    source = runs.copy()
    if samples is not None:
        source = pd.concat([source, samples], ignore_index=True)
    # min_shots is a rule for the runs given an N: a run that ends by a threshold is never dropped for the shots it used (analysis.prepare)
    ends_by_a_threshold = source['rounds_policy'].notna() if 'rounds_policy' in source else False
    source = source[(source.method != 'uniform') & ((source.shots >= study.min_shots) | ends_by_a_threshold)].copy()
    source['round_parent'] = source.sample_jsonl.fillna(source.jsonl).map(lambda p: str(Path(p).parent))
    return source


def matched_histories(study: Study, runs: pd.DataFrame, samples: pd.DataFrame | None = None) -> tuple[list[MatchedHistory], list[dict]]:
    """Every round_history file next to an adaptive run, matched to exactly one run; the others as issues (ambiguous or unmatched)."""
    source = round_sources(study, runs, samples)
    key_columns = [c for c in SAMPLE_KEYS if c in source]
    matches, issues = [], []
    for parent, frame in source.groupby('round_parent', sort=False):
        candidates = Candidates(frame)
        for path in sorted((REPO_ROOT / parent).glob('round_history_*.csv')):
            found = match_file(path, candidates)
            identities = found.drop_duplicates(key_columns)
            if len(identities) != 1:
                issues.append(dict(file=display_path(path), issue='ambiguous_match' if len(identities) else 'unmatched',
                                   candidates=len(identities)))
                continue
            identity = identities.iloc[0][key_columns].to_dict()
            identity['history_file'] = display_path(path)
            # the reference energy of the run's system, for the error of every round's intermediate diagonalization
            identity['E_ref'] = found.E_ref.dropna().iloc[0] if 'E_ref' in found and found.E_ref.notna().any() else np.nan
            matches.append(MatchedHistory(path, found, identity))
    return matches, issues


TABLES_CACHE_VERSION = 2       # of the cached history_tables: change it with what history_tables computes or reads (2: the estimated error)


def summary_of(history: Path) -> Path:
    return history.with_name(history.name.replace('round_history_', 'round_summary_', 1))


def history_tables(path: Path) -> dict[str, Any]:
    """The round tables of one round_history file, as records: per round (``metrics``, joined to the fields of its round_summary), per round
    and seniority (``sectors``), the score statistics and the score histogram; ``summary``: whether the file has a round_summary."""
    history = pd.read_csv(path)
    round_metrics, sector_metrics = history_metrics(history)
    summary_path = summary_of(path)
    if summary_path.exists():
        summary = pd.read_csv(summary_path, dtype={'active_sectors': str})     # "0-2-4": a single "10" would read as a number
        if 'round' not in summary or summary.duplicated('round').any():
            raise ValueError('Missing/duplicate round in summary')
        # Summary is authoritative for intermediate solve and determinant counts, and for the seniority sectors
        # open in each round (sector growth) and the states admitted (sector admission); and for the rebuilt states, the seconds
        # of the rebuild and whether this run read it from the cache (a "hit" keeps the seconds of the call that built it); and for the
        # run's estimate of the error of each round's psi_0 (main.py --rounds_policy_estimated_error_threshold; absent otherwise).
        fields = ['round', 'new_this_round', 'enriched_this_round', 'cumulative_unique_dets', 'E0', 'diag_tol',
                  'active_sectors', 'n_admitted', 'n_candidates', 'n_newly_admitted', 'rebuild_seconds_total', 'rebuild_cache',
                  'second_order_energy_outside_the_bag', 'second_order_energy_in_admitted_states',
                  'second_order_energy_outside_admitted_states', 'second_order_determinants_skipped_by_guard']
        round_metrics = round_metrics.merge(summary[[c for c in fields if c in summary]], on='round', how='left', validate='one_to_one')
    return dict(metrics=round_metrics.to_dict('records'), sectors=sector_metrics.to_dict('records'),
                statistics=score_statistics(history).to_dict('records'), histogram=score_histogram(history).to_dict('records'),
                summary=summary_path.exists())


def load(study: Study, runs: pd.DataFrame, samples: pd.DataFrame | None = None, cache: Path | None = None) -> RoundTables:
    """The round tables of every matched history file (:func:`matched_histories`). ``cache``: the folder that keeps each file's tables
    (:func:`history_tables`) under the content hashes of the file and its round_summary (owner, 2026-11-24: the report's speed; reading and
    scoring every file again took 330 s of the N2 grid's report); None computes every one."""
    rows, metrics, sectors, links, statistics, histograms = [], [], [], [], [], []
    matches, issues = matched_histories(study, runs, samples)
    for path, found, identity in matches:
        try:
            if cache is None:
                tables = history_tables(path)
            else:
                summary = summary_of(path)
                key = f'{file_hash(path)}_{file_hash(summary) if summary.exists() else "no_summary"}_v{TABLES_CACHE_VERSION}'
                tables = _cached(cache / f'{key}.json', lambda: history_tables(path))
            if not tables['summary']:
                issues.append(dict(file=display_path(path), issue='missing_round_summary', candidates=1))
        except (ValueError, OSError, pd.errors.ParserError) as exc:
            issues.append(dict(file=display_path(path), issue=str(exc), candidates=1))
            continue
        run = len(rows)
        rows.append({'run': run, **identity})
        metrics += [{'run': run, **row} for row in tables['metrics']]
        sectors += [{'run': run, **row} for row in tables['sectors']]
        statistics += [{'run': run, **row} for row in tables['statistics']]
        histograms += [{'run': run, **row} for row in tables['histogram']]
        for _, row in found[found.kind != 'sample'].drop_duplicates(['jsonl', 'line']).iterrows():
            links.append({'run': run, **{c: row[c] for c in PROCESSING if c in row},
                          'jsonl': row.jsonl, 'line': row.line, 'final_error': row.err,
                          'chemical_accuracy': bool(row.err <= study.chem_acc_ha) if pd.notna(row.err) else None})
    return RoundTables(pd.DataFrame(rows), pd.DataFrame(metrics), pd.DataFrame(sectors), pd.DataFrame(links),
                       pd.DataFrame(issues, columns=['file', 'issue', 'candidates']), pd.DataFrame(statistics), pd.DataFrame(histograms))


def sector_share_summary(sectors: pd.DataFrame) -> pd.DataFrame:
    """Per setting (no seed) and seniority sector: the share of the final cumulative shots, against uniform-over-states, mean over replicates
    (``sectors``: the sector_shots rows joined to their runs, store.read_rounds)."""
    if sectors.empty:
        return pd.DataFrame()
    keys = [c for c in SAMPLE_KEYS if c not in ('replicate', 'seed', 'group') and c in sectors]
    final = sectors[sectors['round'] == sectors['rounds']]
    return final.groupby(keys + ['lead_sen'], dropna=False).agg(
        cumulative_share=('cumulative_share', 'mean'), uniform_share=('uniform_share', 'mean'),
        n_replicates=('replicate', 'nunique')).reset_index()


def run(study: Study, runs: pd.DataFrame, *, samples: pd.DataFrame | None = None, output_dir: str | Path | None = None,
        prefix: str = '') -> tuple[pd.DataFrame, pd.DataFrame]:
    """Round diagnostics of every non-uniform sample: the matched runs (csv/round_runs.csv), per-round metrics, seniority shot shares, the
    history-to-run links and the round scores, each table with the run id only; the files that could not be matched to exactly one sample are
    listed in round_diagnostics.md, which names the tables as the report leaves them (``prefix``: report.prefix_files). Each history file's
    tables are kept in the report's ``cache/round_tables`` (:func:`load`)."""
    output = Path(output_dir or study.output_dir)
    csv = output / 'csv'
    csv.mkdir(parents=True, exist_ok=True)
    tables = load(study, runs, samples, cache=output / 'cache' / 'round_tables')
    # the score histogram is drawn for the headline experiment only (figures.round_score_distribution, every R): only its runs are kept
    headline = {k: v for k, v in experiments_as_conditions(study, study.sections.get('benchmark', {}).get('qsense', {})).items() if k != 'rounds'}
    drawn = set(restrict(tables.runs, headline).run) if headline and len(tables.runs) else set()
    histogram = tables.score_histogram[tables.score_histogram.run.isin(drawn)] if len(tables.score_histogram) else tables.score_histogram
    for name, data in [('round_runs', tables.runs), ('round_metrics', tables.metrics), ('sector_shots', tables.sectors),
                       ('round_run_links', tables.links), ('round_score_statistics', tables.score_statistics),
                       ('round_score_histogram', histogram)]:
        data.to_csv(csv / f'{name}.csv', index=False)
    issues = tables.issues
    if len(issues):
        warnings.warn(f'{len(issues)} round-file issues; see the report\'s round_diagnostics.md', stacklevel=2)
    listed = ''.join(f'\n- `{row.file}`: {row.issue} ({row.candidates} candidate runs)' for row in issues.itertuples()) if len(issues) else ''
    runs_csv, links_csv, statistics_csv, histogram_csv = (f'{prefix}_{name}.csv' if prefix else f'{name}.csv'
                                                          for name in ('round_runs', 'round_run_links', 'round_score_statistics', 'round_score_histogram'))
    (output / 'round_diagnostics.md').write_text(
        '# Adaptive-round diagnostics\n\n'
        f'{runs_csv}: one row per round history matched to exactly one run (sample and processing): its id `run`, the history file and the run\'s '
        f'sampling settings; every other round table carries only `run` and its own columns. Processing variants are linked in {links_csv}; '
        'they do not duplicate round observations. '
        'Round-one missing scores are not counted as zeros. Older exports without new-determinant counts remain missing. '
        'E0 is the recorded intermediate solve, not a final post-completion/rotation energy. diag_tol is read from each round summary. '
        'Curves average within replicate first and show descriptive means, without inferential error bars.\n\n'
        f'{statistics_csv}: per run (one cell, one seed) and round, the number of states (n_states), exact zeros, mean, standard deviation over the states '
        '(ddof = 1), minimum, quartiles, median and maximum of each round score: the shot allocation score of every active state (rounds 2..R), '
        'and the two sector admission scores of every candidate, D_res (Ha^2; the sum over the candidate\'s determinants d outside the bag of '
        '<d|H|psi_0>^2, a quarter of the squared energy gradient over its support) and D_2state (two-state energy lowering, Ha), both against '
        'psi_0 of the previous round. A candidate is scored again every round until admitted, so the rows of different rounds are not independent. '
        f'{histogram_csv}: the same three scores per run and round of the headline experiment (the runs its distribution figure draws), '
        'counted in bins of log10 max(score, 1e-30) (exact zeros at -30).\n'
        + (f'\n## Round files not used ({len(issues)}: ambiguous or unmatched names, unreadable files)\n{listed}\n' if len(issues) else ''))
    return tables.metrics, tables.sectors


@analysis_step(position=50)
def step_of_a_report(inputs: ReportInputs) -> None:
    """The round tables of every matched history file."""
    run(inputs.study, inputs.runs, samples=inputs.samples, output_dir=inputs.output, prefix=inputs.file_prefix())
