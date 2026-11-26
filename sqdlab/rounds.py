"""Round tables of adaptive runs: each round_history file matched to exactly one run, its per-round metrics and score tables.
A file whose name matches no run or several is listed as an issue, never attached to a guessed run."""
from __future__ import annotations

from collections.abc import Iterator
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
# round_history's scores: shot allocation (rounds 2..R), and admission D_res (Ha^2) and D_2state (Ha) against the previous psi_0
ROUND_SCORES: dict[str, str] = {'score': 'shot allocation score', 'admission_support_residual_norm': 'D_res',
                'admission_two_state_energy_lowering': 'D_2state'}
SCORE_BIN_EDGES: np.ndarray = np.arange(-30.5, 1.0 + 1e-9, 0.25)       # log10 bins of the round-score histograms (exact zeros at the floor)
# ordered: a set's order changes between processes, and it sets the columns of round_run_links.csv
PROCESSING: tuple[str, ...] = tuple(name for name, knob in KNOBS.items() if knob.stage == 'processing')
SAMPLE_KEYS: list[str] = ['condition', 'system', 'frame', 'group', 'replicate', 'seed',
               *[name for name in KNOB_COLUMNS if name not in PROCESSING]]


def _same(a: Any, b: Any) -> bool:
    """Whether two values are equal; a missing value equals only another missing one."""
    if pd.isna(a) or pd.isna(b):
        return pd.isna(a) and pd.isna(b)
    return a == b


NOT_COMPARED: object = object()     # a knob of the file name that match_file does not compare


def _key(value: Any) -> Any:
    """``value`` as a dict key that matches as :func:`_same` compares: every missing value is the key None."""
    return None if pd.isna(value) else value


class Candidates:
    """The candidate runs of one folder, indexed once per set of compared knobs, so that matching a round file is a lookup."""

    def __init__(self, frame: pd.DataFrame) -> None:
        self.frame = frame
        self.indexes: dict[tuple[str, ...], dict[tuple[Any, ...], list[int]]] = {}

    def equal_to(self, values: dict[str, Any]) -> pd.DataFrame:
        """The candidates whose every column in ``values`` equals its value (missing equals missing), in their order."""
        if not values:
            return self.frame
        keys = tuple(values)
        if keys not in self.indexes:
            index: dict[tuple[Any, ...], list[int]] = {}
            for position, row in enumerate(zip(*(self.frame[key].tolist() for key in keys))):
                index.setdefault(tuple(map(_key, row)), []).append(position)
            self.indexes[keys] = index
        return self.frame.iloc[self.indexes[keys].get(tuple(map(_key, values.values())), [])]


def match_file(path: Path, candidates: pd.DataFrame | Candidates) -> pd.DataFrame:
    """The candidate runs a round file's name matches: its knobs, its seniority tag and its molecule."""
    candidates = candidates if isinstance(candidates, Candidates) else Candidates(candidates)
    parsed = parse_round_file(path.name)
    if parsed is None:
        return candidates.frame.iloc[:0]
    # a knob that does not apply to the run is not in its name (a run that ends by a threshold has no N)
    compared = {key: value for key, value in parsed.items() if key not in ('kind', 'sen_tag') and key in candidates.frame
                and not (key in KNOBS and not KNOBS[key].applies(parsed))}
    step = compared.pop('sector_step', NOT_COMPARED)
    matched = candidates.equal_to(compared)
    if step is not NOT_COMPARED and len(matched):
        # the name holds the step as given; the table holds none where sector admission alone decided, by the seniorities
        same = [_same(run_step, growth_step_beyond_sector_admission(step, parsed.get('initial_sectors'), parse_senset(senset),
                                                                    parsed.get('sector_admission_scorer')))
                for run_step, senset in zip(matched['sector_step'], matched['senset'])]
        matched = matched.loc[same]
    if matched.empty:
        return matched
    tag = parsed['sen_tag']
    # a tag of one seniority N also names the set 0-2-...-N
    allowed = {tag} if '-' in tag else {tag, '-'.join(map(str, range(0, int(tag) + 1, 2)))}
    matched = matched[matched.senset.isin(allowed)]
    molecule = ROUND_FILE.match(path.name)['mol']
    return matched.loc[matched.fcidump.map(lambda p: Path(p).stem == molecule).astype(bool)]


def history_metrics(history: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """One row per round and one per (round, leading seniority); fields an old export lacks stay missing."""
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
        has_new_counts = 'new_dets_this_round' in funded and funded.new_dets_this_round.notna().any()
        row = dict(round=int(number), n_states=len(group), n_scored=len(scores), n_active=len(funded),
                   score_max=float(scores.max()) if len(scores) else np.nan,
                   zero_score_share=float((scores == 0).mean()) if len(scores) else np.nan,
                   funded_zero_new_share=float((funded.new_dets_this_round.dropna() == 0).mean()) if has_new_counts else np.nan,
                   shots_round=float(group.shots_round_total.sum()),
                   shots_cumulative=float(group.shots_cumulative.sum()),
                   n_funded_cumulative=int((group.shots_cumulative > 0).sum()))
        rows.append(row)
        tagged = group.assign(lead_sen=pd.to_numeric(group.uid.astype(str).str.extract(r'lead_sen=(\d+)', expand=False)))
        for sen, sector in tagged.groupby('lead_sen', dropna=False):
            cumulative_share = float(sector.shots_cumulative.sum() / row['shots_cumulative']) if row['shots_cumulative'] > 0 else np.nan
            sectors.append(dict(round=int(number), lead_sen=sen, n_states=len(sector),
                                n_funded_states=int((sector.shots_round_total > 0).sum()),
                                shots_round=float(sector.shots_round_total.sum()),
                                new_dets_round=float(sector.new_dets_this_round.sum()) if 'new_dets_this_round' in sector else np.nan,
                                uniform_share=len(sector) / len(group),
                                shots_cumulative=float(sector.shots_cumulative.sum()), cumulative_share=cumulative_share))
    return pd.DataFrame(rows), pd.DataFrame(sectors)


def _round_score_values(history: pd.DataFrame) -> Iterator[tuple[int, str, pd.Series]]:
    """(round, score column, its non-missing values) of every score of ROUND_SCORES that a round holds, in round order."""
    for number, group in history.groupby('round', sort=True):
        for column in ROUND_SCORES:
            values = pd.to_numeric(group[column], errors='coerce').dropna() if column in group else pd.Series(dtype=float)
            if not values.empty:
                yield int(number), column, values


def score_statistics(history: pd.DataFrame) -> pd.DataFrame:
    """Per round and score of ROUND_SCORES, over the states: count, exact zeros, mean, SD (ddof = 1), minimum, quartiles, median, maximum."""
    rows = [dict(round=number, score=column, n_states=len(values), n_zero=int((values == 0).sum()), mean=values.mean(),
                 std=values.std(ddof=1), min=values.min(), q25=values.quantile(.25), median=values.median(),
                 q75=values.quantile(.75), max=values.max())
            for number, column, values in _round_score_values(history)]
    return pd.DataFrame(rows)


def score_histogram(history: pd.DataFrame) -> pd.DataFrame:
    """Per round and score (ROUND_SCORES): the counts in SCORE_BIN_EDGES of log10 max(score, SCORE_FLOOR), non-empty bins only."""
    rows = []
    for number, column, values in _round_score_values(history):
        counts, _ = np.histogram(np.log10(values.clip(lower=SCORE_FLOOR)), bins=SCORE_BIN_EDGES)
        rows += [dict(round=number, score=column, log10_low=SCORE_BIN_EDGES[k], log10_high=SCORE_BIN_EDGES[k + 1], count=int(c))
                 for k, c in enumerate(counts) if c]
    return pd.DataFrame(rows)


class RoundTables(NamedTuple):
    """The round tables of a report: ``runs`` has one row per matched history and its id ``run``; the others carry only that id."""
    runs: pd.DataFrame
    metrics: pd.DataFrame
    sectors: pd.DataFrame
    links: pd.DataFrame
    issues: pd.DataFrame
    score_statistics: pd.DataFrame
    score_histogram: pd.DataFrame


class MatchedHistory(NamedTuple):
    """A round_history file and the one run it belongs to: its sample and processing rows (``found``) and its settings."""
    path: Path
    found: pd.DataFrame
    identity: dict[str, Any]


def round_sources(study: Study, runs: pd.DataFrame, samples: pd.DataFrame | None = None) -> pd.DataFrame:
    """The adaptive rows at or above the study's minimum shots, or ending by a threshold, with the folder of their round files."""
    source = runs.copy()
    if samples is not None:
        source = pd.concat([source, samples], ignore_index=True)
    # min_shots applies to runs given an N: a run that ends by a threshold is never dropped for the shots it used
    ends_by_a_threshold = source['rounds_policy'].notna() if 'rounds_policy' in source else False
    source = source[(source.method != 'uniform') & ((source.shots >= study.min_shots) | ends_by_a_threshold)].copy()
    source['round_parent'] = source.sample_jsonl.fillna(source.jsonl).map(lambda p: str(Path(p).parent))
    return source


def matched_histories(study: Study, runs: pd.DataFrame, samples: pd.DataFrame | None = None
                      ) -> tuple[list[MatchedHistory], list[dict[str, Any]]]:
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


TABLES_CACHE_VERSION = 2       # of the cached history_tables: raise it when what they compute or read changes


def summary_of(history: Path) -> Path:
    """The round_summary file of a round_history file."""
    return history.with_name(history.name.replace('round_history_', 'round_summary_', 1))


def history_tables(path: Path) -> dict[str, Any]:
    """The round tables of one round_history file as records (metrics joined to its round_summary); ``summary``: whether it has one."""
    history = pd.read_csv(path)
    round_metrics, sector_metrics = history_metrics(history)
    summary_path = summary_of(path)
    if summary_path.exists():
        summary = pd.read_csv(summary_path, dtype={'active_sectors': str})     # "0-2-4": a single "10" would read as a number
        if 'round' not in summary or summary.duplicated('round').any():
            raise ValueError('Missing/duplicate round in summary')
        # the summary is authoritative for the solves, determinant counts, open sectors, admissions, rebuilds and error estimates
        fields = ['round', 'new_this_round', 'enriched_this_round', 'cumulative_unique_dets', 'E0', 'diag_tol',
                  'active_sectors', 'n_admitted', 'n_candidates', 'n_newly_admitted', 'rebuild_seconds_total', 'rebuild_cache',
                  'second_order_energy_outside_the_bag', 'second_order_energy_in_admitted_states',
                  'second_order_energy_outside_admitted_states', 'second_order_determinants_skipped_by_guard']
        round_metrics = round_metrics.merge(summary[[c for c in fields if c in summary]], on='round', how='left', validate='one_to_one')
    return dict(metrics=round_metrics.to_dict('records'), sectors=sector_metrics.to_dict('records'),
                statistics=score_statistics(history).to_dict('records'), histogram=score_histogram(history).to_dict('records'),
                summary=summary_path.exists())


def load(study: Study, runs: pd.DataFrame, samples: pd.DataFrame | None = None, cache: Path | None = None) -> RoundTables:
    """The round tables of every matched history file.

    ``cache``: folder of each file's tables, keyed by the hashes of the file and its summary; None recomputes them."""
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
    """Per setting and seniority sector, mean over replicates: the final share of the cumulative shots, against uniform over states.

    ``sectors``: the sector_shots rows joined to their runs (store.read_rounds)."""
    if sectors.empty:
        return pd.DataFrame()
    keys = [c for c in SAMPLE_KEYS if c not in ('replicate', 'seed', 'group') and c in sectors]
    final = sectors[sectors['round'] == sectors['rounds']]
    return final.groupby(keys + ['lead_sen'], dropna=False).agg(
        cumulative_share=('cumulative_share', 'mean'), uniform_share=('uniform_share', 'mean'),
        n_replicates=('replicate', 'nunique')).reset_index()


def run(study: Study, runs: pd.DataFrame, *, samples: pd.DataFrame | None = None, output_dir: str | Path | None = None,
        prefix: str = '') -> tuple[pd.DataFrame, pd.DataFrame]:
    """Write the round tables of every adaptive run to csv/ and round_diagnostics.md, which lists the unmatched files.

    ``prefix``: the report's file prefix (report.prefix_files), for the table names the text gives."""
    output = Path(output_dir or study.output_dir)
    csv = output / 'csv'
    csv.mkdir(parents=True, exist_ok=True)
    tables = load(study, runs, samples, cache=output / 'cache' / 'round_tables')
    # only the headline experiment's score histogram is drawn, so only its runs are kept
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
