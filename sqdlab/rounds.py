"""Adaptive-round diagnostics joined to sampling records without pooling settings.

Round filenames omit the RNG seed and some scientific knobs. Ambiguous matches
are reported and skipped, rather than inventing a seed or attaching the wrong run.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any
import warnings
import numpy as np
import pandas as pd
from .columns import KNOB_COLUMNS
from .analysis import select
from .benchmark import experiments_as_conditions
from .config import Study
from .layout import REPO_ROOT, ROUND_FILE, display_path, parse_round_file
from .registry import KNOBS

SCORE_FLOOR = 1e-30       # scores are often exactly 0 (the absorbing-state failure mode); their logs need a floor
PROCESSING = {name for name, knob in KNOBS.items() if knob.stage == 'processing'}
SAMPLE_KEYS = ['condition', 'system', 'frame', 'group', 'replicate', 'seed',
               *[name for name in KNOB_COLUMNS if name not in PROCESSING]]


def _same(a: Any, b: Any) -> bool:
    if pd.isna(a) or pd.isna(b):
        return pd.isna(a) and pd.isna(b)
    return a == b


def match_file(path: Path, candidates: pd.DataFrame) -> pd.DataFrame:
    parsed = parse_round_file(path.name)
    if parsed is None:
        return candidates.iloc[:0]
    matched = candidates
    for key, value in parsed.items():
        if key in ('kind', 'sen_tag') or key not in matched:
            continue
        matched = matched.loc[matched[key].map(lambda v: _same(v, value)).astype(bool)]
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


STATE_ID = ['system', 'condition', 'method', 'amp_access', 'angles', 'rounds', 'shots']


def _selected(identity: dict, selection: dict) -> bool:
    """Whether a run's identity matches a headline selection (keys the identity does not have are not checked)."""
    return all(pd.isna(identity[k]) or identity[k] in (v if isinstance(v, list) else [v]) for k, v in selection.items() if k in identity)


def load(study: Study, runs: pd.DataFrame, samples: pd.DataFrame | None = None, *, state_selection: dict | None = None
         ) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    source = runs.copy()
    if samples is not None:
        source = pd.concat([source, samples], ignore_index=True)
    source = source[(source.method != 'uniform') & (source.shots >= study.min_shots)].copy()
    source['round_parent'] = source.sample_jsonl.fillna(source.jsonl).map(lambda p: str(Path(p).parent))
    metrics, sectors, links, issues, states = [], [], [], [], []
    key_columns = [c for c in SAMPLE_KEYS if c in source]
    largest = select(source, {k: v for k, v in (state_selection or {}).items() if k in source}).groupby('system').shots.max()
    for parent, candidates in source.groupby('round_parent', sort=False):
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
            try:
                history = pd.read_csv(path)
                round_metrics, sector_metrics = history_metrics(history)
                summary_path = path.with_name(path.name.replace('round_history_', 'round_summary_', 1))
                if summary_path.exists():
                    summary = pd.read_csv(summary_path, dtype={'active_sectors': str})     # "0-2-4": a single "10" would read as a number
                    if 'round' not in summary or summary.duplicated('round').any():
                        raise ValueError('Missing/duplicate round in summary')
                    # Summary is authoritative for intermediate solve and determinant counts, and for the seniority sectors
                    # open in each round (sector growth) and the states admitted (sector admission).
                    fields = ['round', 'new_this_round', 'enriched_this_round', 'cumulative_unique_dets', 'E0', 'diag_tol',
                              'active_sectors', 'n_admitted', 'n_candidates', 'n_newly_admitted']
                    round_metrics = round_metrics.merge(summary[[c for c in fields if c in summary]], on='round', how='left', validate='one_to_one')
                else:
                    issues.append(dict(file=display_path(path), issue='missing_round_summary', candidates=1))
            except (ValueError, OSError, pd.errors.ParserError) as exc:
                issues.append(dict(file=display_path(path), issue=str(exc), candidates=1))
                continue
            if state_selection is not None and identity['shots'] == largest.get(identity['system']) and _selected(identity, state_selection):
                last = history[history['round'] == history['round'].max()]
                states.append(last[['uid', 'score', 'shots_cumulative']].assign(
                    replicate=identity['replicate'], **{k: identity[k] for k in STATE_ID if k in identity}))
            for row in round_metrics.to_dict('records'):
                metrics.append({**identity, **row})
            for row in sector_metrics.to_dict('records'):
                sectors.append({**identity, **row})
            for _, row in found[found.kind != 'sample'].drop_duplicates(['jsonl', 'line']).iterrows():
                links.append({**identity, **{c: row[c] for c in PROCESSING if c in row},
                              'jsonl': row.jsonl, 'line': row.line, 'final_error': row.err,
                              'chemical_accuracy': bool(row.err <= study.chem_acc_ha) if pd.notna(row.err) else None})
    return (pd.DataFrame(metrics), pd.DataFrame(sectors), pd.DataFrame(links),
            pd.DataFrame(issues, columns=['file', 'issue', 'candidates']), pd.concat(states, ignore_index=True) if states else pd.DataFrame())


def run(study: Study, runs: pd.DataFrame, *, samples: pd.DataFrame | None = None, output_dir: str | Path | None = None) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Round diagnostics of every non-uniform sample: per-round metrics, seniority shot shares, the
    history-to-run links, and the files that could not be matched to exactly one sample."""
    output = Path(output_dir or study.output_dir)
    csv = output / 'csv'
    csv.mkdir(parents=True, exist_ok=True)
    headline = experiments_as_conditions(study, study.sections.get('benchmark', {}).get('qsense', {}))
    metrics, sectors, links, issues, states = load(study, runs, samples, state_selection=headline or None)
    for name, data in [('round_metrics', metrics), ('sector_shots', sectors), ('round_run_links', links), ('round_issues', issues)]:
        data.to_csv(csv / f'{name}.csv', index=False)
    allocation = pd.DataFrame()
    if len(states):
        # Per state at the largest budget's final round: geometric mean score (floored: many scores are exactly 0)
        # and mean cumulative shots over replicates, with the uniform expectation shots / number of states.
        states['log_score'] = np.log10(pd.to_numeric(states['score'], errors='coerce').clip(lower=SCORE_FLOOR))
        keys = [c for c in STATE_ID if c in states]
        allocation = states.groupby([*keys, 'uid'], dropna=False).agg(
            geometric_score=('log_score', lambda x: 10 ** x.mean()), mean_shots=('shots_cumulative', 'mean'),
            std_shots=('shots_cumulative', 'std'), n_replicates=('replicate', 'nunique')).reset_index()
        allocation['n_states'] = allocation.groupby(keys, dropna=False).uid.transform('size')
        allocation['uniform_shots'] = allocation['shots'] / allocation['n_states']
    allocation.to_csv(csv / 'state_allocation.csv', index=False)
    if len(issues):
        warnings.warn(f'{len(issues)} round-file issues; see round_issues.csv', stacklevel=2)
    summary = pd.DataFrame()
    if len(sectors):
        keys = [c for c in SAMPLE_KEYS if c not in ('replicate', 'seed', 'group')]
        final = sectors[sectors['round'] == sectors['rounds']]
        summary = final.groupby(keys + ['lead_sen'], dropna=False).agg(
            cumulative_share=('cumulative_share', 'mean'), uniform_share=('uniform_share', 'mean'),
            n_replicates=('replicate', 'nunique')).reset_index()
    summary.to_csv(csv / 'sector_shots_summary.csv', index=False)
    (output / 'round_diagnostics.md').write_text(
        '# Adaptive-round diagnostics\n\n'
        'Each CSV preserves sampling settings and the originating history file. Processing variants are linked separately in round_run_links.csv; '
        'they do not duplicate round observations. Ambiguous filename matches are excluded and listed in round_issues.csv. '
        'Round-one missing scores are not counted as zeros. Older exports without new-determinant counts remain missing. '
        'E0 is the recorded intermediate solve, not a final post-completion/rotation energy. diag_tol is read from each round summary. '
        'Curves average within replicate first and show descriptive means, without inferential error bars.\n')
    return metrics, sectors
