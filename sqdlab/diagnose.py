"""Spin, log-normality, sample-size warnings and runtime diagnostics, as CSVs and a note.

Writes ``csv/lognormality.csv``, ``normality_qq_values.csv``, ``runtime_summary.csv``, ``spin.csv``,
``spin_fractions.csv`` (replicates in the target spin state per scorer and budget, the table of the wrong-spin heatmap), ``theta_tiers.csv``,
``runtime_by_rotation.csv`` and ``diagnostics.md``; ``figures.py`` draws them.
"""
from __future__ import annotations
import argparse
from pathlib import Path
import warnings
import numpy as np
import pandas as pd
from .analysis import main_subset, prepare, replicate_values
from .columns import CELL, THETA_COLUMNS
from .config import Study, load_study
from .load import load_runs
from .references import attach_errors, study_references
from .registry import KNOBS
from .stats import geometric_summary, lognormality, power_warning, bh_adjust

RUNTIME_METRICS = ('t_end_to_end', 't_processing', 't_sample_total', 't_sampling', 't_diag')
SPIN_CELL = ['system', 'condition', 'angles', 'scorer', 'rounds', 'shots']      # one heatmap cell: a scorer's replicates at one shot budget


def spin_fractions(spins: pd.DataFrame) -> pd.DataFrame:
    """Per ``SPIN_CELL``: the replicates whose reported energy has a known spin (``n``), those in the target spin state (``n_target``) and their fraction.
    A replicate with any run in a wrong spin state counts as wrong; rows with unknown spin are left out (``spin_mismatch`` is false for them)."""
    known = spins[~spins.spin_unknown.astype(bool)]
    rows = []
    for key, group in known.groupby(SPIN_CELL, dropna=False, sort=False):
        wrong = group.groupby('replicate').spin_mismatch.any()
        rows.append({**dict(zip(SPIN_CELL, key)), 'n': len(wrong), 'n_target': int((~wrong).sum())})
    table = pd.DataFrame(rows, columns=[*SPIN_CELL, 'n', 'n_target'])
    table['fraction'] = table.n_target / table.n
    return table


def run(study: Study, runs: pd.DataFrame | None = None, *, output_dir: str | Path | None = None) -> tuple[pd.DataFrame, pd.DataFrame]:
    output = Path(output_dir or study.output_dir)
    csv = output / 'csv'
    csv.mkdir(parents=True, exist_ok=True)
    if runs is None:
        runs, _, report = load_runs(study)
        runs = attach_errors(runs, study_references(study))
        report.frame().to_csv(csv / 'load_issues.csv', index=False)
    runs = prepare(runs, study)
    cols = [c for c in CELL if c in runs]
    normal, runtime, qq_values = [], [], []
    for key, group in runs.groupby(cols, dropna=False, sort=False):
        identity = dict(zip(cols, key))
        values = replicate_values(group, 'err')
        normal.append({**identity, **lognormality(values),
                       **{f'paired_{k}': v for k, v in power_warning(len(values)).items()},
                       'rows': len(group), 'replicate_aggregation': 'arithmetic mean within replicate folder; repeated seeds collapse'})
        for scale, observed in [('raw', values), ('log', np.log(values[values > 0]))]:
            observed = observed[np.isfinite(observed)]
            if len(observed) >= 3 and observed.std(ddof=1) > 0:
                for z in (observed - observed.mean()) / observed.std(ddof=1):
                    qq_values.append({**identity, 'scale': scale, 'standardized_value': float(z)})
        for metric in RUNTIME_METRICS:
            runtime.append({**identity, 'metric': metric, **geometric_summary(replicate_values(group, metric))})
    normals, times = pd.DataFrame(normal), pd.DataFrame(runtime)
    if len(normals):
        normals['shapiro_log_q'] = bh_adjust(normals.shapiro_log_p)
    normals.to_csv(csv / 'lognormality.csv', index=False)
    times.to_csv(csv / 'runtime_summary.csv', index=False)
    pd.DataFrame(qq_values, columns=[*cols, 'scale', 'standardized_value']).to_csv(csv / 'normality_qq_values.csv', index=False)
    spin_cols = [*CELL, 'scorer', 'replicate', 'seed', 'E_before', 'E_after', 'S2_before', 'S2_after', 'S2_headline']
    spins = runs[spin_cols].copy()
    spins['spin_unknown'] = spins.S2_headline.isna()
    spins['spin_mismatch'] = [bool(abs(s2 - study.systems[system].spin * (study.systems[system].spin + 1)) > 1e-3)
                              if pd.notna(s2) else False for s2, system in zip(spins.S2_headline, spins.system)]
    spins.to_csv(csv / 'spin.csv', index=False)
    subset = main_subset(study, spins)         # the rows of the benchmark figures (all rows when no [power] subset is declared)
    spin_fractions(subset if len(subset) else spins).to_csv(csv / 'spin_fractions.csv', index=False)
    # Theta counts belong to sampling records: one row per drawn sample, not per processing of it.
    sampling = [c for c in CELL if c not in KNOBS or KNOBS[c].stage != 'processing']
    theta = runs.drop_duplicates([*sampling, 'replicate', 'seed', 'sds_file', 'sample_jsonl'])
    theta[['condition', 'system', 'frame', 'replicate', 'seed', 'shots', 'senset', 'theta_source', *THETA_COLUMNS]
          ].to_csv(csv / 'theta_tiers.csv', index=False)
    # Processing time by rotation, for experiments that ran several rotations on the same samples.
    timed = runs[(runs.kind == 'pp') & runs.t_processing.notna()]
    several = timed.groupby('condition').pp_rot.nunique()
    timed = timed[timed.condition.isin(several[several > 1].index)]
    rotation = timed.groupby(['system', 'pp_rot', 'shots']).t_processing.agg(mean_s='mean', median_s='median', rows='size').reset_index()
    baseline = rotation[rotation.pp_rot == 'none'].set_index(['system', 'shots']).mean_s
    rotation['mean_vs_none'] = [m / baseline.get((s, n), np.nan) for m, s, n in zip(rotation.mean_s, rotation.system, rotation.shots)]
    rotation.to_csv(csv / 'runtime_by_rotation.csv', index=False)
    messages, flagged = [], []
    if len(normals):
        low = int(normals.paired_warning.ne('').sum())
        if low:
            messages.append(f'{low} cells lack enough replicates for p<0.05 even in an ideal exact paired Wilcoxon test. This is a prospective bound, not evidence of actual pairing.')
            flagged.append(messages[-1])
        rejected = int((normals.shapiro_log_q < .05).sum())
        messages.append(f'{rejected} cells reject log-normality after BH adjustment; non-rejection with small n is inconclusive.')
        flagged.append(messages[-1])
    messages.append(f'{int(spins.spin_unknown.sum())} reported energies have unknown spin; {int(spins.spin_mismatch.sum())} have a recorded spin mismatch.')
    messages.append('Runtime is per-cell subprocess wall time, not sweep makespan. End-to-end pp time includes the matched sampling invocation; unmatched samples remain missing. Shared cache warmup is not allocated across cells.')
    messages.append('Raw/log QQ panels pool values standardized separately within each complete experimental cell. They are descriptive displays; normality tests remain per cell and the pooled points are not treated as independent replicates.')
    (output / 'diagnostics.md').write_text('\n\n'.join(messages) + '\n')
    for message in flagged:
        warnings.warn(message, stacklevel=2)
    return normals, times


def main(argv: list[str] | None = None) -> None:
    from .layout import report_lock
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('study')
    parser.add_argument('--output-dir')
    args = parser.parse_args(argv)
    study = load_study(args.study)
    with report_lock(Path(args.output_dir or study.output_dir)):
        run(study, output_dir=args.output_dir)


if __name__ == '__main__':
    main()
