"""The diagnostics of the runs: log-normality per cell, runtimes, spin fractions and the load issues.

Writes ``csv/normality_qq_values.csv``, ``runtime_summary.csv``, ``spin_fractions.csv`` and ``diagnostics.md``.
"""
from __future__ import annotations
import argparse
from pathlib import Path
import warnings
import numpy as np
import pandas as pd
from .analysis import main_subset, prepare, replicate_values, separating_knobs
from .columns import CELL
from .config import Study, load_study
from .load import load_runs
from .references import attach_errors, study_references
from .stats import geometric_summary, lognormality, power_warning, bh_adjust
from .extension_points import ReportInputs, analysis_step

RUNTIME_METRICS = ('t_end_to_end', 't_processing', 't_sample_total', 't_sampling', 't_diag')
SPIN_CELL = ['system', 'condition', 'angles', 'scorer', 'rounds', 'shots']      # one heatmap cell: a scorer's replicates at one shot budget


def spin_fractions(spins: pd.DataFrame) -> pd.DataFrame:
    """Per ``SPIN_CELL`` and separating knob: replicates of known spin ``n``, those in the target spin ``n_target``, and the fraction.

    A replicate with any run in a wrong spin state counts as wrong."""
    known = spins[~spins.spin_unknown.astype(bool)]
    cell = [*SPIN_CELL, *separating_knobs(known, SPIN_CELL)]
    rows = []
    for key, group in known.groupby(cell, dropna=False, sort=False):
        wrong = group.groupby('replicate').spin_mismatch.any()
        rows.append({**dict(zip(cell, key)), 'n': len(wrong), 'n_target': int((~wrong).sum())})
    table = pd.DataFrame(rows, columns=[*cell, 'n', 'n_target'])
    table['fraction'] = table.n_target / table.n
    return table


def _cell_diagnostics(runs: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """(log-normality, runtime, standardized values for the Q-Q panels) of every cell of ``runs``, over its replicates."""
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
    return normals, times, pd.DataFrame(qq_values, columns=[*cols, 'scale', 'standardized_value'])


def _spins(study: Study, runs: pd.DataFrame) -> pd.DataFrame:
    """The spin columns of ``runs``, with whether each reported energy's spin is unknown or not the system's."""
    spin_cols = [*CELL, 'scorer', 'replicate', 'seed', 'E_before', 'E_after', 'S2_before', 'S2_after', 'S2_headline']
    spins = runs[spin_cols].copy()
    spins['spin_unknown'] = spins.S2_headline.isna()
    spins['spin_mismatch'] = [bool(abs(s2 - study.systems[system].spin * (study.systems[system].spin + 1)) > 1e-3)
                              if pd.notna(s2) else False for s2, system in zip(spins.S2_headline, spins.system)]
    return spins


def _messages(normals: pd.DataFrame, spins: pd.DataFrame, issues: pd.DataFrame | None) -> tuple[list[str], list[str]]:
    """(the paragraphs of diagnostics.md, those also raised as warnings)."""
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
    if issues is not None and len(issues):          # what the loader could not use; no csv file of its own
        messages.append('Load issues (scope, event, count): ' + '; '.join(f'{scope}: {event} ({count})' for scope, event, count
                                                                       in issues[['scope', 'event', 'count']].itertuples(index=False)) + '.')
    return messages, flagged


def run(study: Study, runs: pd.DataFrame | None = None, *, output_dir: str | Path | None = None, issues: pd.DataFrame | None = None
        ) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Write the diagnostics tables and ``diagnostics.md``; returns the normality and runtime tables."""
    output = Path(output_dir or study.output_dir)
    csv = output / 'csv'
    csv.mkdir(parents=True, exist_ok=True)
    if runs is None:
        runs, _, report = load_runs(study)
        runs = attach_errors(runs, study_references(study))
        issues = report.frame()
    runs = prepare(runs, study)
    normals, times, qq_values = _cell_diagnostics(runs)
    times.to_csv(csv / 'runtime_summary.csv', index=False)
    qq_values.to_csv(csv / 'normality_qq_values.csv', index=False)
    spins = _spins(study, runs)
    subset = main_subset(study, spins)         # the rows of the benchmark figures (all rows when no [power] subset is declared)
    spin_fractions(subset if len(subset) else spins).to_csv(csv / 'spin_fractions.csv', index=False)
    messages, flagged = _messages(normals, spins, issues)
    (output / 'diagnostics.md').write_text('\n\n'.join(messages) + '\n')
    for message in flagged:
        warnings.warn(message, stacklevel=2)
    return normals, times


@analysis_step(position=40)
def step_of_a_report(inputs: ReportInputs) -> None:
    """The diagnostics notes and tables of the runs."""
    run(inputs.study, inputs.runs, output_dir=inputs.output, issues=inputs.issues.frame())


def main(argv: list[str] | None = None) -> None:
    """``python -m sqdlab.diagnose <study> [--output-dir DIR]``."""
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
