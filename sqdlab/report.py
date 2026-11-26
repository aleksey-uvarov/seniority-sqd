"""Regenerate a study's whole report from its result files: raw tables, summaries, figures and tables.

    python -m sqdlab.report studies/n2.toml [--compile-tex] [--only figures_and_tables]

Everything the report wrote before is removed first (its directories and top-level files; the FCI/HCI caches and the
on-demand ``power/`` stay), so no output of an earlier declaration survives; a report that fails part way leaves the
outputs written so far. ``--only power`` runs the pilot power analysis instead; ``--only figures_and_tables`` draws the figures and tables
again from the csv files of the last complete report (:func:`redraw`). Every file name starts with the study's system,
``<molecule>_<orbitals>o<electrons>e`` (``plots.file_prefix``; owner, 2026-10-25), then ``fixedsectors`` or ``expandingsectors`` (both:
``fixed_and_expandingsectors``): a figure by the adaptive curves it draws, every other file by the declared headline (``plots.report_prefix``).
``README.md``, the fairness manifest and ``raw/`` (named by experiment) keep their names.
"""
from __future__ import annotations
import argparse
from collections.abc import Mapping
from pathlib import Path
import re
import shutil
import subprocess
from typing import Any
import pandas as pd
from .analysis import place_runs_that_end_by_a_threshold, prepare
from .config import Study, load_study
from .load import load_runs, load_ucj
from .references import study_references, attach_errors
from .layout import REPO_ROOT, display_path, report_lock
from .provenance import Provenance
from .store import MANIFEST, manifest as headline_manifest
from . import (ablate, baseline_states, benchmark, benchmark_curves, diagnose, dimension_comparison, figures, parity, plots, power, preparation_states, raw, round_states,
               rounds, rounds_decided_during_the_run, seniority, tables)

GENERATED = ('csv', 'figures', 'tables', 'raw')
NOTES = ('diagnostics.md', 'round_diagnostics.md', 'parity_report.md')      # the text reports the analysis modules write; prefixed by prefix_files
GENERATED_FILES = ('README.md', MANIFEST, *NOTES)
UNROTATED = 'unrotated'     # the ``--energy before`` view of a study, inside the study's output directory (not a GENERATED name, so the main report leaves it alone)
CSV_LINE = '- `csv/`: the summaries every figure and table is drawn from ('      # the README's list of the csv files (finalize; read back by why_not_redrawn)


def report_dir(study: Study, energy: str = 'after', output_dir: str | Path | None = None) -> Path:
    """Where a report is written: ``output_dir`` if given, else the study's output directory, or its ``unrotated/`` folder for ``energy = 'before'``."""
    if output_dir:
        return Path(output_dir)
    return study.output_dir / UNROTATED if energy == 'before' else study.output_dir


def run(study: Study, *, output_dir: str | Path | None = None, force: bool = False, dry_run: bool = False, compile_tex: bool = False,
        only: str | None = None, energy: str = 'after') -> pd.DataFrame | None:
    with report_lock(report_dir(study, energy, output_dir)):
        return _run(study, output_dir=output_dir, force=force, dry_run=dry_run, compile_tex=compile_tex, only=only, energy=energy)


def _run(study: Study, *, output_dir: str | Path | None, force: bool, dry_run: bool, compile_tex: bool, only: str | None,
         energy: str) -> pd.DataFrame | None:
    if force:
        benchmark.regenerate_ucj(study, dry_run=dry_run)
        if dry_run:
            return
    output = report_dir(study, energy, output_dir)
    runs, samples, issues = load_runs(study)
    # a run that ends by a threshold has no N: every module reads it at its cell's median shots used (analysis.prepare)
    runs, samples = place_runs_that_end_by_a_threshold(runs), place_runs_that_end_by_a_threshold(samples)
    refs = study_references(study)
    runs = attach_errors(runs, refs, energy)
    if only == 'power':
        power.run(study, runs, output_dir=output)
        return runs
    if only == 'figures_and_tables':
        redraw(study, output, runs, samples, refs, issues, compile_tex=compile_tex, energy=energy)
        return runs
    ucj = attach_errors(load_ucj(study, issues), refs)
    for name in GENERATED:
        shutil.rmtree(output / name, ignore_errors=True)
    for path in [*(output / name for name in GENERATED_FILES), *(p for name in NOTES for p in output.glob(f'*_{name}'))]:
        path.unlink(missing_ok=True)
    (output / 'csv').mkdir(parents=True, exist_ok=True)
    raw.write(runs, samples, ucj, output)
    if runs.empty:
        note = [f'# {study.label}: analysis report', 'No diagonalized results have been produced yet for this study.',
                *[f'- `{scope}`: {event} ({count})' for scope, event, count in issues.frame()[['scope', 'event', 'count']].itertuples(index=False)]]
        (output / 'README.md').write_text('\n\n'.join(note) + '\n')
        prefix_files(output, plots.file_prefix(study))
        return runs
    benchmark.run(study, runs=runs, refs=refs, output_dir=output, energy=energy)
    prefix = plots.report_prefix(study, prepare(runs, study), output)      # the headline's sector kinds: known once the benchmark has recorded it
    parity.run(study, output_dir=output)
    ablate.run(study, runs, output_dir=output)
    diagnose.run(study, runs, output_dir=output, issues=issues.frame())
    rounds.run(study, runs, samples=samples, output_dir=output, prefix=prefix)
    round_states.run(study, runs, samples=samples, output_dir=output)
    baseline_states.run(study, output_dir=output)
    preparation_states.run(study, runs, samples=samples, output_dir=output)
    seniority.run(study, refs, output_dir=output)
    dimension_comparison.run(study, output)
    # the decisions of the runs whose rounds and shots are decided during the run (the benchmark's headline curve and HCI are their references)
    rounds_decided_during_the_run.run(study, runs, output_dir=output)
    provenance = Provenance.build(study, refs, runs, issues)
    figures_made = figures.run(study, runs, output_dir=output, provenance=provenance, prefix=prefix)
    tables_made = tables.run(study, runs, output_dir=output, provenance=provenance, prefix=prefix)
    prefix_files(output, prefix)
    finalize(study, output, prefix, len(runs), len(samples), figures_made, tables_made, compile_tex=compile_tex, energy=energy)
    return runs


def redraw(study: Study, output: Path, runs: pd.DataFrame, samples: pd.DataFrame, refs: Mapping, issues: Any, *, compile_tex: bool,
           energy: str) -> None:
    """``--only figures_and_tables`` (owner, 2026-11-24: a figure change should not wait minutes for the whole report): the figures and the
    tables drawn again, and the README written again, from the csv files of the last complete report, which are read, not recomputed. Refused
    when those files are missing or older than a run record (:func:`why_not_redrawn`). The analysis settings and code are those of that
    report: after a change to what a csv file holds, run the full report."""
    # the tables of baseline runs the benchmark curves are read from (sqdlab.benchmark_curves; none unless declared) are inputs too
    baseline_tables = [REPO_ROOT / source for source in benchmark_curves.declared(study).values() if source != benchmark_curves.FROM_THE_REPORT]
    why = why_not_redrawn(output, runs, samples, inputs=[path for path in baseline_tables if path.exists()])
    if why:
        raise RuntimeError(f'--only figures_and_tables refused: {why}')
    for name in ('figures', 'tables'):
        shutil.rmtree(output / name, ignore_errors=True)
    prefix = plots.report_prefix(study, prepare(runs, study), output)
    provenance = Provenance.build(study, refs, runs, issues)
    figures_made = figures.run(study, runs, output_dir=output, provenance=provenance, prefix=prefix)
    tables_made = tables.run(study, runs, output_dir=output, provenance=provenance, prefix=prefix)
    finalize(study, output, prefix, len(runs), len(samples), figures_made, tables_made, compile_tex=compile_tex, energy=energy)


def why_not_redrawn(output: Path, runs: pd.DataFrame, samples: pd.DataFrame, inputs: list[Path] = ()) -> str | None:
    """Why the figures and tables of ``output`` cannot be drawn from its csv files (:func:`redraw`): no complete report (its README, written
    last, lists the csv files: :data:`CSV_LINE`), a listed file missing, or one older than the newest run record the report reads (the
    JSONL files of the runs and samples) or than another input file it read (``inputs``: a declared table of baseline runs); None when
    they can."""
    readme = output / 'README.md'
    line = next((p for p in readme.read_text().split('\n\n') if p.startswith(CSV_LINE)), '') if readme.exists() else ''
    names = re.findall(r'`([^`]+\.csv)`', line)
    if not names:
        return f'{output} holds no complete report (a README.md that lists its csv files); run the full report'
    missing = [name for name in names if not (output / 'csv' / name).exists()]
    if missing:
        return f'{output / "csv"} lacks {", ".join(missing)}; run the full report'
    records = {REPO_ROOT / path for frame in (runs, samples) for column in ('jsonl', 'sample_jsonl') if column in frame
               for path in frame[column].dropna().unique()} | {Path(path) for path in inputs}
    newest = max(records, key=lambda path: path.stat().st_mtime, default=None)
    oldest = min((output / 'csv' / name for name in names), key=lambda path: path.stat().st_mtime)
    if newest is not None and oldest.stat().st_mtime < newest.stat().st_mtime:
        return f'{oldest} is older than the run record {display_path(newest)}; run the full report'
    return None


def prefix_files(output: Path, prefix: str) -> None:
    """``csv/<name>.csv`` and the text reports (:data:`NOTES`) renamed ``<prefix>_<name>``, once every analysis module has read them back
    (figures and tables are named so when written)."""
    for path in [*(output / 'csv').glob('*.csv'), *(output / name for name in NOTES)]:
        if path.exists() and not path.name.startswith(f'{prefix}_'):
            path.rename(path.with_name(f'{prefix}_{path.name}'))


def finalize(study: Study, output: Path, prefix: str, n_runs: int, n_samples: int, figures_made: pd.DataFrame, tables_made: Mapping[str, list[str]],
             *, compile_tex: bool = False, energy: str = 'after') -> None:
    """The README index, and the compiled ``tables/<prefix>_all_tables.pdf`` and ``figures/<prefix>_all_figures.pdf`` when asked."""
    output = Path(output)
    documents = {'tables': tables.all_tables_name(prefix), 'figures': figures.all_figures_name(prefix)}
    manifest = headline_manifest(output)
    figure_lines = [f'- [{figure}](figures/{figure}.pdf) ([png](figures/{figure}.png), [tex](figures/{figure}.tex)): {description}'
                    for figure, description in zip(figures_made.figure, figures_made.description)]
    tables_written = sorted(name for names in tables_made.values() for name in names)
    lines = [f'# {study.label}: analysis report', f'Configuration: `{study.source.name}`.',
             study.sections.get('benchmark', {}).get('label', ''),
             'QSENSE energy: BEFORE any post-sampling rotation, for every run.' if energy == 'before' else '',
             'UCJ-SQD energy: ' + ('after its post-sampling rotation.' if manifest.get('ucj_energy_reported') == 'after' else 'before any post-sampling rotation.'),
             f'Loaded {n_runs} diagonalized rows and {n_samples} sample-only rows. Analysis uses shots >= {study.min_shots} for runs given a total N (a run that ends by a threshold is kept whatever it used).',
             'These commands analyse existing results; UCJ reruns require `-f`. HCI calculations run only when a grid is declared.',
             '## Benchmark qualifications', *['- ' + w for w in manifest['warnings']],
             f'## Figures ({len(figure_lines)})', *figure_lines,
             f'## Tables ({len(tables_written)})', f'[all tables: source](tables/{documents["tables"]}.tex) / [compiled](tables/{documents["tables"]}.pdf)',
             *[f'- [{name}](tables/{name}.tex)' for name in tables_written],
             '## Data', '- `raw/<experiment>.csv`: every row the loader read from that experiment, before any filtering.',
             CSV_LINE + ', '.join(f'`{p.name}`' for p in sorted((output / 'csv').glob('*.csv'))) + ').']
    (output / 'README.md').write_text('\n\n'.join(lines) + '\n')
    if compile_tex:
        latex = shutil.which('pdflatex')
        tectonic = shutil.which('tectonic')
        if not latex and not tectonic:
            raise RuntimeError('pdflatex or tectonic is required for --compile-tex')
        for folder, name in documents.items():
            document = f'{name}.tex'
            command = ([latex, '-interaction=nonstopmode', '-halt-on-error', document] if latex
                       else [tectonic, '--keep-logs', document])     # tectonic fetches missing TeX packages
            subprocess.run(command, cwd=output / folder, check=True)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('study')
    parser.add_argument('-f', '--force', action='store_true', help='Regenerate UCJ baseline calculations')
    parser.add_argument('--dry-run', action='store_true')
    parser.add_argument('--output-dir')
    parser.add_argument('--compile-tex', action='store_true')
    parser.add_argument('--energy', choices=['after', 'before'], default='after',
                        help='QSENSE energy: after the rotation where one ran (default), or before: the unrotated energy every rotated run also records. '
                             'UCJ-SQD is unrotated unless [benchmark.ucj] rotated = true. Without --output-dir the report goes to <output_dir>/unrotated')
    parser.add_argument('--only', choices=['power', 'figures_and_tables'],
                        help='Run one part instead of the whole report. power: the pilot power analysis, which is slow. figures_and_tables: '
                             'the figures, tables and README drawn again from the csv files of the last complete report, which are not '
                             'recomputed (refused when they are missing or older than a run record; a change to what a csv file holds '
                             'needs the full report)')
    args = parser.parse_args(argv)
    if args.dry_run and not args.force:
        parser.error('--dry-run is for -f regeneration')
    run(load_study(args.study), output_dir=args.output_dir, force=args.force, dry_run=args.dry_run,
        compile_tex=args.compile_tex, only=args.only, energy=args.energy)


if __name__ == '__main__':
    main()
