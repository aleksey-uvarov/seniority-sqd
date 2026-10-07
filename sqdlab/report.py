"""Regenerate a study's whole report from its result files: raw tables, summaries, figures and tables.

    python -m sqdlab.report studies/n2.toml [--compile-tex]

Everything the report wrote before is removed first (its directories and top-level files; the FCI/HCI caches and the
on-demand ``power/`` stay), so no output of an earlier declaration survives; a report that fails part way leaves the
outputs written so far. ``--only power`` runs the pilot power analysis instead.
"""
from __future__ import annotations
import argparse
from collections.abc import Mapping
from pathlib import Path
import shutil
import subprocess
import pandas as pd
from .config import Study, load_study
from .load import load_runs, load_ucj
from .references import study_references, attach_errors
from .layout import report_lock
from .provenance import Provenance
from .store import MANIFEST, manifest as headline_manifest
from . import ablate, benchmark, diagnose, dimension_comparison, figures, parity, power, raw, rounds, seniority, tables

GENERATED = ('csv', 'figures', 'tables', 'raw')
GENERATED_FILES = ('README.md', MANIFEST, 'diagnostics.md', 'round_diagnostics.md', 'parity_report.md')
UNROTATED = 'unrotated'     # the ``--energy before`` view of a study, inside the study's output directory (not a GENERATED name, so the main report leaves it alone)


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
    refs = study_references(study)
    runs = attach_errors(runs, refs, energy)
    if only == 'power':
        power.run(study, runs, output_dir=output)
        return runs
    ucj = attach_errors(load_ucj(study, issues), refs)
    for name in GENERATED:
        shutil.rmtree(output / name, ignore_errors=True)
    for name in GENERATED_FILES:
        (output / name).unlink(missing_ok=True)
    (output / 'csv').mkdir(parents=True, exist_ok=True)
    issues.frame().to_csv(output / 'csv' / 'load_issues.csv', index=False)
    raw.write(runs, samples, ucj, output)
    if runs.empty:
        note = [f'# {study.label}: analysis report', 'No diagonalized results have been produced yet for this study.',
                *[f'- `{scope}`: {event} ({count})' for scope, event, count in issues.frame()[['scope', 'event', 'count']].itertuples(index=False)]]
        (output / 'README.md').write_text('\n\n'.join(note) + '\n')
        return runs
    benchmark.run(study, runs=runs, refs=refs, output_dir=output, energy=energy)
    parity.run(study, output_dir=output)
    ablate.run(study, runs, output_dir=output)
    diagnose.run(study, runs, output_dir=output)
    rounds.run(study, runs, samples=samples, output_dir=output)
    seniority.run(study, refs, output_dir=output)
    dimension_comparison.run(study, output)
    provenance = Provenance.build(study, refs, runs, issues)
    figures_made = figures.run(study, runs, output_dir=output, provenance=provenance)
    tables_made = tables.run(study, runs, output_dir=output, provenance=provenance)
    finalize(study, output, len(runs), len(samples), figures_made, tables_made, compile_tex=compile_tex, energy=energy)
    return runs


def finalize(study: Study, output: Path, n_runs: int, n_samples: int, figures_made: pd.DataFrame, tables_made: Mapping[str, list[str]], *,
             compile_tex: bool = False, energy: str = 'after') -> None:
    """The README index, and the compiled ``tables/all_tables.pdf`` and ``figures/all_figures.pdf`` when asked."""
    output = Path(output)
    manifest = headline_manifest(output)
    figure_lines = [f'- [{figure}](figures/{figure}.pdf) ([png](figures/{figure}.png), [tex](figures/{figure}.tex)): {description}'
                    for figure, description in zip(figures_made.figure, figures_made.description)]
    tables_written = sorted(name for names in tables_made.values() for name in names)
    lines = [f'# {study.label}: analysis report', f'Configuration: `{study.source.name}`.',
             study.sections.get('benchmark', {}).get('label', ''),
             'QSENSE energy: BEFORE any post-sampling rotation, for every run.' if energy == 'before' else '',
             'UCJ-SQD energy: ' + ('after its post-sampling rotation.' if manifest.get('ucj_energy_reported') == 'after' else 'before any post-sampling rotation.'),
             f'Loaded {n_runs} diagonalized rows and {n_samples} sample-only rows. Analysis uses shots >= {study.min_shots}.',
             'These commands analyse existing results; UCJ reruns require `-f`. HCI calculations run only when a grid is declared.',
             '## Benchmark qualifications', *['- ' + w for w in manifest['warnings']],
             f'## Figures ({len(figure_lines)})', *figure_lines,
             f'## Tables ({len(tables_written)})', '[all tables: source](tables/all_tables.tex) / [compiled](tables/all_tables.pdf)',
             *[f'- [{name}](tables/{name}.tex)' for name in tables_written],
             '## Data', '- `raw/<experiment>.csv`: every row the loader read from that experiment, before any filtering.',
             '- `csv/`: the summaries every figure and table is drawn from ('
             + ', '.join(f'`{p.name}`' for p in sorted((output / 'csv').glob('*.csv'))) + ').']
    (output / 'README.md').write_text('\n\n'.join(lines) + '\n')
    if compile_tex:
        latex = shutil.which('pdflatex')
        tectonic = shutil.which('tectonic')
        if not latex and not tectonic:
            raise RuntimeError('pdflatex or tectonic is required for --compile-tex')
        for folder, document in (('tables', 'all_tables.tex'), ('figures', 'all_figures.tex')):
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
    parser.add_argument('--only', choices=['power'], help='Run one analysis instead of the whole report (power: the pilot power analysis, which is slow)')
    args = parser.parse_args(argv)
    if args.dry_run and not args.force:
        parser.error('--dry-run is for -f regeneration')
    run(load_study(args.study), output_dir=args.output_dir, force=args.force, dry_run=args.dry_run,
        compile_tex=args.compile_tex, only=args.only, energy=args.energy)


if __name__ == '__main__':
    main()
