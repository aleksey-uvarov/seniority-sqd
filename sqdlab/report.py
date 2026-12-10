"""Regenerate a study's whole report from its result files: raw tables, summaries, figures and tables.

    python -m sqdlab.report studies/n2.toml [--compile-tex] [--only figures_and_tables [--families <family,...>]]

The outputs of an earlier report are removed first, the FCI and HCI caches and ``power/`` aside. File names start with the system and
the sector kinds, ``<molecule>_<orbitals>o<electrons>e_fixedsectors`` (``plots.report_prefix``); ``README.md``, the manifest and ``raw/`` do not.
"""
from __future__ import annotations
import argparse
from collections.abc import Mapping, Sequence
from pathlib import Path
import re
import shutil
import subprocess
import pandas as pd
from .analysis import place_runs_that_end_by_a_threshold, prepare
from .config import Study, load_study
from .load import LoadReport, load_runs, load_ucj
from .references import SystemReference, study_references, attach_errors
from .layout import REPO_ROOT, display_path, report_lock
from .provenance import Provenance
from . import spin_tags
from .store import MANIFEST, manifest as headline_manifest
from .extension_points import ReportInputs, analysis_steps
from . import benchmark, benchmark_curves, figures, plots, power, raw, tables

GENERATED = ('csv', 'figures', 'tables', 'raw')
NOTES = ('diagnostics.md', 'round_diagnostics.md', 'parity_report.md')      # the text reports the analysis modules write; prefixed by prefix_files
GENERATED_FILES = ('README.md', MANIFEST, *NOTES)
FIGURE_SUFFIXES = ('.png', '.pdf', '.tex')      # the files of one figure
UNROTATED = 'unrotated'     # the folder of the ``--energy before`` report inside the study's; not GENERATED, so the main report keeps it
CSV_LINE = '- `csv/`: the summaries every figure and table is drawn from ('      # the README's list of the csv files (finalize; read back by why_not_redrawn)


def report_dir(study: Study, energy: str = 'after', output_dir: str | Path | None = None) -> Path:
    """``output_dir`` if given, else the study's output directory, or its ``unrotated/`` folder for ``energy = 'before'``."""
    if output_dir:
        return Path(output_dir)
    return study.output_dir / UNROTATED if energy == 'before' else study.output_dir


def run(study: Study, *, output_dir: str | Path | None = None, force: bool = False, dry_run: bool = False, compile_tex: bool = False,
        only: str | None = None, energy: str = 'after', families: Sequence[str] = ()) -> pd.DataFrame | None:
    """Write the study's report under the report lock; returns the runs table, or None after a dry run.
    ``families``: with ``only = 'figures_and_tables'``, redraw only these figure families (:func:`redraw_families`)."""
    if families and only != 'figures_and_tables':
        raise ValueError("families: only with only = 'figures_and_tables'")
    with report_lock(report_dir(study, energy, output_dir)):
        return _run(study, output_dir=output_dir, force=force, dry_run=dry_run, compile_tex=compile_tex, only=only, energy=energy, families=families)


def _run(study: Study, *, output_dir: str | Path | None, force: bool, dry_run: bool, compile_tex: bool, only: str | None,
         energy: str, families: Sequence[str] = ()) -> pd.DataFrame | None:
    """Load the runs, attach the references, run the registered analysis steps, then draw the figures, tables and README."""
    if force:
        benchmark.regenerate_ucj(study, dry_run=dry_run)
        if dry_run:
            return
    output = report_dir(study, energy, output_dir)
    runs, samples, issues = load_runs(study)
    # a run that ends by a threshold has no N: every module places it at its cell's mean shots used
    runs, samples = place_runs_that_end_by_a_threshold(runs), place_runs_that_end_by_a_threshold(samples)
    refs = study_references(study)
    runs = attach_errors(runs, refs, energy)
    if only == 'power':
        power.run(study, runs, output_dir=output)
        return runs
    if only == 'figures_and_tables':
        redraw(study, output, runs, samples, refs, issues, compile_tex=compile_tex, energy=energy, families=families)
        return runs
    ucj = attach_errors(load_ucj(study, issues), refs)
    _remove_earlier_outputs(output)
    (output / 'csv').mkdir(parents=True, exist_ok=True)
    raw.write(runs, samples, ucj, output)
    if runs.empty:
        note = [f'# {study.label}: analysis report', 'No diagonalized results have been produced yet for this study.',
                *[f'- `{scope}`: {event} ({count})' for scope, event, count in issues.frame()[['scope', 'event', 'count']].itertuples(index=False)]]
        (output / 'README.md').write_text('\n\n'.join(note) + '\n')
        prefix_files(output, plots.file_prefix(study))
        return runs
    def file_prefix() -> str:       # the headline's sector kinds: known once the benchmark step has recorded them
        return plots.report_prefix(study, prepare(runs, study), output)
    inputs = ReportInputs(study, runs, samples, refs, issues, output, energy, file_prefix)
    for step in analysis_steps():
        step(inputs)
    prefix = file_prefix()
    figures_made, tables_made = _figures_and_tables(study, output, runs, refs, issues, prefix)
    prefix_files(output, prefix)
    finalize(study, output, prefix, len(runs), len(samples), figures_made, tables_made, compile_tex=compile_tex, energy=energy)
    return runs


def _remove_earlier_outputs(output: Path) -> None:
    """Remove what an earlier report wrote into ``output``: its folders, its top-level files and its prefixed notes."""
    for name in GENERATED:
        shutil.rmtree(output / name, ignore_errors=True)
    for path in [*(output / name for name in GENERATED_FILES), *(p for name in NOTES for p in output.glob(f'*_{name}'))]:
        path.unlink(missing_ok=True)


def _figures_and_tables(study: Study, output: Path, runs: pd.DataFrame, refs: Mapping[str, SystemReference], issues: LoadReport,
                        prefix: str) -> tuple[pd.DataFrame, dict[str, list[str]]]:
    """(figures made, tables made) of the report in ``output``, every file named with ``prefix``."""
    provenance = Provenance.build(study, refs, runs, issues)
    spin_tags.configure(study, output)
    figures_made = figures.run(study, runs, output_dir=output, provenance=provenance, prefix=prefix)
    tables_made = tables.run(study, runs, output_dir=output, provenance=provenance, prefix=prefix)
    return figures_made, tables_made


def redraw(study: Study, output: Path, runs: pd.DataFrame, samples: pd.DataFrame, refs: Mapping[str, SystemReference], issues: LoadReport, *,
           compile_tex: bool, energy: str, families: Sequence[str] = ()) -> None:
    """Draw the figures, tables and README again from the csv files of the last complete report; refused when they are missing or stale.
    ``families``: only these figure families (:func:`redraw_families`)."""
    # the declared tables of baseline runs that the benchmark curves read are inputs too
    baseline_tables = [REPO_ROOT / source for source in benchmark_curves.declared(study).values() if source != benchmark_curves.FROM_THE_REPORT]
    why = why_not_redrawn(output, runs, samples, inputs=[path for path in baseline_tables if path.exists()])
    if why:
        raise RuntimeError(f'--only figures_and_tables refused: {why}')
    if families:
        redraw_families(study, output, runs, refs, issues, families)
        return
    for name in ('figures', 'tables'):
        shutil.rmtree(output / name, ignore_errors=True)
    prefix = plots.report_prefix(study, prepare(runs, study), output)
    figures_made, tables_made = _figures_and_tables(study, output, runs, refs, issues, prefix)
    finalize(study, output, prefix, len(runs), len(samples), figures_made, tables_made, compile_tex=compile_tex, energy=energy)


def redraw_families(study: Study, output: Path, runs: pd.DataFrame, refs: Mapping[str, SystemReference], issues: LoadReport,
                    families: Sequence[str]) -> list[Path]:
    """Draw the named figure families again into ``output``; every other figure, the tables, README and ``all_figures.tex`` stay.
    A figure whose files sit elsewhere under ``figures/`` (moved into ``didnt_make_the_final_cut/``) is written there. Returns the files written."""
    figures.chosen_families(families)       # an unknown name fails before anything is drawn
    placed = figure_files_by_name(output / 'figures')
    provenance = Provenance.build(study, refs, runs, issues)
    spin_tags.configure(study, output)
    prefix = plots.report_prefix(study, prepare(runs, study), output)
    made = figures.run(study, runs, output_dir=output, provenance=provenance, prefix=prefix, families=families)
    written = moved_where_they_sat(output / 'figures', list(made.figure), placed)
    print('\n'.join(display_path(path) for path in written))
    return written


def figure_files_by_name(folder: Path) -> dict[str, list[Path]]:
    """Every figure file under ``folder`` (png, pdf, tex), by its file name."""
    placed: dict[str, list[Path]] = {}
    for path in folder.rglob('*'):
        if path.suffix in FIGURE_SUFFIXES:
            placed.setdefault(path.name, []).append(path)
    return placed


def moved_where_they_sat(folder: Path, names: Sequence[str], placed: Mapping[str, list[Path]]) -> list[Path]:
    """The files of the figures ``names`` just drawn under ``folder``, each moved to where a file of its name sat (``placed``) when not there."""
    written = []
    for name in names:
        for suffix in FIGURE_SUFFIXES:
            drawn = folder / (name + suffix)
            earlier = placed.get(drawn.name, [])
            if drawn.exists() and earlier and drawn not in earlier:      # moved by hand (didnt_make_the_final_cut/): written where it sits
                drawn = drawn.replace(earlier[0])
            written.append(drawn)
    return written


def why_not_redrawn(output: Path, runs: pd.DataFrame, samples: pd.DataFrame, inputs: Sequence[Path] = ()) -> str | None:
    """Why ``output`` cannot be redrawn: no complete report, or a listed csv file missing or older than a run record or ``inputs``; else None."""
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
    """Rename ``csv/<name>.csv`` and the text reports to ``<prefix>_<name>``, once every step has read them back."""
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
    """The command line of the module docstring."""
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
    parser.add_argument('--families', type=lambda text: tuple(text.split(',')), default=(),
                        help='With --only figures_and_tables: redraw only these figure families (comma-separated function names, an unknown one '
                             'lists them all), in place; the other figures, the tables, README and all_figures.tex stay, and a figure moved into '
                             'didnt_make_the_final_cut/ is written there')
    args = parser.parse_args(argv)
    if args.families and args.only != 'figures_and_tables':
        parser.error('--families is for --only figures_and_tables')
    if args.dry_run and not args.force:
        parser.error('--dry-run is for -f regeneration')
    run(load_study(args.study), output_dir=args.output_dir, force=args.force, dry_run=args.dry_run,
        compile_tex=args.compile_tex, only=args.only, energy=args.energy, families=args.families)


if __name__ == '__main__':
    main()
