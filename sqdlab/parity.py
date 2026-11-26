"""Numerical parity of the regenerated per-cell summaries with the notebooks' summary CSVs.

Each ``[[parity]]`` names a notebook CSV, the selection of ``csv/cells.csv`` it corresponds to, and how their key
columns map. Rows are joined on the keys (missing matches missing); the geometric mean and the mean dimension are
compared relatively, the replicate count exactly. Writes ``parity_report.md`` and ``csv/parity_<name>.csv``.
A deviation is listed with the declared ``note``, or as unexplained.
"""
from __future__ import annotations
from pathlib import Path
from typing import Any
import pandas as pd
from .analysis import select
from .config import Study
from .layout import REPO_ROOT
from .extension_points import ReportInputs, analysis_step

TOLERANCE = 1e-10
DEFAULT_VALUES = {'geom_mean': 'geom_mean', 'n': 'n', 'mean_sds': 'mean_dim'}


def _key(value: Any) -> str:
    """A join key: numbers compare as numbers (1.1 = "1.10"), missing as missing."""
    if pd.isna(value):
        return 'missing'
    try:
        return f'{float(value):.6g}'
    except (TypeError, ValueError):
        return str(value)


def compare(cells: pd.DataFrame, spec: dict) -> pd.DataFrame:
    """The notebook rows joined to ours, with the relative difference of every compared value."""
    theirs = pd.read_csv(REPO_ROOT / spec['notebook'])
    ours = select(cells, spec.get('filter', {}))
    keys, values = spec['keys'], spec.get('values', DEFAULT_VALUES)
    for column, mapping in spec.get('recode', {}).items():
        theirs[column] = theirs[column].replace(mapping)
    joined_on = ['_' + k for k in keys]
    for notebook_column, column in keys.items():
        theirs['_' + notebook_column] = theirs[notebook_column].map(_key)
        ours['_' + notebook_column] = ours[column].map(_key)
    theirs = theirs.rename(columns={nb: f'{col}_notebook' for nb, col in values.items()})
    ours = ours.rename(columns={col: f'{col}_ours' for col in values.values()})
    ours_columns = [*joined_on, *[f'{col}_ours' for col in values.values()]]
    if ours.duplicated(joined_on).any():
        raise ValueError(f"parity {spec['name']!r}: several regenerated cells share the join keys {list(keys)}; narrow its filter or add keys")
    joined = theirs.merge(ours[ours_columns], on=joined_on, how='left', indicator=True)
    out = joined[list(keys)].copy()
    out['matched'] = joined['_merge'] == 'both'
    for column in values.values():
        a, b = joined[f'{column}_notebook'], joined[f'{column}_ours']
        out[f'{column}_notebook'], out[f'{column}_ours'] = a, b
        out[f'{column}_abs_diff'] = (a - b).abs()
        out[f'{column}_rel_diff'] = out[f'{column}_abs_diff'] / a.abs().where(a != 0)
    return out


def differing(matched: pd.DataFrame) -> pd.DataFrame:
    """The matched rows whose geometric mean or mean dimension is not within the tolerance (relative; a missing value never agrees)."""
    off = ~(matched.geom_mean_abs_diff <= TOLERANCE * matched.geom_mean_notebook.abs())
    if 'mean_dim_abs_diff' in matched:
        off |= ~(matched.mean_dim_abs_diff <= TOLERANCE * matched.mean_dim_notebook.abs())
    return matched[off]


def reaches_parity(table: pd.DataFrame) -> bool:
    matched = table[table.matched]
    return len(table) == len(matched) and differing(matched).empty and bool((matched.n_notebook == matched.n_ours).all())


def summarize(name: str, table: pd.DataFrame, spec: dict) -> list[str]:
    """The comparison in words. Rows that differ are split into those with another replicate count (a different
    replicate rule) and those with the same count (a numerical difference, quantified by its absolute size)."""
    matched = table[table.matched]
    lines = [f'## {name}', '', f'`{spec["notebook"]}`; selection `{spec.get("filter", {})}`; keys `{spec["keys"]}`.', '',
             f'{len(table)} notebook rows, {len(matched)} matched, {len(table) - len(matched)} without a counterpart.']
    same_count = matched[matched.n_notebook == matched.n_ours] if 'n_notebook' in matched else matched
    differ = differing(matched)
    lines += [f'- geometric mean and mean dimension: {len(matched) - len(differ)} rows agree to {TOLERANCE:g} relative; '
              f'{len(differ)} differ, of which {int((differ.n_notebook != differ.n_ours).sum())} have another replicate count.',
              f'- rows with the same replicate count: largest relative difference {same_count.geom_mean_rel_diff.max():.3g}, '
              f'largest absolute difference {same_count.geom_mean_abs_diff.max():.3g} Ha.']
    if 'mean_dim_rel_diff' in matched:
        lines.append(f'- mean dimension: largest relative difference among rows with the same count '
                     f'{same_count.mean_dim_rel_diff.max():.3g}.')
    ok = reaches_parity(table)
    lines += ['', f'**Parity to {TOLERANCE:g}: {"yes" if ok else "no"}.**' + ('' if ok else f' {spec.get("note", "Unexplained.")}'), '']
    return lines


def run(study: Study, output_dir: str | Path | None = None) -> int:
    """Compare every declared notebook summary; returns the number of declarations that do not reach parity."""
    specs = study.sections.get('parity', [])
    output = Path(output_dir or study.output_dir)
    report = output / 'parity_report.md'
    if not specs:
        report.unlink(missing_ok=True)
        return 0
    cells = pd.read_csv(output / 'csv' / 'cells.csv', dtype={'system': str}, low_memory=False)
    lines = [f'# Parity with the notebook summaries: {study.label}', '']
    failures = 0
    for spec in specs:
        table = compare(cells, spec)
        table.to_csv(output / 'csv' / f'parity_{spec["name"]}.csv', index=False)
        failures += not reaches_parity(table)
        lines += summarize(spec['name'], table, spec)
    report.write_text('\n'.join(lines) + '\n')
    return failures


@analysis_step(position=20)
def step_of_a_report(inputs: ReportInputs) -> None:
    """The parity of the declared notebook summaries."""
    run(inputs.study, output_dir=inputs.output)
