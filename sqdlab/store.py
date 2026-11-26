"""Reading what the analysis modules wrote into a study's output directory: ``csv/<name>.csv`` and the fairness manifest."""
from __future__ import annotations

import hashlib
import json
import os
import re
from pathlib import Path

import pandas as pd

MANIFEST = "fairness_manifest.json"
# the prefix report.prefix_files gives every csv file once a report is complete: <molecule>_<norb>o<nelec>e[_<sector kinds>sectors]_
FINISHED = re.compile(r"[a-z0-9]+_\d+o\d+e(_[a-z_]*sectors)?_")


def read(output: str | Path, name: str) -> pd.DataFrame:
    """``csv/<name>.csv`` of a report (while the report runs) or, in a finished report, ``csv/<prefix>_<name>.csv``; empty if it was not
    written. Two prefixed files of one name (e.g. copied in from a report named before a prefix change) are an error, never a guess."""
    folder = Path(output) / "csv"
    path = folder / f"{name}.csv"
    if not path.exists():
        finished = [p for p in folder.glob(f"*_{name}.csv") if FINISHED.fullmatch(p.name[:-len(name) - 4])]
        if len(finished) > 1:
            raise ValueError(f"{folder}: several prefixed {name}.csv files {sorted(p.name for p in finished)}; keep one")
        path = finished[0] if finished else path
    try:
        return pd.read_csv(path, dtype={"system": str}, low_memory=False)
    except (FileNotFoundError, pd.errors.EmptyDataError):
        return pd.DataFrame()


def manifest(output: str | Path) -> dict:
    path = Path(output) / MANIFEST
    return json.loads(path.read_text()) if path.exists() else {}


def headline_selection(output: str | Path) -> dict:
    """The declared headline's selection, as the benchmark recorded it."""
    return manifest(output).get("qsense_selection", {})


def read_rounds(output: str | Path, name: str) -> pd.DataFrame:
    """A round table (csv/round_metrics.csv, sector_shots, round_run_links, round_score_statistics, round_score_histogram: their rows carry the
    run id only) joined to its runs' settings and history file (csv/round_runs.csv); empty if either was not written. The runs of a fixed number
    of rounds only, which the round diagnostics compare by R: a run that ends by a threshold (``rounds_policy`` set) has its own figures
    (figures.rounds_decided_during_the_run, which reads the tables with :func:`read`)."""
    table, runs = read(output, name), read(output, 'round_runs')
    if table.empty or runs.empty or 'run' not in table:
        return table.iloc[0:0] if runs.empty else table
    if 'rounds_policy' in runs:
        runs = runs[runs['rounds_policy'].isna()]
        table = table[table['run'].isin(runs['run'])]
    return table.merge(runs, on='run', how='left', validate='many_to_one')


def file_hash(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()[:16]


def _cached(path: Path, compute) -> dict:
    """The JSON a computation wrote at ``path``, else compute it and keep it (written to a temporary file and renamed, so a report
    running at the same time never reads half a file)."""
    if path.exists():
        return json.loads(path.read_text())
    result = compute()
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f'.{path.name}.{os.getpid()}.tmp')
    temporary.write_text(json.dumps(result))
    os.replace(temporary, path)
    return result
