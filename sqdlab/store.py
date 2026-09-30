"""Reading what the analysis modules wrote into a study's output directory: ``csv/<name>.csv`` and the fairness manifest."""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

MANIFEST = "fairness_manifest.json"


def read(output: str | Path, name: str) -> pd.DataFrame:
    """``csv/<name>.csv`` of a report, empty if it was not written."""
    try:
        return pd.read_csv(Path(output) / "csv" / f"{name}.csv", dtype={"system": str}, low_memory=False)
    except (FileNotFoundError, pd.errors.EmptyDataError):
        return pd.DataFrame()


def manifest(output: str | Path) -> dict:
    path = Path(output) / MANIFEST
    return json.loads(path.read_text()) if path.exists() else {}


def headline_selection(output: str | Path) -> dict:
    """The declared headline's selection, as the benchmark recorded it."""
    return manifest(output).get("qsense_selection", {})
