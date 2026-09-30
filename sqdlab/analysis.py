"""Preparation and aggregation shared by every report module.

``attach_errors`` (references.py) gives each row its error ``err``; :func:`prepare` adds what the
analyses read next (scorer, reported spin, end-to-end runtime); :func:`summarize` aggregates cells
over independent replicates with the geometric mean and its multiplicative standard error.
"""
from __future__ import annotations

import itertools
from collections.abc import Iterable, Mapping
from typing import Any

import numpy as np
import pandas as pd

from .columns import CELL, KNOB_COLUMNS
from .config import Study
from .registry import KNOBS
from .stats import geometric_summary


def add_scorer(frame: pd.DataFrame) -> pd.DataFrame:
    """``scorer``: the method, with ``_noamp`` appended for exact PT without amplitude access."""
    out = frame.copy()
    out["scorer"] = out["method"].where(out["amp_access"] != False, out["method"] + "_noamp")  # noqa: E712
    return out


def prepare(frame: pd.DataFrame, study: Study) -> pd.DataFrame:
    """Rows at or above the study's minimum shot budget, with the derived columns of the analyses.

    ``S2_headline`` is <S^2> of the reported energy (after the rotation when there is one).
    ``t_end_to_end`` is a processing call's wall time plus its matched sampling call's; the
    processing time alone is ``t_processing``."""
    out = frame[frame["shots"] >= study.min_shots].copy()
    if "method" in out:
        out = add_scorer(out)
    out["S2_headline"] = out["S2_before"].where(out["pp_rot"] == "none", out["S2_after"])
    if "t_sample_total" in out:
        out["t_end_to_end"] = out["t_total"].where(out["kind"] != "pp", out["t_total"] + out["t_sample_total"])
        out["t_processing"] = out["t_total"].where(out["kind"] == "pp")
    return out


UNSET = "unset"


def select(frame: pd.DataFrame, filters: Mapping[str, Any]) -> pd.DataFrame:
    """Rows whose columns take the listed values (a scalar or a list per column). A knob that does not apply
    to a row's method (missing: exact PT has no window, uniform sampling has no rounds) passes; the value
    ``"unset"`` keeps only the rows where the knob was left at the driver's default (missing)."""
    result = frame
    for key, value in filters.items():
        if key not in frame:
            raise ValueError(f"Unknown selection column {key!r}")
        if value == UNSET:
            result = result[result[key].isna()]
            continue
        keep = result[key].isin(value if isinstance(value, list) else [value])
        result = result[keep | result[key].isna()] if key in KNOB_COLUMNS else result[keep]
    return result.copy()


def replicate_values(frame: pd.DataFrame, value: str) -> pd.Series:
    """One value per independent replicate: samples in one replicate folder are one replicate, and a
    seed reused across replicate folders is not independent evidence."""
    if "seed" in frame and frame["seed"].notna().all() and frame["seed"].nunique() < frame["replicate"].nunique():
        return frame.groupby("seed", dropna=False)[value].mean().dropna()
    return frame.groupby("replicate", dropna=False)[value].mean().dropna()


def summarize(frame: pd.DataFrame, keys: list[str]) -> pd.DataFrame:
    """Per group of ``keys``: replicates ``n``, geometric mean error and its multiplicative SEM, mean and
    standard deviation (over replicates) of the diagonalized dimension, and the rows whose reported spin is unknown."""
    rows = []
    for key, group in frame.groupby(keys, dropna=False, sort=False):
        key = key if isinstance(key, tuple) else (key,)
        dims = replicate_values(group, "dim")
        rows.append({**dict(zip(keys, key)), **geometric_summary(replicate_values(group, "err")),
                     "mean_dim": dims.mean(), "std_dim": dims.std(ddof=1) if len(dims) > 1 else np.nan,
                     "n_spin_unknown": int(group["S2_headline"].isna().sum()) if "S2_headline" in group else len(group)})
    return pd.DataFrame(rows, columns=[*keys, "n", "geom_mean", "geom_sem_factor", "mean_dim", "std_dim", "n_spin_unknown"])


def varying(frame: pd.DataFrame, columns: Iterable[str], *, count_missing: bool = True) -> list[str]:
    """The ``columns`` that take more than one value in ``frame``. Missing values count as a value unless
    ``count_missing`` is false (a knob missing for the methods it does not apply to is not thereby varying)."""
    return [c for c in columns if c in frame and frame[c].nunique(dropna=not count_missing) > 1]


def unpooled_knobs(frame: pd.DataFrame, keys: list[str]) -> list[str]:
    """The knob columns outside ``keys`` that take several values within some group of ``keys``: settings that a summary
    by ``keys`` would silently pool into one number."""
    knobs = [c for c in ("condition", "group", "frame", *KNOB_COLUMNS) if c in frame and c not in keys]
    groups = frame.groupby(keys, dropna=False, sort=False)
    return [c for c in knobs if bool((groups[c].nunique(dropna=False) > 1).any())]


def summarize_cells(frame: pd.DataFrame, keys: list[str]) -> pd.DataFrame:
    """``summarize`` that refuses to pool settings: a knob outside ``keys`` that varies within a group is an error."""
    pooled = unpooled_knobs(frame, keys)
    if pooled:
        raise ValueError(f"{pooled} take several values within a cell of {keys}; pin them in the study's [power] filter")
    return summarize(frame, keys)


def select_subset(frame: pd.DataFrame, settings: Mapping[str, Any], moved: Mapping[str, Any] | None = None
                  ) -> tuple[pd.DataFrame, str | None]:
    """The main-analysis subset and the rotation it uses. ``moved`` overrides nuisance defaults.

    A filter value may be a list of accepted values. A knob that does not apply to a row (NaN: uniform
    sampling has no rounds or window) passes. The rotation is the first of ``settings["pp_rot"]`` that
    has rows."""
    moved = dict(moved or {})
    chosen = select(frame, {**settings["filter"], **moved})
    for rotation in ([moved["pp_rot"]] if "pp_rot" in moved else settings.get("pp_rot", ["none"])):
        rows = chosen[chosen["pp_rot"] == rotation]
        if len(rows):
            return rows, rotation
    return chosen.iloc[0:0], None


def main_subset(study: Study, data: pd.DataFrame, free: tuple[str, ...] = ()) -> pd.DataFrame:
    """Rows of the study's main-analysis subset over every system: the ``[power]`` filter without its system (and without the
    ``free`` knobs, which the caller spans), with each system's own most preferred rotation."""
    settings = study.sections.get("power")
    if not settings or data.empty:
        return data.iloc[0:0]
    open_filter = {**settings, "filter": {k: v for k, v in settings["filter"].items() if k not in ("system", *free)}}
    return pd.concat([select_subset(group, open_filter)[0] for _, group in data.groupby("system", sort=False)])


def restrict(frame: pd.DataFrame, selection: Mapping[str, Any]) -> pd.DataFrame:
    """Rows matching a headline selection. A table of sampling records has no processing-stage knobs (the post-sampling
    rotation), which then cannot select; any other missing column is an error."""
    if frame.empty:
        return frame
    absent = [k for k in selection if k not in frame and k != "experiment"]
    missing = sorted(k for k in absent if not (k in KNOBS and KNOBS[k].stage == "processing"))
    if missing:
        raise ValueError(f"cannot restrict to the headline: the table has no column {missing}")
    return select(frame, {k: v for k, v in selection.items() if k != "experiment" and k not in absent})


def shots_label(shots: float) -> str:
    """A shot budget for labels: ``$10^{6}$`` for a power of ten, else the number."""
    exponent = np.log10(shots)
    return rf"$10^{{{int(round(exponent))}}}$" if abs(exponent - round(exponent)) < 1e-9 else f"{int(shots):,}"


def panel_rows(frame: pd.DataFrame, combo: Mapping[str, Any]) -> pd.DataFrame:
    """The rows of one panel row: those taking the row's value of each of its knobs."""
    for column, value in combo.items():
        frame = frame[frame[column] == value] if pd.notna(value) else frame[frame[column].isna()]
    return frame


def ablation_grid(spec: Mapping[str, Any], data: pd.DataFrame, max_rows: int = 8) -> tuple[pd.DataFrame, list[dict[str, Any]]]:
    """The rows a declared ablation is drawn from, and the knobs that split them into panel rows.

    Panel columns are the systems; panel rows are the combinations of the other knobs the declaration lists (``blocks``,
    ``interaction``) that vary. A knob that varies and is not listed (nor in ``defined_by``: the knobs that come with the
    factor, such as the orbital energies with the angle source) would be averaged over in a panel, which is an error."""
    factor, name = spec["factor"], spec["name"]
    frame = select(data, spec.get("filter", {}))
    frame = frame[frame[factor].isin(spec["levels"])]
    listed = [c for c in dict.fromkeys([*spec.get("blocks", []), *([spec["interaction"]] if spec.get("interaction") else [])])
              if c not in ("system", factor)]
    rows = varying(frame, listed)
    combos = [dict(zip(rows, values)) for values in itertools.product(*(sorted(frame[c].unique(), key=str) for c in rows))]
    if len(combos) > max_rows:
        raise ValueError(f"ablation {name!r} needs {len(combos)} panel rows (> {max_rows}); narrow its filter")
    others = [c for c in CELL if c not in ("shots", "condition", "group", "system", factor, *rows, *spec.get("defined_by", []))]
    extra = sorted({c for system in frame.system.unique() for combo in combos
                    for c in varying(panel_rows(frame[frame.system == system], combo), others)})
    if extra:
        raise ValueError(f"ablation {name!r}: {extra} vary inside a panel; narrow its filter or list them in blocks")
    for system in frame.system.unique():
        for combo in combos:
            per_level = panel_rows(frame[frame.system == system], combo).groupby([factor, "shots"])[["condition", "group"]].nunique()
            if (per_level > 1).any(axis=None):
                raise ValueError(f"ablation {name!r}: a level of {factor} at one shot budget comes from several experiments; "
                                 "their replicates would be pooled, so narrow its filter")
    return frame, combos
