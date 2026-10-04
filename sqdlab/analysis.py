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
from .registry import KNOBS, NO_ROTATION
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
    unrotated = (out["pp_rot"] == "none") | (out.get("energy_reported", "after") == "before")
    out["S2_headline"] = out["S2_before"].where(unrotated, out["S2_after"])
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
    """Per group of ``keys``: replicates ``n``, geometric mean error and its
    multiplicative SEM, mean and standard deviation (over replicates) of the diagonalized dimension, and the rows whose reported spin is unknown."""
    rows = []
    for key, group in frame.groupby(keys, dropna=False, sort=False):
        key = key if isinstance(key, tuple) else (key,)
        dims = replicate_values(group, "dim")
        rows.append({**dict(zip(keys, key)), **geometric_summary(replicate_values(group, "err")),
                     "mean_dim": dims.mean(), "std_dim": dims.std(ddof=1) if len(dims) > 1 else np.nan,
                     "n_spin_unknown": int(group["S2_headline"].isna().sum()) if "S2_headline" in group else len(group)})
    return pd.DataFrame(rows, columns=[*keys, "n", "geom_mean", "geom_sem_factor", "geom_sd_factor", "mean_dim", "std_dim", "n_spin_unknown"])


def replicate_points(frame: pd.DataFrame, keys: list[str]) -> pd.DataFrame:
    """One row per independent replicate of each group of ``keys`` (the same replicates ``summarize`` averages): the keys, the replicate's error ``err``
    and its diagonalized dimension ``dim``."""
    rows = []
    for key, group in frame.groupby(keys, dropna=False, sort=False):
        key = key if isinstance(key, tuple) else (key,)
        err, dim = replicate_values(group, "err"), replicate_values(group, "dim")
        rows.append(pd.DataFrame({**dict(zip(keys, key)), "err": err.to_numpy(), "dim": dim.reindex(err.index).to_numpy()}))
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=[*keys, "err", "dim"])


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


def exact_pt_filter(study: Study) -> dict[str, list[bool]]:
    """The ``amp_access`` filter that ``[benchmark] exact_pt_amplitude_access`` stands for: exact PT without amplitude access (the default,
    ``false``), with it (``true``), or both variants (``"both"``: no filter). Scorers without amplitude access (a knob of exact PT only) pass."""
    variant = study.sections.get("benchmark", {}).get("exact_pt_amplitude_access", False)
    return {} if variant == "both" else {"amp_access": [bool(variant)]}


def main_subset(study: Study, data: pd.DataFrame, free: tuple[str, ...] = ()) -> pd.DataFrame:
    """Rows of the study's main-analysis subset over every system: the ``[power]`` filter without its system (and without the
    ``free`` knobs, which the caller spans), with exact PT as ``[benchmark] exact_pt_amplitude_access`` declares, and each system's own
    most preferred rotation."""
    settings = study.sections.get("power")
    if not settings or data.empty:
        return data.iloc[0:0]
    open_filter = {**settings, "filter": {**exact_pt_filter(study), **{k: v for k, v in settings["filter"].items() if k not in ("system", *free)}}}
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


def rotation_before_after(frame: pd.DataFrame, factor: str, levels: list[Any]) -> pd.DataFrame:
    """Rows of a ``pp_rot`` ablation: each rotated run's ``err_before`` is the ``none`` level and its ``err_after`` the rotated
    level. Rows recorded with ``pp_rot = none`` repeat ``err_before`` and are dropped, and the unrotated copy has no runtime.
    Any other factor, and levels that do not pair ``none`` with exactly one rotation (their rotations are separate runs), pass through."""
    rotated_levels = [level for level in levels if level != NO_ROTATION]
    if factor != "pp_rot" or NO_ROTATION not in levels or len(rotated_levels) != 1:
        return frame
    rotated = frame[(frame["pp_rot"] == rotated_levels[0]) & frame["err_after"].notna()]
    after = rotated.assign(err=rotated["err_after"], dE=rotated["dE_after"], S2_headline=rotated["S2_after"])
    before = rotated.assign(pp_rot=NO_ROTATION, err=rotated["err_before"], dE=rotated["dE_before"],
                            S2_headline=rotated["S2_before"])
    for column in ("t_total", "t_end_to_end", "t_processing"):
        if column in before:
            before[column] = np.nan
    return pd.concat([before, after], ignore_index=True)


def unrotated_rows(frame: pd.DataFrame, identity: list[str]) -> pd.DataFrame:
    """Every run as a ``pp_rot = none`` row reporting its energy before any rotation: a rotated run gives its ``err_before``. A run
    recorded both unrotated and rotated counts once (``identity`` names the columns that tell runs apart, without ``pp_rot``; the unrotated energy tells apart unseeded runs of one replicate)."""
    rows = frame.assign(pp_rot=NO_ROTATION, err=frame["err_before"], dE=frame["dE_before"], S2_headline=frame["S2_before"])
    energy = frame["E_before"].round(8) if "E_before" in frame else 0.0
    return rows.assign(_energy=energy).drop_duplicates([*(c for c in identity if c in rows), "_energy"]).drop(columns="_energy")


def contrast_rows(spec: Mapping[str, Any], data: pd.DataFrame) -> pd.DataFrame:
    """The rows a declared ablation or comparison reads: its filter, the rotation levels, and its factor's declared levels."""
    factor = spec["factor"]
    frame = rotation_before_after(select(data, spec.get("filter", {})), factor, spec["levels"])
    if factor not in frame:
        raise ValueError(f"{spec['name']}: unknown factor {factor}")
    return frame[frame[factor].isin(spec["levels"])].copy()


def has_contrast(frame: pd.DataFrame, spec: Mapping[str, Any]) -> bool:
    """Whether ``frame`` (``contrast_rows`` of ``spec``) holds the reference and at least one other declared level of the factor."""
    return spec["reference"] in set(frame[spec["factor"]]) and frame[spec["factor"]].nunique() >= 2


def no_data_note(name: str, frame: pd.DataFrame, spec: Mapping[str, Any]) -> str:
    """The one line printed for a declaration that has nothing to compare (``name``: its file stem)."""
    present = sorted(map(str, set(frame[spec["factor"]]))) if len(frame) else []
    return f"no data for {name}: {len(frame)} rows match its filter, levels present {present}, declared {[str(v) for v in spec['levels']]}"


def ablation_grid(spec: Mapping[str, Any], data: pd.DataFrame, max_rows: int = 8) -> tuple[pd.DataFrame, list[dict[str, Any]]]:
    """The rows a declared ablation is drawn from, and the knobs that split them into panel rows.

    Panel columns are the systems; panel rows are the combinations of the other knobs the declaration lists (``blocks``,
    ``interaction``) that vary. A knob that varies and is not listed (nor in ``defined_by``: the knobs that come with the
    factor, such as the orbital energies with the angle source) would be averaged over in a panel, which is an error."""
    factor, name = spec["factor"], spec["name"]
    frame = contrast_rows(spec, data)
    listed = [c for c in dict.fromkeys([*spec.get("blocks", []), *([spec["interaction"]] if spec.get("interaction") else [])])
              if c not in ("system", factor)]
    rows = varying(frame, listed)
    # numbers in numeric order (R = 3, 9, 12, not 12, 3, 9), anything else by its text
    order = lambda v: (0, float(v), '') if isinstance(v, (int, float, np.number)) and not isinstance(v, bool) else (1, 0.0, str(v))
    combos = [dict(zip(rows, values)) for values in itertools.product(*(sorted(frame[c].unique(), key=order) for c in rows))]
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
