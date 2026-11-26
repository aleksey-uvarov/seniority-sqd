"""The analysis of the runs table that every report module shares: derived columns, selections, summaries and contrasts.

Summaries are over independent replicates, with the geometric mean of the errors and its multiplicative standard error.
"""
from __future__ import annotations

import itertools
from collections.abc import Iterable, Mapping
from fractions import Fraction
from typing import Any

import numpy as np
import pandas as pd

from en_csf_angle_options import (DEFAULT_EN_CSF_ANGLE_CAP_MAGNITUDE, EN_CSF_ANGLE_REFERENCES, current_en_csf_angle_cap_magnitude,
                                  en_csf_angle_method)

from .columns import CELL, KNOB_COLUMNS
from .config import Study
from .registry import KNOBS, NO_ROTATION
from .stats import figure_error_mean, geometric_summary


def add_scorer(frame: pd.DataFrame) -> pd.DataFrame:
    """``scorer``: the method, with ``_noamp`` appended for exact PT without amplitude access."""
    out = frame.copy()
    out["scorer"] = out["method"].where(out["amp_access"] != False, out["method"] + "_noamp")  # noqa: E712
    return out


def prepare(frame: pd.DataFrame, study: Study) -> pd.DataFrame:
    """Rows at or above ``study.min_shots`` (a run that ends by a threshold always), with the derived columns the analyses read."""
    frame = place_runs_that_end_by_a_threshold(frame)
    out = frame[(frame["shots"] >= study.min_shots) | _ends_by_a_threshold(frame)].copy()
    if "method" in out:
        out = add_scorer(out)
    unrotated = (out["pp_rot"] == "none") | (out.get("energy_reported", "after") == "before")
    out["S2_headline"] = out["S2_before"].where(unrotated, out["S2_after"])
    if "rounds" in out and "exploration" in out:
        _add_budget_shares(out)
    if "initial_sectors" in out:
        _add_sector_selection(out)
        _add_en_csf_angle_options(out)
    if "t_sample_total" in out:
        out["t_end_to_end"] = out["t_total"].where(out["kind"] != "pp", out["t_total"] + out["t_sample_total"])
        out["t_processing"] = out["t_total"].where(out["kind"] == "pp")
    return out


def _add_budget_shares(out: pd.DataFrame) -> None:
    """Add round 1's share of the budget and the uniformly drawn share, from the round-1 fraction or the retired exploration slice."""
    exploration = out["exploration"].fillna(0)
    explored_in_round_one = _column(out, "exploration_first_round").fillna(False).astype(bool)
    exploration_share = exploration + (1 - exploration) / out["rounds"]
    legacy_share = exploration_share.where(explored_in_round_one, 1 / out["rounds"])
    first = _uniform_frac(out).fillna(pd.to_numeric(_column(out, "first_round_share"))).fillna(legacy_share)
    out["round1_budget_share"] = first.round(4).where(out["rounds"].notna())
    # the uniformly drawn share: round 1's, or e + (1 - e)/R where exploration spread over every round; 1 for uniform sampling
    spread = (exploration > 0) & ~explored_in_round_one
    out["uniform_budget_share"] = (out["round1_budget_share"].where(~spread, exploration_share.round(4))
                                   .where(_adaptive(out), 1.0).where(out["method"] != "uniform_sectors"))


def _add_sector_selection(out: pd.DataFrame) -> None:
    """Set gradual sector growth, and add the states a run could fund and its round-1 share as labels."""
    # False, not missing, for uniform sampling, so a filter on it keeps or drops those rows like any other
    growth = _column(out, "gradual_sector_growth").fillna(out["initial_sectors"].notna()).astype(bool)
    out["gradual_sector_growth"] = growth
    # the states a run could fund: all_states, growth, or <admission scorer>_<threshold>; missing for non-adaptive sampling
    scorer, threshold = _column(out, "sector_admission_scorer"), pd.to_numeric(_column(out, "sector_admission_threshold"))
    admission = scorer.astype(str) + "_" + threshold.map(lambda v: f"{v:g}", na_action="ignore").astype(str)
    out["sector_selection"] = (admission.where(scorer.notna(), "growth").where(growth, "all_states")
                               .where(_adaptive(out) if "rounds" in out else True))
    legacy = pd.to_numeric(_column(out, "first_round_share"))
    declared = _column(out, "first_round_uniform_frac").where(lambda v: v.notna(), legacy.map(lambda v: f"{v:g}", na_action="ignore"))
    # a run that ends by a threshold gives b shots to each seed state in round 1: no share of a total
    out["round1_share"] = declared.where(declared.notna(), "even").where(growth, "none").where(~_ends_by_a_threshold(out))


def _rebuilds_candidates(reference: Any) -> bool:
    """Whether an en-csf angle reference rebuilds its candidates each admission round; False for an unknown or missing one."""
    return EN_CSF_ANGLE_REFERENCES[reference].rebuilds_candidates_each_admission_round if reference in EN_CSF_ANGLE_REFERENCES else False


def _add_en_csf_angle_options(out: pd.DataFrame) -> None:
    """Add the en-csf angle options as ablation factors; missing without rounds or without en-csf angles."""
    adaptive = _adaptive(out) if "rounds" in out else pd.Series(True, index=out.index)
    en_csf = adaptive & (_column(out, "angles") == "en-csf")
    out["angle_reference"] = _column(out, "en_csf_angle_reference").where(en_csf)
    # the donor source: "none" when the angles are not rebuilt
    rebuilds = out["angle_reference"].map(_rebuilds_candidates)
    out["angle_donor_source"] = _column(out, "en_csf_angle_donor_source").where(rebuilds.astype(bool), "none").where(en_csf)
    # reference, cap rule and cap magnitude as one level (en_csf_angle_method)
    magnitude = _column(out, "en_csf_angle_cap_magnitude").map(current_en_csf_angle_cap_magnitude, na_action="ignore")
    magnitudes = [str(m) if isinstance(m, str) else DEFAULT_EN_CSF_ANGLE_CAP_MAGNITUDE for m in magnitude]
    methods = [en_csf_angle_method(str(reference), str(cap), m)
               for reference, cap, m in zip(out["angle_reference"], _column(out, "en_csf_angle_cap"), magnitudes)]
    out["angle_method"] = pd.Series(methods, index=out.index).where(en_csf)


def _ends_by_a_threshold(frame: pd.DataFrame) -> pd.Series:
    """Rows whose rounds are decided during the run (``rounds_policy`` set)."""
    return _column(frame, "rounds_policy").notna()


def _adaptive(frame: pd.DataFrame) -> pd.Series:
    """Adaptive rows: those with R, and those that end by a threshold (no R)."""
    return frame["rounds"].notna() | _ends_by_a_threshold(frame)


def place_runs_that_end_by_a_threshold(frame: pd.DataFrame) -> pd.DataFrame:
    """``shots`` of a run that ends by a threshold: the mean ``shots_used`` of its cell's replicates (it has no N of its own)."""
    late = _ends_by_a_threshold(frame)
    if not late.any():
        return frame
    out = frame.copy()
    keys = [c for c in CELL if c in out and c != "shots"]
    mean = out[late].groupby(keys, dropna=False)["shots_used"].transform("mean")
    out.loc[late, "shots"] = mean.round()
    return out


def _column(frame: pd.DataFrame, name: str) -> pd.Series:
    """A column, or missing values where the frame predates it."""
    return frame[name] if name in frame else pd.Series(None, index=frame.index, dtype=object)


def _uniform_frac(frame: pd.DataFrame) -> pd.Series:
    """first_round_uniform_frac as a number ("1/3" -> 0.333...), missing where unset."""
    return pd.to_numeric(_column(frame, "first_round_uniform_frac").map(lambda v: float(Fraction(str(v))), na_action="ignore"))


UNSET = "unset"


def select(frame: pd.DataFrame, filters: Mapping[str, Any]) -> pd.DataFrame:
    """Rows whose columns take the listed values; a knob missing on a row passes, and ``"unset"`` keeps only rows where it is missing."""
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
    """The mean ``value`` of each independent replicate: per seed when seeds repeat across replicate folders, else per folder."""
    if "seed" in frame and frame["seed"].notna().all() and frame["seed"].nunique() < frame["replicate"].nunique():
        return frame.groupby("seed", dropna=False)[value].mean().dropna()
    return frame.groupby("replicate", dropna=False)[value].mean().dropna()


def summarize(frame: pd.DataFrame, keys: list[str]) -> pd.DataFrame:
    """Per group of ``keys``: replicates, geometric error statistics, figure mean, dimension mean and SD, unknown spins, error floor."""
    rows = []
    for key, group in frame.groupby(keys, dropna=False, sort=False):
        key = key if isinstance(key, tuple) else (key,)
        dims, errors = replicate_values(group, "dim"), replicate_values(group, "err")
        rows.append({**dict(zip(keys, key)), **geometric_summary(errors), **figure_error_mean(errors),
                     "mean_dim": dims.mean(), "std_dim": dims.std(ddof=1) if len(dims) > 1 else np.nan,
                     "n_spin_unknown": int(group["S2_headline"].isna().sum()) if "S2_headline" in group else len(group),
                     "err_floor": group["err_floor"].max() if "err_floor" in group else np.nan})
    return pd.DataFrame(rows, columns=[*keys, "n", "geom_mean", "geom_sem_factor", "geom_sd_factor", "error_mean", "error_low", "error_high",
                                       "mean_dim", "std_dim", "n_spin_unknown", "err_floor"])


def replicate_points(frame: pd.DataFrame, keys: list[str]) -> pd.DataFrame:
    """One row per independent replicate of each group of ``keys``: the keys, its error ``err`` and dimension ``dim``."""
    rows = []
    for key, group in frame.groupby(keys, dropna=False, sort=False):
        key = key if isinstance(key, tuple) else (key,)
        err, dim = replicate_values(group, "err"), replicate_values(group, "dim")
        rows.append(pd.DataFrame({**dict(zip(keys, key)), "err": err.to_numpy(), "dim": dim.reindex(err.index).to_numpy()}))
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=[*keys, "err", "dim"])


def varying(frame: pd.DataFrame, columns: Iterable[str], *, count_missing: bool = True) -> list[str]:
    """The ``columns`` that take several values in ``frame``; missing counts as a value unless ``count_missing`` is false."""
    return [c for c in columns if c in frame and frame[c].nunique(dropna=not count_missing) > 1]


def unpooled_knobs(frame: pd.DataFrame, keys: list[str], candidates: Iterable[str] = ("condition", "group", "frame", *KNOB_COLUMNS)) -> list[str]:
    """The ``candidates`` outside ``keys`` that vary (missing is a value) within a group of ``keys``: what a summary would pool."""
    knobs = [c for c in candidates if c in frame and c not in keys]
    if frame.empty or not knobs:
        return []
    groups = frame.groupby([k for k in keys if k in frame] or (lambda _: 0), dropna=False, sort=False)
    return [c for c in knobs if bool((groups[c].nunique(dropna=False) > 1).any())]


def separating_knobs(frame: pd.DataFrame, keys: list[str]) -> list[str]:
    """The registry knobs a table or legend keyed on ``keys`` must add to tell its rows apart, without those another one implies."""
    found: list[str] = []
    for c in unpooled_knobs(frame, keys, KNOBS):
        if not (frame[c].nunique() == 1 and any(frame[c].isna().equals(frame[f].isna()) for f in found)):
            found.append(c)
    return found


def summarize_cells(frame: pd.DataFrame, keys: list[str]) -> pd.DataFrame:
    """:func:`summarize`, refusing a knob outside ``keys`` that varies within a group."""
    pooled = unpooled_knobs(frame, keys)
    if pooled:
        raise ValueError(f"{pooled} take several values within a cell of {keys}; pin them in the study's [power] filter")
    return summarize(frame, keys)


def select_subset(frame: pd.DataFrame, settings: Mapping[str, Any], moved: Mapping[str, Any] | None = None
                  ) -> tuple[pd.DataFrame, str | None]:
    """(rows, rotation) of the main-analysis subset: its filter with ``moved`` overrides, at the first listed rotation that has rows."""
    moved = dict(moved or {})
    chosen = select(frame, {**settings["filter"], **moved})
    for rotation in ([moved["pp_rot"]] if "pp_rot" in moved else settings.get("pp_rot", ["none"])):
        rows = chosen[chosen["pp_rot"] == rotation]
        if len(rows):
            return rows, rotation
    return chosen.iloc[0:0], None


def exact_pt_filter(study: Study) -> dict[str, list[bool]]:
    """The ``amp_access`` filter of ``[benchmark] exact_pt_amplitude_access``: false (the default), true, or "both" (no filter)."""
    variant = study.sections.get("benchmark", {}).get("exact_pt_amplitude_access", False)
    return {} if variant == "both" else {"amp_access": [bool(variant)]}


def main_subset(study: Study, data: pd.DataFrame, free: tuple[str, ...] = ()) -> pd.DataFrame:
    """The main-analysis rows of every system: the ``[power]`` filter but its system and ``free`` knobs, ``held_fixed``, each system's rotation."""
    settings = study.sections.get("power")
    if not settings or data.empty:
        return data.iloc[0:0]
    held = {k: [v] for k, v in study.held_fixed.items() if k not in free}          # as every figure holds them
    declared = {k: v for k, v in settings["filter"].items() if k not in ("system", *free)}
    open_filter = {**settings, "filter": {**exact_pt_filter(study), **held, **declared}}
    return pd.concat([select_subset(group, open_filter)[0] for _, group in data.groupby("system", sort=False)])


def restrict(frame: pd.DataFrame, selection: Mapping[str, Any]) -> pd.DataFrame:
    """Rows matching a headline selection; a processing knob a table of sampling records lacks is skipped, any other missing column raises."""
    if frame.empty:
        return frame
    absent = [k for k in selection if k not in frame and k != "experiment"]
    missing = sorted(k for k in absent if not (k in KNOBS and KNOBS[k].stage == "processing"))
    if missing:
        raise ValueError(f"cannot restrict to the headline: the table has no column {missing}")
    return select(frame, {k: v for k, v in selection.items() if k != "experiment" and k not in absent})


def _sector_kind(rows: pd.DataFrame) -> pd.Series:
    """``expanding`` where an adaptive run grows or admits sectors, else ``fixed`` (every sector of the seniority set from round 1)."""
    if "sector_selection" in rows:
        expanding = rows["sector_selection"].notna() & rows["sector_selection"].ne("all_states")
    else:
        expanding = pd.Series(False, index=rows.index)
        if "gradual_sector_growth" in rows:
            expanding |= rows["gradual_sector_growth"].fillna(False).astype(bool)
        if "sector_admission_scorer" in rows:
            expanding |= rows["sector_admission_scorer"].notna()
    return expanding.map({True: "expanding", False: "fixed"})


def sector_kind_by_condition(data: pd.DataFrame) -> dict[str, frozenset[str]]:
    """Experiment -> the sector kinds of its adaptive runs, for summaries that keep only the experiment."""
    adaptive = data[data["method"].ne("uniform")] if {"method", "condition"} <= set(data) else data.iloc[0:0]
    return {condition: frozenset(_sector_kind(rows)) for condition, rows in adaptive.groupby("condition")}


def sector_kinds(frame: pd.DataFrame, by_condition: Mapping[str, frozenset[str]] | None = None) -> set[str]:
    """Whether the adaptive QSENSE curves of ``frame`` fund ``fixed`` or ``expanding`` sectors, by their columns, else their experiment.

    Uniform sampling alone is ``fixed``; a frame without QSENSE rows gives none."""
    column = next((c for c in ("scorer", "method") if c in frame), None)
    if column is None:
        return set()
    qsense = frame[frame[column].notna()]
    adaptive = qsense[qsense[column] != "uniform"]
    if adaptive.empty:
        return {"fixed"} if len(qsense) else set()
    if by_condition and "condition" in adaptive and not {"sector_selection", "sector_admission_scorer", "gradual_sector_growth"} & set(adaptive):
        return set().union(*(by_condition.get(c, {"fixed"}) for c in adaptive["condition"].dropna().unique())) or {"fixed"}
    return set(_sector_kind(adaptive))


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
    """A ``pp_rot`` ablation's rows: each rotated run as a ``none`` row (energy before, no runtime) and a rotated one; other cases pass."""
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
    """Every run once as a ``pp_rot = none`` row with its energy before rotation; ``identity`` tells runs apart, without ``pp_rot``."""
    rows = frame.assign(pp_rot=NO_ROTATION, err=frame["err_before"], dE=frame["dE_before"], S2_headline=frame["S2_before"])
    energy = frame["E_before"].round(8) if "E_before" in frame else 0.0
    return rows.assign(_energy=energy).drop_duplicates([*(c for c in identity if c in rows), "_energy"]).drop(columns="_energy")


def add_units(frame: pd.DataFrame) -> pd.DataFrame:
    """``unit``, the independent replicate: ``system:seed``, or ``condition:rep<replicate>`` without a recorded seed."""
    if not {"system", "seed", "condition", "replicate"} <= set(frame):
        return frame
    unit = frame.system.astype(str) + ":" + frame.seed.astype(str)
    return frame.assign(unit=unit.where(frame.seed.notna(), frame.condition.astype(str) + ":rep" + frame.replicate.astype(str)))


def pairing_keys(spec: Mapping[str, Any], frame: pd.DataFrame) -> list[str]:
    """The columns two runs of a contrast share to be compared: ``match``, else the cell knobs but the factor's; plus ``scorer``."""
    factor, defined = spec["factor"], spec.get("defined_by", [])
    keys = list(spec.get("match", [c for c in CELL if c not in ("condition", "group", factor, *defined)]))
    if "scorer" in frame and not {"scorer", "method", "amp_access"} & {factor, *defined}:
        keys.append("scorer")
    return [c for c in dict.fromkeys(keys) if c != factor and c in frame]


def cells_of(frame: pd.DataFrame, spec: Mapping[str, Any]) -> pd.Series:
    """Each row's cell: its group of :func:`pairing_keys` (one cell when there are no keys)."""
    keys = pairing_keys(spec, frame)
    return frame.groupby(keys, dropna=False).ngroup() if keys else pd.Series(0, index=frame.index)


def contrasted(frame: pd.DataFrame, spec: Mapping[str, Any]) -> pd.DataFrame:
    """The rows of cells holding at least two levels of the factor: the only rows a contrast can test."""
    if frame.empty:
        return frame
    return frame[frame[spec["factor"]].groupby(cells_of(frame, spec)).transform("nunique") > 1]


def matched_units(frame: pd.DataFrame, spec: Mapping[str, Any]) -> pd.DataFrame:
    """Per cell, the replicates present at every level, else those pairing with the reference; a cell with nothing to pair stays whole."""
    factor, reference = spec["factor"], spec["reference"]
    if frame.empty or "unit" not in frame:
        return frame
    cell = cells_of(frame, spec)
    levels_in_cell = frame[factor].groupby(cell).transform("nunique")
    levels_of_unit = frame[factor].groupby([cell, frame.unit]).transform("nunique")
    complete = levels_of_unit == levels_in_cell
    pairs_reference = (frame[factor] == reference).groupby([cell, frame.unit]).transform("any") & (levels_of_unit > 1)
    any_complete, any_pair = complete.groupby(cell).transform("any"), pairs_reference.groupby(cell).transform("any")
    keep = (levels_in_cell < 2) | complete | (~any_complete & (pairs_reference | ~any_pair))
    return frame[keep]


def contrast_rows(spec: Mapping[str, Any], data: pd.DataFrame, *, paired: bool = False) -> pd.DataFrame:
    """The rows a declared ablation or comparison reads, with their ``unit``; ``paired`` keeps the matched replicates."""
    factor = spec["factor"]
    frame = rotation_before_after(select(data, spec.get("filter", {})), factor, spec["levels"])
    if factor not in frame:
        raise ValueError(f"{spec['name']}: unknown factor {factor}")
    frame = add_units(frame[frame[factor].isin(spec["levels"])].copy())
    return matched_units(frame, spec) if paired else frame


def has_contrast(frame: pd.DataFrame, spec: Mapping[str, Any]) -> bool:
    """Whether ``frame`` (``contrast_rows`` of ``spec``) holds the reference and at least one other declared level of the factor."""
    return spec["reference"] in set(frame[spec["factor"]]) and frame[spec["factor"]].nunique() >= 2


def no_data_note(name: str, frame: pd.DataFrame, spec: Mapping[str, Any]) -> str:
    """The one line printed for a declaration that has nothing to compare (``name``: its file stem)."""
    present = sorted(map(str, set(frame[spec["factor"]]))) if len(frame) else []
    return f"no data for {name}: {len(frame)} rows match its filter, levels present {present}, declared {[str(v) for v in spec['levels']]}"


def _numbers_first(value: Any) -> tuple[int, float, str]:
    """A sort key: numbers in numeric order (R = 3, 9, 12, not 12, 3, 9), then anything else by its text."""
    if isinstance(value, (int, float, np.number)) and not isinstance(value, bool):
        return (0, float(value), '')
    return (1, 0.0, str(value))


def ablation_grid(spec: Mapping[str, Any], data: pd.DataFrame, max_rows: int = 8, *, paired: bool = False) -> tuple[pd.DataFrame, list[dict[str, Any]]]:
    """(rows, panel rows) of a declared ablation; a knob varying inside a panel, or a level from several experiments, raises."""
    factor, name = spec["factor"], spec["name"]
    frame = contrast_rows(spec, data, paired=paired)
    listed = [c for c in dict.fromkeys([*spec.get("blocks", []), *([spec["interaction"]] if spec.get("interaction") else [])])
              if c not in ("system", factor, spec.get("curves_by"))]          # the curves_by knob shares a panel (its own curves)
    rows = varying(frame, listed)
    combos = [dict(zip(rows, values)) for values in itertools.product(*(sorted(frame[c].unique(), key=_numbers_first) for c in rows))]
    if len(combos) > max_rows:
        raise ValueError(f"ablation {name!r} needs {len(combos)} panel rows (> {max_rows}); narrow its filter")
    together = ["method", "amp_access"] if spec.get("curves_by") == "scorer" else [spec.get("curves_by")]      # the scorer is method and access
    # a knob that depends on the factor (registry depends_on) may differ between its levels, never inside one
    with_factor = [c for c in CELL if c in KNOBS and factor in KNOBS[c].depends_on]
    others = [c for c in CELL if c not in ("shots", "condition", "group", "system", factor, *rows, *spec.get("defined_by", []), *together,
                                           *with_factor)]
    by = spec.get("curves_by")
    curves = [{by: value} for value in pd.unique(frame[by])] if by else [{}]       # a setting may differ between curves, never inside one
    panels = [panel_rows(frame[frame.system == system], {**combo, **curve})
              for system in frame.system.unique() for combo in combos for curve in curves]
    inside_a_panel = {c for panel in panels for c in varying(panel, others)}
    inside_a_level = {c for panel in panels for _, level in panel.groupby(factor, dropna=False) for c in varying(level, with_factor)}
    extra = sorted(inside_a_panel | inside_a_level)
    if extra:
        raise ValueError(f"ablation {name!r}: {extra} vary inside a panel; narrow its filter or list them in blocks")
    for system in frame.system.unique():
        for combo in combos:
            per_level = panel_rows(frame[frame.system == system], combo).groupby([factor, "shots", *([by] if by else [])], dropna=False)[
                ["condition", "group"]].nunique()
            if (per_level > 1).any(axis=None):
                raise ValueError(f"ablation {name!r}: a level of {factor} at one shot budget comes from several experiments; "
                                 "their replicates would be pooled, so narrow its filter")
    return frame, combos


def is_level(values: pd.Series, level: Any) -> np.ndarray:
    """Where ``values`` are ``level``: a number to 1e-9 relative (as written back from a CSV too), a name exactly."""
    if isinstance(level, (int, float)) and not isinstance(level, bool):
        return np.isclose(pd.to_numeric(values, errors="coerce"), level, rtol=1e-9, atol=0)
    return (values.astype(str) == str(level)).to_numpy()
