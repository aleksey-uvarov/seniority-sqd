"""The analysis of runs whose rounds and shots per round are decided during the run: figure groups, factors, designs, paired effects,
verdicts, picks and configurations. Over seeds, an error is averaged geometrically, a shot count or a dimension arithmetically."""
from __future__ import annotations

import itertools
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from . import benchmark_curves, setting_diagnostics
from .analysis import is_level, prepare
from .benchmark import role_curves
from .config import Study
from .error_bound_runs import FIGURE_BOUND, report_bounds
from .layout import REPO_ROOT
from .plots import scorer_style
from .stats import bh_adjust, figure_error_mean, log_log_interpolation, sign_flip_p
from .store import read
from .extension_points import ReportInputs, analysis_step

# the knobs an experiment can list levels of in one sampling call, as the legends and tables write them
LEVEL_KNOBS = {"shots_per_round_policy_fixed_shots": "$b$", "rounds_policy_energy_lowering_threshold": r"$\epsilon_1$",
               "shots_per_round_policy_score_floor": "score floor", "sector_admission_threshold": r"$\epsilon_2$"}
EPSILON_1 ="rounds_policy_energy_lowering_threshold"
# the settings that make two runs of one seed different runs; two that differ in epsilon_1 alone are one run stopped at different
# rounds, the larger epsilon_1 replaying the smaller one's rounds
SETTINGS_OF_A_RUN = ("scorer", "shots_per_round_policy", "sector_admission_scorer", *LEVEL_KNOBS)


def one_run_stopped_at_each_level(rows: pd.DataFrame, by: str) -> bool:
    """Whether the runs at ``by``'s levels that share a system and seed differ in epsilon_1 alone: one run, stopped at different rounds."""
    if EPSILON_1 not in rows or rows[by].nunique() < 2:
        return False
    settings = [c for c in SETTINGS_OF_A_RUN if c in rows and c != EPSILON_1]
    for _, g in rows.groupby(["system", "seed"]):
        if g[EPSILON_1].nunique() != g[by].nunique() or (g[settings].astype(str).nunique() > 1).any():
            return False
    return True


def _section(study: Study) -> Mapping[str, Any]:
    """The study's ``[rounds_decided_during_the_run]`` section, empty when it declares none."""
    return study.sections.get("rounds_decided_during_the_run", {})


def _with_conditions(study: Study, key: str) -> list[Mapping[str, Any]]:
    """The section's groups under ``key``, each with its experiments' run-table names (``conditions``)."""
    return [dict(group, conditions=[study.experiment(name).name for name in group["experiments"]]) for group in _section(study).get(key, [])]


def _decisions_of_kind(study: Study, kinds: tuple[str, ...]) -> list[Mapping[str, Any]]:
    """The declared decisions whose ``kind`` is one of ``kinds``."""
    return [d for d in _section(study).get("decision", []) if d["kind"] in kinds]


def figure_groups(study: Study) -> list[Mapping[str, Any]]:
    """The declared figure groups (``name``, ``title``, ``experiments``), each with its experiments' run-table names (``conditions``)."""
    return _with_conditions(study, "figure")


def power_of_ten(value: float) -> str:
    """``10^{4}`` for 1e4, ``3 \\times 10^{-5}`` for 3e-5, ``1``, ``10``, ``100`` as they are (math, without the dollars)."""
    if float(value).is_integer() and 1 <= value <= 100:
        return f"{int(value)}"
    exponent = int(np.floor(np.log10(abs(value))))
    mantissa = value / 10 ** exponent
    return f"10^{{{exponent}}}" if np.isclose(mantissa, 1) else f"{mantissa:g} \\times 10^{{{exponent}}}"


def level_text(row: Mapping[str, Any], knobs: list[str]) -> str:
    """A cell's levels of ``knobs``, e.g. ``$b = 10^{4}$, $\\epsilon_1 = 10^{-5}$`` (a missing score floor: none)."""
    parts = []
    for knob in knobs:
        value = row.get(knob)
        symbol = LEVEL_KNOBS[knob].strip("$")
        if value is None or (isinstance(value, float) and np.isnan(value)):
            parts.append(f"no {LEVEL_KNOBS[knob]}")
        elif knob == "sector_admission_threshold":     # recorded in Ha^2, written in Ha (owner, 2026-11-23)
            parts.append(f"${symbol} = {square_root(float(value))}$ Ha")
        else:
            parts.append(f"${symbol} = {power_of_ten(float(value))}$" if LEVEL_KNOBS[knob].startswith("$") else
                         f"{LEVEL_KNOBS[knob]} ${power_of_ten(float(value))}$")
    return ", ".join(parts)


def varying_levels(frame: pd.DataFrame, by: list[str]) -> list[str]:
    """The level knobs that take several values within some group of ``by`` (one curve): what tells a curve's points apart."""
    knobs = [k for k in LEVEL_KNOBS if k in frame]
    return [k for k in knobs if (frame.groupby(by, dropna=False)[k].nunique(dropna=False) > 1).any()]


def trajectories(round_runs: pd.DataFrame, round_metrics: pd.DataFrame, conditions: list[str]) -> pd.DataFrame:
    """One row per run of ``conditions`` and round: shots, E0, its error ``err_E0`` against E_ref and its ``lowering`` from the round before (Ha).
    A round that funds no state repeats the round before's E0 and is kept with 0 shots."""
    if round_runs.empty or round_metrics.empty:
        return pd.DataFrame()
    runs = round_runs[round_runs["condition"].isin(conditions)]
    rows = round_metrics.merge(runs, on="run", how="inner").sort_values(["run", "round"])
    rows["err_E0"] = rows["E0"] - rows["E_ref"]
    rows["lowering"] = -rows.groupby("run")["E0"].diff()
    return rows.reset_index(drop=True)


def trajectory_groups(study: Study) -> list[Mapping[str, Any]]:
    """The declared per-round figures (``name``, ``title``, ``experiments``; in a grid ``held`` and ``stops_marked``), with their conditions."""
    return _with_conditions(study, "trajectory")


def trajectory_selection(frame: pd.DataFrame, study: Study, group: Mapping[str, Any]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """The rows a per-round figure draws and those whose stops it marks: the group's experiments at its ``held`` levels.
    With ``stops_marked``, drawn at the smallest epsilon_1, whose runs replay every larger level's rounds, and marked at the others."""
    declared = factors(study)
    rows = frame[frame["condition"].isin(group["conditions"])]
    for name, level in group.get("held", {}).items():
        rows = rows[is_level(factor_level(rows, declared[name]), level)]
    if "stops_marked" not in group:
        return rows, rows.iloc[0:0]
    factor = declared[group["stops_marked"]]
    at = factor_level(rows, factor)
    drawn = is_level(at, min(factor["levels"]))
    return rows[drawn], rows[~drawn & at.notna().to_numpy()]


def means_over_seeds(frame: pd.DataFrame, keys: list[str], errors: list[str], arithmetic: Sequence[str] = ()) -> pd.DataFrame:
    """Per group of ``keys``: each of ``errors``'s figure mean with its one-SD bar, each of ``arithmetic``'s mean and SD, and ``seeds``.
    A geometric mean over a value at or below zero is missing, never taken over the other seeds."""
    def summary(g: pd.DataFrame) -> pd.Series:
        out = {}
        for c in errors:
            mean = figure_error_mean(g[c].to_numpy(float))
            out.update({c: mean["error_mean"], f"{c}_low": mean["error_low"], f"{c}_high": mean["error_high"]})
        for c in arithmetic:
            out.update({c: g[c].mean(), f"{c}_sd": g[c].std(ddof=1)})
        return pd.Series({**out, "seeds": g["seed"].nunique()})

    means = frame.groupby(keys, dropna=False, sort=True).apply(summary, include_groups=False).reset_index()
    return means.astype({"seeds": int}) if len(means) else means


def mean_trajectories(rounds: pd.DataFrame, curve_keys: list[str]) -> pd.DataFrame:
    """Per curve and round over the seeds that reached it: ``err_E0``'s figure mean, the means of the shots so far and the dimension.
    ``seeds``: the seeds still running; ``seeds_of_curve``: those of round 1."""
    means = means_over_seeds(rounds, [*curve_keys, "round"], ["err_E0"], [c for c in ("shots_cumulative", "cumulative_unique_dets") if c in rounds])
    means["seeds_of_curve"] = means.groupby(curve_keys, dropna=False)["seeds"].transform("max")
    return means


def decisions(study: Study) -> list[Mapping[str, Any]]:
    """The declared decisions between arms (kind paired or trade_off), one figure each; the factor and policy kinds are read apart."""
    return _decisions_of_kind(study, ("paired", "trade_off"))


def arm_rows(study: Study, data: pd.DataFrame, arm: str) -> pd.DataFrame:
    """The runs of one declared arm (its experiment and the run-column values that select it), with its name in ``arm``."""
    spec = dict(study.sections["rounds_decided_during_the_run"]["arms"][arm])
    rows = data[data["condition"] == study.experiment(spec.pop("experiment")).name]
    for column, value in spec.items():
        rows = rows[np.isclose(rows[column].astype(float), float(value)) if isinstance(value, (int, float)) else rows[column] == value]
    return rows.assign(arm=arm)


# ── the factorial grid: factors, designs, the run table with its criteria, paired effects and verdicts ──

# the criteria, each lower-is-better: name -> (run column, label); the first four are ratios to a reference curve at the run's shots
# or dimension, interpolated in log-log, missing outside its stored points; the AF-seeded HCI curve only where the study has it
CRITERIA: dict[str, tuple[str, str]] = {
    "energy_for_the_shots": ("error_over_headline_error_at_the_same_shots",
                             "Error after rotation / fixed-$N$ headline error at the same shots"),
    "energy_for_the_dimension": ("error_over_hci_error_at_the_same_dimension",
                                 "Error after rotation / HCI (HF seed) error at the same dimension"),
    "energy_for_the_dimension_against_af_seeded_hci": ("error_over_af_seeded_hci_error_at_the_same_dimension",
                                                       "Error after rotation / HCI (AF seed) error at the same dimension"),
    "energy_for_the_dimension_against_the_headline": ("error_over_headline_error_at_the_same_dimension",
                                                      "Error after rotation / fixed-$N$ headline error at the same dimension"),
    "error_after_rotation": ("err_after", "Error after rotation (Ha)"),
    "shots_used": ("shots_used", "Shots used"),
    "dimension": ("dim", "Determinants diagonalized"),
    "rounds_run": ("rounds_used", "Rounds run"),
    "wall_time": ("t_end_to_end", "Wall time, sampling and processing (s)"),
    "wall_time_with_every_state_rebuild_charged": ("t_end_to_end_with_every_state_rebuild_charged",
                                                   "Wall time, every state rebuild charged, one-off setup not (s)"),
}
HCI_SEEDS = {"error_over_hci_error_at_the_same_dimension": "hf", "error_over_af_seeded_hci_error_at_the_same_dimension": "af"}   # -> HCI seed
WITHIN_TEN_PERCENT = (0.9, 1.11)      # an effect A / B inside this range is "within 10 %", beside every verdict
RELATIVE_TIE = 1e-9      # two runs whose criterion agrees to this (relative) are a tie: the same run, which stopped alike at both levels
POOLED = "pooled"        # the `system` of a line pooled over the study's systems (N2: its three geometries, 21 seeds)


def factors(study: Study) -> dict[str, Mapping[str, Any]]:
    """The declared factors by name: ``column``, ``label``, ``unit``, ``levels`` in order, ``reference`` and optional keys."""
    return {f["name"]: f for f in _section(study).get("factor", [])}


ADMISSION_COLUMN = "sector_admission_threshold"
# epsilon_2 names the threshold in Ha on the residual norm (owner, 2026-11-25), defined once in each caption or box that uses it
ADMISSION_DEFINITION ='$\\epsilon_2$: a sector is admitted when its residual norm, $\\sqrt{D_\\mathrm{res}}$, is above $\\epsilon_2$ (Ha)'


def admission_factor(study: Study) -> Mapping[str, Any] | None:
    """The declared factor of the sector admission threshold, if any."""
    return next((f for f in factors(study).values() if f["column"] == ADMISSION_COLUMN), None)


def admission_named_by_its_symbol(study: Study) -> bool:
    """Whether the texts write the admission threshold as $\\epsilon_2$ in Ha (the default), not $\\sqrt{\\epsilon_2}$: a study's admission
    factor may set ``symbol_names_the_square_root = false`` for the older notation."""
    factor = admission_factor(study)
    return factor is None or bool(factor.get("symbol_names_the_square_root", True))


def admission_symbol(study: Study) -> str:
    """The admission threshold's symbol in Ha as the texts write it: ``$\\epsilon_2$`` or ``$\\sqrt{\\epsilon_2}$``."""
    return "$\\epsilon_2$" if admission_named_by_its_symbol(study) else "$\\sqrt{\\epsilon_2}$"


def admission_text(study: Study, level: float) -> str:
    """An admission level (Ha^2, as the runs record it) as the texts write it: ``$\\epsilon_2 = 10^{-3}$ Ha`` or with the square root."""
    return f"${admission_symbol(study).strip('$')} = {square_root(level)}$ Ha"


def with_extension_levels(factor: Mapping[str, Any]) -> dict[str, Any]:
    """``factor`` with its ``extension_levels`` among its levels, largest value first like the declared thresholds."""
    levels = [*factor["levels"], *factor.get("extension_levels", [])]
    return dict(factor, levels=sorted(levels, key=float, reverse=True) if factor.get("extension_levels") else levels)


def allocation_scorers_drawn(study: Study) -> list[str] | None:
    """The shot allocation scorers the figures draw (``allocation_scorers_drawn``); None for every scorer. The tables keep every scorer."""
    return _section(study).get("allocation_scorers_drawn")


def drawn(frame: pd.DataFrame, study: Study) -> pd.DataFrame:
    """The rows of ``frame`` (runs or rounds, with ``scorer``) whose shot allocation scorer the figures draw."""
    scorers = allocation_scorers_drawn(study)
    return frame if scorers is None or "scorer" not in frame else frame[frame["scorer"].isin(scorers)]


def figure_factors(study: Study) -> dict[str, Mapping[str, Any]]:
    """:func:`factors` as the figures read them: the allocation scorer at the levels they draw (:func:`allocation_scorers_drawn`)."""
    scorers = allocation_scorers_drawn(study)
    return {name: dict(f, levels=[level for level in f["levels"] if level in scorers]) if scorers is not None and f["column"] == "scorer" else f
            for name, f in factors(study).items()}


def scorers_not_drawn_text(study: Study, frame: pd.DataFrame) -> str:
    """The caption sentence naming the scorers of ``frame`` (before :func:`drawn`) a figure does not draw; empty when there are none."""
    scorers = allocation_scorers_drawn(study)
    left_out = sorted(set(frame["scorer"].dropna()) - set(scorers)) if scorers is not None and "scorer" in frame else []
    if not left_out:
        return ""
    return (f" Not drawn (owner, 2026-11-23): the runs whose shots are allocated by {', '.join(scorer_style(s)[0] for s in left_out)}, "
            "the squared residual norm, a score in Ha$^2$; the tables keep them.")


def designs(study: Study) -> list[Mapping[str, Any]]:
    """The declared sub-designs (``name``, ``experiment``, ``factors``) with their run-table names, ``condition``, ``joined_conditions`` (more
    experiments whose runs are the design's own, e.g. one run folder per scorer) and ``extension_conditions``."""
    return [dict(d, condition=study.experiment(d["experiment"]).name,
                 joined_conditions=[study.experiment(e).name for e in d.get("joined_experiments", [])],
                 extension_conditions=[study.experiment(e).name for e in d.get("extension_experiments", [])])
            for d in _section(study).get("design", [])]


def factor_decisions(study: Study) -> list[Mapping[str, Any]]:
    """The declared decisions of ``kind = "factor"``: the levels of one factor compared in every design that varies it."""
    return _decisions_of_kind(study, ("factor",))


def factor_level(frame: pd.DataFrame, factor: Mapping[str, Any]) -> pd.Series:
    """Each run's declared level of ``factor``, missing for an undeclared value; a factor with ``values`` has one value per level and scorer."""
    values = frame[factor["column"]]
    out = pd.Series(None, index=frame.index, dtype=object)
    if "values" in factor:
        for scorer, by_level in factor["values"].items():
            for level, value in zip(factor["levels"], by_level):
                out[(frame["scorer"] == scorer) & is_level(values, value)] = level
        return out
    for level in factor["levels"]:
        out[is_level(values, level)] = level
    return out


def level_label(factor: Mapping[str, Any], level: Any) -> str:
    """A level as tables and legends write it: ``$\\epsilon_1 = 10^{-5}$ Ha``, ``$b = 100$``, a scorer by its name, a level declared by
    name (the score floor) as ``low score floor``."""
    if factor["column"] == "scorer":
        return scorer_style(level)[0]
    if "values" in factor or not isinstance(level, (int, float)):
        return f"{level} {factor['label'].lower()}"
    symbol = factor["label"].strip("$") if factor["label"].startswith("$") else None
    if factor.get("square_root_unit") and factor.get("symbol_names_the_square_root", True):
        # the symbol names the threshold in that unit: $\epsilon_2 = 10^{-3}$ Ha
        return f"${symbol} = {square_root(level)}$ {factor['square_root_unit']}"
    if factor.get("square_root_unit"):
        # the older notation: epsilon_2 by its square root alone, in Ha, not Ha^2
        return f"$\\sqrt{{{symbol}}} = {square_root(level)}$ {factor['square_root_unit']}"
    number = power_of_ten(float(level))
    unit = f" {factor['unit']}" if factor.get("unit") and factor["unit"] != "shots" else ""
    return f"${symbol} = {number}${unit}" if symbol else f"{factor['label']} ${number}${unit}"


def square_root(level: float) -> str:
    """The square root of a level to two figures, as :func:`power_of_ten` writes it: ``10^{-3}`` for 1e-6, ``3.2 \\times 10^{-4}`` for 1e-7."""
    return power_of_ten(float(f"{np.sqrt(float(level)):.2g}"))


def factorial_runs(study: Study, data: pd.DataFrame, headline: pd.DataFrame, hci: pd.DataFrame, *, extension: bool = False
                   ) -> pd.DataFrame:
    """The run table of the declared designs: per run its design, system, seed, factor levels (a column per factor), outcomes and CRITERIA.
    ``headline``: the stored fixed-N headline curve; ``hci``: the HCI table; ``extension``: the extension experiments' runs instead."""
    declared = {name: with_extension_levels(f) for name, f in factors(study).items()} if extension else factors(study)
    parts = []
    for design in designs(study):
        rows = data[data["condition"].isin(design["extension_conditions"] if extension else [design["condition"], *design["joined_conditions"]])].copy()
        if rows.empty:
            continue
        rows["design"] = design["name"]
        for name in design["factors"]:
            rows[name] = factor_level(rows, declared[name])
        parts.append(rows)
    if not parts:
        return pd.DataFrame()
    runs = pd.concat(parts, ignore_index=True)
    runs["system"] = runs["system"].astype(str)
    _check_the_levels(runs, study, extension=extension)
    runs = with_criteria(runs, headline, hci)
    keep = ["design", "condition", "system", "frame", "seed", "replicate", *dict.fromkeys(f for d in designs(study) for f in d["factors"]),
            "scorer", "stop_reason", *(c for c, _ in CRITERIA.values()), "err_before", "jsonl", "line"]
    return runs[[c for c in dict.fromkeys(keep) if c in runs]]


def _check_the_levels(runs: pd.DataFrame, study: Study, *, extension: bool) -> None:
    """Raises when a run is at a level no factor of its design declares, or an extension run at declared levels only."""
    for design in designs(study):
        if not (runs["design"] == design["name"]).any():      # no runs (the extension of another design): its factors are no columns
            continue
        # a run at a level no factor declares would pair with nothing: the declaration does not match the experiment
        stray = runs.loc[runs["design"] == design["name"], design["factors"]].isna().any(axis=1)
        if stray.any():
            raise ValueError(f"{design['name']}: {int(stray.sum())} runs at a level no factor of {design['factors']} declares")
        if extension:
            mine = runs[runs["design"] == design["name"]]
            at_an_extension_level = np.zeros(len(mine), bool)
            for name in design["factors"]:
                for level in factors(study)[name].get("extension_levels", []):
                    at_an_extension_level |= is_level(mine[name], level)
            if not at_an_extension_level.all():     # a run at declared levels only repeats a configuration of the complete grid
                raise ValueError(f"{design['name']}: {int((~at_an_extension_level).sum())} runs of its extension experiments at declared "
                                 "levels only (a configuration of the complete grid run again)")


def with_criteria(runs: pd.DataFrame, headline: pd.DataFrame, hci: pd.DataFrame) -> pd.DataFrame:
    """``runs`` with CRITERIA's ratios: the error after rotation over the headline's at its shots and dimension, over HCI's at its dimension."""
    runs = runs.copy()
    runs["system"] = runs["system"].astype(str)
    over = {"error_over_headline_error_at_the_same_shots": ("shots_used", "shots"),
            "error_over_headline_error_at_the_same_dimension": ("dim", "mean_dim")}
    for column in [*over, *HCI_SEEDS]:
        runs[column] = np.nan
    for system, index in runs.groupby("system").groups.items():
        rows = runs.loc[index]
        ref = headline[headline["system"].astype(str) == system] if len(headline) else headline
        for column, (x, curve_x) in over.items():
            if len(ref):
                runs.loc[index, column] = rows["err_after"].to_numpy(float) / log_log_interpolation(rows[x], ref[curve_x], ref["geom_mean"])
        if len(hci):
            for frame, at in rows.groupby("frame").groups.items():
                for column, seed in HCI_SEEDS.items():
                    curve = hci[(hci["system"].astype(str) == system) & (hci["frame"] == frame) & (hci["seed"] == seed)]
                    if len(curve):
                        runs.loc[at, column] = (runs.loc[at, "err_after"].to_numpy(float)
                                                / log_log_interpolation(runs.loc[at, "dim"], curve["dim"], curve["err"]))
    for column, _ in CRITERIA.values():
        if column not in runs:          # an outcome older records do not have
            runs[column] = np.nan
    return runs


def scored_criteria(runs: pd.DataFrame) -> list[str]:
    """The criteria with at least one scored run in ``runs``: a study without an AF-seeded HCI curve has no rows of that criterion."""
    return [name for name, (column, _) in CRITERIA.items() if column in runs and runs[column].notna().any()]


def level_pairs(factor: Mapping[str, Any]) -> list[tuple[Any, Any]]:
    """Every two declared levels as (A, B) of "A / B": first each level against the reference (B), then the other pairs in declared order."""
    pairs = [(b, a) if a == factor["reference"] else (a, b) for a, b in itertools.combinations(factor["levels"], 2)]
    return sorted(pairs, key=lambda pair: pair[1] != factor["reference"])


def matched_pairs(runs: pd.DataFrame, design: Mapping[str, Any], factor: str, a: Any, b: Any, criterion: str) -> pd.DataFrame:
    """Per system, seed and combination of the design's other factors: the criterion at levels ``a`` and ``b``, and ``present`` (both ran).
    With an ``extension`` column in ``runs``: ``extension``, whether either run is an extension run."""
    column = CRITERIA[criterion][0]
    rows = runs[runs["design"] == design["name"]]
    keys = ["system", "seed", *(f for f in design["factors"] if f != factor)]

    def at(level: Any, value: str = column) -> pd.Series:
        side = rows[rows[factor] == level]
        if side.duplicated(keys).any():
            raise ValueError(f"{design['name']}: several runs share {keys} at {factor} = {level}; one run per seed and configuration")
        return side.set_index(keys)[value]

    side_a, side_b = at(a).astype(float), at(b).astype(float)
    pairs = pd.concat({"a": side_a, "b": side_b}, axis=1)
    pairs["present"] = pairs.index.isin(side_a.index) & pairs.index.isin(side_b.index)
    if "extension" in rows:
        flags = pd.concat({"a": at(a, "extension"), "b": at(b, "extension")}, axis=1).reindex(pairs.index)
        pairs["extension"] = flags.eq(True).any(axis=1)
    return pairs.reset_index()


def _student_t_half_width(values: pd.Series | np.ndarray) -> float:
    """The half width of the 95 % Student t interval of the mean of ``values``; NaN for fewer than two."""
    n = len(values)
    return float(stats.t.ppf(.975, n - 1) * values.std(ddof=1) / np.sqrt(n)) if n > 1 else np.nan


def _systems_with_runs(study: Study, runs: pd.DataFrame) -> list[str]:
    """The study's systems that have runs in ``runs``, in the declared order."""
    return [s for s in study.systems if s in set(runs["system"])] if len(runs) else []


def _scopes(pairs: pd.DataFrame, systems: list[str]) -> list[tuple[str, pd.DataFrame]]:
    """The pairs of each system, then all of them as POOLED when there are several systems."""
    return [(s, pairs[pairs["system"] == s]) for s in systems] + ([(POOLED, pairs)] if len(systems) > 1 else [])


def _within_ten_percent(effect: float) -> bool:
    """Whether an effect A / B lies within WITHIN_TEN_PERCENT."""
    return bool(WITHIN_TEN_PERCENT[0] <= effect <= WITHIN_TEN_PERCENT[1])


def paired_effect_of_levels(pairs: pd.DataFrame, units: list[str]) -> tuple[dict[str, Any], pd.Series]:
    """The effect A / B = exp(mean over units of d), d a unit's mean log(A) - log(B), its Student t interval and sign-flip p; and each d.
    ``units``: the independent unit's columns. Ties, missing and unscored pairs are counted; a value at or below zero leaves no effect."""
    scored = pairs[pairs["present"] & pairs["a"].notna() & pairs["b"].notna()]
    nonpositive = int(((scored["a"] <= 0) | (scored["b"] <= 0)).sum())
    out = {"pairs": len(scored), "missing_combinations": int((~pairs["present"]).sum()),
           "pairs_not_scored": int((pairs["present"] & (pairs["a"].isna() | pairs["b"].isna())).sum()), "nonpositive": nonpositive}
    tie = np.isclose(scored["a"], scored["b"], rtol=RELATIVE_TIE, atol=0)
    out.update({"a_lower": int(((scored["a"] < scored["b"]) & ~tie).sum()), "equal": int(tie.sum()),
                "a_higher": int(((scored["a"] > scored["b"]) & ~tie).sum())})
    empty = {"units": 0, "effect": np.nan, "low": np.nan, "high": np.nan, "p": np.nan, "p_floor": np.nan,
             "spread_p10": np.nan, "spread_p50": np.nan, "spread_p90": np.nan}
    if nonpositive or scored.empty:
        return {**out, **empty}, pd.Series(dtype=float)
    difference = np.log(scored["a"]) - np.log(scored["b"])
    per_unit = difference.groupby([scored[u] for u in units]).mean()
    n, mean = len(per_unit), float(per_unit.mean())
    half = _student_t_half_width(per_unit)
    combinations =[c for c in scored.columns if c not in ("seed", "a", "b", "present")]
    # the spread: percentiles over the matched combinations of each one's own A / B, its geometric mean over the seeds
    per_combination = np.exp(difference.groupby([scored[c] for c in combinations]).mean()) if combinations else np.exp(difference)
    test = sign_flip_p(per_unit.to_numpy())
    out.update({"units": n, "effect": float(np.exp(mean)), "low": float(np.exp(mean - half)), "high": float(np.exp(mean + half)),
                "p": test["p"], "p_floor": test["floor"],
                **{f"spread_p{q}": float(np.percentile(per_combination, q)) for q in (10, 50, 90)}})
    return out, per_unit


def verdict(effect: Mapping[str, Any]) -> str:
    """"A better" when the interval of A / B lies below 1, "B better" above, else "not separated"; or why there is no interval."""
    low, high = effect.get("low", np.nan), effect.get("high", np.nan)
    if effect.get("nonpositive"):
        return "not computable"
    if not effect.get("pairs"):
        return "no pair scored"
    if not (np.isfinite(low) and np.isfinite(high)):
        return "one seed"
    return "A better" if high < 1 else "B better" if low > 1 else "not separated"


def verdict_over_systems(by_system: Mapping[str, str]) -> str:
    """One comparison's verdict over the systems: better, better or not separated, or not separated everywhere; else each system's."""
    found = set(by_system.values())
    for side in ("A", "B"):
        if found == {f"{side} better"}:
            return f"{side} better everywhere"
    if found == {"not separated"}:
        return "not separated everywhere"
    for side in ("A", "B"):
        if found == {f"{side} better", "not separated"}:
            return f"{side} better or not separated everywhere"
    return "depends on the system: " + "; ".join(f"{system}: {v}" for system, v in by_system.items())


def factor_effects(runs: pd.DataFrame, study: Study, decision: Mapping[str, Any], *, extension: pd.DataFrame | None = None
                   ) -> tuple[pd.DataFrame, pd.DataFrame]:
    """One factor decision's effects per design, pair of levels, criterion and system, then pooled, then within each ``split_by`` level;
    and each unit's log difference. ``p_bh`` over the unsplit and the split rows apart; ``extension``: only pairs holding an extension run."""
    declared = factors(study)
    name = decision["factor"]
    if extension is not None:
        runs = pd.concat([runs.assign(extension=False), extension.assign(extension=True)], ignore_index=True)
        declared = {n: with_extension_levels(f) for n, f in declared.items()}
    systems = _systems_with_runs(study, runs)
    rows, seeds = [], []
    for design in designs(study):
        if name not in design["factors"] or not (runs["design"] == design["name"]).any():
            continue
        if extension is not None and not (extension["design"] == design["name"]).any():
            continue
        splits = [None, *(s for s in decision.get("split_by", []) if s in design["factors"])]
        criteria = scored_criteria(runs[runs["design"] == design["name"]])
        for (a, b), criterion, split in itertools.product(level_pairs(declared[name]), criteria, splits):
            pairs = matched_pairs(runs, design, name, a, b, criterion)
            if extension is not None:
                pairs = pairs[pairs.pop("extension")]
            for split_level in (declared[split]["levels"] if split else [None]):
                within = pairs[pairs[split] == split_level] if split else pairs
                if extension is not None and within.empty:
                    continue
                for system, these in _scopes(within, systems):
                    if extension is not None and these.empty:
                        continue
                    effect, per_unit = paired_effect_of_levels(these, ["system", "seed"])
                    row = {"decision": decision["name"], "design": design["name"], "factor": name, "level_a": a, "level_b": b,
                           "criterion": criterion, "system": system, "split_factor": split, "split_level": split_level, **effect,
                           "verdict": verdict(effect), "within_ten_percent": _within_ten_percent(effect["effect"])}
                    rows.append(row)
                    if split is None and system != POOLED:
                        seeds.extend({**{k: row[k] for k in ("decision", "design", "factor", "level_a", "level_b", "criterion", "system")},
                                      "seed": seed, "log_difference": float(d)} for (_, seed), d in per_unit.items())
    effects = pd.DataFrame(rows)
    if len(effects):
        effects["p_bh"] = np.nan
        for split, index in effects.groupby(effects["split_factor"].notna()).groups.items():
            effects.loc[index, "p_bh"] = bh_adjust(effects.loc[index, "p"].to_numpy())
    return effects, pd.DataFrame(seeds)


def verdicts_over_systems(effects: pd.DataFrame) -> pd.DataFrame:
    """One row per design, comparison and criterion of ``effects`` (unsplit, per system): each system's verdict and the verdict over them."""
    main = effects[effects["split_factor"].isna() & (effects["system"] != POOLED)]
    keys = [k for k in ("decision", "design", "comparison", "level_a", "level_b", "criterion") if k in main]      # comparison: policy's
    rows = []
    for key, g in main.groupby(keys, sort=False, dropna=False):
        rows.append({**dict(zip(keys, key)), "over_the_systems": verdict_over_systems(dict(zip(g["system"], g["verdict"])))})
    return pd.DataFrame(rows)


def with_every_state_rebuild_charged(data: pd.DataFrame, output: Path) -> pd.DataFrame:
    """``data`` with the wall time plus the state rebuilds read from the shared cache, minus the one-off setup built for later calls (s).
    Unlike the measured time, it does not depend on the order the runs ran in."""
    column = CRITERIA["wall_time_with_every_state_rebuild_charged"][0]
    metrics, links = read(output, "round_metrics"), read(output, "round_run_links")
    if metrics.empty or links.empty or "rebuild_cache" not in metrics or "t_setup_not_read_from_the_cache" not in data:
        return data.assign(**{column: np.nan})
    read_from_the_cache = metrics[metrics["rebuild_cache"] == "hit"].groupby("run")["rebuild_seconds_total"].sum()
    seconds = links[["jsonl", "line"]].assign(rebuild_seconds_read_from_the_cache=links["run"].map(read_from_the_cache).fillna(0.0).to_numpy())
    data = data.drop(columns=["rebuild_seconds_read_from_the_cache"], errors="ignore").merge(seconds, on=["jsonl", "line"], how="left",
                                                                                              validate="many_to_one")
    data[column] = data["t_end_to_end"] + data["rebuild_seconds_read_from_the_cache"] - data["t_setup_not_read_from_the_cache"]
    return data


def run(study: Study, runs: pd.DataFrame, *, output_dir: str | Path | None = None) -> None:
    """Writes a report's decision tables after the benchmark: the grid's runs and effects, benchmark curves, every setting, setting
    diagnostics, arm decisions and error bounds, each when declared."""
    spec = _section(study)
    if not designs(study) and not spec.get("arms"):
        return
    output = Path(output_dir or study.output_dir)
    data, headline, hci = prepare(runs, study), role_curves(read(output, "cells"), "headline"), read(output, "hci")
    data = with_every_state_rebuild_charged(data, output)
    (output / "csv").mkdir(parents=True, exist_ok=True)
    if designs(study):
        _write_the_factorial_grid(study, runs, data, headline, hci, output)
    if spec.get("arms"):
        _write_the_arm_decisions(study, data, headline, hci, output)
    if spec.get("error_bound_lines"):
        # each run's own bound for the epsilon_2 figures, cached per run under the report's cache
        report_bounds(study, output).to_csv(output / "csv" / "error_bound_runs.csv", index=False)


def _write_stacked(frames: list[pd.DataFrame], path: Path) -> None:
    """Writes ``frames`` stacked into one csv file, an empty one when there are none."""
    (pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()).to_csv(path, index=False)


def _write_the_factorial_grid(study: Study, runs: pd.DataFrame, data: pd.DataFrame, headline: pd.DataFrame, hci: pd.DataFrame,
                              output: Path) -> None:
    """Writes the grid's run tables and decision effects, then its benchmark curves, every-setting table and setting diagnostics."""
    table = factorial_runs(study, data, headline, hci)
    table.to_csv(output / "csv" / "factorial_runs.csv", index=False)
    _write_stacked([*(factor_effects(table, study, decision)[0] for decision in factor_decisions(study)),
                    *(policy_effects(table, study, decision) for decision in policy_decisions(study))],
                   output / "csv" / "factorial_decision_effects.csv")
    extension = _write_the_extension(study, table, data, headline, hci, output)
    every_run = pd.concat([table.assign(extension=False), extension.assign(extension=True)], ignore_index=True)
    ratios = _write_the_benchmark_curves(study, runs, every_run, output) if benchmark_curves.declared(study) else pd.DataFrame()
    if _section(study).get("every_setting_table"):
        every_setting(study, every_run, ratios).to_csv(output / "csv" / "factorial_every_setting.csv", index=False)
    if setting_diagnostics.groups(study):
        _write_the_setting_diagnostics(study, every_run, output)


def _write_the_extension(study: Study, table: pd.DataFrame, data: pd.DataFrame, headline: pd.DataFrame, hci: pd.DataFrame,
                         output: Path) -> pd.DataFrame:
    """The extension experiments' run table, written with the effects of their pairs for each factor with extension levels."""
    if not any(d["extension_conditions"] for d in designs(study)):
        return pd.DataFrame()
    extension = factorial_runs(study, data, headline, hci, extension=True)
    extension.to_csv(output / "csv" / "factorial_extension_runs.csv", index=False)
    results = [factor_effects(table, study, decision, extension=extension)[0] for decision in factor_decisions(study)
               if factors(study)[decision["factor"]].get("extension_levels")] if len(extension) else []
    _write_stacked(results, output / "csv" / "factorial_extension_decision_effects.csv")
    return extension


def _write_the_benchmark_curves(study: Study, runs: pd.DataFrame, every_run: pd.DataFrame, output: Path) -> pd.DataFrame:
    """Writes the baselines' curve points and each run's error over theirs, and returns the latter."""
    # a baseline table's errors are checked against this report's exact energies
    exact = runs.groupby(runs["system"].astype(str))["E_ref"].first().to_dict() if "E_ref" in runs else None
    curves = benchmark_curves.curves(study, output, exact)
    curves.to_csv(output / "csv" / "benchmark_curves.csv", index=False)
    ratios = benchmark_curves.ratios(every_run, curves, list(benchmark_curves.declared(study)))
    ratios.to_csv(output / "csv" / "factorial_benchmark_ratios.csv", index=False)
    return ratios


def _write_the_setting_diagnostics(study: Study, every_run: pd.DataFrame, output: Path) -> None:
    """Writes the declared settings' state rows, run checks, round-score histograms and, when asked, the state rows by round."""
    states, checks, histogram, by_round = setting_diagnostics.compute(study, every_run, output)
    states.to_csv(output / "csv" / "setting_diagnostics_states.csv", index=False)
    checks.to_csv(output / "csv" / "setting_diagnostics_runs.csv", index=False)
    histogram.to_csv(output / "csv" / "setting_diagnostics_score_histogram.csv", index=False)
    if any(g.get("remaining_exact_weight_per_round") for g in setting_diagnostics.groups(study)):
        by_round.to_csv(output / "csv" / "setting_diagnostics_states_by_round.csv", index=False)


def _write_the_arm_decisions(study: Study, data: pd.DataFrame, headline: pd.DataFrame, hci: pd.DataFrame, output: Path) -> None:
    """Writes the paired arm decisions' effects and, for a decision that asks, whether two arms sampled the same determinants."""
    arms = arm_runs(study, data, headline, hci)
    _write_stacked([arm_effects(arms, study, decision) for decision in decisions(study) if decision["kind"] == "paired"],
                   output / "csv" / "arm_decision_effects.csv")
    same = [same_sampled_determinants(arms, decision) for decision in decisions(study) if decision.get("same_samples")]
    if same:
        pd.concat(same, ignore_index=True).to_csv(output / "csv" / "arm_decision_same_samples.csv", index=False)


@analysis_step(position=110)
def step_of_a_report(inputs: ReportInputs) -> None:
    """The decisions of the runs that end by a threshold."""
    run(inputs.study, inputs.runs, output_dir=inputs.output)


# ── the rule from the verdicts to a pick, and each option against the stored headline ──

# step 1: they must agree (a conflict is not separated); against both HCI curves where the study has two ([2Fe-2S]), each one counts
ENERGY_CRITERIA = ("energy_for_the_shots", "energy_for_the_dimension", "energy_for_the_dimension_against_af_seeded_hci")
# step 2: the quantum and the classical cost, likewise; the measured wall time depends on the run order, so it is read, not picked by
COST_CRITERIA =("shots_used", "wall_time_with_every_state_rebuild_charged")


def _side(verdicts: list[str]) -> str | None:
    """"A" or "B" when at least one of ``verdicts`` separates the two and none points the other way; else None."""
    sides = {{"A better": "A", "B better": "B"}.get(v) for v in verdicts} - {None}
    return sides.pop() if len(sides) == 1 else None


def preferred_level(effects: pd.DataFrame, factor: Mapping[str, Any], a: Any, b: Any) -> tuple[Any, int]:
    """(The preferred level of ``a`` and ``b``, the step that chose it) on one system's and design's unsplit rows of ``effects``.
    1: the energy criteria separate them; 2: else the cost criteria; 3: else the lower ``rank_by_least_work``, None for equal ranks."""
    rows = effects[decided_pair(effects, a, b)]
    flipped = rows.empty
    if flipped:
        rows = effects[decided_pair(effects, b, a)]
    by = dict(zip(rows["criterion"], rows["verdict"]))
    for step, criteria in ((1, ENERGY_CRITERIA), (2, COST_CRITERIA)):
        side = _side([by.get(c, "") for c in criteria])
        if side:
            return ((a, b) if not flipped else (b, a))[side == "B"], step
    rank = dict(zip(factor["levels"], factor.get("rank_by_least_work", range(len(factor["levels"])))))
    return (None if rank[a] == rank[b] else a if rank[a] < rank[b] else b), 3


def decided_pair(effects: pd.DataFrame, a: Any, b: Any) -> np.ndarray:
    """The rows of ``effects`` that compare ``a`` (as A) with ``b`` (as B)."""
    return is_level(effects["level_a"], a) & is_level(effects["level_b"], b)


def picks(effects: pd.DataFrame, study: Study, decision: Mapping[str, Any]) -> pd.DataFrame:
    """Per design and system: the rule's choice between every two levels (``pairwise``) and the level preferred to all others (``pick``)."""
    factor = factors(study)[decision["factor"]]
    main = effects[(effects["decision"] == decision["name"]) & effects["split_factor"].isna() & (effects["system"] != POOLED)]
    rows = []
    for (design, system), g in main.groupby(["design", "system"], sort=False):
        chosen = {(a, b): preferred_level(g, factor, a, b) for a, b in level_pairs(factor)}
        winners = [level for level in factor["levels"]
                   if all(choice == level for (a, b), (choice, _) in chosen.items() if level in (a, b))]
        # a level as the study writes it: epsilon_2 in Ha when its symbol names the square root, else as stored
        named = (lambda v: tick_label(factor, v)) if factor.get("square_root_unit") and factor.get("symbol_names_the_square_root", True) else str
        rows.append({"decision": decision["name"], "design": design, "system": system, "pick": winners[0] if winners else None,
                     "pairwise": "; ".join(f"{named(a)} vs {named(b)}: {'the owner chooses' if c is None else named(c)} (step {s})"
                                           for (a, b), (c, s) in chosen.items())})
    return pd.DataFrame(rows)


def shots_factor(design: Mapping[str, Any], study: Study) -> str:
    """The design's factor of b, the shots its policy gives one state per round: the variable each figure curve runs through."""
    declared = factors(study)
    return next(f for f in design["factors"] if declared[f]["column"] == "shots_per_round_policy_fixed_shots")


def epsilon_1_factor(design: Mapping[str, Any], study: Study) -> str | None:
    """The design's factor of epsilon_1, if it varies it: its levels of one setting are the same runs stopped at different rounds."""
    declared = factors(study)
    return next((f for f in design["factors"] if declared[f]["column"] == EPSILON_1), None)


def _factors_by_column(design: Mapping[str, Any], declared: Mapping[str, Mapping[str, Any]]) -> dict[str, str]:
    """The design's factors by their run column."""
    return {declared[f]["column"]: f for f in design["factors"]}


# a run's bound at probability 1 - gamma (sqdlab.error_bound_runs.FIGURE_BOUND), when its report draws the bound's lines
ERROR_BOUND = "error_bound"


def with_error_bounds(runs: pd.DataFrame, output: Path) -> pd.DataFrame:
    """``runs`` with each run's bound (:data:`ERROR_BOUND`, Ha) and admission certificate (``admission_certificate``, Ha) from
    csv/error_bound_runs.csv, by its post-processing record; unchanged when the report has none."""
    bounds = read(output, "error_bound_runs")
    if bounds.empty or not {"jsonl", "line"} <= set(runs):
        return runs
    columns = bounds[["jsonl", "line", FIGURE_BOUND, "E_adm_certificate"]].rename(columns={FIGURE_BOUND: ERROR_BOUND,
                                                                                            "E_adm_certificate": "admission_certificate"})
    return runs.drop(columns=[ERROR_BOUND, "admission_certificate"], errors="ignore").merge(columns, on=["jsonl", "line"], how="left",
                                                                                           validate="many_to_one")


def figure_point(runs: pd.DataFrame) -> dict[str, float]:
    """One decision-figure point over ``runs``: the error's figure mean with its one-SD bar, shots and dimension means with SDs, bounds."""
    error = figure_error_mean(runs["err_after"].to_numpy(float))
    point = {"error_after_rotation": error["error_mean"], "error_after_rotation_low": error["error_low"],
             "error_after_rotation_high": error["error_high"], "shots_used": float(runs["shots_used"].mean()),
             "shots_used_sd": float(runs["shots_used"].std(ddof=1)), "dimension": float(runs["dim"].mean()),
             "dimension_sd": float(runs["dim"].std(ddof=1))}
    if ERROR_BOUND in runs:       # the bound's figure mean over the runs that have one (csv/error_bound_runs.csv merged in)
        point.update(error_bound=figure_error_mean(runs[ERROR_BOUND].dropna().to_numpy(float))["error_mean"],
                     error_bound_runs=int(runs[ERROR_BOUND].notna().sum()))
    return point


def level_curves(runs: pd.DataFrame, study: Study, decision: Mapping[str, Any]) -> pd.DataFrame:
    """Per design varying the decision's factor, system, level and b: :func:`figure_point`, and the ratio to the headline at the run's shots
    over the seeds (``headline_ratio``, its 95 % interval, and ``against_headline``: below, above, not separated or not compared)."""
    name = decision["factor"]
    rows = []
    for design in designs(study):
        mine = runs[runs["design"] == design["name"]]
        if name not in design["factors"] or mine.empty:
            continue
        along = shots_factor(design, study)
        keys = ["system", name] + ([along] if along != name else [])
        for key, g in mine.groupby(keys, sort=False):
            system, level, b = key[0], key[1], key[-1]      # b is the level itself when the decision's factor is b
            ratio = np.log(g["error_over_headline_error_at_the_same_shots"])
            per_seed = ratio.groupby(g["seed"]).mean().dropna()
            n = len(per_seed)
            half = _student_t_half_width(per_seed)
            low, high = np.exp(per_seed.mean() - half), np.exp(per_seed.mean() + half)
            rows.append({"decision": decision["name"], "design": design["name"], "system": system, "level": level, "b": b,
                         "runs": len(g), **figure_point(g),
                         "seeds_against_headline": n, "runs_against_headline": int(ratio.notna().sum()),
                         "headline_ratio": float(np.exp(per_seed.mean())) if n else np.nan, "headline_ratio_low": low, "headline_ratio_high": high,
                         "against_headline": _against_headline(n, low, high)})
    return pd.DataFrame(rows)


def _against_headline(seeds: int, low: float, high: float) -> str:
    """Where a curve point's interval of the ratio to the headline lies: below or above 1, not separated, or why not compared."""
    if not seeds:
        return "no headline data"
    if seeds < 2:
        return "one seed"
    return "below" if high < 1 else "above" if low > 1 else "not separated"


def beats_the_headline(curves: pd.DataFrame) -> pd.DataFrame:
    """Per design, system and level (a curve): where it beats the stored headline, ``always``, ``never`` or ``over b = ...``; uncompared apart."""
    rows = []
    for (design, system, level), g in curves.groupby(["design", "system", "level"], sort=False):
        compared = g[g["against_headline"] != "no headline data"]
        below = compared[compared["against_headline"] == "below"]
        verdict = ("no headline data" if compared.empty else "always" if len(below) == len(compared) else "never" if below.empty
                   else "over " + ", ".join(f"b = {b:g} ({s:.2g} shots)" for b, s in zip(below["b"], below["shots_used"])))
        rows.append({"design": design, "system": system, "level": level, "beats_the_headline": verdict,
                     "not_compared": ", ".join(f"b = {b:g}" for b in g.loc[g["against_headline"] == "no headline data", "b"])})
    return pd.DataFrame(rows)


# ── the policy decision: two shot policies, which share no b ──

# "every b": every b of one policy against every b of the other, on the reference scales only; "best b": each policy at its b of the
# lowest median criterion (the cost criteria at the b of the energy for the shots)
POLICY_COMPARISONS = {"every b": ENERGY_CRITERIA, "best b": (*ENERGY_CRITERIA, *COST_CRITERIA, "wall_time")}     # the measured one: read only


def policy_decisions(study: Study) -> list[Mapping[str, Any]]:
    """The declared decisions of kind policy: two designs (``designs``) differing in shot policy, the second at each ``each_level_of`` level."""
    return _decisions_of_kind(study, ("policy",))


def best_b(rows: pd.DataFrame, keys: list[str], by: str) -> pd.DataFrame:
    """Per combination of ``keys``: the ``b`` whose median over the seeds of ``by`` is the lowest (none where no b is scored)."""
    medians = rows.groupby([*keys, "b"], dropna=False)[by].median().reset_index()
    medians = medians[medians[by].notna()]
    return medians.loc[medians.groupby(keys, dropna=False)[by].idxmin(), [*keys, "b"]]


def policy_pairs(runs: pd.DataFrame, study: Study, decision: Mapping[str, Any], criterion: str, comparison: str,
                 level: Any = None) -> pd.DataFrame:
    """One policy comparison's pairs as :func:`matched_pairs` gives them, with each side's b; the second design at ``level``."""
    by_name = {d["name"]: d for d in designs(study)}
    first, second = (by_name[name] for name in decision["designs"])
    shared = [f for f in first["factors"] if f in second["factors"]]
    column, chooser = CRITERIA[criterion][0], CRITERIA[criterion if criterion in ENERGY_CRITERIA else "energy_for_the_shots"][0]
    keys = ["system", "seed", *shared]

    def side(design: Mapping[str, Any], at: Any) -> pd.DataFrame:
        rows = runs[runs["design"] == design["name"]]
        if at is not None:
            rows = rows[is_level(rows[decision["each_level_of"]], at)]
        rows = rows[[*dict.fromkeys([*keys, shots_factor(design, study), column, chooser])]].rename(
            columns={shots_factor(design, study): "b"})
        if comparison == "best b":
            rows = rows.merge(best_b(rows, ["system", *shared], chooser), on=["system", *shared, "b"])
        return rows.rename(columns={column: "value"})[[*keys, "b", "value"]]

    a, b = side(first, None), side(second, level)
    pairs = a.merge(b, on=keys, how="outer", suffixes=("_a", "_b"), indicator=True)
    pairs["present"] = pairs.pop("_merge") == "both"
    pairs = pairs.rename(columns={"value_a": "a", "value_b": "b"})
    return pairs[[*keys, "b_a", "b_b", "a", "b", "present"]]


def policy_effects(runs: pd.DataFrame, study: Study, decision: Mapping[str, Any]) -> pd.DataFrame:
    """The policy decision's effects in :func:`factor_effects`'s rows, first design (A) against second (B), per comparison, level,
    criterion and system, then pooled; ``p_bh`` within the decision."""
    each = decision.get("each_level_of")
    levels = factors(study)[each]["levels"] if each else [None]
    systems = _systems_with_runs(study, runs)
    rows = []
    for comparison, criteria in POLICY_COMPARISONS.items():
        for level, criterion in itertools.product(levels, [c for c in criteria if c in scored_criteria(runs)]):
            pairs = policy_pairs(runs, study, decision, criterion, comparison, level)
            for system, these in _scopes(pairs, systems):
                effect, _ = paired_effect_of_levels(these, ["system", "seed"])
                rows.append({"decision": decision["name"], "design": "both", "factor": "shot_policy", "comparison": comparison,
                             "level_a": decision["designs"][0],
                             "level_b": decision["designs"][1] + (f" at the {level} {factors(study)[each]['label'].lower()}" if each else ""),
                             "criterion": criterion, "system": system, "split_factor": None, "split_level": None, **effect,
                             "verdict": verdict(effect), "within_ten_percent": _within_ten_percent(effect["effect"])})
    effects = pd.DataFrame(rows)
    if len(effects):
        effects["p_bh"] = bh_adjust(effects["p"].to_numpy())
    return effects


def policy_picks(effects: pd.DataFrame, decision: Mapping[str, Any]) -> pd.DataFrame:
    """The rule between the two policies per system and level, at the best b, where the cost is compared; step 3 by the decision's ranks."""
    mine = effects[(effects["decision"] == decision["name"]) & (effects["comparison"] == "best b") & (effects["system"] != POOLED)]
    option = {"levels": list(decision["designs"]), "rank_by_least_work": decision.get("rank_by_least_work", [0, 0])}
    rows = []
    for (system, level_b), g in mine.groupby(["system", "level_b"], sort=False):
        by = g.assign(level_b=decision["designs"][1])
        choice, step = preferred_level(by, option, *decision["designs"])
        rows.append({"decision": decision["name"], "system": system, "level_b": level_b, "comparison": "best b",
                     "pick": "the owner chooses" if choice is None else choice if choice == decision["designs"][0] else level_b, "step": step})
    return pd.DataFrame(rows)


# ── the first runs: the declared arms, their paired effects, and whether two arms sampled the same determinants ──

def arm_runs(study: Study, data: pd.DataFrame, headline: pd.DataFrame, hci: pd.DataFrame) -> pd.DataFrame:
    """The runs of every declared arm with the criteria, one row per arm and run, and their sampling call's ``sds_file``."""
    arms = _section(study).get("arms", {})
    rows = pd.concat([arm_rows(study, data, arm) for arm in arms], ignore_index=True) if arms else pd.DataFrame()
    if rows.empty:
        return rows
    rows = with_criteria(rows, headline, hci)
    keep = ["arm", "condition", "system", "frame", "seed", "replicate", "scorer", "stop_reason", *(c for c, _ in CRITERIA.values()), "err_before",
            "sds_file", "sample_jsonl", "jsonl", "line"]
    return rows[[c for c in dict.fromkeys(keep) if c in rows]]


def arm_pairs(arms: pd.DataFrame, arm_a: str, arm_b: str, column: str) -> pd.DataFrame:
    """Two arms' runs paired by system and seed (the first runs' arms share their seeds), as :func:`matched_pairs` gives them."""
    def side(arm: str) -> pd.Series:
        rows = arms[arms["arm"] == arm]
        if rows.duplicated(["system", "seed"]).any():
            raise ValueError(f"arm {arm}: several runs share a system and seed")
        return rows.set_index(["system", "seed"])[column].astype(float)

    a, b = side(arm_a), side(arm_b)
    pairs = pd.concat({"a": a, "b": b}, axis=1)
    pairs["present"] = pairs.index.isin(a.index) & pairs.index.isin(b.index)
    return pairs.reset_index()


def direction(effect: float) -> str | None:
    """What one seed can say: A lower, equal (to RELATIVE_TIE) or higher than B; None without an effect."""
    if not np.isfinite(effect):
        return None
    return "equal" if abs(np.log(effect)) <= RELATIVE_TIE else "A lower" if effect < 1 else "A higher"


def arm_effects(arms: pd.DataFrame, study: Study, decision: Mapping[str, Any]) -> pd.DataFrame:
    """A paired arm decision per series, two arms (A the later declared), criterion and system, then pooled: effect, verdict, direction."""
    systems = _systems_with_runs(study, arms)
    rows = []
    for series in decision["series"]:
        for i, j in itertools.combinations(range(len(series["arms"])), 2):
            arm_a, arm_b = series["arms"][j], series["arms"][i]
            for criterion in scored_criteria(arms[arms["arm"].isin([arm_a, arm_b])]):
                pairs = arm_pairs(arms, arm_a, arm_b, CRITERIA[criterion][0])
                for system, these in _scopes(pairs, systems):
                    effect, _ = paired_effect_of_levels(these, ["system", "seed"])
                    rows.append({"decision": decision["name"], "series": series["label"], "level_a": decision["levels"][j],
                                 "level_b": decision["levels"][i], "arm_a": arm_a, "arm_b": arm_b, "criterion": criterion, "system": system,
                                 **effect, "verdict": verdict(effect), "direction": direction(effect["effect"]),
                                 "within_ten_percent": _within_ten_percent(effect["effect"])})
    effects = pd.DataFrame(rows)
    if len(effects):
        effects["p_bh"] = bh_adjust(effects["p"].to_numpy())
    return effects


def sampled_determinants_file(row: Mapping[str, Any]) -> Path | None:
    """The sampled-determinant file of a run: ``sds_file`` in its sampling record's folder (or below it, as the driver nests them)."""
    if not row.get("sds_file") or not row.get("sample_jsonl"):
        return None
    folder = REPO_ROOT / Path(row["sample_jsonl"]).parent
    return next((p for p in (folder / row["sds_file"], *folder.rglob(row["sds_file"])) if p.is_file()), None)


def same_sampled_determinants(arms: pd.DataFrame, decision: Mapping[str, Any]) -> pd.DataFrame:
    """Per series, two arms, system and seed: whether their sampled-determinant files are identical, hold the same set, and the counts."""
    rows = []
    for series in decision["series"]:
        for i, j in itertools.combinations(range(len(series["arms"])), 2):
            arm_a, arm_b = series["arms"][j], series["arms"][i]
            a, b = (arms[arms["arm"] == arm].set_index(["system", "seed"]) for arm in (arm_a, arm_b))
            for system, seed in sorted(set(a.index) | set(b.index), key=str):
                files = [sampled_determinants_file(side.loc[(system, seed)]) if (system, seed) in side.index else None for side in (a, b)]
                row = {"decision": decision["name"], "series": series["label"], "arm_a": arm_a, "arm_b": arm_b, "system": system,
                       "seed": seed, "present": all(files)}
                if all(files):
                    determinants = [set(f.read_text().splitlines()) - {""} for f in files]
                    row.update(identical_files=files[0].read_bytes() == files[1].read_bytes(), same_determinants=determinants[0] == determinants[1],
                               determinants_a=len(determinants[0]), determinants_b=len(determinants[1]),
                               only_in_a=len(determinants[0] - determinants[1]), only_in_b=len(determinants[1] - determinants[0]))
                rows.append(row)
    return pd.DataFrame(rows)


# ── the configurations: which reach a target error, and the fronts ──

TARGET_ERRORS_HA = (1.6e-3, 1e-4, 1e-5)      # chemical accuracy, 0.1 mHa and 0.01 mHa, after rotation
# axis -> (the configurations' column, the criteria read on it)
FRONT_AXES: dict[str, tuple[str, tuple[str, ...]]] = {"shots": ("mean_shots_used", ("energy_for_the_shots",)),
              "dimension": ("mean_dimension", ("energy_for_the_dimension", "energy_for_the_dimension_against_af_seeded_hci",
                                                 "energy_for_the_dimension_against_the_headline"))}


def geometric_interval(values: pd.Series) -> tuple[float, float, float, int]:
    """The geometric mean over the seeds, its 95 % Student t interval on the logs, and the seeds; missing where a value is not positive."""
    x = values.dropna().to_numpy(float)
    if not len(x) or (x <= 0).any():
        return np.nan, np.nan, np.nan, len(x)
    z = np.log(x)
    half = _student_t_half_width(z)
    return float(np.exp(z.mean())), float(np.exp(z.mean() - half)), float(np.exp(z.mean() + half)), len(z)


def configuration_text(row: Mapping[str, Any], design: Mapping[str, Any]) -> str:
    """A configuration as one string, its design and factor levels: the same in every study, so systems' configurations match."""
    return "; ".join([design["name"], *(f"{f} = {row[f]}" for f in design["factors"])])


def configurations(runs: pd.DataFrame, study: Study) -> pd.DataFrame:
    """Per design, system and configuration over its seeds: mean shots and dimension, median rounds, the error's and each reference
    scale's geometric mean with its interval, and the seeds reaching each of TARGET_ERRORS_HA."""
    rows = []
    for design in designs(study):
        mine = runs[runs["design"] == design["name"]]
        if mine.empty:      # a design without runs here (the extension runs of another design): its factors are no columns
            continue
        for key, g in mine.groupby(["system", *design["factors"]], sort=False):
            row = {"design": design["name"], **dict(zip(["system", *design["factors"]], key)), "seeds": g["seed"].nunique(), "runs": len(g),
                   "mean_shots_used": g["shots_used"].mean(), "mean_dimension": g["dim"].mean(),
                   "median_rounds_run": g["rounds_used"].median(), "error_after_rotation": geometric_interval(g["err_after"])[0]}
            row["configuration"] = configuration_text(row, design)
            for criterion in ("energy_for_the_shots", *FRONT_AXES["dimension"][1]):
                value, low, high, n = geometric_interval(g[CRITERIA[criterion][0]] if CRITERIA[criterion][0] in g else pd.Series(dtype=float))
                row.update({criterion: value, f"{criterion}_low": low, f"{criterion}_high": high, f"{criterion}_seeds": n})
            for target in TARGET_ERRORS_HA:
                row[f"seeds_reaching_{target:g}_ha"] = int((g["err_after"] <= target).sum())
            rows.append(row)
    return pd.DataFrame(rows)


def reaches(configs: pd.DataFrame, target: float) -> pd.Series:
    """The configurations whose seeds reach ``target`` (Ha) after rotation in all but at most one (6 of 7)."""
    return (configs["seeds"] >= 2) & (configs[f"seeds_reaching_{target:g}_ha"] >= configs["seeds"] - 1)


def target_configurations(configs: pd.DataFrame, target: float, *, top: int = 5) -> pd.DataFrame:
    """Per system, of the configurations reaching ``target``, the ``top`` cheapest by mean shots and by mean dimension (``ranked_by``)."""
    reached = configs[reaches(configs, target)].assign(target_ha=target)
    reached["every_seed"] = reached[f"seeds_reaching_{target:g}_ha"] == reached["seeds"]
    parts = [g.sort_values(column, kind="stable").head(top).assign(ranked_by=by)
             for _, g in reached.groupby("system", sort=False)
             for by, column in (("shots", "mean_shots_used"), ("dimension", "mean_dimension"))]
    return pd.concat(parts, ignore_index=True) if parts else reached.assign(ranked_by=None).iloc[0:0]


def serving_every_system(configs: pd.DataFrame, target: float) -> pd.DataFrame:
    """The configurations reaching ``target`` in every system, ranked by the geometric means over the systems of mean shots and dimension.
    ``configs``: the studies' configurations stacked; empty when none serves every system."""
    systems = configs["system"].nunique()
    reached = configs[reaches(configs, target)]
    served = reached.groupby("configuration").filter(lambda g: g["system"].nunique() == systems)
    if served.empty:
        return pd.DataFrame(columns=["configuration", "systems", "shots_over_the_systems", "dimension_over_the_systems"])
    out = served.groupby("configuration").agg(systems=("system", "nunique"),
                                              shots_over_the_systems=("mean_shots_used", lambda v: float(np.exp(np.log(v).mean()))),
                                              dimension_over_the_systems=("mean_dimension", lambda v: float(np.exp(np.log(v).mean()))))
    out["rank_by_shots"] = out["shots_over_the_systems"].rank(method="min").astype(int)
    out["rank_by_dimension"] = out["dimension_over_the_systems"].rank(method="min").astype(int)
    return out.sort_values("rank_by_shots").reset_index().assign(target_ha=target)


def on_the_front(x: pd.Series, y: pd.Series) -> np.ndarray:
    """Points no other point beats on both: none with a lower ``x`` and a lower ``y`` (a missing value is on no front)."""
    x, y = x.to_numpy(float), y.to_numpy(float)
    good = np.isfinite(x) & np.isfinite(y)
    beaten = ((x[None, :] < x[:, None]) & (y[None, :] < y[:, None]) & good[None, :]).any(axis=1)
    return good & ~beaten


def fronts(configs: pd.DataFrame) -> pd.DataFrame:
    """Per system and axis of FRONT_AXES, the configurations on the front of the error after rotation against mean shots or dimension."""
    parts = [g[on_the_front(g[x], g["error_after_rotation"])].assign(axis=axis).sort_values(x)
             for _, g in configs.groupby("system", sort=False) for axis, (x, _) in FRONT_AXES.items()]
    return pd.concat(parts, ignore_index=True) if parts else configs.iloc[0:0]


def front_verdicts(front: pd.DataFrame) -> pd.DataFrame:
    """Per system, axis and reference scale: the front's size, those compared, those below 1 and with interval below 1, and the smallest."""
    rows = []
    for (system, axis), g in front.groupby(["system", "axis"], sort=False):
        for criterion in FRONT_AXES[axis][1]:
            compared = g[g[criterion].notna()]
            best = compared.loc[compared[criterion].idxmin()] if len(compared) else None
            rows.append({"system": system, "axis": axis, "criterion": criterion, "front": len(g), "compared": len(compared),
                         "below_one": int((compared[criterion] < 1).sum()), "interval_below_one": int((compared[f"{criterion}_high"] < 1).sum()),
                         "smallest": best[criterion] if best is not None else np.nan,
                         "smallest_low": best[f"{criterion}_low"] if best is not None else np.nan,
                         "smallest_high": best[f"{criterion}_high"] if best is not None else np.nan,
                         "smallest_configuration": best["configuration"] if best is not None else None})
    return pd.DataFrame(rows)


# ── supporting measures: they explain verdicts, they are not verdicts ──

VARIANCE_OUTCOMES = ("error_after_rotation", "shots_used", "dimension", "rounds_run", "wall_time_with_every_state_rebuild_charged")
# the run columns of the factor pairs the two-setting tables cross; a design that does not vary both has none of that pair
TWO_SETTINGS =(("shots_per_round_policy_fixed_shots", "scorer"), ("scorer", "shots_per_round_policy_score_floor"),
                ("shots_per_round_policy_fixed_shots", "shots_per_round_policy_score_floor"),
                ("shots_per_round_policy_fixed_shots", "rounds_policy_energy_lowering_threshold"),
                ("rounds_policy_energy_lowering_threshold", "sector_admission_threshold"))


def balance(runs: pd.DataFrame, design: Mapping[str, Any], study: Study) -> dict[str, int]:
    """The design's cells (every combination of its factors' levels, per seed) and those without exactly one run."""
    declared = factors(study)
    seeds = runs["seed"].nunique()
    expected = seeds * int(np.prod([len(declared[f]["levels"]) for f in design["factors"]]))
    counts = runs.groupby([*design["factors"], "seed"], dropna=False).size()
    return {"cells": expected, "cells_not_one_run": int(expected - (counts == 1).sum())}


def variance_shares(runs: pd.DataFrame, study: Study) -> pd.DataFrame:
    """Per design, system and outcome (log10): each term's share of the sum of squares, least squares with the seed as a block.
    Main effects and two-factor interactions; order-free when balanced. An outcome with a value missing or not positive gets no shares."""
    import statsmodels.formula.api as smf
    from statsmodels.stats.anova import anova_lm
    rows = []
    for design in designs(study):
        mine = runs[runs["design"] == design["name"]]
        names = {f"C(Q('{f}'))": f for f in design["factors"]}
        terms = list(names)
        interactions = {f"{a}:{b}": f"{names[a]} x {names[b]}" for a, b in itertools.combinations(terms, 2)}
        formula = " + ".join(["C(Q('seed'))", *terms, *interactions])
        for system, g in mine.groupby("system", sort=False):
            base = {"design": design["name"], "system": system, **balance(g, design, study)}
            for outcome in VARIANCE_OUTCOMES:
                values = g[CRITERIA[outcome][0]].astype(float)
                bad = int((values.isna() | (values <= 0)).sum())
                if bad:
                    rows.append({**base, "outcome": outcome, "term": None, "share": np.nan, "values_missing_or_not_positive": bad})
                    continue
                frame = g[[*design["factors"], "seed"]].astype(str).assign(y=np.log10(values.to_numpy()))
                table = anova_lm(smf.ols("y ~ " + formula, frame).fit(), typ=1)
                total = float(((frame["y"] - frame["y"].mean()) ** 2).sum())
                labels = {"C(Q('seed'))": "seed", **names, **interactions, "Residual": "rest"}
                for term, ss in table["sum_sq"].items():
                    rows.append({**base, "outcome": outcome, "term": labels.get(term, term), "share": float(ss) / total if total else np.nan,
                                 "values_missing_or_not_positive": 0})
    return pd.DataFrame(rows)


def two_settings(runs: pd.DataFrame, study: Study) -> pd.DataFrame:
    """Per design, system, pair of TWO_SETTINGS and energy criterion, at each pair of levels: the criterion's geometric mean over its runs."""
    declared = factors(study)
    rows = []
    for design in designs(study):
        mine = runs[runs["design"] == design["name"]]
        by_column = _factors_by_column(design, declared)
        for first, second in ((by_column[a], by_column[b]) for a, b in TWO_SETTINGS if a in by_column and b in by_column):
            for criterion in (c for c in ENERGY_CRITERIA if c in scored_criteria(mine)):
                column = CRITERIA[criterion][0]
                for (system, level_first, level_second), g in mine.groupby(["system", first, second], sort=False):
                    scored = g[column].dropna()
                    rows.append({"design": design["name"], "system": system, "first": first, "second": second, "level_first": level_first,
                                 "level_second": level_second, "criterion": criterion, "geometric_mean": geometric_interval(scored)[0],
                                 "runs_scored": len(scored), "runs": len(g)})
    return pd.DataFrame(rows)


def rounds_and_endings(runs: pd.DataFrame, study: Study) -> pd.DataFrame:
    """Per design, system, epsilon_1 and epsilon_2: the rounds run (median, 10th, 90th percentile), the stop reasons, the median wall time."""
    declared = factors(study)
    rows = []
    for design in designs(study):
        mine = runs[runs["design"] == design["name"]]
        by_column = _factors_by_column(design, declared)
        keys = ["system", by_column["rounds_policy_energy_lowering_threshold"], by_column["sector_admission_threshold"]]
        for (system, eps1, eps2), g in mine.groupby(keys, sort=False):
            stops = g["stop_reason"].fillna("none").value_counts()
            rows.append({"design": design["name"], "system": system, "energy_lowering_threshold": eps1, "admission_threshold": eps2,
                         "runs": len(g), "median_rounds_run": g["rounds_used"].median(), "rounds_run_p10": g["rounds_used"].quantile(.1),
                         "rounds_run_p90": g["rounds_used"].quantile(.9), "stop_reasons": ", ".join(f"{r} ({n})" for r, n in stops.items()),
                         "share_no_score_left": float((g["stop_reason"] == "no_score_left").mean()),
                         "median_wall_time": g[CRITERIA["wall_time_with_every_state_rebuild_charged"][0]].median()})
    return pd.DataFrame(rows)


# the table of every setting: the run column of each factor it is keyed by -> its column there (a design without one of them, or with a
# score floor, is not in it)
EVERY_SETTING_KEYS = {"scorer": "scorer", "shots_per_round_policy_fixed_shots": "b", EPSILON_1: "epsilon_1_ha",
                      "sector_admission_threshold": "epsilon_2_ha2"}
# the outcomes of a setting over its seeds: (column of the table, run column), errors by the figure mean, the others arithmetic
EVERY_SETTING_ERRORS = (("error_after_rotation", "err_after"), ("error_before_rotation", "err_before"))
EVERY_SETTING_MEANS = (("dimension", "dim"), ("shots_used", "shots_used"), ("rounds_run", "rounds_used"))


def every_setting(study: Study, runs: pd.DataFrame, ratios: pd.DataFrame | None = None) -> pd.DataFrame:
    """One row per setting without a score floor, over its seeds: chemical accuracy, errors, means and each reference scale's geometric mean.
    ``runs``: both run tables (``extension`` marks the second); ``ratios``: the benchmark curves' ratios, if any."""
    if runs.empty:
        return pd.DataFrame()
    if ratios is not None and len(ratios):
        runs = runs.merge(ratios, on=["jsonl", "line"], how="left", validate="one_to_one")
    declared = factors(study)
    reference_scales = [c for c in (*(CRITERIA[k][0] for k in ("energy_for_the_shots", *FRONT_AXES["dimension"][1])),
                                    *(c for c in (ratios.columns if ratios is not None else []) if c.startswith("error_over_")))
                        if c in runs and runs[c].notna().any()]
    rows = []
    for design in designs(study):
        by_column = _factors_by_column(design, declared)
        if "shots_per_round_policy_score_floor" in by_column or not set(EVERY_SETTING_KEYS) <= set(by_column):
            continue
        mine = runs[runs["design"] == design["name"]]
        keys = [by_column[c] for c in EVERY_SETTING_KEYS]
        for (system, *levels), g in mine.groupby(["system", *keys], sort=False):
            if g["seed"].duplicated().any() or g["extension"].nunique() > 1:
                raise ValueError(f"{design['name']}, {system}, {dict(zip(keys, levels))}: a seed twice, or runs of both run tables")
            rows.append(_setting_row(design, system, levels, g, study.chem_acc_ha, reference_scales))
    table = pd.DataFrame(rows)
    if table.empty:
        return table
    return _in_the_declared_order(table, study, declared)


def _setting_row(design: Mapping[str, Any], system: str, levels: list[Any], runs: pd.DataFrame, chemical_accuracy_ha: float,
                 reference_scales: list[str]) -> dict[str, Any]:
    """One row of :func:`every_setting`: a setting's levels and, over its seeds, the outcomes and the reference scales' geometric means."""
    row = {"design": design["name"], "system": str(system), **dict(zip(EVERY_SETTING_KEYS.values(), levels))}
    row.update(sqrt_epsilon_2_ha=float(np.sqrt(float(row["epsilon_2_ha2"]))), extension=bool(runs["extension"].iloc[0]),
               seeds=int(runs["seed"].nunique()), seeds_at_chemical_accuracy=int((runs["err_after"] <= chemical_accuracy_ha).sum()))
    for name, column in EVERY_SETTING_ERRORS:
        mean = figure_error_mean(runs[column].to_numpy(float))
        row.update({name: mean["error_mean"], f"{name}_low": mean["error_low"], f"{name}_high": mean["error_high"]})
    for name, column in EVERY_SETTING_MEANS:
        row.update({name: float(runs[column].mean()), f"{name}_sd": float(runs[column].std(ddof=1)) if len(runs) > 1 else np.nan})
    for column in reference_scales:
        value, _, _, n = geometric_interval(runs[column])
        row.update({column: value, f"{column}_seeds": n})
    return row


def _in_the_declared_order(table: pd.DataFrame, study: Study, declared: Mapping[str, Mapping[str, Any]]) -> pd.DataFrame:
    """``table`` sorted by the declared designs, systems and scorers, then epsilon_2 and epsilon_1 largest first, b smallest first."""
    order = {"design": [d["name"] for d in designs(study)], "system": [str(s) for s in study.systems],
             "scorer": next((f["levels"] for f in declared.values() if f["column"] == "scorer"), [])}
    rank = {c: table[c].map({v: i for i, v in enumerate(levels)}) for c, levels in order.items()}
    table = table.assign(**{f"_{c}": r for c, r in rank.items()}, _eps2=-table["epsilon_2_ha2"].astype(float),
                         _eps1=-table["epsilon_1_ha"].astype(float), _b=table["b"].astype(float))
    table = table.sort_values(["_design", "_system", "_scorer", "_eps2", "_b", "_eps1"], kind="stable")
    return table.drop(columns=[c for c in table if c.startswith("_")]).reset_index(drop=True)


def is_a_study_of_these_runs(study: Study) -> bool:
    """Whether the study declares ``[rounds_decided_during_the_run]``: its fixed N and R benchmark and diagnostics figures are not drawn."""
    return bool(_section(study))


def seeds_text(runs: pd.DataFrame, study: Study) -> str:
    """The seeds a table or figure rests on: ``7 per system, shared by every configuration of it``, or the range per configuration too."""
    counts = runs.groupby("system")["seed"].nunique()
    if counts.empty:
        return "none"
    n = f"{counts.min()}" if counts.min() == counts.max() else f"{counts.min()} to {counts.max()}"
    levels = [f for f in factors(study) if f in runs]
    per_configuration = runs.groupby(["system", "design", *levels], dropna=False)["seed"].nunique() if "design" in runs else counts
    if per_configuration.min() < counts.min():
        return f"{n} per system; {per_configuration.min()} to {per_configuration.max()} per configuration (not every seed ran every one)"
    return f"{n} per system, shared by every configuration of it"


def smallest_p(seeds: int) -> float:
    """The smallest p the exact two-sided sign-flip test over ``seeds`` units can give: 2 / 2^seeds (2/128 = 0.0156 with seven)."""
    return 2 / 2 ** seeds if seeds else np.nan


def policy_curves(runs: pd.DataFrame, study: Study, decision: Mapping[str, Any]) -> pd.DataFrame:
    """The policy figure's points: per policy (the second at each ``each_level_of`` level), system and b, :func:`figure_point`."""
    by_name = {d["name"]: d for d in designs(study)}
    each = decision.get("each_level_of")
    rows = []
    for k, name in enumerate(decision["designs"]):
        design = by_name[name]
        mine = runs[runs["design"] == name]
        b = shots_factor(design, study)
        split = [each] if k == 1 and each else []
        for key, g in mine.groupby(["system", *split, b], sort=False):
            system, *level, b_value = key
            rows.append({"decision": decision["name"], "design": name, "system": system, "b": b_value, "runs": len(g),
                         "option": name + (f" at the {level[0]} {factors(study)[each]['label'].lower()}" if level else ""),
                         "option_order": (k, factors(study)[each]["levels"].index(level[0]) if level else -1),
                         **figure_point(g)})
    return pd.DataFrame(rows).sort_values("option_order", kind="stable") if rows else pd.DataFrame()


def surface_groups(study: Study) -> list[Mapping[str, Any]]:
    """The declared surfaces of the error over b, epsilon_1 and epsilon_2: ``name``, ``title``, ``design``, ``held`` for the other factors."""
    return list(_section(study).get("surface", []))


def surface_factors(design: Mapping[str, Any], study: Study) -> list[str]:
    """The three factors a surface spans: b, epsilon_1 and epsilon_2 (the factor of the sector admission threshold)."""
    declared = factors(study)
    eps2 = next(f for f in design["factors"] if declared[f]["column"] == "sector_admission_threshold")
    return [shots_factor(design, study), epsilon_1_factor(design, study), eps2]


def surface_cells(runs: pd.DataFrame, study: Study, group: Mapping[str, Any]) -> pd.DataFrame:
    """Per system, b, epsilon_1 and epsilon_2, other factors held: the figure mean over the seeds of the error after rotation (Ha)."""
    design = next(d for d in designs(study) if d["name"] == group["design"])
    rows = runs[runs["design"] == design["name"]]
    for name, level in group.get("held", {}).items():
        rows = rows[is_level(rows[name], level)]
    return means_over_seeds(rows.rename(columns={"err_after": "error_after_rotation"}), ["system", *surface_factors(design, study)],
                            ["error_after_rotation"])


def axis_label(factor: Mapping[str, Any]) -> str:
    """A factor as an axis names it, label and unit: ``$\\epsilon_1$ (Ha)``, ``$\\sqrt{\\epsilon_2}$ (Ha)``; a score floor without a unit."""
    unit = factor.get("unit", "")
    if factor.get("square_root_unit") and factor.get("symbol_names_the_square_root", True):
        return f"{factor['label']} ({factor['square_root_unit']})"
    if factor.get("square_root_unit"):
        return f"$\\sqrt{{{factor['label'].strip('$')}}}$ ({factor['square_root_unit']})"
    return f"{factor['label']} ({unit})" if unit and "values" not in factor else factor["label"]


def tick_label(factor: Mapping[str, Any], level: Any) -> str:
    """A level as a tick writes it: ``$10^{-5}$``, ``low``, a scorer by name without the amplitude access, which no grid scorer has."""
    if factor["column"] == "scorer":
        return scorer_style(level)[0].replace(", no amplitude access", "")
    if "values" in factor or not isinstance(level, (int, float)):
        return str(level)
    if factor.get("square_root_unit"):      # the square root alone, as the axis names it
        return f"${square_root(level)}$"
    return f"${power_of_ten(float(level))}$"
