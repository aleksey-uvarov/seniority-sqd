"""Runs whose number of rounds and shots per round are decided during the run (main.py --rounds_policy until_energy_lowering_below_threshold
with a score-driven --shots_per_round_policy; adaptive_round_policies): what the ``[rounds_decided_during_the_run]`` figures and table read.

Such a run has neither N nor R: it ends after the first round r >= 2 with E0_{r-1} - E0_r < epsilon_1, and the highest-scored state (b_max) or
the lowest-scored funded state (b_min, above the score floor when one is set) gets b shots in each round, every other funded state in
proportion to its score. A declared figure group (``[[rounds_decided_during_the_run.figure]]``: ``name``, ``title``, ``experiments``) draws
one curve per (experiment, scorer) whose points are the levels of the knobs the experiment lists (b, epsilon_1, ...), each cell at the mean
of its replicates' shots used (analysis.prepare) and each replicate at its own. Over seeds, an error is averaged geometrically and a shot
count or a dimension arithmetically (owner, 2026-11-23: a cost adds up).

A factorial grid of such runs (plan docs/unsolved/plan_2026-11-20_analysis_of_the_factorial_grid_of_the_new_loop.md) declares its factors
(``[[rounds_decided_during_the_run.factor]]``: ``name``, the run ``column``, ``label``, ``unit``, the ``levels`` in order, the ``reference``
level, ``rank_by_least_work`` (the owner's step 3, plan 3.5: per level, 0 for the least work or new formalism; equal ranks are the owner's
choice); the score floor by level, low / middle / high, with its ``values`` per allocation scorer) and its sub-designs
(``[[rounds_decided_during_the_run.design]]``: ``name``, ``experiment``, the ``factors`` that vary in it). A decision of ``kind = "factor"``
compares the levels of one factor in every design that varies it. :func:`factorial_runs` is the run table with the criteria (CRITERIA);
:func:`factor_effects` the paired effects (plan section 3.2) and their verdicts (3.3): the seed is the independent unit, and two runs pair
when they share the seed and the level of every other factor of their design.
"""
from __future__ import annotations

import itertools
from collections.abc import Mapping
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from . import benchmark_curves, setting_diagnostics
from .analysis import prepare
from .benchmark import role_curves
from .layout import REPO_ROOT
from .plots import scorer_style
from .stats import bh_adjust, figure_error_mean, sign_flip_p
from .store import read

# the knobs whose levels an experiment of these runs can list in one sampling call (main.py writes them into its file names), as the
# legends and the table write them
LEVEL_KNOBS = {"shots_per_round_policy_fixed_shots": "$b$", "rounds_policy_energy_lowering_threshold": r"$\epsilon_1$",
               "shots_per_round_policy_score_floor": "score floor", "sector_admission_threshold": r"$\epsilon_2$"}
RULES = {"fixed_shots_to_highest_scored_state": "highest-scored state gets $b$", "fixed_shots_to_lowest_scored_state":
         "lowest-scored funded state gets $b$", "fixed_shots_to_highest_scored_state_only": "only the highest-scored state gets $b$"}
EPSILON_1 = "rounds_policy_energy_lowering_threshold"
# the settings that make two runs of one seed different runs; two that differ in epsilon_1 alone are one run stopped at different rounds
SETTINGS_OF_A_RUN = ("scorer", "shots_per_round_policy", "sector_admission_scorer", *LEVEL_KNOBS)


def one_run_stopped_at_each_level(rows: pd.DataFrame, by: str) -> bool:
    """Whether the runs of ``rows`` at the levels of ``by`` (the arms of a decision) that share a system and seed are one run stopped at
    different rounds: they differ in epsilon_1 and in no other setting (SETTINGS_OF_A_RUN). A run at a larger epsilon_1 replays the rounds of
    the run at a smaller one, round for round (8,064 of 8,064 grid pairs at 10 orbitals, 2026-11-21; replicate 1 at 14 orbitals, 2026-11-22),
    so a line through such points joins the points of one run (owner, 2026-11-22: the points of one run are joined by a line)."""
    if EPSILON_1 not in rows or rows[by].nunique() < 2:
        return False
    settings = [c for c in SETTINGS_OF_A_RUN if c in rows and c != EPSILON_1]
    for _, g in rows.groupby(["system", "seed"]):
        if g[EPSILON_1].nunique() != g[by].nunique() or (g[settings].astype(str).nunique() > 1).any():
            return False
    return True


def figure_groups(study: Any) -> list[Mapping[str, Any]]:
    """The declared figure groups, each with the experiments' conditions (run-table names)."""
    spec = study.sections.get("rounds_decided_during_the_run", {})
    return [dict(group, conditions=[study.experiment(name).name for name in group["experiments"]]) for group in spec.get("figure", [])]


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
        else:
            parts.append(f"${symbol} = {power_of_ten(float(value))}$" if LEVEL_KNOBS[knob].startswith("$") else
                         f"{LEVEL_KNOBS[knob]} ${power_of_ten(float(value))}$")
    return ", ".join(parts)


def varying_levels(frame: pd.DataFrame, by: list[str]) -> list[str]:
    """The level knobs that take several values within some group of ``by`` (one curve): what tells a curve's points apart."""
    knobs = [k for k in LEVEL_KNOBS if k in frame]
    return [k for k in knobs if (frame.groupby(by, dropna=False)[k].nunique(dropna=False) > 1).any()]


def trajectories(round_runs: pd.DataFrame, round_metrics: pd.DataFrame, conditions: list[str]) -> pd.DataFrame:
    """One row per (run, round) of the runs of ``conditions``: the round's shots and their running total, E0 of its solve, its error against
    E_ref (``err_E0``, Ha, before any rotation) and the lowering of E0 from the round before (``lowering``, Ha; missing in round 1). A round
    that funds no state (stop reason no_score_left) repeats the round before's E0 and is kept with 0 shots."""
    if round_runs.empty or round_metrics.empty:
        return pd.DataFrame()
    runs = round_runs[round_runs["condition"].isin(conditions)]
    rows = round_metrics.merge(runs, on="run", how="inner").sort_values(["run", "round"])
    rows["err_E0"] = rows["E0"] - rows["E_ref"]
    rows["lowering"] = -rows.groupby("run")["E0"].diff()
    return rows.reset_index(drop=True)


def trajectory_groups(study: Any) -> list[Mapping[str, Any]]:
    """The declared per-round figures (``[[rounds_decided_during_the_run.trajectory]]``: ``name``, ``title``, ``experiments``; in a
    factorial grid also ``held``, the level each other declared factor is held at, and ``stops_marked``, the factor of epsilon_1), each with
    the experiments' conditions."""
    spec = study.sections.get("rounds_decided_during_the_run", {})
    return [dict(group, conditions=[study.experiment(name).name for name in group["experiments"]]) for group in spec.get("trajectory", [])]


def trajectory_selection(frame: pd.DataFrame, study: Any, group: Mapping[str, Any]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """The rows of ``frame`` (runs or rounds, with ``scorer``) that a per-round figure draws, and those whose stops it marks: the group's
    experiments at its ``held`` levels; with ``stops_marked``, the drawn rows are at the smallest epsilon_1 and the marked ones at the other
    levels. A run at a larger epsilon_1 replays the rounds of the run at the smallest one that shares its seed and other settings, and stops
    earlier (every one of the 8,064 such grid runs, 2026-11-21), so the smallest level's curves carry every level's rounds."""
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


def means_over_seeds(frame: pd.DataFrame, keys: list[str], errors: list[str], arithmetic: list[str] = ()) -> pd.DataFrame:
    """Per group of ``keys`` (the figures' points): the figure mean of each of ``errors`` (sqdlab.stats.figure_error_mean: the geometric
    mean, owner 2026-11-23) with the ends of its one-SD error bar (``<column>_low``, ``<column>_high``), the arithmetic mean of each of
    ``arithmetic`` (shots and dimensions; owner, 2026-11-23) with its SD (``<column>_sd``), and the seeds they are over (``seeds``). A
    geometric mean over a value at or below zero is missing, never taken over the other seeds (owner, 2026-10-26)."""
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
    """Per curve (``curve_keys``) and round of :func:`trajectories` rows, over the seeds that reached the round: the figure mean of the
    error of the round's solve (``err_E0``, Ha, before any rotation) and the arithmetic means of the shots drawn so far and of the
    determinants the round diagonalized (``cumulative_unique_dets``: spin partners included; at the last round, the run's dimension)
    (:func:`means_over_seeds`), with the seeds still running (``seeds``) and the curve's seeds (``seeds_of_curve``, those of round 1)."""
    means = means_over_seeds(rounds, [*curve_keys, "round"], ["err_E0"], [c for c in ("shots_cumulative", "cumulative_unique_dets") if c in rounds])
    means["seeds_of_curve"] = means.groupby(curve_keys, dropna=False)["seeds"].transform("max")
    return means


def decisions(study: Any) -> list[Mapping[str, Any]]:
    """The declared decisions between arms (``[[rounds_decided_during_the_run.decision]]``, kind paired or trade_off): one figure each.
    Those of kind factor are :func:`factor_decisions`, those of kind policy :func:`policy_decisions`."""
    return [d for d in study.sections.get("rounds_decided_during_the_run", {}).get("decision", []) if d["kind"] in ("paired", "trade_off")]


def arm_rows(study: Any, data: pd.DataFrame, arm: str) -> pd.DataFrame:
    """The runs of one declared arm (``[rounds_decided_during_the_run.arms]``: its experiment and the values of the run columns that
    select it), with the arm's name in ``arm``."""
    spec = dict(study.sections["rounds_decided_during_the_run"]["arms"][arm])
    rows = data[data["condition"] == study.experiment(spec.pop("experiment")).name]
    for column, value in spec.items():
        rows = rows[np.isclose(rows[column].astype(float), float(value)) if isinstance(value, (int, float)) else rows[column] == value]
    return rows.assign(arm=arm)


# ── the factorial grid: factors, designs, the run table with its criteria, paired effects and verdicts ─────────────────────────────

# The criteria a decision is read on (plan section 3.1), each lower-is-better: name -> (run-table column, label with its unit). The first
# four put a run on the scale of a reference at its own shots or dimension (the reference curve interpolated in log-log between its stored
# points; a run outside them is not scored on that criterion and is counted); the others are the raw outcomes. HCI from the AF seed is a
# second dimension reference where the study has it ([2Fe-2S]; owner, 2026-11-20: "both HCI curves"); a study without it has no such rows.
CRITERIA = {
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
HCI_SEEDS = {"error_over_hci_error_at_the_same_dimension": "hf", "error_over_af_seeded_hci_error_at_the_same_dimension": "af"}
WITHIN_TEN_PERCENT = (0.9, 1.11)      # an effect A / B inside this range is "within 10 %" (plan 3.3), beside every verdict
RELATIVE_TIE = 1e-9      # two runs whose criterion agrees to this (relative) are a tie: the same run, which stopped alike at both levels
POOLED = "pooled"        # the `system` of a line pooled over the study's systems (N2: its three geometries, 21 seeds)


def factors(study: Any) -> dict[str, Mapping[str, Any]]:
    """The declared factors by name."""
    return {f["name"]: f for f in study.sections.get("rounds_decided_during_the_run", {}).get("factor", [])}


ADMISSION_COLUMN = "sector_admission_threshold"
# the admission threshold as the figures and tables write it when the study's factor of it has ``symbol_names_the_square_root`` (owner,
# 2026-11-25: "let's stop showing epsilon2 with the squared root: just epsilon2 now"): the symbol names the threshold in Ha on the residual
# norm, and every caption or box that uses it defines it once
ADMISSION_DEFINITION = '$\\epsilon_2$: a sector is admitted when its residual norm, $\\sqrt{D_\\mathrm{res}}$, is above $\\epsilon_2$ (Ha)'


def admission_factor(study: Any) -> Mapping[str, Any] | None:
    """The declared factor of the sector admission threshold, if any."""
    return next((f for f in factors(study).values() if f["column"] == ADMISSION_COLUMN), None)


def admission_named_by_its_symbol(study: Any) -> bool:
    """Whether the figures and tables write the admission threshold as $\\epsilon_2$ in Ha (its factor's ``symbol_names_the_square_root``)
    rather than as $\\sqrt{\\epsilon_2}$."""
    factor = admission_factor(study)
    return bool(factor and factor.get("symbol_names_the_square_root"))


def admission_symbol(study: Any) -> str:
    """The admission threshold's symbol in Ha as the texts write it: ``$\\epsilon_2$`` or ``$\\sqrt{\\epsilon_2}$``."""
    return "$\\epsilon_2$" if admission_named_by_its_symbol(study) else "$\\sqrt{\\epsilon_2}$"


def admission_text(study: Any, level: float) -> str:
    """A level of the admission threshold (Ha^2, as the runs record it) as the texts write it: ``$\\epsilon_2 = 10^{-3}$ Ha`` or
    ``$\\sqrt{\\epsilon_2} = 10^{-3}$ Ha``."""
    return f"${admission_symbol(study).strip('$')} = {square_root(level)}$ Ha"


def with_extension_levels(factor: Mapping[str, Any]) -> dict[str, Any]:
    """``factor`` with its ``extension_levels`` (levels only a design's extension experiments have) among its levels, in descending order
    of value like the declared ones (both thresholds are declared largest first)."""
    levels = [*factor["levels"], *factor.get("extension_levels", [])]
    return dict(factor, levels=sorted(levels, key=float, reverse=True) if factor.get("extension_levels") else levels)


def allocation_scorers_drawn(study: Any) -> list[str] | None:
    """The shot allocation scorers the figures draw (``allocation_scorers_drawn`` of ``[rounds_decided_during_the_run]``; owner,
    2026-11-23: the squared residual norm, a score in Ha^2, is not drawn, exact PT allocates); None, every scorer, when the study lists
    none. The tables keep every scorer."""
    return study.sections.get("rounds_decided_during_the_run", {}).get("allocation_scorers_drawn")


def drawn(frame: pd.DataFrame, study: Any) -> pd.DataFrame:
    """The rows of ``frame`` (runs or rounds, with ``scorer``) whose shot allocation scorer the figures draw (:func:`allocation_scorers_drawn`)."""
    scorers = allocation_scorers_drawn(study)
    return frame if scorers is None or "scorer" not in frame else frame[frame["scorer"].isin(scorers)]


def figure_factors(study: Any) -> dict[str, Mapping[str, Any]]:
    """:func:`factors` as the figures read them: the allocation scorer at the levels they draw (:func:`allocation_scorers_drawn`)."""
    scorers = allocation_scorers_drawn(study)
    return {name: dict(f, levels=[level for level in f["levels"] if level in scorers]) if scorers is not None and f["column"] == "scorer" else f
            for name, f in factors(study).items()}


def scorers_not_drawn_text(study: Any, frame: pd.DataFrame) -> str:
    """The caption sentence of a figure whose runs ``frame`` (before :func:`drawn`) include a shot allocation scorer it does not draw;
    empty when they include none."""
    scorers = allocation_scorers_drawn(study)
    left_out = sorted(set(frame["scorer"].dropna()) - set(scorers)) if scorers is not None and "scorer" in frame else []
    if not left_out:
        return ""
    return (f" Not drawn (owner, 2026-11-23): the runs whose shots are allocated by {', '.join(scorer_style(s)[0] for s in left_out)}, "
            "the squared residual norm, a score in Ha$^2$; the tables keep them.")


def designs(study: Any) -> list[Mapping[str, Any]]:
    """The declared sub-designs, each with its experiment's run-table name (``condition``) and those of its extension experiments
    (``extension_conditions``)."""
    spec = study.sections.get("rounds_decided_during_the_run", {})
    return [dict(d, condition=study.experiment(d["experiment"]).name,
                 extension_conditions=[study.experiment(e).name for e in d.get("extension_experiments", [])]) for d in spec.get("design", [])]


def factor_decisions(study: Any) -> list[Mapping[str, Any]]:
    """The declared decisions of ``kind = "factor"`` (the others are the first runs' arm decisions, :func:`decisions`)."""
    return [d for d in study.sections.get("rounds_decided_during_the_run", {}).get("decision", []) if d["kind"] == "factor"]


def factor_level(frame: pd.DataFrame, factor: Mapping[str, Any]) -> pd.Series:
    """Each run's level of ``factor``, as declared (a run whose value is no declared level: missing). A factor with ``values`` (the score
    floor) is declared by level, its values per allocation scorer (the ``scorer`` column): the level is the one whose value for the run's
    scorer it is."""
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


def is_level(values: pd.Series, level: Any) -> np.ndarray:
    """Where ``values`` are ``level``: a number to 1e-9 relative (as written back from a CSV too), a name exactly."""
    if isinstance(level, (int, float)) and not isinstance(level, bool):
        return np.isclose(pd.to_numeric(values, errors="coerce"), level, rtol=1e-9, atol=0)
    return (values.astype(str) == str(level)).to_numpy()


def level_label(factor: Mapping[str, Any], level: Any) -> str:
    """A level as tables and legends write it: ``$\\epsilon_1 = 10^{-5}$ Ha``, ``$b = 100$``, a scorer by its name, a level declared by
    name (the score floor) as ``low score floor``."""
    if factor["column"] == "scorer":
        return scorer_style(level)[0]
    if "values" in factor or not isinstance(level, (int, float)):
        return f"{level} {factor['label'].lower()}"
    symbol = factor["label"].strip("$") if factor["label"].startswith("$") else None
    if factor.get("square_root_unit") and factor.get("symbol_names_the_square_root"):
        # the symbol names the threshold in that unit (owner, 2026-11-25: "just epsilon2 now"): $\epsilon_2 = 10^{-3}$ Ha
        return f"${symbol} = {square_root(level)}$ {factor['square_root_unit']}"
    if factor.get("square_root_unit"):
        # epsilon_2 by its square root alone, in Ha (owner, 2026-11-23: admission stated on sqrt(D_res), in Ha; 2026-11-24: "just put it in
        # Hartrees", not Ha^2 with the root beside it)
        return f"$\\sqrt{{{symbol}}} = {square_root(level)}$ {factor['square_root_unit']}"
    number = power_of_ten(float(level))
    unit = f" {factor['unit']}" if factor.get("unit") and factor["unit"] != "shots" else ""
    return f"${symbol} = {number}${unit}" if symbol else f"{factor['label']} ${number}${unit}"


def square_root(level: float) -> str:
    """The square root of a level to two figures, as :func:`power_of_ten` writes it: ``10^{-3}`` for 1e-6, ``3.2 \\times 10^{-4}`` for 1e-7."""
    return power_of_ten(float(f"{np.sqrt(float(level)):.2g}"))


def log_log_interpolation(x: pd.Series | np.ndarray, points_x: Any, points_y: Any) -> np.ndarray:
    """``points_y`` at ``x``, linear in log x and log y between the stored points (sorted by x); missing outside their range or where a
    stored value is not positive."""
    px, py = np.asarray(points_x, float), np.asarray(points_y, float)
    good = np.isfinite(px) & np.isfinite(py) & (px > 0) & (py > 0)
    px, py = px[good], py[good]
    x = np.asarray(x, float)
    if not len(px):
        return np.full(x.shape, np.nan)
    order = np.argsort(px)
    px, py = px[order], py[order]
    inside = np.isfinite(x) & (x >= px[0]) & (x <= px[-1])
    out = np.full(x.shape, np.nan)
    out[inside] = np.exp(np.interp(np.log(x[inside]), np.log(px), np.log(py)))
    return out


def factorial_runs(study: Any, data: pd.DataFrame, headline: pd.DataFrame, hci: pd.DataFrame, *, extension: bool = False) -> pd.DataFrame:
    """The run table of the declared designs: one row per run, with its ``design``, ``system``, ``seed`` (the independent unit, shared by
    every configuration of a system), the level of each factor its design varies (a column named by the factor), the outcomes and the
    criteria (CRITERIA). ``headline``: the stored fixed-N headline curve (``benchmark.role_curves(cells, 'headline')``: per system, the
    geometric-mean error at each budget and its mean dimension); ``hci``: the HCI table, of which the HF-seeded curve in the run's frame is
    the reference on the dimension axis. ``extension``: the runs of the designs' extension experiments instead, each at an extension level
    of at least one factor (a run at declared levels only would repeat a configuration of the complete grid)."""
    declared = {name: with_extension_levels(f) for name, f in factors(study).items()} if extension else factors(study)
    parts = []
    for design in designs(study):
        rows = data[data["condition"].isin(design["extension_conditions"] if extension else [design["condition"]])].copy()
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
            if not at_an_extension_level.all():
                raise ValueError(f"{design['name']}: {int((~at_an_extension_level).sum())} runs of its extension experiments at declared "
                                 "levels only (a configuration of the complete grid run again)")
    runs = with_criteria(runs, headline, hci)
    keep = ["design", "condition", "system", "frame", "seed", "replicate", *dict.fromkeys(f for d in designs(study) for f in d["factors"]),
            "scorer", "stop_reason", *(c for c, _ in CRITERIA.values()), "err_before", "jsonl", "line"]
    return runs[[c for c in dict.fromkeys(keep) if c in runs]]


def with_criteria(runs: pd.DataFrame, headline: pd.DataFrame, hci: pd.DataFrame) -> pd.DataFrame:
    """``runs`` with the criteria of CRITERIA: the error after rotation over the stored fixed-N headline's at the run's shots used and at
    its dimension, and over HCI's at its dimension, from each HCI seed the study has in the run's frame (HCI_SEEDS); missing where the run
    lies outside the reference's stored points."""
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
    """One row per system, seed and combination of the design's other factors that has a run at ``a`` or at ``b``: the criterion's value
    at each (``a``, ``b``; missing where that run is missing or the criterion does not score it), and ``present`` (both runs exist). When
    ``runs`` has an ``extension`` column (:func:`factor_effects` with extension runs): ``extension``, whether either run is one."""
    column = CRITERIA[criterion][0]
    rows = runs[runs["design"] == design["name"]]
    keys = ["system", "seed", *(f for f in design["factors"] if f != factor)]

    def at(level, value=column):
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


def paired_effect_of_levels(pairs: pd.DataFrame, units: list[str]) -> tuple[dict[str, Any], pd.Series]:
    """The effect of A against B over ``pairs`` (:func:`matched_pairs`), and the log difference of each independent unit (``units``: system
    and seed). Per unit, d = the mean over its matched combinations of log(A) - log(B); effect A / B = exp(mean d), its 95 % interval by
    Student t on the d (units - 1 degrees of freedom), the exact two-sided sign-flip p over the units with its floor. Counts over the
    matched pairs: A lower, equal (RELATIVE_TIE), higher; a combination with a run missing at one level, and a pair the criterion does not
    score, are left out and counted. A value at or below zero leaves the effect not computable (counted in ``nonpositive``). ``spread``:
    the 10th, 50th and 90th percentile over the matched combinations of each one's own A / B (its geometric mean over the seeds)."""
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
    half = float(stats.t.ppf(.975, n - 1) * per_unit.std(ddof=1) / np.sqrt(n)) if n > 1 else np.nan
    combinations = [c for c in scored.columns if c not in ("seed", "a", "b", "present")]
    per_combination = np.exp(difference.groupby([scored[c] for c in combinations]).mean()) if combinations else np.exp(difference)
    test = sign_flip_p(per_unit.to_numpy())
    out.update({"units": n, "effect": float(np.exp(mean)), "low": float(np.exp(mean - half)), "high": float(np.exp(mean + half)),
                "p": test["p"], "p_floor": test["floor"],
                **{f"spread_p{q}": float(np.percentile(per_combination, q)) for q in (10, 50, 90)}})
    return out, per_unit


def verdict(effect: Mapping[str, Any]) -> str:
    """Plan 3.3: "A better" when the interval of A / B lies below 1, "B better" above 1, else "not separated". Without an interval: "not
    computable" (a value at or below zero), "no pair scored" (every pair outside the reference curve), "one seed"."""
    low, high = effect.get("low", np.nan), effect.get("high", np.nan)
    if effect.get("nonpositive"):
        return "not computable"
    if not effect.get("pairs"):
        return "no pair scored"
    if not (np.isfinite(low) and np.isfinite(high)):
        return "one seed"
    return "A better" if high < 1 else "B better" if low > 1 else "not separated"


def verdict_over_systems(by_system: Mapping[str, str]) -> str:
    """The verdicts of one comparison over the systems (plan 3.3): "A better everywhere", "A better or not separated everywhere", the same
    for B, "not separated everywhere", or "depends on the system" with each system's verdict."""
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


def factor_effects(runs: pd.DataFrame, study: Any, decision: Mapping[str, Any], *, extension: pd.DataFrame | None = None
                   ) -> tuple[pd.DataFrame, pd.DataFrame]:
    """The effects of one factor decision: for every design that varies the factor, every two of its levels (:func:`level_pairs`), every
    criterion and every system, one row (:func:`paired_effect_of_levels`, :func:`verdict`), then the same pooled over the study's systems
    when it has several (``system`` = POOLED), then, per factor of the decision's ``split_by`` the design varies, the same within each of
    that factor's levels (``split_factor``, ``split_level``: what the verdict depends on). Benjamini-Hochberg within the decision (``p_bh``),
    over its unsplit rows, and separately over its split rows. Also returns each unit's log difference (the figure's seed lines).

    ``extension``: the runs of the designs' extension experiments (:func:`factorial_runs` with ``extension``). The rows are then those of
    the pairs at least one of whose runs is an extension run, alone (a row of the complete grid's pairs is the row without ``extension``),
    over every two levels and split levels including the extension levels; a row without such a pair is left out. Benjamini-Hochberg
    within these rows."""
    declared = factors(study)
    name = decision["factor"]
    if extension is not None:
        runs = pd.concat([runs.assign(extension=False), extension.assign(extension=True)], ignore_index=True)
        declared = {n: with_extension_levels(f) for n, f in declared.items()}
    systems = [s for s in study.systems if s in set(runs["system"])] if len(runs) else []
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
                scopes = [(s, within[within["system"] == s]) for s in systems]
                if len(systems) > 1:
                    scopes.append((POOLED, within))
                for system, these in scopes:
                    if extension is not None and these.empty:
                        continue
                    effect, per_unit = paired_effect_of_levels(these, ["system", "seed"])
                    row = {"decision": decision["name"], "design": design["name"], "factor": name, "level_a": a, "level_b": b,
                           "criterion": criterion, "system": system, "split_factor": split, "split_level": split_level, **effect,
                           "verdict": verdict(effect)}
                    row["within_ten_percent"] = bool(WITHIN_TEN_PERCENT[0] <= effect["effect"] <= WITHIN_TEN_PERCENT[1])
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
    keys = [k for k in ("decision", "design", "comparison", "level_a", "level_b", "criterion") if k in main]      # comparison: D3's
    rows = []
    for key, g in main.groupby(keys, sort=False, dropna=False):
        rows.append({**dict(zip(keys, key)), "over_the_systems": verdict_over_systems(dict(zip(g["system"], g["verdict"])))})
    return pd.DataFrame(rows)


def with_every_state_rebuild_charged(data: pd.DataFrame, output: Path) -> pd.DataFrame:
    """``data`` with ``t_end_to_end_with_every_state_rebuild_charged``: the wall time (``t_end_to_end``) plus the seconds of every state
    rebuild its sampling call read from the cache (a "hit" round of round_summary keeps the seconds of the call that built it) and minus
    the one-off setup that call built for later ones (``t_setup_not_read_from_the_cache``). The cache is shared by the runs of a study, so
    the first run to reach a rebuild pays for it and the measured wall time depends on the order the runs ran in (results page
    docs/unsolved/2026-11-20_decisions_from_the_factorial_grid_of_the_new_loop.md, section 1a; owner's option (c), 2026-11-21). From the
    round tables sqdlab.rounds wrote before (round_metrics, round_run_links); missing for a run without matched round files."""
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


def run(study: Any, runs: pd.DataFrame, *, output_dir: str | Path | None = None) -> None:
    """The decisions of a report, after the benchmark (its ``cells``, the headline curve, and ``hci``). A factorial grid (declared designs):
    ``csv/factorial_runs.csv`` (:func:`factorial_runs`; the figures and the configuration, front, variance and two-setting tables are
    computed from it) and ``csv/factorial_decision_effects.csv`` (the factor decisions, :func:`factor_effects`, and the policy decision,
    :func:`policy_effects`; the tables read it). With a design's extension experiments: ``csv/factorial_extension_runs.csv`` (their runs,
    which the configurations figures draw beside the complete grid's) and ``csv/factorial_extension_decision_effects.csv`` (the decisions of
    a factor with extension levels on the pairs that hold an extension run, :func:`factor_effects`). Declared arms (the first runs): ``csv/arm_decision_effects.csv`` (:func:`arm_effects`) and,
    for a decision that asks whether two arms sampled the same determinants, ``csv/arm_decision_same_samples.csv``
    (:func:`same_sampled_determinants`, from the sampled-determinant files). With ``error_bound_lines``: ``csv/error_bound_runs.csv``, every
    run's bound for the epsilon_2 figures (sqdlab.error_bound_runs.report_bounds). With ``benchmark_curves`` (2026-11-25):
    ``csv/benchmark_curves.csv``, the baselines' curve points the configurations figures draw, and ``csv/factorial_benchmark_ratios.csv``,
    each run's (of both run tables, by ``jsonl`` and ``line``) error over each baseline's at its own dimension and shots
    (sqdlab.benchmark_curves). With ``every_setting_table``: ``csv/factorial_every_setting.csv`` (:func:`every_setting`)."""
    spec = study.sections.get("rounds_decided_during_the_run", {})
    if not designs(study) and not spec.get("arms"):
        return
    output = Path(output_dir or study.output_dir)
    data, headline, hci = prepare(runs, study), role_curves(read(output, "cells"), "headline"), read(output, "hci")
    data = with_every_state_rebuild_charged(data, output)
    (output / "csv").mkdir(parents=True, exist_ok=True)
    if designs(study):
        table = factorial_runs(study, data, headline, hci)
        table.to_csv(output / "csv" / "factorial_runs.csv", index=False)
        results = [*(factor_effects(table, study, decision)[0] for decision in factor_decisions(study)),
                   *(policy_effects(table, study, decision) for decision in policy_decisions(study))]
        (pd.concat(results, ignore_index=True) if results else pd.DataFrame()).to_csv(output / "csv" / "factorial_decision_effects.csv",
                                                                                     index=False)
        extension = pd.DataFrame()
        if any(d["extension_conditions"] for d in designs(study)):
            # the runs at extension levels (owner, 2026-11-24): their own table and, for the decisions of a factor with extension levels, the
            # effects of the pairs that hold one of them; everything else reads the complete grid above
            extension = factorial_runs(study, data, headline, hci, extension=True)
            extension.to_csv(output / "csv" / "factorial_extension_runs.csv", index=False)
            results = [factor_effects(table, study, decision, extension=extension)[0] for decision in factor_decisions(study)
                       if factors(study)[decision["factor"]].get("extension_levels")] if len(extension) else []
            (pd.concat(results, ignore_index=True) if results else pd.DataFrame()).to_csv(
                output / "csv" / "factorial_extension_decision_effects.csv", index=False)
        every_run = pd.concat([table.assign(extension=False), extension.assign(extension=True)], ignore_index=True)
        ratios = pd.DataFrame()
        if benchmark_curves.declared(study):
            # the benchmark curves of the configurations figures (owner, 2026-11-25: UCJ-SQD and random-CR beside HCI) and each run's error
            # over theirs at its own dimension and shots; a table's errors checked against the exact energies of this report
            exact = runs.groupby(runs["system"].astype(str))["E_ref"].first().to_dict() if "E_ref" in runs else None
            curves = benchmark_curves.curves(study, output, exact)
            curves.to_csv(output / "csv" / "benchmark_curves.csv", index=False)
            ratios = benchmark_curves.ratios(every_run, curves, list(benchmark_curves.declared(study)))
            ratios.to_csv(output / "csv" / "factorial_benchmark_ratios.csv", index=False)
        if spec.get("every_setting_table"):
            every_setting(study, every_run, ratios).to_csv(output / "csv" / "factorial_every_setting.csv", index=False)
        if setting_diagnostics.groups(study):
            # the diagnostics of one setting (owner, 2026-11-25): per run and UCSF state its shots and, with remaining_exact_weight, the FCI
            # weight it never diagonalized; the per-run checks; the round-score histograms of its runs
            states, checks, histogram, by_round = setting_diagnostics.compute(study, every_run, output)
            states.to_csv(output / "csv" / "setting_diagnostics_states.csv", index=False)
            checks.to_csv(output / "csv" / "setting_diagnostics_runs.csv", index=False)
            histogram.to_csv(output / "csv" / "setting_diagnostics_score_histogram.csv", index=False)
            if any(g.get("remaining_exact_weight_per_round") for g in setting_diagnostics.groups(study)):
                by_round.to_csv(output / "csv" / "setting_diagnostics_states_by_round.csv", index=False)
    if spec.get("arms"):
        arms = arm_runs(study, data, headline, hci)
        effects = [arm_effects(arms, study, decision) for decision in decisions(study) if decision["kind"] == "paired"]
        (pd.concat(effects, ignore_index=True) if effects else pd.DataFrame()).to_csv(output / "csv" / "arm_decision_effects.csv", index=False)
        same = [same_sampled_determinants(arms, decision) for decision in decisions(study) if decision.get("same_samples")]
        if same:
            pd.concat(same, ignore_index=True).to_csv(output / "csv" / "arm_decision_same_samples.csv", index=False)
    if spec.get("error_bound_lines"):
        # the bound's lines of the epsilon_2 figures (owner, 2026-11-23), every run's own estimate, cached per run under the report's cache
        from .error_bound_runs import report_bounds
        report_bounds(study, output).to_csv(output / "csv" / "error_bound_runs.csv", index=False)


# ── the owner's rule from the verdicts to a pick (plan 3.5), and each option against the stored headline ─────────────────────────

# step 1: they must agree (a conflict is not separated); against both HCI curves where the study has two ([2Fe-2S]), each one counts
ENERGY_CRITERIA = ("energy_for_the_shots", "energy_for_the_dimension", "energy_for_the_dimension_against_af_seeded_hci")
# step 2: quantum cost and classical cost, likewise; the classical cost free of the order the runs ran in (owner, 2026-11-21, option (c)):
# the measured wall time stays a criterion to read, not to pick by
COST_CRITERIA = ("shots_used", "wall_time_with_every_state_rebuild_charged")


def _side(verdicts: list[str]) -> str | None:
    """"A" or "B" when at least one of ``verdicts`` separates the two and none points the other way; else None."""
    sides = {{"A better": "A", "B better": "B"}.get(v) for v in verdicts} - {None}
    return sides.pop() if len(sides) == 1 else None


def preferred_level(effects: pd.DataFrame, factor: Mapping[str, Any], a: Any, b: Any) -> tuple[Any, int]:
    """The owner's rule (plan 3.5) between levels ``a`` and ``b`` of ``factor`` on the unsplit rows of one system and design: (the
    preferred level, the step that chose it). 1: the energy separates them (energy for the shots and for the dimension; opposite
    directions are not separated); 2: else the cost does (shots used and wall time, likewise); 3: else the level with the least work or
    new formalism (the factor's ``rank_by_least_work``, lowest first; levels of equal rank: None, the owner chooses)."""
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


def picks(effects: pd.DataFrame, study: Any, decision: Mapping[str, Any]) -> pd.DataFrame:
    """Per design and system (no pooled pick), the rule's choice between every two levels (``pairwise``: "A vs B: pick (step)") and
    the ``pick``: the level preferred to every other one, or missing when none is."""
    factor = factors(study)[decision["factor"]]
    main = effects[(effects["decision"] == decision["name"]) & effects["split_factor"].isna() & (effects["system"] != POOLED)]
    rows = []
    for (design, system), g in main.groupby(["design", "system"], sort=False):
        chosen = {(a, b): preferred_level(g, factor, a, b) for a, b in level_pairs(factor)}
        winners = [level for level in factor["levels"]
                   if all(choice == level for (a, b), (choice, _) in chosen.items() if level in (a, b))]
        # a level as the study writes it: epsilon_2 in Ha when its symbol names the square root (owner, 2026-11-25), else as stored
        named = (lambda v: tick_label(factor, v)) if factor.get("symbol_names_the_square_root") else str
        rows.append({"decision": decision["name"], "design": design, "system": system, "pick": winners[0] if winners else None,
                     "pairwise": "; ".join(f"{named(a)} vs {named(b)}: {'the owner chooses' if c is None else named(c)} (step {s})"
                                           for (a, b), (c, s) in chosen.items())})
    return pd.DataFrame(rows)


def shots_factor(design: Mapping[str, Any], study: Any) -> str:
    """The design's factor of the fixed shots b (the shots a policy gives one state per round): the variable each figure curve runs through."""
    declared = factors(study)
    return next(f for f in design["factors"] if declared[f]["column"] == "shots_per_round_policy_fixed_shots")


def epsilon_1_factor(design: Mapping[str, Any], study: Any) -> str | None:
    """The design's factor of epsilon_1, if it varies it: its levels of one setting are the same runs stopped at different rounds."""
    declared = factors(study)
    return next((f for f in design["factors"] if declared[f]["column"] == EPSILON_1), None)


# a run's bound at probability 1 - gamma (sqdlab.error_bound_runs.FIGURE_BOUND), when its report draws the bound's lines
ERROR_BOUND = "error_bound"


def with_error_bounds(runs: pd.DataFrame, output: Path) -> pd.DataFrame:
    """``runs`` with each run's bound (:data:`ERROR_BOUND`, Ha) and admission certificate (``admission_certificate``, Ha) from
    csv/error_bound_runs.csv, by its post-processing record; unchanged when the report has none."""
    bounds = read(output, "error_bound_runs")
    if bounds.empty or not {"jsonl", "line"} <= set(runs):
        return runs
    from .error_bound_runs import FIGURE_BOUND
    columns = bounds[["jsonl", "line", FIGURE_BOUND, "E_adm_certificate"]].rename(columns={FIGURE_BOUND: ERROR_BOUND,
                                                                                            "E_adm_certificate": "admission_certificate"})
    return runs.drop(columns=[ERROR_BOUND, "admission_certificate"], errors="ignore").merge(columns, on=["jsonl", "line"], how="left",
                                                                                           validate="many_to_one")


def figure_point(runs: pd.DataFrame) -> dict[str, float]:
    """One point of a decision figure over ``runs``: the figure mean of the error after rotation with the ends of its one-SD error bar
    (sqdlab.stats.figure_error_mean), the arithmetic means of the shots used and the dimension with their SDs, and with
    :func:`with_error_bounds`, the figure mean of the runs' bounds (``error_bound``) and how many runs have one."""
    error = figure_error_mean(runs["err_after"].to_numpy(float))
    point = {"error_after_rotation": error["error_mean"], "error_after_rotation_low": error["error_low"],
             "error_after_rotation_high": error["error_high"], "shots_used": float(runs["shots_used"].mean()),
             "shots_used_sd": float(runs["shots_used"].std(ddof=1)), "dimension": float(runs["dim"].mean()),
             "dimension_sd": float(runs["dim"].std(ddof=1))}
    if ERROR_BOUND in runs:       # the bound's figure mean over the runs that have one (csv/error_bound_runs.csv merged in)
        point.update(error_bound=figure_error_mean(runs[ERROR_BOUND].dropna().to_numpy(float))["error_mean"],
                     error_bound_runs=int(runs[ERROR_BOUND].notna().sum()))
    return point


def level_curves(runs: pd.DataFrame, study: Any, decision: Mapping[str, Any]) -> pd.DataFrame:
    """Per design that varies the decision's factor, system, level of the factor and b (:func:`shots_factor`), over the seeds and the
    combinations of the other factors: :func:`figure_point` (the design is balanced, so two levels' geometric means differ by the mean
    paired difference); and the point against the stored headline: per seed, the mean
    over its runs of log(error / headline error at the run's shots), over the seeds ``headline_ratio`` with its 95 % interval and
    ``against_headline`` (``below``: the interval lies below 1; ``above``; ``not separated``; ``no headline data``: no run inside the
    headline's budgets, which is not compared)."""
    name = decision["factor"]
    rows = []
    for design in designs(study):
        mine = runs[runs["design"] == design["name"]]
        if name not in design["factors"] or mine.empty:
            continue
        along = shots_factor(design, study)
        keys = ["system", name] + ([along] if along != name else [])
        for key, g in mine.groupby(keys, sort=False):
            ratio = np.log(g["error_over_headline_error_at_the_same_shots"])
            per_seed = ratio.groupby(g["seed"]).mean().dropna()
            n = len(per_seed)
            half = float(stats.t.ppf(.975, n - 1) * per_seed.std(ddof=1) / np.sqrt(n)) if n > 1 else np.nan
            low, high = np.exp(per_seed.mean() - half), np.exp(per_seed.mean() + half)
            rows.append({"decision": decision["name"], "design": design["name"], **dict(zip(["system", "level", "b"], (*key, key[-1]))),
                         "runs": len(g), **figure_point(g),
                         "seeds_against_headline": n, "runs_against_headline": int(ratio.notna().sum()),
                         "headline_ratio": float(np.exp(per_seed.mean())) if n else np.nan, "headline_ratio_low": low, "headline_ratio_high": high,
                         "against_headline": ("no headline data" if not n else "one seed" if n < 2 else "below" if high < 1
                                              else "above" if low > 1 else "not separated")})
    return pd.DataFrame(rows)


def beats_the_headline(curves: pd.DataFrame) -> pd.DataFrame:
    """Per design, system and level (one figure curve), where it beats the stored headline (owner, 2026-11-20: "over some range, never,
    or always"), over its points with headline data: ``always`` (every such point below), ``never`` (none below), or ``over b = ...``
    (the points below, with their shots used); the points without headline data are listed apart, not compared."""
    rows = []
    for (design, system, level), g in curves.groupby(["design", "system", "level"], sort=False):
        compared = g[g["against_headline"] != "no headline data"]
        below = compared[compared["against_headline"] == "below"]
        verdict = ("no headline data" if compared.empty else "always" if len(below) == len(compared) else "never" if below.empty
                   else "over " + ", ".join(f"b = {b:g} ({s:.2g} shots)" for b, s in zip(below["b"], below["shots_used"])))
        rows.append({"design": design, "system": system, "level": level, "beats_the_headline": verdict,
                     "not_compared": ", ".join(f"b = {b:g}" for b in g.loc[g["against_headline"] == "no headline data", "b"])})
    return pd.DataFrame(rows)


# ── D3: the two shot policies, which share no b (plan 3.2) ────────────────────────────────────────────────────────────────────────

# "every b": every b of one policy against every b of the other, at the same seed and levels of the factors both vary; "best b": each policy
# at its b with the lowest median over the seeds of the criterion (the cost criteria at the b of the energy for the shots), per system and
# combination. Only the reference scales put the two on one scale over every b; the cost is compared at the best b.
POLICY_COMPARISONS = {"every b": ENERGY_CRITERIA, "best b": (*ENERGY_CRITERIA, *COST_CRITERIA, "wall_time")}     # the measured one: read only


def policy_decisions(study: Any) -> list[Mapping[str, Any]]:
    """The declared decisions of ``kind = "policy"``: two designs (``designs``) that differ in their shot policy and share no b, the second
    one's ``each_level_of`` factor (the score floor) compared level by level (plan section 2, D3)."""
    return [d for d in study.sections.get("rounds_decided_during_the_run", {}).get("decision", []) if d["kind"] == "policy"]


def best_b(rows: pd.DataFrame, keys: list[str], by: str) -> pd.DataFrame:
    """Per combination of ``keys``: the ``b`` whose median over the seeds of ``by`` is the lowest (none where no b is scored)."""
    medians = rows.groupby([*keys, "b"], dropna=False)[by].median().reset_index()
    medians = medians[medians[by].notna()]
    return medians.loc[medians.groupby(keys, dropna=False)[by].idxmin(), [*keys, "b"]]


def policy_pairs(runs: pd.DataFrame, study: Any, decision: Mapping[str, Any], criterion: str, comparison: str,
                 level: Any = None) -> pd.DataFrame:
    """The pairs of one policy comparison (:data:`POLICY_COMPARISONS`) as :func:`matched_pairs` gives them: one row per system, seed and
    combination of the factors both designs vary (with "every b", per b of each policy too: ``b_a``, ``b_b``), the second design at
    ``level`` of its ``each_level_of`` factor."""
    by_name = {d["name"]: d for d in designs(study)}
    first, second = (by_name[name] for name in decision["designs"])
    shared = [f for f in first["factors"] if f in second["factors"]]
    column, chooser = CRITERIA[criterion][0], CRITERIA[criterion if criterion in ENERGY_CRITERIA else "energy_for_the_shots"][0]
    keys = ["system", "seed", *shared]

    def side(design, at):
        rows = runs[runs["design"] == design["name"]]
        if at is not None:
            rows = rows[is_level(rows[decision["each_level_of"]], at)]
        rows = rows[[*dict.fromkeys([*keys, shots_factor(design, study), column, chooser])]].rename(columns={shots_factor(design, study): "b"})
        if comparison == "best b":
            rows = rows.merge(best_b(rows, ["system", *shared], chooser), on=["system", *shared, "b"])
        return rows.rename(columns={column: "value"})[[*keys, "b", "value"]]

    a, b = side(first, None), side(second, level)
    pairs = a.merge(b, on=keys, how="outer", suffixes=("_a", "_b"), indicator=True)
    pairs["present"] = pairs.pop("_merge") == "both"
    pairs = pairs.rename(columns={"value_a": "a", "value_b": "b"})
    return pairs[[*keys, "b_a", "b_b", "a", "b", "present"]]


def policy_effects(runs: pd.DataFrame, study: Any, decision: Mapping[str, Any]) -> pd.DataFrame:
    """The effects of the policy decision, in the rows of :func:`factor_effects`: per comparison (:data:`POLICY_COMPARISONS`, in
    ``comparison``), level of the second design's ``each_level_of`` factor, criterion and system (then pooled), the first design (A)
    against the second (B; ``level_b`` names its level, e.g. ``lowest_scored_state_gets_b at the low score floor``), with the verdict.
    Benjamini-Hochberg within the decision (``p_bh``)."""
    each = decision.get("each_level_of")
    levels = factors(study)[each]["levels"] if each else [None]
    systems = [s for s in study.systems if s in set(runs["system"])] if len(runs) else []
    rows = []
    for comparison, criteria in POLICY_COMPARISONS.items():
        for level, criterion in itertools.product(levels, [c for c in criteria if c in scored_criteria(runs)]):
            pairs = policy_pairs(runs, study, decision, criterion, comparison, level)
            scopes = [(s, pairs[pairs["system"] == s]) for s in systems] + ([(POOLED, pairs)] if len(systems) > 1 else [])
            for system, these in scopes:
                effect, _ = paired_effect_of_levels(these, ["system", "seed"])
                rows.append({"decision": decision["name"], "design": "both", "factor": "shot_policy", "comparison": comparison,
                             "level_a": decision["designs"][0],
                             "level_b": decision["designs"][1] + (f" at the {level} {factors(study)[each]['label'].lower()}" if each else ""),
                             "criterion": criterion, "system": system, "split_factor": None, "split_level": None, **effect,
                             "verdict": verdict(effect),
                             "within_ten_percent": bool(WITHIN_TEN_PERCENT[0] <= effect["effect"] <= WITHIN_TEN_PERCENT[1])})
    effects = pd.DataFrame(rows)
    if len(effects):
        effects["p_bh"] = bh_adjust(effects["p"].to_numpy())
    return effects


def policy_picks(effects: pd.DataFrame, decision: Mapping[str, Any]) -> pd.DataFrame:
    """The owner's rule (plan 3.5) between the two policies, per system and level of the second one's ``each_level_of`` factor, at the
    best b (where the cost is compared; over every b only the energy is, and a pick there would skip step 2). Step 3: the declared
    ``rank_by_least_work`` of the two designs."""
    mine = effects[(effects["decision"] == decision["name"]) & (effects["comparison"] == "best b") & (effects["system"] != POOLED)]
    option = {"levels": list(decision["designs"]), "rank_by_least_work": decision.get("rank_by_least_work", [0, 0])}
    rows = []
    for (system, level_b), g in mine.groupby(["system", "level_b"], sort=False):
        by = g.assign(level_b=decision["designs"][1])
        choice, step = preferred_level(by, option, *decision["designs"])
        rows.append({"decision": decision["name"], "system": system, "level_b": level_b, "comparison": "best b",
                     "pick": "the owner chooses" if choice is None else choice if choice == decision["designs"][0] else level_b, "step": step})
    return pd.DataFrame(rows)


# ── the first runs: the declared arms with the criteria, their paired effects (D2, D5 "none", D10), and D2's identity ─────────────

def arm_runs(study: Any, data: pd.DataFrame, headline: pd.DataFrame, hci: pd.DataFrame) -> pd.DataFrame:
    """The runs of every declared arm with the criteria (:func:`with_criteria`): one row per arm and run (a run in two arms, as A2, is in
    both), with the sampled-determinant file of its sampling call (``sds_file``, beside ``sample_jsonl``)."""
    arms = study.sections.get("rounds_decided_during_the_run", {}).get("arms", {})
    rows = pd.concat([arm_rows(study, data, arm) for arm in arms], ignore_index=True) if arms else pd.DataFrame()
    if rows.empty:
        return rows
    rows = with_criteria(rows, headline, hci)
    keep = ["arm", "condition", "system", "frame", "seed", "replicate", "scorer", "stop_reason", *(c for c, _ in CRITERIA.values()), "err_before",
            "sds_file", "sample_jsonl", "jsonl", "line"]
    return rows[[c for c in dict.fromkeys(keep) if c in rows]]


def arm_pairs(arms: pd.DataFrame, arm_a: str, arm_b: str, column: str) -> pd.DataFrame:
    """Two arms' runs paired by system and seed (the first runs' arms share their seeds), as :func:`matched_pairs` gives them."""
    def side(arm):
        rows = arms[arms["arm"] == arm]
        if rows.duplicated(["system", "seed"]).any():
            raise ValueError(f"arm {arm}: several runs share a system and seed")
        return rows.set_index(["system", "seed"])[column].astype(float)

    a, b = side(arm_a), side(arm_b)
    pairs = pd.concat({"a": a, "b": b}, axis=1)
    pairs["present"] = pairs.index.isin(a.index) & pairs.index.isin(b.index)
    return pairs.reset_index()


def direction(effect: float) -> str | None:
    """What one seed can say (plan D10, the 14-orbital first runs): A lower, equal (RELATIVE_TIE) or higher than B."""
    if not np.isfinite(effect):
        return None
    return "equal" if abs(np.log(effect)) <= RELATIVE_TIE else "A lower" if effect < 1 else "A higher"


def arm_effects(arms: pd.DataFrame, study: Any, decision: Mapping[str, Any]) -> pd.DataFrame:
    """A paired decision of the first runs (plan 3.2 on its arms): per series, every two of its levels (B the earlier declared, A the later:
    "No score floor / Score floor 1e-6 Ha"), criterion and system, then pooled, the effect A / B over the seeds both arms ran, its verdict
    and ``direction`` (:func:`direction`; with one seed, at 14 orbitals, the only reading)."""
    systems = [s for s in study.systems if s in set(arms["system"])] if len(arms) else []
    rows = []
    for series in decision["series"]:
        for i, j in itertools.combinations(range(len(series["arms"])), 2):
            arm_a, arm_b = series["arms"][j], series["arms"][i]
            for criterion in scored_criteria(arms[arms["arm"].isin([arm_a, arm_b])]):
                pairs = arm_pairs(arms, arm_a, arm_b, CRITERIA[criterion][0])
                scopes = [(s, pairs[pairs["system"] == s]) for s in systems] + ([(POOLED, pairs)] if len(systems) > 1 else [])
                for system, these in scopes:
                    effect, _ = paired_effect_of_levels(these, ["system", "seed"])
                    rows.append({"decision": decision["name"], "series": series["label"], "level_a": decision["levels"][j],
                                 "level_b": decision["levels"][i], "arm_a": arm_a, "arm_b": arm_b, "criterion": criterion, "system": system,
                                 **effect, "verdict": verdict(effect), "direction": direction(effect["effect"]),
                                 "within_ten_percent": bool(WITHIN_TEN_PERCENT[0] <= effect["effect"] <= WITHIN_TEN_PERCENT[1])})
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
    """D2 (plan section 2): per series, every two arms, system and seed, whether the two runs sampled the same determinants, read from their
    sampled-determinant files (one determinant per line): ``identical_files`` (byte for byte), ``same_determinants`` (the same set), the
    determinants of each and those of one only. A pair with a run or a file missing is listed with ``present`` False."""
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


# ── D8 and D9: the configurations (plan 3.4) ──────────────────────────────────────────────────────────────────────────────────────

TARGET_ERRORS_HA = (1.6e-3, 1e-4, 1e-5)      # plan 3.4: chemical accuracy, 0.1 mHa and 0.01 mHa, after rotation
FRONT_AXES = {"shots": ("mean_shots_used", ("energy_for_the_shots",)),
              "dimension": ("mean_dimension", ("energy_for_the_dimension", "energy_for_the_dimension_against_af_seeded_hci",
                                                 "energy_for_the_dimension_against_the_headline"))}


def geometric_interval(values: pd.Series) -> tuple[float, float, float, int]:
    """The geometric mean of ``values`` over the seeds (one each) with its 95 % interval by Student t on the logs, and the seeds it rests
    on; missing where a value is not positive."""
    x = values.dropna().to_numpy(float)
    if not len(x) or (x <= 0).any():
        return np.nan, np.nan, np.nan, len(x)
    z = np.log(x)
    half = float(stats.t.ppf(.975, len(z) - 1) * z.std(ddof=1) / np.sqrt(len(z))) if len(z) > 1 else np.nan
    return float(np.exp(z.mean())), float(np.exp(z.mean() - half)), float(np.exp(z.mean() + half)), len(z)


def configuration_text(row: Mapping[str, Any], design: Mapping[str, Any]) -> str:
    """A configuration as one string, the same in every study (its design and the declared level of each factor): it matches a
    configuration of N2 with the same one of [2Fe-2S]."""
    return "; ".join([design["name"], *(f"{f} = {row[f]}" for f in design["factors"])])


def configurations(runs: pd.DataFrame, study: Any) -> pd.DataFrame:
    """One row per design, system and configuration (a combination of the levels of the design's factors), over its seeds (one run each):
    their number; the means of the shots used and the dimension, the median of the rounds run; the geometric mean of the error after rotation (missing
    when one is not positive); per reference scale (the energy criteria of CRITERIA) its geometric mean over the seeds it scores, with the
    95 % interval and that number of seeds; per target error (TARGET_ERRORS_HA) the seeds that reach it after rotation."""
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
    """D8: the configurations whose seeds reach ``target`` after rotation in all but at most one (6 of 7)."""
    return (configs["seeds"] >= 2) & (configs[f"seeds_reaching_{target:g}_ha"] >= configs["seeds"] - 1)


def target_configurations(configs: pd.DataFrame, target: float, *, top: int = 5) -> pd.DataFrame:
    """D8 per system: among the configurations that reach ``target`` (:func:`reaches`; ``every_seed``: all of them do), the ``top`` with
    the fewest mean shots used (``ranked_by`` shots) and the ``top`` with the smallest mean dimension (``dimension``)."""
    reached = configs[reaches(configs, target)].assign(target_ha=target)
    reached["every_seed"] = reached[f"seeds_reaching_{target:g}_ha"] == reached["seeds"]
    parts = [g.sort_values(column, kind="stable").head(top).assign(ranked_by=by)
             for _, g in reached.groupby("system", sort=False)
             for by, column in (("shots", "mean_shots_used"), ("dimension", "mean_dimension"))]
    return pd.concat(parts, ignore_index=True) if parts else reached.assign(ranked_by=None).iloc[0:0]


def serving_every_system(configs: pd.DataFrame, target: float) -> pd.DataFrame:
    """D8's verdict: the configurations that reach ``target`` in every system of ``configs`` (the studies' configurations stacked; N2 at
    each geometry and [2Fe-2S] are systems), with the geometric mean over the systems of their mean shots used and mean dimension
    (each system counted once), cheapest first by shots (``rank_by_shots``) and by dimension (``rank_by_dimension``); empty: none serves
    all."""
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
    """D9 (plan 3.4): per system and axis (FRONT_AXES), the configurations of every design on the front of the geometric-mean error after
    rotation against the mean shots used, or against the mean dimension, with their reference scales (:func:`configurations`)."""
    parts = [g[on_the_front(g[x], g["error_after_rotation"])].assign(axis=axis).sort_values(x)
             for _, g in configs.groupby("system", sort=False) for axis, (x, _) in FRONT_AXES.items()]
    return pd.concat(parts, ignore_index=True) if parts else configs.iloc[0:0]


def front_verdicts(front: pd.DataFrame) -> pd.DataFrame:
    """D9's verdict per system, axis and reference scale: the front's configurations, those the scale compares (some seeds inside the
    reference's stored points), the share of them below 1 and the share whose interval lies below 1, and the smallest value with its
    interval and configuration."""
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


# ── supporting measures (plan section 4: they explain verdicts, they are not verdicts) ───────────────────────────────────────────────

VARIANCE_OUTCOMES = ("error_after_rotation", "shots_used", "dimension", "rounds_run", "wall_time_with_every_state_rebuild_charged")
# the two-setting tables of plan section 4, by the run columns of their factors: (policy and b, scorer), (scorer, floor), (b, floor),
# (b, epsilon_1), (epsilon_1, epsilon_2); a design that does not vary both has none of that pair
TWO_SETTINGS = (("shots_per_round_policy_fixed_shots", "scorer"), ("scorer", "shots_per_round_policy_score_floor"),
                ("shots_per_round_policy_fixed_shots", "shots_per_round_policy_score_floor"),
                ("shots_per_round_policy_fixed_shots", "rounds_policy_energy_lowering_threshold"),
                ("rounds_policy_energy_lowering_threshold", "sector_admission_threshold"))


def balance(runs: pd.DataFrame, design: Mapping[str, Any], study: Any) -> dict[str, int]:
    """The design's cells (every combination of its factors' levels, per seed) and those without exactly one run."""
    declared = factors(study)
    seeds = runs["seed"].nunique()
    expected = seeds * int(np.prod([len(declared[f]["levels"]) for f in design["factors"]]))
    counts = runs.groupby([*design["factors"], "seed"], dropna=False).size()
    return {"cells": expected, "cells_not_one_run": int(expected - (counts == 1).sum())}


def variance_shares(runs: pd.DataFrame, study: Any) -> pd.DataFrame:
    """Which factor moves an outcome most (plan section 4): per design, system and outcome (VARIANCE_OUTCOMES, log10), least squares with
    the seed as a block, every main effect and every two-factor interaction; the share of the total sum of squares of each term, of the seed
    and of the rest (the higher interactions and the scatter). Balanced (every cell one run), the shares do not depend on the order of the
    terms; ``cells_not_one_run`` says when a cell breaks the balance. No p-values. An outcome with a missing or non-positive value is
    listed with its count and no shares."""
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


def two_settings(runs: pd.DataFrame, study: Any) -> pd.DataFrame:
    """Two settings at a time (plan section 4): per design, system, pair of TWO_SETTINGS the design varies and energy criterion, at each
    pair of levels the geometric mean over the seeds and the combinations of the other factors of the criterion, with the runs it scores
    and the runs there are."""
    declared = factors(study)
    rows = []
    for design in designs(study):
        mine = runs[runs["design"] == design["name"]]
        by_column = {declared[f]["column"]: f for f in design["factors"]}
        for first, second in ((by_column[a], by_column[b]) for a, b in TWO_SETTINGS if a in by_column and b in by_column):
            for criterion in (c for c in ENERGY_CRITERIA if c in scored_criteria(mine)):
                column = CRITERIA[criterion][0]
                for (system, level_first, level_second), g in mine.groupby(["system", first, second], sort=False):
                    scored = g[column].dropna()
                    rows.append({"design": design["name"], "system": system, "first": first, "second": second, "level_first": level_first,
                                 "level_second": level_second, "criterion": criterion,
                                 "geometric_mean": float(np.exp(np.log(scored).mean())) if len(scored) and (scored > 0).all() else np.nan,
                                 "runs_scored": len(scored), "runs": len(g)})
    return pd.DataFrame(rows)


def rounds_and_endings(runs: pd.DataFrame, study: Any) -> pd.DataFrame:
    """Rounds and endings (plan section 4): per design, system, epsilon_1 and epsilon_2, over the runs of every other setting: the rounds
    run (median, 10th and 90th percentile), the runs ended by each stop reason, the share ended by no_score_left (no state left above the
    score floor), and the median wall time."""
    declared = factors(study)
    rows = []
    for design in designs(study):
        mine = runs[runs["design"] == design["name"]]
        by_column = {declared[f]["column"]: f for f in design["factors"]}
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


def every_setting(study: Any, runs: pd.DataFrame, ratios: pd.DataFrame | None = None) -> pd.DataFrame:
    """One table of every setting (2026-11-25: the main session picks the best setting from it): one row per design without a score floor
    (the settings the configurations figures draw), system, allocation scorer, epsilon_2, b and epsilon_1, the complete grid and its
    extension together (``runs``: both run tables, ``extension`` true for the latter's runs), over the setting's seeds: their number, those
    at chemical accuracy (error after rotation at most the study's ``chem_acc_ha``), the figure mean of the error after and before rotation
    with the ends of its one-SD bar (sqdlab.stats.figure_error_mean: geometric, owner 2026-11-23), the arithmetic mean and SD of the
    dimension, the shots used and the rounds run, and per reference scale (the energy criteria of CRITERIA, and with ``ratios`` the
    benchmark curves' ratios, sqdlab.benchmark_curves) the geometric mean over the seeds it scores and their number (a run outside the
    reference's stored points has no ratio). Rows in the declared order of the designs, the systems and the scorers, then epsilon_2 and
    epsilon_1 largest first and b smallest first."""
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
        by_column = {declared[f]["column"]: f for f in design["factors"]}
        if "shots_per_round_policy_score_floor" in by_column or not set(EVERY_SETTING_KEYS) <= set(by_column):
            continue
        mine = runs[runs["design"] == design["name"]]
        keys = [by_column[c] for c in EVERY_SETTING_KEYS]
        for (system, *levels), g in mine.groupby(["system", *keys], sort=False):
            if g["seed"].duplicated().any() or g["extension"].nunique() > 1:
                raise ValueError(f"{design['name']}, {system}, {dict(zip(keys, levels))}: a seed twice, or runs of both run tables")
            row = {"design": design["name"], "system": str(system), **dict(zip(EVERY_SETTING_KEYS.values(), levels))}
            row.update(sqrt_epsilon_2_ha=float(np.sqrt(float(row["epsilon_2_ha2"]))), extension=bool(g["extension"].iloc[0]),
                       seeds=int(g["seed"].nunique()), seeds_at_chemical_accuracy=int((g["err_after"] <= study.chem_acc_ha).sum()))
            for name, column in EVERY_SETTING_ERRORS:
                mean = figure_error_mean(g[column].to_numpy(float))
                row.update({name: mean["error_mean"], f"{name}_low": mean["error_low"], f"{name}_high": mean["error_high"]})
            for name, column in EVERY_SETTING_MEANS:
                row.update({name: float(g[column].mean()), f"{name}_sd": float(g[column].std(ddof=1)) if len(g) > 1 else np.nan})
            for column in reference_scales:
                value, _, _, n = geometric_interval(g[column])
                row.update({column: value, f"{column}_seeds": n})
            rows.append(row)
    table = pd.DataFrame(rows)
    if table.empty:
        return table
    order = {"design": [d["name"] for d in designs(study)], "system": [str(s) for s in study.systems],
             "scorer": next((f["levels"] for f in declared.values() if f["column"] == "scorer"), [])}
    rank = {c: table[c].map({v: i for i, v in enumerate(levels)}) for c, levels in order.items()}
    table = table.assign(**{f"_{c}": r for c, r in rank.items()}, _eps2=-table["epsilon_2_ha2"].astype(float),
                         _eps1=-table["epsilon_1_ha"].astype(float), _b=table["b"].astype(float))
    table = table.sort_values(["_design", "_system", "_scorer", "_eps2", "_b", "_eps1"], kind="stable")
    return table.drop(columns=[c for c in table if c.startswith("_")]).reset_index(drop=True)


def is_a_study_of_these_runs(study: Any) -> bool:
    """A study that declares ``[rounds_decided_during_the_run]``: its benchmark and diagnostics figures would hold only the stored references
    at a definite N and R, and are not drawn (plan 2026-11-20, section 6); the references appear inside its own figures."""
    return bool(study.sections.get("rounds_decided_during_the_run"))


def seeds_text(runs: pd.DataFrame, study: Any) -> str:
    """The seeds a table or figure of the grid rests on, from its runs: ``7 per system, shared by every configuration of it`` (a range when
    the systems differ); when some configuration (design and levels of its factors) lacks a seed of its system, the range over the
    configurations as well."""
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


def policy_curves(runs: pd.DataFrame, study: Any, decision: Mapping[str, Any]) -> pd.DataFrame:
    """D3's figure (and D4's: b within each policy): per policy (the second at each level of its ``each_level_of`` factor, named as
    :func:`policy_effects` names it), system and b, over the seeds and the combinations of the factors both policies vary:
    :func:`figure_point`."""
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


def surface_groups(study: Any) -> list[Mapping[str, Any]]:
    """The declared figures of the error over b, epsilon_1 and epsilon_2 (``[[rounds_decided_during_the_run.surface]]``: ``name``,
    ``title``, ``design``, and ``held``, a level for every other factor of the design; owner, 2026-11-23)."""
    return list(study.sections.get("rounds_decided_during_the_run", {}).get("surface", []))


def surface_factors(design: Mapping[str, Any], study: Any) -> list[str]:
    """The three factors a surface spans: b, epsilon_1 and epsilon_2 (the factor of the sector admission threshold)."""
    declared = factors(study)
    eps2 = next(f for f in design["factors"] if declared[f]["column"] == "sector_admission_threshold")
    return [shots_factor(design, study), epsilon_1_factor(design, study), eps2]


def surface_cells(runs: pd.DataFrame, study: Any, group: Mapping[str, Any]) -> pd.DataFrame:
    """Per system and combination of b, epsilon_1 and epsilon_2 of the group's design, its other factors at the ``held`` levels: the
    figure mean over the seeds of the error after rotation (``error_after_rotation``, Ha; :func:`means_over_seeds`) and the seeds it is over
    (``seeds``)."""
    design = next(d for d in designs(study) if d["name"] == group["design"])
    rows = runs[runs["design"] == design["name"]]
    for name, level in group.get("held", {}).items():
        rows = rows[is_level(rows[name], level)]
    return means_over_seeds(rows.rename(columns={"err_after": "error_after_rotation"}), ["system", *surface_factors(design, study)],
                            ["error_after_rotation"])


def axis_label(factor: Mapping[str, Any]) -> str:
    """A factor as an axis names it: its label with its unit (``$\\epsilon_1$ (Ha)``; with a ``square_root_unit``, its square root in that
    unit, as the ticks write it: ``$\\sqrt{\\epsilon_2}$ (Ha)``); a score floor's unit differs by scorer."""
    unit = factor.get("unit", "")
    if factor.get("square_root_unit") and factor.get("symbol_names_the_square_root"):
        return f"{factor['label']} ({factor['square_root_unit']})"
    if factor.get("square_root_unit"):
        return f"$\\sqrt{{{factor['label'].strip('$')}}}$ ({factor['square_root_unit']})"
    return f"{factor['label']} ({unit})" if unit and "values" not in factor else factor["label"]


def tick_label(factor: Mapping[str, Any], level: Any) -> str:
    """A level as a tick writes it, the axis naming the factor: ``$10^{-5}$``, ``low``, a scorer by its name without the amplitude access
    (every scorer of the grid has none; the caption says so)."""
    if factor["column"] == "scorer":
        return scorer_style(level)[0].replace(", no amplitude access", "")
    if "values" in factor or not isinstance(level, (int, float)):
        return str(level)
    if factor.get("square_root_unit"):      # the square root alone, as the axis names it
        return f"${square_root(level)}$"
    return f"${power_of_ten(float(level))}$"
