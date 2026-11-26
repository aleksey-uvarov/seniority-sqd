"""The benchmark curves the configurations figures of a factorial grid draw beside HCI (owner, 2026-11-25: "We are benchmarking against
HCI right now, but I also want benchmarks against UCJ and against noise plus configuration recovery"), and each run's error over
theirs at the same dimension and at the same shots.

A study declares them in ``[rounds_decided_during_the_run.benchmark_curves]``, a baseline name -> where its runs are:

    ucj_sqd = "ucj_variants"    the report's own declared UCJ-SQD curve: the ``headline_best`` rows of csv/ucj_variants.csv
                                ([benchmark.ucj.curve]; in the grid studies three repetitions, split spins on), its error before any rotation
    random_cr = "<table>"       the rows of that ``baseline`` in a table with :data:`BASELINE_RUNS_COLUMNS` (the baseline agent's
                                ``baseline_runs.csv``, 2026-11-25): random-CR at its last recovery iteration; ``ucj_sqd`` from such a
                                table at the repetitions [benchmark.ucj.curve] declares; the ``*_pooled_alpha_and_beta_strings`` arms
                                (:data:`POOLED_ARMS`) the same samples solved in U x U, U the alpha and beta strings pooled; the
                                ``*_sampled_determinants_only`` arms (:data:`SAMPLED_DETERMINANTS_ONLY`, owner 2026-11-25) solved in
                                the span of the sampled determinants alone, no product of strings

A curve point is one shot budget of one system: over its seeds, the figure mean of the error (sqdlab.stats.figure_error_mean, with the
ends of its one-SD bar), the geometric mean (``geom_mean``, what the ratios divide by, as the stored headline's), and the arithmetic mean
and SD of the diagonalized dimension. A baseline whose table does not exist yet, or holds none of its rows, has no points and is not drawn
(no error); the figures' captions say so. Kernel functions only: :func:`curves` and :func:`ratios` return frames, the report writes them
(sqdlab.rounds_decided_during_the_run.run).
"""
from __future__ import annotations

from collections.abc import Mapping
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from .layout import REPO_ROOT
from .references import DEFAULT_SOLVER_TOL_HA
from .stats import figure_error_mean, geometric_summary
from .store import read

# the columns of the baseline agent's table (experiments/baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25/TASK.md,
# section 7): one row per run and, for random-CR, per recovery iteration; energies and errors in Ha, the error above the exact singlet energy
BASELINE_RUNS_COLUMNS = ("baseline", "system", "frame", "replicate", "seed", "shots", "ucj_repetitions", "recovery_iteration",
                         "is_last_recovery_iteration", "n_alpha_strings", "n_beta_strings", "dim", "energy", "error", "wall_seconds",
                         "source_file")
FROM_THE_REPORT = "ucj_variants"       # the source of the report's own declared UCJ-SQD curve
RANDOM_CR = ("random_cr", "random_cr_pooled_alpha_and_beta_strings", "random_cr_sampled_determinants_only")   # read at the last recovery iteration
UCJ_SQD = ("ucj_sqd", "ucj_sqd_pooled_alpha_and_beta_strings", "ucj_sqd_sampled_determinants_only")         # read at [benchmark.ucj.curve] reps
# the arms solved in U x U, U the sampled alpha and beta strings pooled (the published SQD recipe; 2026-11-25), against A x B (apart)
POOLED_ARMS = ("random_cr_pooled_alpha_and_beta_strings", "ucj_sqd_pooled_alpha_and_beta_strings")
# the arms solved in the span of the sampled determinants only, no product of strings (owner, 2026-11-25: "can we try actually just
# diagonalizing in the span of sampled determinants?"), as QSENSE is
SAMPLED_DETERMINANTS_ONLY = ("random_cr_sampled_determinants_only", "ucj_sqd_sampled_determinants_only")
# the names the figures and tables write (owner, 2026-11-25: "UCJ-SQD", "Random-CR (uniform random bitstrings + configuration recovery)"
# for the drawn arms, the pooled ones since 2026-11-25); one colour, marker and line style each, none of HCI's (pink, grey, dotted), the
# stored headline's (blue, dashed) or the QSENSE settings' (an orange ramp, thin solid lines); Okabe-Ito colours (colour-blind safe)
NAMES = {"ucj_sqd_pooled_alpha_and_beta_strings": "UCJ-SQD",
         "random_cr_pooled_alpha_and_beta_strings": "Random-CR (uniform random bitstrings + configuration recovery)",
         "ucj_sqd": "UCJ-SQD, A x B (alpha and beta strings apart)",
         "random_cr": "Random-CR, A x B (alpha and beta strings apart; uniform random bitstrings + configuration recovery)",
         "ucj_sqd_sampled_determinants_only": "UCJ-SQD, sampled determinants only",
         "random_cr_sampled_determinants_only": "Random-CR, sampled determinants only (uniform random bitstrings + configuration recovery)"}
SHORT_NAMES = {"ucj_sqd_pooled_alpha_and_beta_strings": "UCJ-SQD", "random_cr_pooled_alpha_and_beta_strings": "Random-CR",
               "ucj_sqd": "UCJ-SQD (A x B)", "random_cr": "Random-CR (A x B)",
               "ucj_sqd_sampled_determinants_only": "UCJ-SQD (sampled determinants only)",
               "random_cr_sampled_determinants_only": "Random-CR (sampled determinants only)"}
# the names of a figure that draws a method with and without the product of strings (the benchmark figures after every round; owner,
# 2026-11-25): what tells the two kinds apart in the name
KIND_NAMES = {"ucj_sqd_pooled_alpha_and_beta_strings": "UCJ-SQD (product of strings)",
              "ucj_sqd_sampled_determinants_only": "UCJ-SQD (sampled determinants only)",
              "random_cr_pooled_alpha_and_beta_strings": "Random-CR (product of strings)",
              "random_cr_sampled_determinants_only": "Random-CR (sampled determinants only)",
              "ucj_sqd": "UCJ-SQD (A x B)", "random_cr": "Random-CR (A x B)"}      # no comma: a legend moves a part every entry shares
STYLES = {"ucj_sqd_pooled_alpha_and_beta_strings": ("black", "s", "-"), "random_cr_pooled_alpha_and_beta_strings": ("#009E73", "^", "-."),
          "ucj_sqd": ("dimgray", "P", "-"), "random_cr": ("#00563F", "v", "-."),
          # one colour and marker per method; the sampled-determinants arm with another line style and hollow markers (HOLLOW)
          "ucj_sqd_sampled_determinants_only": ("black", "s", (0, (5, 2))), "random_cr_sampled_determinants_only": ("#009E73", "^", (0, (3, 1, 1, 1, 1, 1)))}
HOLLOW = SAMPLED_DETERMINANTS_ONLY      # the baselines drawn with open markers
CURVE_COLUMNS = ["baseline", "system", "frame", "shots", "seeds", "geom_mean", "error_mean", "error_low", "error_high", "mean_dim",
                 "std_dim", "source"]
ENERGY_TOLERANCE_HA = 1e-8       # a table's error must be its energy minus the report's exact energy of the system to this


def declared(study: Any) -> dict[str, str]:
    """The declared benchmark curves, baseline name -> source (``ucj_variants`` or a table's repository-relative path), in the
    declared order; empty when the study declares none."""
    return dict(study.sections.get("rounds_decided_during_the_run", {}).get("benchmark_curves", {}))


def drawn(study: Any) -> list[str]:
    """The declared benchmark curves the configurations figures draw (``benchmark_curves_drawn``; every declared one when absent): the
    others are in the csv files only (2026-11-25: the pooled random-CR arm)."""
    section = study.sections.get("rounds_decided_during_the_run", {})
    return list(section.get("benchmark_curves_drawn", list(declared(study))))


def smallest_shots(study: Any) -> dict[str, float]:
    """The smallest shot budget each benchmark curve keeps (``[rounds_decided_during_the_run] benchmark_curves_smallest_shots``, a
    baseline -> shots; owner, 2026-11-25: the 1e2-shot UCJ-SQD point removed): its points below it are left out of the figures and the
    ratios alike (what is compared is what is drawn); the table keeps the runs. Every budget when absent."""
    return {b: float(v) for b, v in study.sections.get("rounds_decided_during_the_run", {}).get("benchmark_curves_smallest_shots", {}).items()}


def ucj_curve_reps(study: Any) -> list[int]:
    """The UCJ repetitions of the declared UCJ-SQD curve (``[benchmark.ucj.curve] reps``)."""
    return [int(r) for r in study.sections.get("benchmark", {}).get("ucj", {}).get("curve", {}).get("reps", [])]


def name(baseline: str) -> str:
    return NAMES.get(baseline, baseline)


def column(baseline: str, axis: str) -> str:
    """The run-table column of a run's error over a baseline's at the same ``axis`` (``dimension`` or ``shots``)."""
    return f"error_over_{baseline}_error_at_the_same_{axis}"


def read_baseline_runs(path: str | Path) -> pd.DataFrame | None:
    """The table at ``path`` (repository-relative or absolute), its ``system`` and ``frame`` as text (``1.10``, not 1.1); None when it
    does not exist yet. A table without one of :data:`BASELINE_RUNS_COLUMNS` is an error."""
    path = Path(path) if Path(path).is_absolute() else REPO_ROOT / path
    if not path.exists():
        return None
    table = pd.read_csv(path, dtype={"system": str, "frame": str, "baseline": str, "source_file": str}, low_memory=False)
    missing = [c for c in BASELINE_RUNS_COLUMNS if c not in table]
    if missing:
        raise ValueError(f"{path}: lacks the columns {missing} of a baseline table (sqdlab.benchmark_curves.BASELINE_RUNS_COLUMNS)")
    return table


def _is_true(values: pd.Series) -> np.ndarray:
    return values.astype(str).str.strip().str.lower().isin(["true", "1", "1.0"]).to_numpy()


def baseline_rows(table: pd.DataFrame, baseline: str, study: Any) -> pd.DataFrame:
    """The runs of ``baseline`` a curve is drawn from: random-CR at its last recovery iteration, UCJ-SQD at the repetitions of the
    declared curve. One row per system, frame, shot budget and replicate, or an error."""
    rows = table[table["baseline"] == baseline]
    if baseline in RANDOM_CR:
        rows = rows[_is_true(rows["is_last_recovery_iteration"])]
    elif baseline in UCJ_SQD:
        reps = ucj_curve_reps(study)
        if not reps:
            raise ValueError(f"{baseline} from a baseline table: [benchmark.ucj.curve] reps names the repetitions of the declared curve")
        rows = rows[pd.to_numeric(rows["ucj_repetitions"], errors="coerce").isin(reps)]
    keys = ["system", "frame", "shots", "replicate"]
    twice = rows[rows.duplicated(keys, keep=False)]
    if len(twice):
        raise ValueError(f"{baseline}: {len(twice)} rows share a system, frame, shot budget and replicate "
                         f"(e.g. {twice[keys].iloc[0].to_dict()}); one run each")
    return rows


def checked_errors(rows: pd.DataFrame, exact: Mapping[str, float], baseline: str) -> None:
    """Each row's ``error`` is its ``energy`` minus the report's exact energy of its system (``exact``: system -> E_ref, Ha), so that the
    baselines and QSENSE are measured from one reference; a system the report has no energy for is not checked."""
    reference = rows["system"].map(exact)
    known = reference.notna()
    off = (rows.loc[known, "energy"] - reference[known] - rows.loc[known, "error"]).abs() > ENERGY_TOLERANCE_HA
    if off.any():
        first = rows.loc[known][off.to_numpy()].iloc[0]
        raise ValueError(f"{baseline}: {int(off.sum())} rows whose error is not energy - E_ref of the report (first: system "
                         f"{first['system']}, shots {first['shots']}, replicate {first['replicate']}: error {first['error']!r}, energy "
                         f"{first['energy']!r}, E_ref {exact[first['system']]!r})")


def points(rows: pd.DataFrame, baseline: str, source: str) -> pd.DataFrame:
    """The curve points of one baseline's runs (``system``, ``frame``, ``shots``, ``error``, ``dim``, ``replicate``): per system, frame and
    shot budget, the seeds, the geometric mean of the error, its figure mean with the ends of the one-SD bar, and the mean and SD of the
    dimension. A system with runs in several frames is an error (one curve per system)."""
    out = []
    for system, g in rows.groupby("system", sort=False):
        if g["frame"].nunique() > 1:
            raise ValueError(f"{baseline}: system {system} has runs in the frames {sorted(g['frame'].unique())}; one curve per system")
    for (system, frame, shots), g in rows.groupby(["system", "frame", "shots"], sort=True):
        errors = g["error"].to_numpy(float)
        mean = figure_error_mean(errors)
        out.append({"baseline": baseline, "system": str(system), "frame": frame, "shots": float(shots), "seeds": int(g["replicate"].nunique()),
                    "geom_mean": geometric_summary(errors)["geom_mean"], **mean, "mean_dim": float(g["dim"].mean()),
                    "std_dim": float(g["dim"].std(ddof=1)) if len(g) > 1 else np.nan, "source": source})
    return pd.DataFrame(out, columns=CURVE_COLUMNS)


def ucj_from_the_report(output: Path) -> pd.DataFrame:
    """The report's declared UCJ-SQD curve (csv/ucj_variants.csv, ``headline_best``: [benchmark.ucj.curve]) as curve points."""
    ucj = read(output, "ucj_variants")
    if ucj.empty or "headline_best" not in ucj:
        return pd.DataFrame(columns=CURVE_COLUMNS)
    best = ucj[ucj["headline_best"].astype(bool)]
    return pd.DataFrame({"baseline": "ucj_sqd", "system": best["system"].astype(str), "frame": best["frame"], "shots": best["shots"].astype(float),
                         "seeds": best["n"].astype(int), "geom_mean": best["geom_mean"], "error_mean": best["error_mean"],
                         "error_low": best["error_low"], "error_high": best["error_high"], "mean_dim": best["mean_dim"],
                         "std_dim": best["std_dim"], "source": [f"csv/ucj_variants.csv ({s})" for s in best["source"]]},
                        columns=CURVE_COLUMNS).reset_index(drop=True)


def curves(study: Any, output: str | Path, exact: Mapping[str, float] | None = None) -> pd.DataFrame:
    """Every declared benchmark curve's points (:data:`CURVE_COLUMNS`), in the declared order, for the study's systems; a baseline
    without data yet has no rows. ``exact``: system -> the report's exact energy (Ha), against which a table's errors are checked."""
    parts = []
    for baseline, source in declared(study).items():
        if source == FROM_THE_REPORT:
            part = ucj_from_the_report(Path(output))
        else:
            table = read_baseline_runs(source)
            if table is None:
                continue
            rows = baseline_rows(table, baseline, study)
            if exact:
                checked_errors(rows, exact, baseline)
            # measured as every error of the report is (sqdlab.references.attach_errors): |E - E_ref|, at least the solver's tolerance
            rows = rows.assign(error=rows["error"].astype(float).abs().clip(lower=DEFAULT_SOLVER_TOL_HA))
            part = points(rows, baseline, str(source))
        part = part[part["system"].isin(list(study.systems))]
        if baseline in smallest_shots(study):
            part = part[part["shots"].astype(float) >= smallest_shots(study)[baseline]]
        parts.append(part)
    present = [p for p in parts if len(p)]
    return pd.concat(present, ignore_index=True) if present else pd.DataFrame(columns=CURVE_COLUMNS)


def log_log_interpolation(x: Any, points_x: Any, points_y: Any) -> np.ndarray:
    """``points_y`` at ``x``, linear in log x and log y between the stored points; missing outside them (as the HCI and headline ratios,
    sqdlab.rounds_decided_during_the_run.log_log_interpolation, which this calls)."""
    from .rounds_decided_during_the_run import log_log_interpolation as interpolation
    return interpolation(x, points_x, points_y)


def ratios(runs: pd.DataFrame, curves_: pd.DataFrame, baselines: list[str]) -> pd.DataFrame:
    """Per run of ``runs`` (``jsonl``, ``line``, ``system``, ``err_after``, ``dim``, ``shots_used``): its error after rotation over each
    baseline's at its own dimension (the curve's mean dimension against its geometric-mean error, interpolated in log-log) and at its own
    shots used (the curve's shot budgets), as the HCI and stored-headline ratios are formed; missing where the run lies outside the
    baseline's stored points or the baseline has no curve for its system. One column pair per baseline of ``baselines``."""
    out = runs[["jsonl", "line"]].copy()
    system = runs["system"].astype(str).to_numpy()
    for baseline in baselines:
        for axis, x, curve_x in (("dimension", "dim", "mean_dim"), ("shots", "shots_used", "shots")):
            values = np.full(len(runs), np.nan)
            for name_, curve in curves_[curves_["baseline"] == baseline].groupby("system"):
                at = system == str(name_)
                if at.any():
                    values[at] = (runs.loc[at, "err_after"].to_numpy(float)
                                  / log_log_interpolation(runs.loc[at, x], curve[curve_x], curve["geom_mean"]))
            out[column(baseline, axis)] = values
    return out.reset_index(drop=True)


def seeds_text(points_: pd.DataFrame) -> str:
    """A curve's seeds per shot budget, exact (owner, 2026-10-26): ``5 at each shot budget``, or ``7 (5 at 1e4)``."""
    counts = points_["seeds"].astype(int)
    if counts.nunique() == 1:
        return f'{int(counts.iloc[0])} at each shot budget'
    common = int(counts.value_counts().sort_index().idxmax())
    others = [f'{v} at ' + ', '.join(f'{b:.0e}'.replace('e+0', 'e').replace('e+', 'e') for b in sorted(points_.loc[counts == v, "shots"].unique()))
              for v in sorted(counts.unique()) if v != common]
    return f'{common} ({"; ".join(others)})'
