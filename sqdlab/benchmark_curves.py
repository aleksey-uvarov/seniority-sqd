"""The baseline curves (UCJ-SQD, random-CR) the configurations figures of a factorial grid draw beside HCI, declared in
``[rounds_decided_during_the_run.benchmark_curves]``, and each run's error over theirs at the same dimension and shots."""
from __future__ import annotations

from collections.abc import Mapping
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd

from .layout import REPO_ROOT
from .registry import DEFAULT_SOLVER_TOL_HA
from .stats import figure_error_mean, geometric_summary, log_log_interpolation
from .store import read

if TYPE_CHECKING:       # config imports this module
    from .config import Study

# the baseline table: one row per run and, for random-CR, per recovery iteration; the error (Ha) is above the exact singlet energy
BASELINE_RUNS_COLUMNS = ("baseline", "system", "frame", "replicate", "seed", "shots", "ucj_repetitions", "recovery_iteration",
                         "is_last_recovery_iteration", "n_alpha_strings", "n_beta_strings", "dim", "energy", "error", "wall_seconds",
                         "source_file")
FROM_THE_REPORT = "ucj_variants"       # the source of the report's own declared UCJ-SQD curve, the headline_best rows of ucj_variants.csv
RANDOM_CR = ("random_cr", "random_cr_pooled_alpha_and_beta_strings", "random_cr_sampled_determinants_only")   # read at the last recovery iteration
UCJ_SQD = ("ucj_sqd", "ucj_sqd_pooled_alpha_and_beta_strings", "ucj_sqd_sampled_determinants_only")         # read at [benchmark.ucj.curve] reps
# solved in U x U, U the sampled alpha and beta strings pooled (the published SQD recipe), against A x B (apart)
POOLED_ARMS = ("random_cr_pooled_alpha_and_beta_strings", "ucj_sqd_pooled_alpha_and_beta_strings")
# solved in the span of the sampled determinants only, no product of strings, as QSENSE is
SAMPLED_DETERMINANTS_ONLY = ("random_cr_sampled_determinants_only", "ucj_sqd_sampled_determinants_only")
# styles: none of HCI's (pink, grey, dotted), the headline's (blue, dashed) or QSENSE's (orange ramp); Okabe-Ito, colour-blind safe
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
# the names of a figure that draws a method with and without the product of strings (the benchmark after every round)
KIND_NAMES = {"ucj_sqd_pooled_alpha_and_beta_strings": "UCJ-SQD (product of strings)",
              "ucj_sqd_sampled_determinants_only": "UCJ-SQD (sampled determinants only)",
              "random_cr_pooled_alpha_and_beta_strings": "Random-CR (product of strings)",
              "random_cr_sampled_determinants_only": "Random-CR (sampled determinants only)",
              "ucj_sqd": "UCJ-SQD (A x B)", "random_cr": "Random-CR (A x B)"}      # no comma: a legend moves a part every entry shares
STYLES = {"ucj_sqd_pooled_alpha_and_beta_strings": ("black", "s", "-"), "random_cr_pooled_alpha_and_beta_strings": ("#009E73", "^", "-."),
          "ucj_sqd": ("dimgray", "p", "-"), "random_cr": ("#00563F", "<", "-."),
          # one colour per method and one marker shape per curve (owner, 2026-11-27); the sampled-determinants arm with another line style and hollow markers (HOLLOW)
          "ucj_sqd_sampled_determinants_only": ("black", "D", (0, (5, 2))),
          "random_cr_sampled_determinants_only": ("#009E73", "v", (0, (3, 1, 1, 1, 1, 1)))}
HOLLOW = SAMPLED_DETERMINANTS_ONLY      # the baselines drawn with open markers
CURVE_COLUMNS = ["baseline", "system", "frame", "shots", "seeds", "geom_mean", "error_mean", "error_low", "error_high", "mean_dim",
                 "std_dim", "source", "soft_singlet_penalty", "S2_max", "spin_contaminated_seeds"]
# a run whose root has <S^2> above this is spin-contaminated (a pure singlet has 0, a triplet 2); unrecorded spin: NaN in the points
SPIN_CONTAMINATION_THRESHOLD = 0.1
# the axes of the ratios: (axis, the run's column, the curve's column)
RATIO_AXES = (("dimension", "dim", "mean_dim"), ("shots", "shots_used", "shots"))
ENERGY_TOLERANCE_HA = 1e-8      # a table's error must be its energy minus the report's exact energy of the system to this


def curves_section(study: Study) -> Mapping[str, object]:
    """Where a study declares its benchmark curves: ``[rounds_decided_during_the_run]`` when it has one, else ``[benchmark]``."""
    sections = study.sections
    return sections["rounds_decided_during_the_run"] if "rounds_decided_during_the_run" in sections else sections.get("benchmark", {})


def declared(study: Study) -> dict[str, str]:
    """The declared curves in order, baseline -> source (``ucj_variants`` or a table's repository-relative path); empty when none."""
    return dict(curves_section(study).get("benchmark_curves", {}))


def drawn(study: Study) -> list[str]:
    """The declared curves the figures draw (``benchmark_curves_drawn``, every declared one when absent); the others are in csv only."""
    return list(curves_section(study).get("benchmark_curves_drawn", list(declared(study))))


def smallest_shots(study: Study) -> dict[str, float]:
    """Baseline -> the smallest shot budget its figures and ratios keep (``benchmark_curves_smallest_shots``); every budget when absent."""
    return {b: float(v) for b, v in curves_section(study).get("benchmark_curves_smallest_shots", {}).items()}


def ucj_curve_reps(study: Study) -> list[int]:
    """The UCJ repetitions of the declared UCJ-SQD curve (``[benchmark.ucj.curve] reps``)."""
    return [int(r) for r in study.sections.get("benchmark", {}).get("ucj", {}).get("curve", {}).get("reps", [])]


def name(baseline: str) -> str:
    """The baseline's name in figures and tables."""
    return NAMES.get(baseline, baseline)


def column(baseline: str, axis: str) -> str:
    """The run-table column of a run's error over a baseline's at the same ``axis`` (``dimension`` or ``shots``)."""
    return f"error_over_{baseline}_error_at_the_same_{axis}"


def read_baseline_runs(path: str | Path) -> pd.DataFrame | None:
    """The baseline table at ``path`` (repository-relative or absolute), ``system`` and ``frame`` as text (``1.10``); None if absent."""
    path = Path(path) if Path(path).is_absolute() else REPO_ROOT / path
    if not path.exists():
        return None
    table = pd.read_csv(path, dtype={"system": str, "frame": str, "baseline": str, "source_file": str}, low_memory=False)
    missing = [c for c in BASELINE_RUNS_COLUMNS if c not in table]
    if missing:
        raise ValueError(f"{path}: lacks the columns {missing} of a baseline table (sqdlab.benchmark_curves.BASELINE_RUNS_COLUMNS)")
    return table


def _is_true(values: pd.Series) -> np.ndarray:
    """Which values read as true in a csv column (``True``, ``1``, ``1.0``)."""
    return values.astype(str).str.strip().str.lower().isin(["true", "1", "1.0"]).to_numpy()


def baseline_rows(table: pd.DataFrame, baseline: str, study: Study) -> pd.DataFrame:
    """The runs a baseline's curve is drawn from: random-CR at its last recovery iteration, UCJ-SQD at the declared repetitions."""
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
    """Raises unless each row's ``error`` is its ``energy`` minus ``exact`` (system -> the report's E_ref, Ha): one reference for all."""
    reference = rows["system"].map(exact)
    known = reference.notna()
    off = (rows.loc[known, "energy"] - reference[known] - rows.loc[known, "error"]).abs() > ENERGY_TOLERANCE_HA
    if off.any():
        first = rows.loc[known][off.to_numpy()].iloc[0]
        raise ValueError(f"{baseline}: {int(off.sum())} rows whose error is not energy - E_ref of the report (first: system "
                         f"{first['system']}, shots {first['shots']}, replicate {first['replicate']}: error {first['error']!r}, energy "
                         f"{first['energy']!r}, E_ref {exact[first['system']]!r})")


def points(rows: pd.DataFrame, baseline: str, source: str) -> pd.DataFrame:
    """CURVE_COLUMNS per system, frame and shot budget over the seeds: the error's geometric and figure means, the dimension's mean and SD."""
    out = []
    for system, g in rows.groupby("system", sort=False):
        if g["frame"].nunique() > 1:
            raise ValueError(f"{baseline}: system {system} has runs in the frames {sorted(g['frame'].unique())}; one curve per system")
    for (system, frame, shots), g in rows.groupby(["system", "frame", "shots"], sort=True):
        errors = g["error"].to_numpy(float)
        mean = figure_error_mean(errors)
        out.append({"baseline": baseline, "system": str(system), "frame": frame, "shots": float(shots), "seeds": int(g["replicate"].nunique()),
                    "geom_mean": geometric_summary(errors)["geom_mean"], **mean, "mean_dim": float(g["dim"].mean()),
                    "std_dim": float(g["dim"].std(ddof=1)) if len(g) > 1 else np.nan, "source": source, **spin_of_the_point(g, baseline)})
    return pd.DataFrame(out, columns=CURVE_COLUMNS)


def spin_of_the_point(rows: pd.DataFrame, baseline: str) -> dict[str, float]:
    """A curve point's lambda (one per point), its largest <S^2> and how many seeds are spin-contaminated; NaN where unrecorded."""
    if "S2" not in rows or rows["S2"].isna().all():
        return {"soft_singlet_penalty": np.nan, "S2_max": np.nan, "spin_contaminated_seeds": np.nan}
    penalties = pd.to_numeric(rows["soft_singlet_penalty"], errors="coerce").fillna(0.0).unique()
    if len(penalties) > 1:
        raise ValueError(f"{baseline}: one curve point holds runs of several soft singlet penalties {sorted(penalties)}")
    s2 = rows["S2"].astype(float)
    return {"soft_singlet_penalty": float(penalties[0]), "S2_max": float(s2.max()),
            "spin_contaminated_seeds": float(rows.loc[s2 > SPIN_CONTAMINATION_THRESHOLD, "replicate"].nunique())}


def ucj_from_the_report(output: Path) -> pd.DataFrame:
    """The report's declared UCJ-SQD curve (the ``headline_best`` rows of csv/ucj_variants.csv) as curve points."""
    ucj = read(output, "ucj_variants")
    if ucj.empty or "headline_best" not in ucj:
        return pd.DataFrame(columns=CURVE_COLUMNS)
    best = ucj[ucj["headline_best"].astype(bool)]
    return pd.DataFrame({"baseline": "ucj_sqd", "system": best["system"].astype(str), "frame": best["frame"], "shots": best["shots"].astype(float),
                         "seeds": best["n"].astype(int), "geom_mean": best["geom_mean"], "error_mean": best["error_mean"],
                         "error_low": best["error_low"], "error_high": best["error_high"], "mean_dim": best["mean_dim"],
                         "std_dim": best["std_dim"], "source": [f"csv/ucj_variants.csv ({s})" for s in best["source"]],
                         # its lambda (0: any spin, also for a table written before the column); the spin of its runs is not summarized
                         "soft_singlet_penalty": best.get("soft_singlet_penalty", pd.Series(0.0, index=best.index)).fillna(0.0)},
                        columns=CURVE_COLUMNS).reset_index(drop=True)


def curves(study: Study, output: str | Path, exact: Mapping[str, float] | None = None) -> pd.DataFrame:
    """Every declared curve's points in order, none for a baseline without data. ``exact``: system -> E_ref (Ha) the errors are checked on."""
    floors = smallest_shots(study)
    parts = []
    for baseline, source in declared(study).items():
        part = _source_points(baseline, source, study, Path(output), exact)
        if part is None:
            continue
        part = part[part["system"].isin(list(study.systems))]
        if baseline in floors:
            part = part[part["shots"].astype(float) >= floors[baseline]]
        parts.append(part)
    present = [p for p in parts if len(p)]
    return pd.concat(present, ignore_index=True) if present else pd.DataFrame(columns=CURVE_COLUMNS)


def _source_points(baseline: str, source: str, study: Study, output: Path, exact: Mapping[str, float] | None) -> pd.DataFrame | None:
    """One baseline's curve points from its declared source, the report's UCJ-SQD curve or a baseline table; None before the table exists."""
    if source == FROM_THE_REPORT:
        return ucj_from_the_report(output)
    table = read_baseline_runs(source)
    if table is None:
        return None
    rows = baseline_rows(table, baseline, study)
    if exact:
        checked_errors(rows, exact, baseline)
    # as every error of the report: |E - E_ref|, at least the solver's tolerance
    rows = rows.assign(error=rows["error"].astype(float).abs().clip(lower=DEFAULT_SOLVER_TOL_HA))
    return points(rows, baseline, str(source))


def ratios(runs: pd.DataFrame, curves_: pd.DataFrame, baselines: list[str]) -> pd.DataFrame:
    """Per run, its error after rotation over each baseline's geometric mean at its dimension and shots, interpolated in log-log.
    Missing outside the baseline's points; ``curves_``: :func:`curves`."""
    out = runs[["jsonl", "line"]].copy()
    system = runs["system"].astype(str).to_numpy()
    for baseline in baselines:
        for axis, x, curve_x in RATIO_AXES:
            values = np.full(len(runs), np.nan)
            for name_, curve in curves_[curves_["baseline"] == baseline].groupby("system"):
                at = system == str(name_)
                if at.any():
                    values[at] = (runs.loc[at, "err_after"].to_numpy(float)
                                  / log_log_interpolation(runs.loc[at, x], curve[curve_x], curve["geom_mean"]))
            out[column(baseline, axis)] = values
    return out.reset_index(drop=True)


def seeds_text(points_: pd.DataFrame) -> str:
    """A curve's seeds per shot budget, exactly: ``5 at each shot budget``, or ``7 (5 at 1e4)``."""
    counts = points_["seeds"].astype(int)
    if counts.nunique() == 1:
        return f'{int(counts.iloc[0])} at each shot budget'
    common = int(counts.value_counts().sort_index().idxmax())
    others = [f'{v} at ' + ', '.join(f'{b:.0e}'.replace('e+0', 'e').replace('e+', 'e')
                                     for b in sorted(points_.loc[counts == v, "shots"].unique()))
              for v in sorted(counts.unique()) if v != common]
    return f'{common} ({"; ".join(others)})'
