"""Pilot power analysis: how many replicates per cell a comparison needs.

``python -m sqdlab.report studies/<study>.toml --only power`` reads the existing (pilot) rows,
fixes every nuisance factor at the defaults declared in ``[power]``, and writes
``<output_dir>/power/``:

- ``pilot_cells.csv``     one row per cell of the main-analysis subset: n, mean and SD of
                          y = log10(error), geometric mean error in mHa
- ``pilot_sigma.csv``     per shot budget: pooled within-cell SD and its one-sided 80% upper
                          confidence limit (the conservative input), the median and largest cell SD,
                          baseline error e0, pair correlation
- ``pilot_sigma_by_factor.csv``  the pooled SD within each level of scorer, rounds, angle source, experiment
- ``power_table.csv/.md`` replicates per cell needed for 80% power at alpha = 0.05 (two-sided), by
                          effect size, shot budget, and test (paired t, Wilcoxon signed-rank,
                          three-factor OLS contrast)
- ``robustness.csv``      the pooled SD with each nuisance moved, one at a time
- ``subset.json``         what was selected (including which rotation the subset ended up using)

An effect of D mHa becomes a log effect delta = log10(e0) - log10(e0 - D) at the pilot's baseline
error e0 of that shot budget; fold changes are added because the model lives on the log scale.
"""
from __future__ import annotations

import contextlib
import io
import json
import math
import warnings
from collections.abc import Callable, Mapping
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.power import FTestAnovaPower

from .columns import CELL
from .config import POWER_FACTORS, Study
from .analysis import prepare as prepare_runs, replicate_values, select_subset
from .stats import paired_t_power

ALPHA = 0.05
POWER = 0.80
SIGMA_CONFIDENCE = 0.80          # one-sided confidence of the conservative SD
EFFECTS_MHA = (0.05, 0.1, 0.2, 0.5, 1.0, 1.6)
FOLD_CHANGES = (1.25, 1.5, 2.0)
N_GRID = (*range(2, 31), *range(32, 62, 2), *range(65, 205, 5))     # replicates per cell searched
N_SIMULATIONS = 2000
RHO_CAP = 0.95                   # keep 1 - rho away from zero
MIN_PAIRS = 10                   # residual pairs needed to estimate a correlation
SIGMA_VARIANTS = ("point", "ucl80", "typical")
DEFAULT_LEVELS = {"scorer": 5, "rounds": 2, "angles": 3}


# ── the pilot data ─────────────────────────────────────────────────────────────────────────────

def prepare(runs: pd.DataFrame, study: Study) -> pd.DataFrame:
    """The prepared rows (``analysis.prepare``) with a positive error, and the metric ``y = log10(err)``."""
    frame = prepare_runs(runs, study)
    frame = frame[frame["err"] > 0].copy()
    frame["y"] = np.log10(frame["err"])
    return frame


def observations(frame: pd.DataFrame) -> pd.DataFrame:
    """One value of y per (cell, replicate unit), by the replicate rule of every other analysis:
    samples repeating a seed, or sharing a replicate folder, are one replicate. A unit is named by its
    seed when the replicate has exactly one (that is what pairs cells), else by its replicate number."""
    rows = []
    for cell, (key, group) in enumerate(frame.groupby(list(CELL), dropna=False, sort=False)):
        values = replicate_values(group, "y")
        if values.index.name == "seed":
            units = [f"seed{int(u)}" for u in values.index]
        else:
            seeds = group.groupby("replicate")["seed"].agg(["nunique", "first"]).reindex(values.index)
            units = [f"seed{int(s)}" if k == 1 and pd.notna(s) else f"replicate{u}"
                     for u, k, s in zip(values.index, seeds["nunique"], seeds["first"])]
        identity = dict(zip(CELL, key))
        for unit, y in zip(units, values):
            rows.append({**identity, "scorer": group["scorer"].iat[0], "cell": cell, "y": y, "unit": unit})
    return pd.DataFrame(rows)


def cell_summary(obs: pd.DataFrame) -> pd.DataFrame:
    out = obs.groupby("cell", sort=True).agg(n=("y", "size"), mean_log10_err=("y", "mean"),
                                             sd_log10_err=("y", "std"))
    identity = obs.drop_duplicates("cell").set_index("cell")[[*CELL, "scorer"]]
    out = identity.join(out).reset_index(drop=True)
    out["geom_mean_mHa"] = 1000 * 10 ** out["mean_log10_err"]
    return out


def pooled_sigma(cells: pd.DataFrame) -> dict:
    """Pooled within-cell SD of y, its one-sided ``SIGMA_CONFIDENCE`` upper confidence limit
    sigma * sqrt(df / chi2_{1-confidence, df}), the median and largest cell SD, and the baseline error e0.

    Cells with one replicate carry no within-cell variance. Cells whose replicates all agree exactly are
    "stuck" (a deterministic outcome, e.g. every seed ending on the same wrong-spin state): they say nothing
    about replicate-to-replicate spread, so they are counted and left out of all of these."""
    replicated = cells[cells["n"] >= 2]
    usable = replicated[replicated["sd_log10_err"] > 0]
    df = int((usable["n"] - 1).sum())
    counts = dict(n_cells=len(cells), n_cells_used=len(usable), n_cells_stuck=len(replicated) - len(usable),
                  n_obs=int(usable["n"].sum()), df=df)
    if df == 0:
        return dict(**counts, sigma_point=np.nan, sigma_ucl80=np.nan, sigma_typical=np.nan, sd_cell_max=np.nan,
                    e0_mHa=np.nan)
    sigma = math.sqrt(((usable["n"] - 1) * usable["sd_log10_err"] ** 2).sum() / df)
    ucl = sigma * math.sqrt(df / stats.chi2.ppf(1 - SIGMA_CONFIDENCE, df))
    return dict(**counts, sigma_point=sigma, sigma_ucl80=ucl, sigma_typical=float(usable["sd_log10_err"].median()),
                sd_cell_max=float(usable["sd_log10_err"].max()), e0_mHa=1000 * 10 ** usable["mean_log10_err"].mean())


def residuals(obs: pd.DataFrame) -> pd.DataFrame:
    """Within-cell residuals of y, scaled by sqrt(n/(n-1)) so their variance is the cell variance;
    cells with one replicate or none of the spread (``pooled_sigma``: stuck) are left out."""
    obs = obs.copy()
    size = obs.groupby("cell")["y"].transform("size")
    obs["residual"] = (obs["y"] - obs.groupby("cell")["y"].transform("mean")) * np.sqrt(size / (size - 1))
    return obs[(size >= 2) & (obs.groupby("cell")["y"].transform("std") > 0)]


def paired_residuals(resid: pd.DataFrame) -> np.ndarray:
    """(m, 2) residual pairs of cells of one experiment, at one shot budget, that share seeds (three
    or more). Cells of different experiments never pair: a seed number alone establishes nothing."""
    pairs = []
    seeded = resid[resid["unit"].str.startswith("seed")]
    for _, group in seeded.groupby(["condition", "shots"], dropna=False):
        wide = group.pivot_table(index="unit", columns="cell", values="residual")
        columns = list(wide.columns)
        for i, a in enumerate(columns):
            for b in columns[i + 1:]:
                both = wide[[a, b]].dropna()
                if len(both) >= 3:
                    pairs.append(both.to_numpy())
    return np.concatenate(pairs) if pairs else np.empty((0, 2))


def correlation(pairs: np.ndarray) -> float:
    if len(pairs) < MIN_PAIRS or pairs[:, 0].std() == 0 or pairs[:, 1].std() == 0:
        return np.nan
    return float(np.corrcoef(pairs.T)[0, 1])


# ── power of each test: replicates per cell ────────────────────────────────────────────────────

def smallest_n(power_at: Callable[[int], float], grid=N_GRID) -> int | None:
    """Smallest n of ``grid`` with power >= POWER (binary search: power rises with n; common random numbers
    per n keep a simulated search stable). None when even the largest n falls short."""
    if power_at(grid[-1]) < POWER:
        return None
    low, high = 0, len(grid) - 1
    while low < high:
        mid = (low + high) // 2
        if power_at(grid[mid]) >= POWER:
            high = mid
        else:
            low = mid + 1
    return grid[low]


EXACT_GRID = range(2, N_GRID[-1] + 1)     # analytic power is cheap: every integer n


def paired_t_n(delta: float, sd_difference: float) -> int | None:
    """Pairs for the two-sided paired t-test to reach POWER."""
    return smallest_n(lambda n: paired_t_power(delta / sd_difference, n), EXACT_GRID)


@lru_cache(maxsize=None)
def signed_rank_null(n: int) -> tuple[np.ndarray, np.ndarray]:
    """P(T <= t) and P(T >= t) of the Wilcoxon signed-rank statistic T under the null, t = 0..n(n+1)/2."""
    top = n * (n + 1) // 2
    counts = np.zeros(top + 1)
    counts[0] = 1.0
    for k in range(1, n + 1):
        counts[k:] = counts[k:] + counts[:top + 1 - k].copy()
    pmf = counts / counts.sum()
    return np.cumsum(pmf), np.cumsum(pmf[::-1])[::-1]


def signed_rank_p(d: np.ndarray) -> np.ndarray:
    """Exact two-sided Wilcoxon signed-rank p-value of each row of ``d`` (no zeros; ties get midranks,
    treated as if untied)."""
    ranks = stats.rankdata(np.abs(d), axis=1)
    t = np.where(d > 0, ranks, 0.0).sum(axis=1).round().astype(int)
    below, above = signed_rank_null(d.shape[1])
    return np.minimum(1.0, 2 * np.minimum(below[t], above[t]))


def wilcoxon_power(n: int, delta: float, draw: Callable, rng_seed: int) -> float:
    """Power of the exact two-sided Wilcoxon signed-rank test on n paired log differences
    ``delta + draw``, by simulation. Differences resampled from a finite pilot can tie; a jitter
    far below any pilot difference breaks ties at random."""
    rng = np.random.default_rng([rng_seed, n])
    d = delta + draw(rng, (N_SIMULATIONS, n))
    d = d + rng.normal(0, 1e-9, d.shape)
    return float((signed_rank_p(d) < ALPHA).mean())


def ols_power(n: int, delta: float, sigma: float, cells: int, per_level: int, rng_seed: int) -> float:
    """Power of the t-test of one scorer contrast in the three-factor OLS (all interactions, so
    ``cells`` cell means, ``n`` replicates each): the average over the ``per_level`` cells of each of the two
    scorers differs by ``delta``. Cell means are N(0, sigma^2/n) and the residual sum of squares
    sigma^2 * chi2(cells (n-1)), independent: the exact sampling distribution under normal errors."""
    rng = np.random.default_rng([rng_seed, n])
    df = cells * (n - 1)
    means = rng.normal(0, sigma / math.sqrt(n), (N_SIMULATIONS, cells))
    s2 = sigma ** 2 * rng.chisquare(df, N_SIMULATIONS) / df
    contrast = means[:, :per_level].mean(axis=1) - means[:, per_level:2 * per_level].mean(axis=1) + delta
    t = contrast / np.sqrt(s2 * 2 / (n * per_level))
    return float((2 * stats.t.sf(np.abs(t), df) < ALPHA).mean())


def ftest_n(delta: float, sigma: float, per_level: int) -> int | None | float:
    """Replicates per cell from statsmodels' one-way F-test of two scorer groups: an independent
    cross-check of ``ols_power``, which ignores the degrees of freedom the other cells cost. None when the answer
    lies beyond the grid, NaN where statsmodels' root finder fails (tiny effects, or effects so large that
    it wants fewer observations than the test has degrees of freedom)."""
    try:
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()), \
                warnings.catch_warnings():
            warnings.simplefilter("ignore")
            total = float(np.ravel(FTestAnovaPower().solve_power(effect_size=delta / 2 / sigma, alpha=ALPHA, power=POWER,
                                                                 k_groups=2))[0])
    except (TypeError, ValueError, RuntimeError):
        return math.nan
    if not np.isfinite(total) or total <= 0:
        return math.nan
    n = max(2, math.ceil(total / (2 * per_level)))
    return n if n <= N_GRID[-1] else None


def independent_draw(pool: np.ndarray, scale: float) -> Callable:
    """Difference of two independent residuals resampled from the pilot (rho = 0)."""
    def draw(rng, shape):
        a, b = pool[rng.integers(0, len(pool), shape)], pool[rng.integers(0, len(pool), shape)]
        return scale * (a - b)
    return draw


def paired_draw(pairs: np.ndarray, scale: float) -> Callable:
    """Difference of a residual pair resampled together from the pilot (keeps its correlation)."""
    def draw(rng, shape):
        picked = pairs[rng.integers(0, len(pairs), shape)]
        return scale * (picked[..., 0] - picked[..., 1])
    return draw


def effects(e0_mHa: float) -> list[dict]:
    """The effect sizes as log10 effects at the baseline error ``e0_mHa`` (a change of D mHa is
    not applicable where D >= e0); fold changes need no baseline."""
    rows = []
    for d in EFFECTS_MHA:
        applicable = bool(np.isfinite(e0_mHa)) and d < e0_mHa
        rows.append(dict(effect=f"{d:g} mHa", kind="mHa", size=d, applicable=applicable,
                         delta=math.log10(e0_mHa) - math.log10(e0_mHa - d) if applicable else np.nan))
    rows += [dict(effect=f"{f:g}x", kind="fold", size=f, applicable=True, delta=math.log10(f)) for f in FOLD_CHANGES]
    return rows


def power_table(system: str, shots: int, sigma: Mapping, rho: float, pairs: np.ndarray, pool: np.ndarray,
                levels: Mapping[str, int]) -> list[dict]:
    """Replicates per cell for every effect size, sigma variant and test at one shot budget."""
    cells = math.prod(levels.values())
    per_level = cells // levels["scorer"]
    rho_used = 0.0 if np.isnan(rho) else min(max(rho, 0.0), RHO_CAP)
    rows = []
    for effect in effects(sigma["e0_mHa"]):
        for variant in SIGMA_VARIANTS:
            s = sigma[f"sigma_{variant}"]
            base = dict(system=system, shots=shots, sigma_variant=variant, sigma=s, e0_mHa=sigma["e0_mHa"],
                        effect=effect["effect"], effect_kind=effect["kind"], effect_size=effect["size"],
                        delta_log10=effect["delta"], rho_estimated=rho, rho_used=rho_used)
            if not effect["applicable"] or not s > 0:
                rows += [{**base, "test": test, "replicates_per_cell": np.nan,
                          "status": "not_applicable" if not effect["applicable"] else "no_sigma"}
                         for test in TESTS]
                continue
            d = effect["delta"]
            seed = int(shots) % 100003
            scale_pairs = s / pairs.std() if len(pairs) >= MIN_PAIRS else np.nan
            found = {
                "paired_t_rho_estimated": paired_t_n(d, s * math.sqrt(2 * (1 - rho_used))),
                "paired_t_rho_zero": paired_t_n(d, s * math.sqrt(2)),
                "wilcoxon_rho_estimated": smallest_n(lambda n: wilcoxon_power(
                    n, d, paired_draw(pairs, scale_pairs) if np.isfinite(scale_pairs)
                    else independent_draw(pool, s / pool.std()), seed)),
                "wilcoxon_rho_zero": smallest_n(lambda n: wilcoxon_power(
                    n, d, independent_draw(pool, s / pool.std()), seed)),
                "ols_three_factor": smallest_n(lambda n: ols_power(n, d, s, cells, per_level, seed)),
                "ftest_check": ftest_n(d, s, per_level),
            }
            rows += [{**base, "test": test, "replicates_per_cell": np.nan if n is None else n,
                      "status": f"above_{N_GRID[-1]}" if n is None else "unavailable" if np.isnan(n) else "ok"}
                     for test, n in found.items()]
    return rows


TESTS = ("paired_t_rho_estimated", "paired_t_rho_zero", "wilcoxon_rho_estimated", "wilcoxon_rho_zero",
         "ols_three_factor", "ftest_check")


# ── one study ──────────────────────────────────────────────────────────────────────────────────

def sigma_by_shots(obs: pd.DataFrame) -> pd.DataFrame:
    rows = [dict(shots=shots, **pooled_sigma(cell_summary(g))) for shots, g in obs.groupby("shots")]
    return pd.DataFrame(rows)


def sigma_by_level(cells: pd.DataFrame) -> pd.DataFrame:
    """The pooled SD within each level of each crossed factor (and of the experiment), per shot budget: a
    pooled SD dominated by a few cells shows up as one level far above the rest."""
    rows = []
    for factor in (*POWER_FACTORS, "condition"):
        for (shots, level), g in cells.groupby(["shots", factor], dropna=False):
            rows.append(dict(factor=factor, level=level, shots=shots, **pooled_sigma(g)))
    return pd.DataFrame(rows)


def robustness(frame: pd.DataFrame, settings: Mapping, default: pd.DataFrame, rotation: str | None
               ) -> pd.DataFrame:
    """The pooled SD with each fixed nuisance (the declared filter keys and the rotation) moved to every
    other value the pilot data has, one at a time."""
    rows = []
    for nuisance in (*settings["filter"], "pp_rot"):
        declared = rotation if nuisance == "pp_rot" else settings["filter"][nuisance]
        if isinstance(declared, list):
            continue                    # a restriction to several levels of a factor, not a nuisance default
        for value in frame[nuisance].dropna().unique():
            if value == declared:
                continue
            subset, _ = select_subset(frame, settings, {nuisance: value})
            if subset.empty:
                continue
            sigma = sigma_by_shots(observations(subset))
            for _, row in sigma.merge(default[["shots", "sigma_point"]], on="shots", suffixes=("", "_default")).iterrows():
                rows.append(dict(nuisance=nuisance, value=value, shots=row["shots"], n_cells=row["n_cells_used"],
                                 n_obs=row["n_obs"], sigma=row["sigma_point"], sigma_default=row["sigma_point_default"],
                                 ratio_to_default=row["sigma_point"] / row["sigma_point_default"]))
    return pd.DataFrame(rows, columns=["nuisance", "value", "shots", "n_cells", "n_obs", "sigma", "sigma_default",
                                       "ratio_to_default"])


def analyse(study: Study, runs: pd.DataFrame) -> dict:
    """Every table of the power analysis of one study, as DataFrames (and the subset record)."""
    settings = dict(study.sections["power"])
    levels = {**DEFAULT_LEVELS, **settings.get("levels", {})}
    frame = prepare(runs, study)
    subset, rotation = select_subset(frame, settings)
    if subset.empty:
        raise ValueError(f"{study.name}: the [power] filter selects no rows")
    obs = observations(subset)
    cells = cell_summary(obs)
    sigma = sigma_by_shots(obs)
    resid = residuals(obs)
    table, correlations = [], []
    system = str(settings["filter"].get("system", "all"))
    for _, row in sigma.iterrows():
        at = resid[resid["shots"] == row["shots"]]
        pairs = paired_residuals(at)
        rho = correlation(pairs)
        correlations.append(dict(shots=row["shots"], rho_estimated=rho, n_pairs=len(pairs)))
        if row["df"] > 0:
            table += power_table(system, int(row["shots"]), row, rho, pairs, at["residual"].to_numpy(), levels)
    sigma = sigma.merge(pd.DataFrame(correlations), on="shots")
    record = dict(filter=settings["filter"], pp_rot_preferences=settings.get("pp_rot", ["none"]), pp_rot_used=rotation,
                  levels=levels, rows=len(subset), cells=len(cells), conditions=sorted(subset["condition"].unique()),
                  scorers=sorted(subset["scorer"].unique()), rounds=sorted(subset["rounds"].dropna().unique().tolist()),
                  angles=sorted(subset["angles"].unique()), stuck_cells=int((cells["sd_log10_err"] == 0).sum()),
                  stuck_conditions=sorted(cells.loc[cells["sd_log10_err"] == 0, "condition"].unique()),
                  cells_with_one_replicate=int((cells["n"] < 2).sum()))
    return dict(cells=cells, sigma=sigma, by_level=sigma_by_level(cells), table=pd.DataFrame(table),
                robustness=robustness(frame, settings, sigma.drop(columns=["rho_estimated", "n_pairs"]), rotation),
                record=record)


def _cell(row) -> str:
    return ("-" if row.status == "not_applicable" else f">{N_GRID[-1]}" if row.status.startswith("above")
            else "?" if row.status in ("no_sigma", "unavailable") else f"{int(row.replicates_per_cell)}")


def markdown(study: Study, result: Mapping) -> str:
    """The power table and its assumptions as one readable page."""
    record, sigma, table, by_level = result["record"], result["sigma"], result["table"], result["by_level"]
    filter_text = json.dumps(record["filter"])
    lines = [f"# Pilot power analysis: {study.label}", "",
             f"Replicates per cell for {POWER:.0%} power at alpha = {ALPHA} (two-sided), from the existing pilot data. "
             f"Filter: `{filter_text}`; rotation `{record['pp_rot_used']}` (preference {record['pp_rot_preferences']}); "
             f"{record['rows']} rows in {record['cells']} cells.", "",
             "## Pilot spread (y = log10 error in Ha)", "",
             "| shots | cells used | stuck (left out) | replicates | pooled sigma | sigma, 80% UCL | typical cell SD | "
             "largest cell SD | e0 (mHa) | rho | pairs |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for _, r in sigma.iterrows():
        lines.append(f"| {r['shots']:.0e} | {int(r['n_cells_used'])} | {int(r['n_cells_stuck'])} | {int(r['n_obs'])} | "
                     f"{r['sigma_point']:.3f} | {r['sigma_ucl80']:.3f} | {r['sigma_typical']:.3f} | {r['sd_cell_max']:.3f} | "
                     f"{r['e0_mHa']:.3g} | {r['rho_estimated']:.2f} | {int(r['n_pairs'])} |")
    if len(by_level):
        budgets = sorted(by_level["shots"].unique())
        lines += ["", "Pooled sigma within each level of the crossed factors and of the experiment (a level far above "
                  "the others drives the pooled value):", "",
                  "| factor | level | " + " | ".join(f"{b:.0e}" for b in budgets) + " |", "|---|---|" + "---|" * len(budgets)]
        for (factor, level), g in by_level.groupby(["factor", "level"], sort=False, dropna=False):
            values = g.set_index("shots")["sigma_point"]
            lines.append(f"| {factor} | {level} | " + " | ".join(f"{values.get(b, np.nan):.3f}" for b in budgets) + " |")
    titles = {"ucl80": "conservative: sigma at its 80% upper confidence limit",
              "typical": "typical: sigma = the median cell SD (optimistic for the noisiest cells)"}
    lines += ["", "## Replicates per cell", "",
              "Columns: paired t with the pilot's correlation rho, paired t with rho = 0, Wilcoxon signed-rank (pilot residual "
              "pairs, then independent residuals), three-factor OLS contrast between two scorers "
              f"(design {record['levels']}), and the one-way F-test cross-check. `-` = not applicable (D >= e0); "
              f"`>{N_GRID[-1]}` = beyond the search grid.", ""]
    for shots, at in table.groupby("shots"):
        for variant, title in titles.items():
            shown = at[at["sigma_variant"] == variant]
            if shown.empty:
                continue
            lines += [f"### {shots:.0e} shots, {title}", "",
                      "| effect | delta (log10) | t, rho | t, rho=0 | Wilcoxon, rho | Wilcoxon, rho=0 | OLS | F check |",
                      "|---|---|---|---|---|---|---|---|"]
            for effect, rows in shown.groupby("effect", sort=False):
                entry = {r.test: _cell(r) for r in rows.itertuples()}
                delta = rows["delta_log10"].iloc[0]
                lines.append(f"| {effect} | {'-' if np.isnan(delta) else f'{delta:.3f}'} | "
                             + " | ".join(entry[t] for t in TESTS) + " |")
            lines.append("")
    rob = result["robustness"]
    if len(rob):
        lines += ["## Robustness of sigma to the nuisance factors", "",
                  "Pooled sigma with one nuisance moved off its default, relative to the default subset (median over shot "
                  "budgets).", "", "| nuisance | value | cells per budget | sigma ratio |", "|---|---|---|---|"]
        for (nuisance, value), g in rob.groupby(["nuisance", "value"], sort=False):
            lines.append(f"| {nuisance} | {value} | {int(g['n_cells'].median())} | {g['ratio_to_default'].median():.2f} |")
        lines.append("")
    lines += ["## Assumptions and caveats", "",
              "- The pilot is legacy data: sampled before the UCSF-order fix (a random draw of the pair order) and before the "
              "current code. Its spreads inform the re-run; they are not measurements of it.",
              "- sigma is the pooled within-cell SD of log10(error): the replicate-to-replicate spread of one configuration, "
              "estimated separately at each budget. Cells differing in any knob (including the experiment) are separate cells. "
              "A pooled SD assumes equal spread everywhere; the by-level table shows where it does not hold.",
              f"- Stuck cells ({record['stuck_cells']}: every replicate gives the same energy, from "
              f"{', '.join(record['stuck_conditions']) or 'no experiment'}) and cells with one replicate "
              f"({record['cells_with_one_replicate']}) carry no replicate-to-replicate spread and are left out of sigma, e0 and "
              "the residual pool.",
              "- Effects: D mHa becomes a log effect at e0, the geometric mean of the cell-mean errors of the subset at that "
              "budget; a different baseline changes the log effect, not sigma.",
              "- Paired t: SD of the differences is sigma * sqrt(2 (1 - rho)); rho comes from residual pairs of cells of one "
              f"experiment sharing seeds (fewer than {MIN_PAIRS} pairs: rho = 0), capped at {RHO_CAP}. Legacy seeds may not "
              "have been matched across methods; the re-runs pair by design.",
              f"- Wilcoxon: simulated from the pilot's own scaled residuals ({N_SIMULATIONS} draws per n, no normality assumed), "
              "exact two-sided signed-rank p-values. With n <= 5 pairs the smallest attainable p is 0.0625, so n >= 6 is a "
              "floor, not a power result. Heavy-tailed pilot residuals make it need fewer replicates than the t-test.",
              "- OLS: all interactions of the crossed factors (cell-means model), so the power of the contrast between two "
              "scorers, averaged over the other factors, does not depend on the other effects in a balanced design; simulated "
              "from normal errors with the pilot sigma. The F-test column ignores the degrees of freedom the other cells cost "
              "(slightly optimistic).",
              "- Monte-Carlo error of a simulated power is about 1% near 80%, so a simulated value can be off by one grid step.",
              "- Replicates are independent draws of the sampling stage only; every comparison holds the Hamiltonian, frame and "
              "UCSF pool fixed."]
    return "\n".join(lines) + "\n"



def run(study: Study, runs: pd.DataFrame, *, output_dir: str | Path | None = None) -> dict:
    """Write ``<output_dir>/power/`` for one study; ``runs`` must carry the errors (``attach_errors``)."""
    if "power" not in study.sections:
        raise ValueError(f"{study.source.name}: declare a [power] section to run the power analysis")
    output = Path(output_dir or study.output_dir) / "power"
    output.mkdir(parents=True, exist_ok=True)
    result = analyse(study, runs)
    if result["table"].empty:
        raise ValueError("the pilot has no cell with two or more replicates (all cells unreplicated or stuck): no power table")
    result["cells"].to_csv(output / "pilot_cells.csv", index=False)
    result["sigma"].to_csv(output / "pilot_sigma.csv", index=False)
    result["by_level"].to_csv(output / "pilot_sigma_by_factor.csv", index=False)
    result["table"].to_csv(output / "power_table.csv", index=False)
    result["robustness"].to_csv(output / "robustness.csv", index=False)
    (output / "subset.json").write_text(json.dumps(result["record"], indent=2, default=str) + "\n")
    (output / "power_table.md").write_text(markdown(study, result))
    return result
