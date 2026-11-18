"""Energy error against wall time for every UCSF pair-excitation order of the 2026-11-15 study (owner request, 2026-11-16).

One figure per system, written to <data directory>/end_to_end_analysis/figures/: N2 (10e,10o) (rows: angle cap π/4, π/5; columns:
geometry), Fe2S2 (10e,10o) (columns: cap) and N2 (10e,14o) with the CSF-span screen (rows: cap; columns: geometry).

Default (owner, 2026-11-16: lower budgets only add noise to the comparison; the order's own cost, not the machine's load, on the
x axis; every replicate, no medians): the error after the orbital rotation at the largest shot budget (mHa, against the FCI
energies of runs.csv), one marker per replicate, against the order's pair-ordering time (s): the sum of the timings_s the order
recorded in its UCSF cache entry's pair_order_record (pair_selection.pkl), as the offline comparison reads them; for R0, which
records none, its whole [TIMING] ucsf_generation (the ordering plus the state build, an upper bound; the build is the other
orders' ucsf_generation less their ordering, 15-20 s at 10o and ~800 s at 14o). The ordering of one pool serves every replicate,
so an order's replicates share one x.

--all-budgets also draws the earlier figures: per order one curve through every budget's median error against the median wall
time of one result from nothing, which is
    the order's UCSF warm-up (main.py's [TIMING] total of the cache-building call, less its CSF-span screen solve)
  + that budget's sampling call + its post-processing call (runs.csv: each record's own execution_time).
The warm-up is charged in full to every point, although one warm-up serves every budget and replicate of its pool.

Warm-up sources (every call's log; seconds from main.py's [TIMING] lines):
- the six new orders: logs/warmups/<family>__<cap>__<rule>[__seedN]__<geometry>.log of this study (10o 1 worker, 14o 3 workers);
- R0 at 10o: logs/r0_warmup_timing_2026-11-16/ (fresh builds into an empty scratch cache, 2026-11-16, 1 worker, π/4; R0's pair
  ordering runs with zero angles, so its cost is the cap's at π/5 too); this study's own R0 calls reused cloned caches (2 s);
- R0 at 14o: the 2026-10-31 builds of exactly the cache entries this study cloned (main folder
  experiments/n2_no_seniority_cap_reruns_2026-10-31/logs/warmup_<geometry>.log, tied to the keys by its chain.log; 5 workers, three
  geometries at once). Their screen solve (156-405 s) is removed: the new orders loaded the saved screen weights.
R0's errors and per-budget times: this study's R0 reruns at 10o (5 replicates), the stored screened R0 records at 14o (3), the same
references as the report's tables. Usage: .venv/bin/python experiments/<this file> [--all-budgets]
"""
from __future__ import annotations

import argparse
import pickle
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "experiments"))
from run_cheap_pair_excitation_orders import DATA, MAIN_FOLDER_EXPERIMENTS, FAMILIES as RUNNER_FAMILIES  # noqa: E402
from compare_cheap_pair_excitation_orders_offline import find_entry  # noqa: E402
from notebooks import plot_style as style  # noqa: E402
from sqdlab import plots  # noqa: E402

FONT_SCALE = 1.4
OUT = DATA / "end_to_end_analysis" / "figures"
CHEMICAL_ACCURACY_MHA = 1.6
PAIR_ORDERING_TICKS_S = [1e-3, 1e-2, 1e-1, 1, 10, 100, 1_000, 10_000, 100_000]
WALL_TIME_TICKS_S = [10, 20, 50, 100, 200, 500, 1_000, 2_000, 5_000, 10_000, 20_000, 50_000]
ERROR_TICKS_MHA = [0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20]
SAME_LABEL_DECADES = 0.07      # budget labels of consecutive points closer than this (log10 of the error) merge into one range label
R0 = "global_energy_lowering"
# name, colour, marker, filled; random seeds are drawn separately (grey, one legend entry). Left out (owner, 2026-11-16): R3b
# (two_state_lowering_vs_pool_ground_state), which needs the whole pool like R0-exact-fast and only approximates it, and R3b-psi_0
# (two_state_lowering_vs_angle_reference); their runs stay on disk and in the analysis tables.
ORDERS = {
    R0: ("R0, naive: one pool diagonalization per pair (exponentially many)", style.CB_BLUE, "o", True),
    "global_energy_lowering_from_secular_equation": ("R0-exact-fast, smarter: one pool diagonalization, then a secular equation "
                                                     "per pair (still exponentially many)", style.CB_VERMIL, "s", False),
    "fermi_level_distance": ("Fermi distance", style.CB_PURPLE, "D", True),
    "diagonal_energy_gap": ("Diagonal energy gap", style.CB_SKY, "P", True),
    "two_state_lowering_vs_own_csf": (r"Two-dimensional subspace eigenvalue, span$\{\Phi_b, \Phi_b^{ia}\}$", "black", "X", True),
    "three_state_lowering_vs_own_csf_and_angle_reference": (
        r"Three-dimensional subspace eigenvalue, span$\{\psi, \Phi_b, \Phi_b^{ia}\}$", style.CB_GREEN, "*", True),
}
RANDOM = "uniform_random"
RANDOM_COLOR = "#8c8c8c"
CAPS = {"quarter_pi": "π/4 cap", "fifth_pi": "π/5 cap"}
FAMILIES = {
    "n2_10o": dict(file="n2_10o10e", title="N$_2$ (10e,10o)", geometries=["1.10", "1.50", "2.50"], caps=["quarter_pi", "fifth_pi"]),
    "fe2s2_10o": dict(file="fe2s2_10o10e", title="Fe$_2$S$_2$ (10e,10o)", geometries=["fe2s2"], caps=["quarter_pi", "fifth_pi"]),
    "n2_14o_screened": dict(file="n2_14o10e", title="N$_2$ (10e,14o), CSF-span screen", geometries=["1.10", "1.50", "2.50"],
                            caps=["quarter_pi", "fifth_pi"]),
}
R0_10O_WARMUPS = DATA / "logs" / "r0_warmup_timing_2026-11-16"
R0_14O_WARMUPS = MAIN_FOLDER_EXPERIMENTS / "n2_no_seniority_cap_reruns_2026-10-31" / "logs"
TIMING = re.compile(r"\[TIMING\] ([a-z_]+)(?: \([a-z ]+\))?: ([0-9.]+)s")


def warmup_seconds(log: Path) -> float:
    """main.py's [TIMING] total of a cache-building call, less its CSF-span screen solve (the last total in the log)."""
    timings: dict[str, float] = {}
    for name, seconds in TIMING.findall(log.read_text(errors="replace")):
        timings[name] = float(seconds)
    if "total" not in timings or "ucsf_generation" not in timings:
        raise RuntimeError(f"{log}: no [TIMING] total / ucsf_generation line")
    return timings["total"] - timings.get("csf_span_screen", 0.0)


def timings(log: Path) -> dict:
    return {name: float(seconds) for name, seconds in TIMING.findall(log.read_text(errors="replace"))}


def pair_ordering_seconds(family: str, cap: str, rule: str, seed: str, geometry: str) -> float:
    """The order's own pair-ordering time (module docstring); R0: its whole ucsf_generation, an upper bound."""
    if rule == R0:
        return timings(warmup_log(family, cap, rule, seed, geometry))["ucsf_generation"]
    entry = find_entry(DATA / RUNNER_FAMILIES[family]["cache"], geometry, cap, rule, int(seed.replace("seed", "")) if seed else None,
                       family == "n2_14o_screened")
    if entry is None:
        raise RuntimeError(f"no UCSF cache entry for {family} {cap} {rule} {seed} {geometry}")
    record = pickle.load(open(entry / "pair_selection.pkl", "rb"))["pair_order_record"]
    return float(sum(record["timings_s"].values()))


def warmup_log(family: str, cap: str, rule: str, seed: str, geometry: str) -> Path:
    if rule == R0:
        if family == "n2_14o_screened":
            return R0_14O_WARMUPS / f"warmup_{geometry}.log"
        return R0_10O_WARMUPS / f"{family}__quarter_pi__{R0}__{geometry}.log"
    order = f"{rule}__{seed}" if seed else rule
    return DATA / "logs" / "warmups" / f"{family}__{cap}__{order}__{geometry}.log"


def replicate_results() -> pd.DataFrame:
    """One row per run (order, seed, geometry, cap, budget, replicate) with its error and wall time."""
    runs = pd.read_csv(DATA / "end_to_end_analysis" / "runs.csv", dtype={"geometry": str, "seed": str}, keep_default_na=False)
    runs = runs[runs["family"].isin(list(FAMILIES)) & runs["rule"].isin(list(ORDERS) + [RANDOM])]
    # R0: this study's reruns at 10o, the stored records at 14o (budgets 1e5-1e7, as every other order there)
    r0_source = np.where(runs["family"] == "n2_14o_screened", "stored", "this study")
    keep = np.where(runs["rule"] == R0, runs["source"] == r0_source, runs["source"] == "this study")
    runs = runs[keep]
    runs = runs[~((runs["family"] == "n2_14o_screened") & (runs["shots"].astype(int) > 10_000_000))].copy()
    runs["warmup_s"] = [warmup_seconds(warmup_log(*key)) for key in
                        runs[["family", "cap", "rule", "seed", "geometry"]].itertuples(index=False)]
    runs["wall_s"] = runs["warmup_s"] + runs["sampling_s"].astype(float) + runs["postprocessing_s"].astype(float)
    pools = runs[["family", "cap", "rule", "seed", "geometry"]].drop_duplicates()
    pools["pair_ordering_s"] = [pair_ordering_seconds(*key) for key in pools.itertuples(index=False)]
    runs = runs.merge(pools, on=["family", "cap", "rule", "seed", "geometry"], how="left")
    runs["shots"] = runs["shots"].astype(int)
    return runs


def budget_medians(runs: pd.DataFrame) -> pd.DataFrame:
    return (runs.groupby(["family", "cap", "rule", "seed", "geometry", "shots"])
            .agg(error_mHa=("error_after_mHa", "median"), wall_s=("wall_s", "median"), warmup_s=("warmup_s", "first"),
                 replicates=("replicate", "nunique"))
            .reset_index())


def draw_all_budgets(family: str, medians: pd.DataFrame) -> Path:
    spec = FAMILIES[family]
    plots.set_font_scale(FONT_SCALE)
    columns = spec["caps"] if family == "fe2s2_10o" else spec["geometries"]
    rows = [None] if family == "fe2s2_10o" else spec["caps"]
    fig, axes = plots.grid(len(rows), len(columns), panel=(4.6, 3.8), sharex=True, sharey=True)
    for i, row in enumerate(rows):
        for j, column in enumerate(columns):
            ax = axes[i, j]
            cap, geometry = (column, "fe2s2") if family == "fe2s2_10o" else (row, column)
            panel = medians[(medians["family"] == family) & (medians["cap"] == cap) & (medians["geometry"] == geometry)]
            for seed, part in panel[panel["rule"] == RANDOM].groupby("seed"):
                part = part.sort_values("shots")
                ax.plot(part["wall_s"], part["error_mHa"], color=RANDOM_COLOR, lw=1.0, marker="o", markersize=3.5, alpha=.7,
                        zorder=2, label="Random order (5 seeds)")
            for rule, (name, color, marker, filled) in ORDERS.items():
                part = panel[panel["rule"] == rule].sort_values("shots")
                if part.empty:
                    continue
                ax.plot(part["wall_s"], part["error_mHa"], color=color, lw=1.8, marker=marker, markersize=7.5,
                        markerfacecolor=color if filled else "white", markeredgecolor=color, markeredgewidth=1.6, zorder=3,
                        label=name)
            if i == 0 and j == 0:      # the shot budget of each point, once per figure, beside R0 (the rightmost curve, alone)
                points = panel[panel["rule"] == R0].sort_values("shots")
                clusters: list[list] = []
                for point in points.itertuples():
                    if clusters and abs(np.log10(point.error_mHa) - np.log10(clusters[-1][0].error_mHa)) < SAME_LABEL_DECADES:
                        clusters[-1].append(point)
                    else:
                        clusters.append([point])
                for cluster in clusters:
                    exponents = [int(round(np.log10(p.shots))) for p in cluster]
                    text = (f"$10^{{{exponents[0]}}}$" if len(cluster) == 1 else
                            f"$10^{{{exponents[0]}}}$-$10^{{{exponents[-1]}}}$") + " shots"
                    ax.annotate(text, (cluster[0].wall_s, cluster[0].error_mHa), xytext=(-9, 0), textcoords="offset points",
                                ha="right", va="center", fontsize=plots.text_size(7.5), color="dimgray")
            plots.reference_line(ax, CHEMICAL_ACCURACY_MHA, "chemical accuracy", vertical=False)
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.xaxis.set_major_locator(FixedLocator(WALL_TIME_TICKS_S))
            ax.xaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:,.0f}"))
            ax.xaxis.set_minor_formatter(NullFormatter())
            ax.yaxis.set_major_locator(FixedLocator(ERROR_TICKS_MHA))
            ax.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:g}"))
            ax.yaxis.set_minor_formatter(NullFormatter())
            where = "Fe$_2$S$_2$" if family == "fe2s2_10o" else f"{geometry} Å"
            ax.set_title(f"{where}, {CAPS[cap]}")
            if i == len(rows) - 1:
                ax.set_xlabel("wall time per result (s)")
            if j == 0:
                ax.set_ylabel("error after\nrotation (mHa)")
    plots.name_reference_lines(fig)
    handles, labels = {}, []
    for ax in axes.ravel():
        for handle, label in zip(*ax.get_legend_handles_labels()):
            if not label.startswith("_") and label not in handles:
                handles[label] = handle
                labels.append(label)
    order = [ORDERS[r][0] for r in ORDERS if ORDERS[r][0] in handles] + [l for l in labels if l.startswith("Random")]
    fig.legend([handles[l] for l in order], order, loc="outside lower center", ncols=2 if len(columns) <= 2 else 3,
               fontsize=plots.LEGEND_SIZE * (0.85 if len(columns) <= 2 else 1.0), frameon=False)
    counts = (medians[medians["family"] == family].assign(kind=lambda f: np.where(f["rule"] == RANDOM, "random", "order"))
              .groupby("kind")["replicates"].max())
    box = (f"{spec['title']}: median over replicates ({counts.get('order', '')} per order, {counts.get('random', '')} per random seed) "
           f"of each shot budget; R = 3, |c|$^2$ draws, PT shot allocation, D$_{{res}}$ > 10$^{{-6}}$ admission, spin targeting. "
           "Wall time = the order's UCSF warm-up + that budget's sampling + post-processing. Only the warm-up's pair-ordering step "
           "depends on the order (R0: nearly all of its warm-up; every other order: at most 72 s of it); the rest varies with the machine's load "
           "when each batch ran (load average up to 10-60 overnight). R3b and R3b-$\\psi_0$ not shown.")
    if family == "n2_14o_screened":
        box += (" π/4: diagonal gap 3 replicates at 1.10 Å, 1 at 1.50 Å, not run at 2.50 Å. π/5: no R0 (its warm-up is 3-5.6 h per "
                "geometry); R0-exact-fast is the reference; random not run.")
    if family == "fe2s2_10o":
        box += (" Fermi distance (π/5 only) is an orbital-index distance here: the CASSCF frame is not energy-ordered "
                "(owner's test). Its wall times include a laptop sleep (2026-11-16, 17:46-20:52): not comparable.")
    fig.suptitle(box, fontsize=plots.text_size(7.5), wrap=True)
    path = OUT / f"{spec['file']}_error_against_wall_time_by_pair_order"
    plots.save(fig, path)
    return path


def draw_largest_budget(family: str, runs: pd.DataFrame) -> Path:
    """The largest shot budget only: one marker per replicate, error after the rotation against the order's pair-ordering time.
    Each panel has its own linear error axis (the orders' errors at one budget span a few per cent, which a shared axis across
    geometries would flatten)."""
    spec = FAMILIES[family]
    runs = runs[runs["family"] == family]
    shots = int(runs["shots"].max())
    runs = runs[runs["shots"] == shots]
    plots.set_font_scale(FONT_SCALE)
    columns = spec["caps"] if family == "fe2s2_10o" else spec["geometries"]
    rows = [None] if family == "fe2s2_10o" else spec["caps"]
    fig, axes = plots.grid(len(rows), len(columns), panel=(4.6, 3.8), sharex=True, sharey=False)
    for i, row in enumerate(rows):
        for j, column in enumerate(columns):
            ax = axes[i, j]
            cap, geometry = (column, "fe2s2") if family == "fe2s2_10o" else (row, column)
            panel = runs[(runs["cap"] == cap) & (runs["geometry"] == geometry)]
            part = panel[panel["rule"] == RANDOM]
            if not part.empty:
                ax.plot(part["pair_ordering_s"], part["error_after_mHa"], ls="none", color=RANDOM_COLOR, marker="o", markersize=4.5,
                        alpha=.7, zorder=2, label="Random order (5 seeds)")
            for rule, (name, color, marker, filled) in ORDERS.items():
                part = panel[panel["rule"] == rule]
                if part.empty:
                    continue
                ax.plot(part["pair_ordering_s"], part["error_after_mHa"], ls="none", marker=marker, markersize=7.5, alpha=.85,
                        markerfacecolor=color if filled else "white", markeredgecolor=color, markeredgewidth=1.5, zorder=3,
                        label=name)
            low, high = panel["error_after_mHa"].min(), panel["error_after_mHa"].max()
            if low * 0.8 <= CHEMICAL_ACCURACY_MHA <= high * 1.25:
                plots.reference_line(ax, CHEMICAL_ACCURACY_MHA, "chemical accuracy", vertical=False)
            ax.set_xscale("log")
            ax.xaxis.set_major_locator(FixedLocator(PAIR_ORDERING_TICKS_S))
            ax.xaxis.set_major_formatter(FuncFormatter(lambda value, _: f"$10^{{{int(round(np.log10(value)))}}}$"))
            ax.xaxis.set_minor_formatter(NullFormatter())
            where = "Fe$_2$S$_2$" if family == "fe2s2_10o" else f"{geometry} Å"
            ax.set_title(f"{where}, {CAPS[cap]}")
            if i == len(rows) - 1:
                ax.set_xlabel("pair-ordering time (s)")
            if j == 0:
                ax.set_ylabel("error after\nrotation (mHa)")
    plots.name_reference_lines(fig)
    handles, labels = {}, []
    for ax in axes.ravel():
        for handle, label in zip(*ax.get_legend_handles_labels()):
            if not label.startswith("_") and label not in handles:
                handles[label] = handle
                labels.append(label)
    order = [ORDERS[r][0] for r in ORDERS if ORDERS[r][0] in handles] + [l for l in labels if l.startswith("Random")]
    fig.legend([handles[l] for l in order], order, loc="outside lower center", ncols=2 if len(columns) <= 2 else 3,
               fontsize=plots.LEGEND_SIZE * (0.85 if len(columns) <= 2 else 1.0), frameon=False)
    counts = runs.groupby(np.where(runs["rule"] == RANDOM, "random", "order"))["replicate"].nunique()
    box = (f"{spec['title']} at the largest shot budget, $10^{{{int(round(np.log10(shots)))}}}$ shots: one marker per replicate "
           f"({counts.get('order', '')} per order, {counts.get('random', '')} per random seed). R = 3, |c|$^2$ draws, PT shot allocation, "
           "D$_{res}$ > 10$^{-6}$ admission, spin targeting. Pair-ordering time = the order's own recorded ordering step, one per pool "
           "(R0: its whole UCSF generation, an upper bound). The diagonal gap and the two- and three-dimensional subspace eigenvalues are "
           "timed as implemented today (PyCI elements of each CSF's determinant expansion), not by their closed form in $n \\times n$ "
           "integrals. "
           "Error axes differ per panel. R3b and R3b-$\\psi_0$ not shown.")
    if family == "n2_10o":
        box += " Not visible at this budget: the diagonal gap's failure at 2.50 Å, π/4, $10^4$ shots (×1.76-2.06)."
    if family == "n2_14o_screened":
        box += (" π/4: diagonal gap 3 replicates at 1.10 Å, 1 at 1.50 Å, not run at 2.50 Å. π/5: no R0 (its warm-up is 3-5.6 h per "
                "geometry); R0-exact-fast is the reference; random not run.")
    if family == "fe2s2_10o":
        box += (" Fermi distance (π/5 only) is an orbital-index distance here: the CASSCF frame is not energy-ordered "
                "(owner's test).")
        box += (" Not visible at this budget: the three-dimensional subspace eigenvalue's failure at π/5, $10^4$-$10^6$ "
                "shots (×1.03-1.11, every replicate above R0).")
    fig.suptitle(box, fontsize=plots.text_size(7.5), wrap=True)
    path = OUT / f"{spec['file']}_error_against_pair_ordering_time_at_largest_budget_by_pair_order"
    plots.save(fig, path)
    return path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--all-budgets", action="store_true",
                        help="also draw the figures with one curve per order through every shot budget (off by default)")
    args = parser.parse_args()
    runs = replicate_results()
    medians = budget_medians(runs)
    warmups = medians.drop_duplicates(["family", "cap", "rule", "seed", "geometry"])
    print(warmups.pivot_table(index=["family", "geometry"], columns="rule", values="warmup_s", aggfunc="median").round(0).to_string())
    for family in FAMILIES:
        print(draw_largest_budget(family, runs))
        if args.all_budgets:
            print(draw_all_budgets(family, medians))


if __name__ == "__main__":
    main()
