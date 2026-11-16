"""Energy error against wall time for every UCSF pair-excitation order of the 2026-11-15 study (owner request, 2026-11-16).

One figure per system, written to <data directory>/end_to_end_analysis/figures/: N2 (10e,10o) (rows: angle cap π/4, π/5; columns:
geometry), Fe2S2 (10e,10o) (columns: cap) and N2 (10e,14o) with the CSF-span screen (π/4 only; columns: geometry).

Per order and shot budget, one point: the median over the replicates of the error after the orbital rotation (mHa, against the FCI
energies of runs.csv) against the median wall time of one result from nothing, which is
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
references as the report's tables. Usage: .venv/bin/python experiments/<this file>
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "experiments"))
from run_cheap_pair_excitation_orders import DATA, MAIN_FOLDER_EXPERIMENTS  # noqa: E402
from notebooks import plot_style as style  # noqa: E402
from sqdlab import plots  # noqa: E402

FONT_SCALE = 1.4
OUT = DATA / "end_to_end_analysis" / "figures"
CHEMICAL_ACCURACY_MHA = 1.6
WALL_TIME_TICKS_S = [10, 20, 50, 100, 200, 500, 1_000, 2_000, 5_000, 10_000, 20_000, 50_000]
ERROR_TICKS_MHA = [0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20]
SAME_LABEL_DECADES = 0.07      # budget labels of consecutive points closer than this (log10 of the error) merge into one range label
R0 = "global_energy_lowering"
# name, colour, marker, filled; random seeds are drawn separately (grey, one legend entry)
ORDERS = {
    R0: ("R0 (bordered lowering over the pool)", style.CB_BLUE, "o", True),
    "global_energy_lowering_from_secular_equation": ("R0-exact-fast (same lowering, secular equation)", style.CB_VERMIL, "s", False),
    "two_state_lowering_vs_pool_ground_state": ("R3b (two-state lowering vs pool ground state)", style.CB_GREEN, "^", True),
    "two_state_lowering_vs_angle_reference": (r"R3b-$\psi_0$ (two-state lowering vs $\psi_{ref}$ / $\psi_0$)", style.CB_ORANGE, "v", True),
    "fermi_level_distance": ("Fermi distance", style.CB_PURPLE, "D", True),
    "diagonal_energy_gap": ("Diagonal energy gap", style.CB_SKY, "P", True),
    "two_state_lowering_vs_own_csf": ("Two-state lowering vs own CSF (gap + (ia|ia))", "black", "X", True),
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


def warmup_log(family: str, cap: str, rule: str, seed: str, geometry: str) -> Path:
    if rule == R0:
        if family == "n2_14o_screened":
            return R0_14O_WARMUPS / f"warmup_{geometry}.log"
        return R0_10O_WARMUPS / f"{family}__quarter_pi__{R0}__{geometry}.log"
    order = f"{rule}__{seed}" if seed else rule
    return DATA / "logs" / "warmups" / f"{family}__{cap}__{order}__{geometry}.log"


def results() -> pd.DataFrame:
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
    return (runs.groupby(["family", "cap", "rule", "seed", "geometry", "shots"])
            .agg(error_mHa=("error_after_mHa", "median"), wall_s=("wall_s", "median"), warmup_s=("warmup_s", "first"),
                 replicates=("replicate", "nunique"))
            .reset_index())


def draw(family: str, medians: pd.DataFrame) -> Path:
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
           "when each batch ran (load average up to 10-60 overnight).")
    if family == "n2_14o_screened":
        box += (" π/4: diagonal gap 3 replicates at 1.10 Å, 1 at 1.50 Å, not run at 2.50 Å. π/5: no R0 (its warm-up is 3-5.6 h per "
                "geometry); R0-exact-fast is the reference; R3b, Fermi distance and random not run. R3b-$\\psi_0$ not run at 14o.")
    if family == "fe2s2_10o":
        box += " Fermi distance needs an energy-ordered frame (not run)."
    fig.suptitle(box, fontsize=plots.text_size(7.5), wrap=True)
    path = OUT / f"{spec['file']}_error_against_wall_time_by_pair_order"
    plots.save(fig, path)
    return path


def main() -> None:
    medians = results()
    warmups = medians.drop_duplicates(["family", "cap", "rule", "seed", "geometry"])
    print(warmups.pivot_table(index=["family", "geometry"], columns="rule", values="warmup_s", aggfunc="median").round(0).to_string())
    for family in FAMILIES:
        print(draw(family, medians))


if __name__ == "__main__":
    main()
