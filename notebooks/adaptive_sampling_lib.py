"""
adaptive_sampling_lib.py
────────────────────────
Companion module for adaptive_sampling_final.ipynb.

Consolidates plot styling, data preparation, and rendering functions
so the notebook contains only orchestration, configuration, and narrative.

Sections
--------
1. Plot style          — rcParams, palette, panel helpers
2. Data preparation    — method classification, geometry labels, combine/aggregate
3. Convergence plots   — faceted n_rounds × geometry convergence renderer
4. Ranking & analysis  — ranking computation, bar charts, heatmaps, convergence curves
"""

from __future__ import annotations

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

import scienceplots  # noqa: F401  (registered on import)
from matplotlib.lines import Line2D
from pathlib import Path
from typing import Dict, List, Optional, Tuple
from scipy.stats import gmean


# ╔═══════════════════════════════════════════════════════════════════════════════╗
# ║  1.  PLOT STYLE                                                              ║
# ╚═══════════════════════════════════════════════════════════════════════════════╝


def apply_style():
    """Activate SciencePlots base and apply all project rcParams overrides."""
    plt.style.use(["science", "no-latex"])
    plt.rcParams.update({
        # ── Typography ──
        "font.family":          "serif",
        "font.size":            10,
        "axes.titlesize":       12,
        "axes.labelsize":       12,
        "xtick.labelsize":      10,
        "ytick.labelsize":      10,
        "legend.fontsize":      10.2,
        "figure.titlesize":     14,
        # ── Lines & markers ──
        "lines.linewidth":      1.2,
        "lines.markersize":     5,
        # ── Axes ──
        "axes.linewidth":       0.6,
        "axes.grid":            False,
        "axes.spines.top":      False,
        "axes.spines.right":    False,
        # ── Ticks ──
        "xtick.direction":      "in",
        "ytick.direction":      "in",
        "xtick.major.width":    0.6,
        "ytick.major.width":    0.6,
        "xtick.minor.visible":  True,
        "ytick.minor.visible":  True,
        "xtick.top":            False,
        "ytick.right":          False,
        "xtick.minor.top":      False,
        "ytick.minor.right":    False,
        # ── Save ──
        "savefig.dpi":          300,
        "savefig.bbox":         "tight",
        "savefig.pad_inches":   0.05,
        "figure.dpi":           150,
    })


# ── Wong (2011) colorblind-safe palette ───────────────────────────────────────

CB_BLUE   = "#0072B2"
CB_ORANGE = "#E69F00"
CB_GREEN  = "#009E73"
CB_VERMIL = "#D55E00"
CB_PURPLE = "#CC79A7"
CB_SKY    = "#56B4E9"
CB_YELLOW = "#F0E442"

COLORS = {
    "blue":    CB_BLUE,
    "orange":  CB_ORANGE,
    "green":   CB_GREEN,
    "vermil":  CB_VERMIL,
    "purple":  CB_PURPLE,
    "sky":     CB_SKY,
    "yellow":  CB_YELLOW,
}


# ── Semantic style assignments ────────────────────────────────────────────────

BASELINE_STYLES = {
    "Uniform": {
        "color":  "grey",
        "marker": "o",
        "ls":     "--",
        "label":  "Uniform",
    },
    "Clairvoyant": {
        "color":  "k",
        "marker": "D",
        "ls":     "--",
        "label":  "Clairvoyant",
    },
}

ADAPTIVE_FAMILY_STYLES = {
    ("diagonal", "Boltzmann"): {"color": CB_GREEN,  "marker": "o"},
    ("diagonal", "Exp"):       {"color": CB_ORANGE, "marker": "s"},
    ("diagonal", "none"):      {"color": CB_BLUE,   "marker": "^"},
    ("en",       "Boltzmann"): {"color": CB_VERMIL, "marker": "v"},
    ("en",       "Exp"):       {"color": CB_PURPLE, "marker": "P"},
    ("en",       "none"):      {"color": CB_SKY,    "marker": "X"},
}

_ADAPTIVE_LS = "-"


def method_style(scorer: str, approx_type: str) -> dict:
    """Return {color, marker, ls} for a given (scorer, approx_type) combo."""
    family = ADAPTIVE_FAMILY_STYLES.get(
        (scorer, approx_type),
        {"color": CB_BLUE, "marker": "o"},
    )
    return {**family, "ls": _ADAPTIVE_LS}


# ── Figure sizing ─────────────────────────────────────────────────────────────

FIGSIZE_2PANEL = (7.0, 3.2)
FIGSIZE_3PANEL = (7.0, 2.6)
FIGSIZE_1PANEL = (3.5, 3.0)
FIGSIZE_TALL2  = (3.5, 5.5)

COL_WIDTH  = 3.5   # inches per geometry column
ROW_HEIGHT = 2.8   # inches per n_rounds row


# ── Panel labels & reference lines ────────────────────────────────────────────

def panel_label(ax, label, x=-0.12, y=1.06):
    """Add a bold (a), (b), … label to a subplot axis."""
    ax.text(x, y, f"({label})", transform=ax.transAxes,
            fontsize=13, fontweight="bold", va="top", ha="left")


CHEM_ACCURACY_HA = 0.0016  # 1 kcal/mol ≈ 0.0016 Ha


def chem_accuracy_handle():
    """Return a Line2D legend handle for the chemical-accuracy reference."""
    return Line2D(
        [], [],
        color=CB_VERMIL, linestyle=":", linewidth=0.9,
        label=f"Chem. accuracy ({CHEM_ACCURACY_HA} Ha)",
    )


# ╔═══════════════════════════════════════════════════════════════════════════════╗
# ║  2.  DATA PREPARATION                                                        ║
# ╚═══════════════════════════════════════════════════════════════════════════════╝


def classify_method(row: pd.Series) -> dict:
    """Return structured method metadata — no string parsing needed later."""
    scorer = row.get("adaptive_sampling_scorer", "?")
    expl   = row.get("exploration", float("nan"))
    adapt  = row.get("adaptation", float("nan"))

    if row.get("approx_clairvoyance_boltzmann", False):
        approx_type = "Boltzmann"
    elif row.get("approx_clairvoyance_exp", False):
        approx_type = "Exp"
    else:
        approx_type = "none"

    label = (
        f"Adaptive+{approx_type} ({scorer}, "
        f"expl={expl:.2f}, adapt={adapt:.2f})"
        if approx_type != "none"
        else f"Adaptive ({scorer}, expl={expl:.2f}, adapt={adapt:.2f})"
    )
    return {"method_label": label, "scorer": scorer, "approx_type": approx_type}


def geometry_label(input_molecule_path: str) -> str:
    """Derive a short geometry label from a full FCIDUMP path."""
    return (
        os.path.basename(input_molecule_path)
        .replace("_FCIDUMP", "")
        .replace("_ccpvdz_10o10e", "")
    )


def pretty_geometry_title(input_molecule_path: str) -> str:
    """Human-readable title for a geometry subplot."""
    label = geometry_label(input_molecule_path)
    return label.replace("_", " ")


PLOT_COLS = [
    "shots",
    "geometry_label",
    "pretty_title",
    "method_label",
    "scorer",
    "approx_type",
    "adaptive_n_rounds",
    "is_baseline",
    "split_spins",
    "sd_count_pre",
    "sd_count_post",
    "abs_error",
]


def _tag_adaptive(df_raw: pd.DataFrame,
                  fci_energies: Dict[str, float]) -> pd.DataFrame:
    """Add derived columns to adaptive-method rows."""
    df = df_raw.copy()

    for old_col, new_col in [
        ("Total SDs (pre-split-spins)",  "sd_count_pre"),
        ("Total SDs (post-split-spins)", "sd_count_post"),
    ]:
        df[new_col] = pd.to_numeric(df.get(old_col, np.nan), errors="coerce")

    df["abs_error"] = df.apply(
        lambda r: abs(
            r["calculated_ground_state_energy"]
            - fci_energies[os.path.basename(r["input_molecule"])]
        ),
        axis=1,
    )

    df["geometry_label"] = df["input_molecule"].apply(geometry_label)
    df["pretty_title"]   = df["input_molecule"].apply(pretty_geometry_title)

    meta = df.apply(classify_method, axis=1, result_type="expand")
    df["method_label"] = meta["method_label"]
    df["scorer"]       = meta["scorer"]
    df["approx_type"]  = meta["approx_type"]
    df["is_baseline"]  = False

    if "split_spins" not in df.columns:
        df["split_spins"] = False

    return df[PLOT_COLS]


def _tag_baseline(df_raw: pd.DataFrame,
                  fci_energies: Dict[str, float],
                  baseline_name: str) -> pd.DataFrame:
    """Add derived columns to a baseline (Uniform / Clairvoyant) DataFrame."""
    df = df_raw.copy()

    for old_col, new_col in [
        ("Total SDs (pre-split-spins)",  "sd_count_pre"),
        ("Total SDs (post-split-spins)", "sd_count_post"),
    ]:
        df[new_col] = pd.to_numeric(df.get(old_col, np.nan), errors="coerce")

    df["abs_error"] = df.apply(
        lambda r: abs(
            r["calculated_ground_state_energy"]
            - fci_energies[os.path.basename(r["input_molecule"])]
        ),
        axis=1,
    )
    df["geometry_label"]    = df["input_molecule"].apply(geometry_label)
    df["pretty_title"]      = df["input_molecule"].apply(pretty_geometry_title)
    df["method_label"]      = baseline_name
    df["scorer"]            = baseline_name.lower()
    df["approx_type"]       = "baseline"
    df["adaptive_n_rounds"] = np.nan
    df["is_baseline"]       = True

    if "split_spins" not in df.columns:
        df["split_spins"] = False

    return df[PLOT_COLS]


def combine_datasets(
    df_adaptive:   pd.DataFrame,
    df_uniform:    pd.DataFrame,
    df_clairvoyant: pd.DataFrame,
    fci_energies:  Dict[str, float],
    geometry_filter: Optional[List[str]] = None,
) -> pd.DataFrame:
    """Merge adaptive + baseline DataFrames into a single clean table."""
    parts = [
        _tag_adaptive(df_adaptive, fci_energies),
        _tag_baseline(df_uniform, fci_energies, "Uniform"),
        _tag_baseline(df_clairvoyant, fci_energies, "Clairvoyant"),
    ]
    df = pd.concat(parts, ignore_index=True)

    if geometry_filter is not None:
        df = df[df["geometry_label"].isin(geometry_filter)].copy()

    return df


def aggregate_for_plot(
    df: pd.DataFrame,
    x_col: str = "sd_count_post",
) -> pd.DataFrame:
    """Group by (method, geometry, n_rounds, split_spins, shots) → summary stats."""
    sentinel = -1.0
    df = df.copy()
    df["_n_rounds"] = df["adaptive_n_rounds"].fillna(sentinel)

    group_keys = [
        "method_label", "scorer", "approx_type",
        "geometry_label", "pretty_title",
        "_n_rounds", "is_baseline", "split_spins", "shots",
    ]

    agg = (
        df.groupby(group_keys, sort=False)
        .agg(
            x_mean=(x_col,      "mean"),
            y_mean=("abs_error", "mean"),
            y_std =("abs_error", "std"),
            n     =("abs_error", "count"),
        )
        .reset_index()
    )
    agg["y_sem"] = agg["y_std"] / np.sqrt(agg["n"])

    agg["adaptive_n_rounds"] = agg["_n_rounds"].replace(sentinel, np.nan)
    agg.drop(columns="_n_rounds", inplace=True)

    return agg.sort_values(["geometry_label", "method_label", "x_mean"])


# ╔═══════════════════════════════════════════════════════════════════════════════╗
# ║  3.  CONVERGENCE PLOT (faceted by n_rounds × geometry)                        ║
# ╚═══════════════════════════════════════════════════════════════════════════════╝


def _get_style(row) -> dict:
    """Resolve visual style for a single aggregated row."""
    label = row["method_label"]
    if label in BASELINE_STYLES:
        return BASELINE_STYLES[label]
    return method_style(row["scorer"], row["approx_type"])


def plot_convergence_faceted(
    agg_df,
    x_label: str = "Slater determinants (post-split)",
    y_label: str = r"|$\Delta E$| (Ha)",
    suptitle: str = "",
    save_stem: Optional[str] = None,
    error_bar: str = "std",
    show_chem_accuracy: bool = True,
) -> Tuple[plt.Figure, np.ndarray]:
    """Render an n_rounds × geometry faceted convergence plot.

    Parameters
    ----------
    agg_df : DataFrame
        Output of ``aggregate_for_plot``.
    save_stem : str or None
        If provided, saves ``{save_stem}.pdf`` and ``{save_stem}.png``.

    Returns
    -------
    (fig, axes)
    """
    apply_style()

    agg_df = agg_df.dropna(subset=["x_mean", "y_mean"])
    agg_df = agg_df[agg_df["x_mean"] > 0]
    agg_df = agg_df[agg_df["y_mean"] > 0]

    geometries = sorted(agg_df["geometry_label"].unique())
    n_rounds_vals = sorted(
        agg_df.loc[agg_df["adaptive_n_rounds"].notna(), "adaptive_n_rounds"]
        .unique()
    )
    if not n_rounds_vals:
        raise ValueError("No adaptive_n_rounds values found in data.")

    n_cols = len(geometries)
    n_rows = len(n_rounds_vals)

    title_map = (
        agg_df[["geometry_label", "pretty_title"]]
        .drop_duplicates()
        .set_index("geometry_label")["pretty_title"]
        .to_dict()
    )

    df_baselines = agg_df[agg_df["is_baseline"]].copy()
    df_adaptive  = agg_df[~agg_df["is_baseline"]].copy()

    method_order = (
        sorted(df_baselines["method_label"].unique())
        + sorted(df_adaptive["method_label"].unique())
    )

    fig, axes = plt.subplots(
        n_rows, n_cols,
        figsize=(COL_WIDTH * n_cols, ROW_HEIGHT * n_rows),
        sharey=True,
        squeeze=False,
    )

    legend_entries = {}
    yerr_col = "y_sem" if error_bar == "sem" else "y_std"

    for row_idx, n_rounds in enumerate(n_rounds_vals):
        df_round = df_adaptive[df_adaptive["adaptive_n_rounds"] == n_rounds]
        df_panel_pool = pd.concat([df_round, df_baselines], ignore_index=True)

        for col_idx, geom in enumerate(geometries):
            ax = axes[row_idx, col_idx]
            df_geom = df_panel_pool[df_panel_pool["geometry_label"] == geom]

            if n_rows * n_cols > 1:
                idx = row_idx * n_cols + col_idx
                panel_label(ax, chr(ord("a") + idx))

            panel_has_data = False
            for meth in method_order:
                sub = df_geom[df_geom["method_label"] == meth].sort_values("x_mean")
                if sub.empty:
                    continue

                panel_has_data = True
                style = _get_style(sub.iloc[0])
                h = ax.errorbar(
                    sub["x_mean"],
                    sub["y_mean"],
                    yerr=sub[yerr_col].fillna(0),
                    marker=style["marker"],
                    linestyle=style["ls"],
                    color=style["color"],
                    capsize=3,
                    linewidth=1.2,
                    markersize=5,
                    markeredgecolor="k",
                    markeredgewidth=0.3,
                    alpha=0.85,
                    zorder=3 if not sub.iloc[0]["is_baseline"] else 2,
                )
                if meth not in legend_entries:
                    legend_entries[meth] = h

            if show_chem_accuracy:
                ax.axhline(
                    y=CHEM_ACCURACY_HA,
                    color=CB_VERMIL,
                    linestyle=":",
                    linewidth=0.9,
                    zorder=1,
                )

            if panel_has_data:
                ax.set_xscale("log")
                ax.set_yscale("log")
            else:
                ax.text(0.5, 0.5, "No data", transform=ax.transAxes,
                        ha="center", va="center", fontsize=9, color="grey")

            if row_idx == n_rows - 1:
                ax.set_xlabel(x_label)
            if col_idx == 0:
                rounds_tag = f"$n_{{\\mathrm{{rounds}}}}={int(n_rounds)}$\n"
                ax.set_ylabel(rounds_tag + y_label)
            if row_idx == 0:
                ax.set_title(title_map.get(geom, geom))

    handles = list(legend_entries.values())
    labels  = list(legend_entries.keys())

    if show_chem_accuracy:
        handles.append(chem_accuracy_handle())
        labels.append(f"Chem. accuracy ({CHEM_ACCURACY_HA} Ha)")

    fig.legend(
        handles, labels,
        loc="lower center",
        bbox_to_anchor=(0.5, -0.08),
        ncol=min(len(labels), 3),
        fontsize=9.6,
        frameon=False,
        handlelength=2.0,
        columnspacing=1.5,
    )

    if suptitle:
        fig.suptitle(suptitle, fontweight="bold")

    fig.tight_layout()

    if save_stem:
        stem = Path(save_stem)
        stem.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(stem.with_suffix(".pdf"), dpi=300, bbox_inches="tight")
        fig.savefig(stem.with_suffix(".png"), dpi=300, bbox_inches="tight")

    return fig, axes


# ╔═══════════════════════════════════════════════════════════════════════════════╗
# ║  4.  RANKING & ANALYSIS PLOTS                                                ║
# ╚═══════════════════════════════════════════════════════════════════════════════╝


def shorten_label(label: str) -> str:
    """Shorten an adaptive-method label for compact display."""
    return (label
            .replace("Adaptive ", "Adap. ")
            .replace(", expl=0.20, adapt=0.80", ""))


def get_method_style(method_label: str) -> Tuple[str, str, str]:
    """Return (color, marker, linestyle) for a method label."""
    if method_label in BASELINE_STYLES:
        s = BASELINE_STYLES[method_label]
        return s["color"], s["marker"], s["ls"]
    for (sc, ap), fam in ADAPTIVE_FAMILY_STYLES.items():
        if sc in method_label:
            return fam["color"], fam["marker"], "-"
    return CB_BLUE, "o", "-"


def rank_methods(df: pd.DataFrame, regime_name: str) -> pd.DataFrame:
    """Compute and print ranking table for a subset of df_combined.

    Parameters
    ----------
    df : DataFrame with 'method_label', 'abs_error', 'geometry_label' columns.
    regime_name : Human-readable label for the regime.

    Returns
    -------
    DataFrame with ranking columns.
    """
    ranking = (
        df.groupby("method_label")["abs_error"]
        .agg(
            arith_mean="mean",
            geom_mean=lambda x: gmean(x[x > 0]),
            median="median",
            std="std",
            count="count",
        )
        .sort_values("geom_mean")
        .reset_index()
    )
    ranking["rank_geom"]  = range(1, len(ranking) + 1)
    ranking["rank_arith"] = ranking["arith_mean"].rank().astype(int)

    print(f"\n{'=' * 88}")
    print(f"  {regime_name}  —  METHOD RANKING  (lower |ΔE| is better)")
    print(f"{'=' * 88}")
    print(
        ranking[["rank_geom", "rank_arith", "method_label",
                 "geom_mean", "arith_mean", "median", "std", "count"]]
        .to_string(index=False, float_format="{:.6f}".format)
    )

    breakdown = (
        df.groupby(["method_label", "geometry_label"])["abs_error"]
        .agg(geom_mean=lambda x: gmean(x[x > 0]))
        .reset_index()
    )
    wins = (
        breakdown
        .loc[breakdown.groupby("geometry_label")["geom_mean"].idxmin()]
        ["method_label"].value_counts().rename("wins")
    )
    print(f"\n  Condition wins (best geom_mean per geometry): "
          f"{wins.to_dict()}")

    return ranking


def plot_ranking_barh(
    rankings: Dict[bool, pd.DataFrame],
    save_stem: Optional[str] = None,
) -> Tuple[plt.Figure, np.ndarray]:
    """Side-by-side bar charts of geometric / arithmetic mean error by regime.

    Parameters
    ----------
    rankings : {split_spins_bool → ranking DataFrame} from rank_methods().
    save_stem : If provided, saves PDF and PNG.

    Returns
    -------
    (fig, axes)
    """
    apply_style()

    fig, axes = plt.subplots(2, 2, figsize=(8.0, 5.5), sharey="row")

    for row_idx, ss_val in enumerate(sorted(rankings.keys())):
        rk = rankings[ss_val]
        regime = "Split Spins" if ss_val else "No Split Spins"

        # --- Geometric mean (left) ---
        rk_g = rk.sort_values("geom_mean")
        short_g = [shorten_label(m) for m in rk_g["method_label"]]
        y_pos = np.arange(len(rk_g))

        ax = axes[row_idx, 0]
        ax.barh(y_pos, rk_g["geom_mean"].values,
                color=[CB_BLUE if "Adap" in s else "grey" for s in short_g],
                edgecolor="k", linewidth=0.4, alpha=0.85)
        ax.set_yticks(y_pos)
        ax.set_yticklabels(short_g, fontsize=7.5)
        ax.set_xscale("log")
        ax.invert_yaxis()
        for i, (v, r) in enumerate(zip(rk_g["geom_mean"], rk_g["rank_geom"])):
            ax.text(v * 1.15, i, f"#{r}", va="center", fontsize=7)
        if row_idx == 0:
            ax.set_title("Geometric Mean", fontweight="bold")
        ax.set_ylabel(regime, fontweight="bold")
        if row_idx == 1:
            ax.set_xlabel(r"|$\Delta E$| (Ha)")

        # --- Arithmetic mean (right) ---
        rk_a = rk.sort_values("arith_mean")
        short_a = [shorten_label(m) for m in rk_a["method_label"]]

        ax = axes[row_idx, 1]
        ax.barh(y_pos, rk_a["arith_mean"].values,
                color=[CB_ORANGE if "Adap" in s else "grey" for s in short_a],
                edgecolor="k", linewidth=0.4, alpha=0.85)
        ax.set_yticks(y_pos)
        ax.set_yticklabels(short_a, fontsize=7.5)
        ax.set_xscale("log")
        ax.invert_yaxis()
        for i, (v, r) in enumerate(zip(rk_a["arith_mean"], rk_a["rank_arith"])):
            ax.text(v * 1.15, i, f"#{r}", va="center", fontsize=7)
        if row_idx == 0:
            ax.set_title("Arithmetic Mean", fontweight="bold")
        if row_idx == 1:
            ax.set_xlabel(r"|$\Delta E$| (Ha)")

    fig.suptitle("Method Ranking by split_spins Regime", fontweight="bold", y=1.01)
    fig.tight_layout()

    if save_stem:
        stem = Path(save_stem)
        stem.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(stem.with_suffix(".pdf"), dpi=300, bbox_inches="tight")
        fig.savefig(stem.with_suffix(".png"), dpi=300, bbox_inches="tight")

    return fig, axes


def aggregate_error_by_shots(df_combined: pd.DataFrame) -> pd.DataFrame:
    """Aggregate |ΔE| by (method, shots, split_spins) for convergence plots.

    Returns
    -------
    DataFrame with arith_mean, geom_mean, median, std, count, sem columns.
    """
    agg = (
        df_combined
        .groupby(["method_label", "shots", "split_spins"])["abs_error"]
        .agg(
            arith_mean="mean",
            geom_mean=lambda x: gmean(x[x > 0]),
            median="median",
            std="std",
            count="count",
        )
        .reset_index()
    )
    agg["sem"] = agg["std"] / np.sqrt(agg["count"])
    return agg


def plot_error_vs_shots_convergence(
    agg_shots: pd.DataFrame,
    save_stem: Optional[str] = None,
) -> Tuple[plt.Figure, np.ndarray]:
    """2×2 convergence curves: (No-SS / SS) × (Geom / Arith mean).

    Parameters
    ----------
    agg_shots : Output of ``aggregate_error_by_shots``.
    save_stem : If provided, saves PDF and PNG.

    Returns
    -------
    (fig, axes)
    """
    apply_style()

    fig, axes = plt.subplots(2, 2, figsize=(8.0, 6.0), sharex=True)

    panel_labels_list = ["a", "b", "c", "d"]
    for i, ax in enumerate(axes.flat):
        ax.text(-0.1, 1.05, panel_labels_list[i], transform=ax.transAxes,
                fontsize=12, fontweight="bold", va="top", ha="right")

    legend_entries = {}
    for row_idx, ss_val in enumerate([False, True]):
        regime = "Split Spins" if ss_val else "No Split Spins"
        df_ss = agg_shots[agg_shots["split_spins"] == ss_val]

        methods_sorted = sorted(df_ss["method_label"].unique(),
                                key=lambda m: (m not in BASELINE_STYLES, m))

        for col_idx, (y_col, title) in enumerate([
            ("geom_mean",  "Geometric Mean"),
            ("arith_mean", "Arithmetic Mean"),
        ]):
            ax = axes[row_idx, col_idx]
            panel_legend = {}

            for meth in methods_sorted:
                sub = df_ss[df_ss["method_label"] == meth].sort_values("shots")
                if sub.empty:
                    continue

                color, marker, ls = get_method_style(meth)
                h = ax.errorbar(
                    sub["shots"], sub[y_col],
                    yerr=sub["sem"].fillna(0) if y_col == "arith_mean" else None,
                    marker=marker, linestyle=ls, color=color,
                    capsize=3, linewidth=1.3, markersize=5,
                    markeredgecolor="k", markeredgewidth=0.3,
                    alpha=0.85, zorder=3 if "Adaptive" in meth else 2,
                )
                panel_legend[shorten_label(meth)] = h

            ax.axhline(y=CHEM_ACCURACY_HA, color=CB_VERMIL, ls=":", lw=0.9, zorder=1)

            ax.set_xscale("log")
            ax.set_yscale("log")

            if row_idx == 0:
                ax.set_title(title, fontweight="bold")
            if row_idx == 1:
                ax.set_xlabel("Number of shots")
            if col_idx == 0:
                ax.set_ylabel(f"{regime}\n" + r"|$\Delta E$| (Ha)", fontweight="bold")

        # Collect legend from last row iteration
        legend_entries = panel_legend

    handles = list(legend_entries.values())
    labels  = list(legend_entries.keys())
    handles.append(chem_accuracy_handle())
    labels.append(f"Chem. accuracy ({CHEM_ACCURACY_HA} Ha)")

    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, -0.06),
               ncol=min(len(labels), 3), fontsize=9.0, frameon=False,
               handlelength=2.0, columnspacing=1.2)

    fig.suptitle("", fontweight="bold", y=1.01)
    fig.tight_layout()

    if save_stem:
        stem = Path(save_stem)
        stem.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(stem.with_suffix(".pdf"), dpi=300, bbox_inches="tight")
        fig.savefig(stem.with_suffix(".png"), dpi=300, bbox_inches="tight")

    return fig, axes


def print_per_shot_rankings(agg_shots: pd.DataFrame) -> None:
    """Print per-shot-budget ranking tables for each split_spins regime."""
    for ss_val in [False, True]:
        regime = "SPLIT SPINS" if ss_val else "NO SPLIT SPINS"
        df_ss = agg_shots[agg_shots["split_spins"] == ss_val].copy()

        print(f"\n{'=' * 95}")
        print(f"  {regime}  —  RANKING PER SHOT BUDGET  (by geometric mean)")
        print(f"{'=' * 95}")

        for shots_val in sorted(df_ss["shots"].unique()):
            sub = (df_ss[df_ss["shots"] == shots_val]
                   .sort_values("geom_mean")
                   .reset_index(drop=True))
            sub["rank"] = range(1, len(sub) + 1)
            print(f"\n  shots = {shots_val:>10,}")
            for _, r in sub.iterrows():
                print(f"    #{int(r['rank'])}  geom={r['geom_mean']:.6f}  "
                      f"arith={r['arith_mean']:.6f}  {shorten_label(r['method_label'])}")


def plot_rank_heatmap(
    agg_shots: pd.DataFrame,
    save_stem: Optional[str] = None,
) -> Tuple[plt.Figure, np.ndarray]:
    """Rank-at-each-shot heatmap comparing No-SS vs SS regimes.

    Parameters
    ----------
    agg_shots : Output of ``aggregate_error_by_shots``.
    save_stem : If provided, saves PDF and PNG.

    Returns
    -------
    (fig, axes)
    """
    apply_style()

    fig, axes = plt.subplots(1, 2, figsize=(8.5, 3.0))

    for ax_idx, ss_val in enumerate([False, True]):
        regime = "Split Spins" if ss_val else "No Split Spins"
        df_ss = agg_shots[agg_shots["split_spins"] == ss_val].copy()

        shot_vals = sorted(df_ss["shots"].unique())
        rank_rows = []
        for shots_val in shot_vals:
            sub = df_ss[df_ss["shots"] == shots_val].sort_values("geom_mean")
            sub["rank"] = range(1, len(sub) + 1)
            for _, r in sub.iterrows():
                rank_rows.append({
                    "method": shorten_label(r["method_label"]),
                    "shots": shots_val,
                    "rank": r["rank"],
                })
        rank_df = pd.DataFrame(rank_rows)
        rank_pivot = rank_df.pivot(index="method", columns="shots", values="rank")

        rank_pivot = rank_pivot.loc[rank_pivot.mean(axis=1).sort_values().index]

        ax = axes[ax_idx]
        n_methods = len(rank_pivot)
        n_shots = len(shot_vals)

        im = ax.imshow(rank_pivot.values, cmap="RdYlGn_r", aspect="auto",
                       vmin=1, vmax=n_methods)

        ax.set_xticks(range(n_shots))
        ax.set_xticklabels([f"{s // 1000}k" if s < 1_000_000 else f"{s // 1_000_000}M"
                            for s in shot_vals], fontsize=7.5, rotation=45)
        ax.set_yticks(range(n_methods))
        ax.set_yticklabels(rank_pivot.index, fontsize=7.5)
        ax.set_xlabel("Shots")
        ax.set_title(regime, fontweight="bold")

        for i in range(n_methods):
            for j in range(n_shots):
                ax.text(j, i, f"{int(rank_pivot.values[i, j])}",
                        ha="center", va="center", fontsize=9, fontweight="bold",
                        color="white" if rank_pivot.values[i, j] >= n_methods - 0.5 else "black")

    fig.suptitle("", fontweight="bold", y=1.04)
    fig.tight_layout()

    if save_stem:
        stem = Path(save_stem)
        stem.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(stem.with_suffix(".pdf"), dpi=300, bbox_inches="tight")
        fig.savefig(stem.with_suffix(".png"), dpi=300, bbox_inches="tight")

    return fig, axes
