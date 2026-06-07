"""
plot_n2.py
──────────
Plotting, ranking, and analysis helpers for N₂ stretch-distance benchmark
notebooks (benchmarks_0-9.ipynb, benchmarks_2-8.ipynb).

Used by both notebooks so that each contains only configuration, data loading,
and narrative — not plotting or analysis implementation.

Public API
──────────
Style constants:
    CSF_METHOD_STYLES, UCJ_REP_STYLES, CHEMICAL_ACCURACY, HILBERT_DIM

Adaptive combo style builder (benchmarks_0-9):
    build_adaptive_combo_styles(df)   → (styles, hp_cols)

Panel-level drawing primitives (internal, called by composers):
    _draw_panel(...)
    _draw_dim_vs_shots_panel(...)

Figure composers:
    plot_single_geometry(...)         → list[(fig, axes)]  one per ss shown
    plot_benchmark_grid(...)          → (fig, axes)
    plot_dim_vs_shots_grid(...)       → (fig, axes)
    plot_three_panel_comparison(...)  → (fig, axes)

Ranking & heatmaps (benchmarks_2-8):
    build_ranking_table(df, split_spins_val)
    plot_heatmap(pivot, title, ax)
    plot_heatmap_safe(pivot, title, ax)
    bin_dims_coarse(dim_series, n_bins)

Quantitative table functions (benchmarks_0-9, parameterised — no globals):
    geom_labels(all_geometries)
    gather_stats(qsense_df, ucj_df, fci_energies, all_geometries, split_spins)
    make_shots_to_accuracy_table(stats, all_geometries, geom_labels_dict, threshold)
    make_energy_table(stats, all_geometries, geom_labels_dict, selected_shots)
    make_dim_table(stats, all_geometries, geom_labels_dict, selected_shots, full_hilbert_size)
    make_dim_growth_rate_table(stats, all_geometries, geom_labels_dict)

Display helpers:
    TBL_CSS, TBL_LABELS, TBL_ORDER
    energy_cell_css(val)
"""

from __future__ import annotations

import os
import re
import sys
from math import comb as _comb
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.lines import Line2D
from scipy.stats import gmean
from scipy.stats import linregress as _linreg

# Ensure workspace root is importable so experiments.* works when loaded from notebooks/
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

from plot_style import (
    apply_style,
    CB_BLUE, CB_ORANGE, CB_GREEN, CB_VERMIL, CB_PURPLE, CB_SKY, CB_YELLOW,
    panel_label,
    CHEM_ACCURACY_HA,
)

try:
    from experiments.analyze_param_sweep_results import (
        extract_stretch_from_filename as _extract_stretch,
    )
except ImportError:
    def _extract_stretch(filename: str) -> Optional[float]:  # type: ignore[misc]
        """Fallback regex: extract stretch distance from filenames like N2_1.20_…"""
        m = re.search(r'_(\d+\.\d+)_', os.path.basename(str(filename)))
        return float(m.group(1)) if m else None


# ╔═══════════════════════════════════════════════════════════════════════════════╗
# ║  1.  CONSTANTS                                                              ║
# ╚═══════════════════════════════════════════════════════════════════════════════╝

CHEMICAL_ACCURACY: float = CHEM_ACCURACY_HA       # 1 kcal/mol in Ha
HILBERT_DIM:       int   = _comb(10, 5) ** 2      # C(10,5)² = 63 504

# ── CSF method style maps ─────────────────────────────────────────────────────
# Contains keys for BOTH notebooks:
#   • benchmarks_0-9  uses  en_n_adaptive_smallest / en_n_adaptive_larger  (relabelled)
#   • benchmarks_2-8  uses  en  directly (not relabelled by n_rounds)
CSF_METHOD_STYLES: dict = {
    # Adaptive – benchmarks_0-9 relabelled keys
    "en_n_adaptive_smallest": {"color": "#006837",  "marker": "o", "ls": "-",  "label": "Adaptive [en] (n_ada smallest)"},
    "en_n_adaptive_larger":   {"color": CB_PURPLE,  "marker": "o", "ls": "--", "label": "Adaptive [en] (n_ada larger)"},
    # Adaptive – benchmarks_2-8 unrenamed key
    "en":                     {"color": CB_GREEN,   "marker": "o", "ls": "-",  "label": "Adaptive [en]"},
    "diagonal":               {"color": CB_ORANGE,  "marker": "^", "ls": "-",  "label": "Adaptive [diagonal]"},
    "string_novelty":         {"color": CB_VERMIL,  "marker": "v", "ls": "-",  "label": "Adaptive [string_novelty]"},
    # Clairvoyant
    "clairvoyant":            {"color": CB_PURPLE,  "marker": "*", "ls": "-",  "label": "Clairvoyant"},
    # Uniform (oblivious)
    "uniform_sen6":           {"color": CB_SKY,     "marker": "D", "ls": "-.", "label": "Uniform (sen ≤ 6)"},
    "uniform_sen4":           {"color": CB_YELLOW,  "marker": "D", "ls": "-.", "label": "Uniform (sen ≤ 4)"},
    "uniform_sen0":           {"color": "#888888",  "marker": "p", "ls": "-.", "label": "Uniform (sen = 0)"},
}

# Keys that use per-hyperparameter-combo plotting when adaptive_combo_styles are built
_ADAPTIVE_KEYS: frozenset = frozenset(
    {"en_n_adaptive_smallest", "en_n_adaptive_larger", "diagonal", "string_novelty"}
)

UCJ_REP_STYLES: dict = {
    1: {"color": "#6BAED6", "marker": "s", "ls": "--", "label": "UCJ (reps=1)"},
    2: {"color": "#2171B5", "marker": "D", "ls": "--", "label": "UCJ (reps=2)"},
    3: {"color": CB_BLUE,   "marker": "o", "ls": "--", "label": "UCJ (reps=3)"},
}


# ╔═══════════════════════════════════════════════════════════════════════════════╗
# ║  2.  RANKING & HEATMAPS  (mainly benchmarks_2-8)                            ║
# ╚═══════════════════════════════════════════════════════════════════════════════╝

# Canonical display order for heatmap/ranking rows
_METHOD_ORDER: List[str] = [
    "Clairvoyant",
    "Adaptive [en]",
    "Adaptive [diagonal]",
    "Adaptive [string_novelty]",
    "Uniform (sen ≤ 6)",
    "UCJ (reps=3)",
    "UCJ (reps=2)",
    "UCJ (reps=1)",
]


def _ordered_methods(methods: list) -> list:
    """Sort *methods* by canonical display order; unknowns sorted at end."""
    known   = [m for m in _METHOD_ORDER if m in methods]
    unknown = sorted(set(methods) - set(_METHOD_ORDER))
    return known + unknown


def build_ranking_table(
    df: pd.DataFrame,
    split_spins_val: bool,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Rank methods by mean absolute energy error over all geometries and shots.

    Parameters
    ----------
    df : unified long-form error table with columns
         method, split_spins, shots, abs_error.
    split_spins_val : which split_spins group to rank.

    Returns
    -------
    (agg, overall)
    - agg     : per-method × shots aggregation (arith_mean, geom_mean).
    - overall : per-method summary sorted by arithmetic rank.
    """
    sub = df[(df["split_spins"] == split_spins_val) & (df["abs_error"] > 0)].copy()
    agg = (
        sub.groupby(["method", "shots"])["abs_error"]
        .agg(arith_mean="mean", geom_mean=lambda x: gmean(x))
        .reset_index()
    )
    overall = (
        agg.groupby("method")
        .agg(
            arith_mean_overall=("arith_mean", "mean"),
            geom_mean_overall=("geom_mean",  "mean"),
        )
        .reset_index()
    )
    overall["rank_arith"] = overall["arith_mean_overall"].rank()
    overall["rank_geom"]  = overall["geom_mean_overall"].rank()
    return agg, overall.sort_values("rank_arith")


def plot_heatmap(
    pivot: pd.DataFrame,
    title: str,
    ax: plt.Axes,
    cbar_label: str = "|ΔE| (Ha)",
    vmin: Optional[float] = None,
    vmax: Optional[float] = None,
) -> object:
    """Draw a log-colour heatmap from a pivot table (methods × x-values)."""
    data = pivot.values.astype(float)
    norm = mcolors.LogNorm(
        vmin=max(data[data > 0].min(), 1e-8) if vmin is None else vmin,
        vmax=data.max() if vmax is None else vmax,
    )
    im = ax.imshow(data, aspect="auto", cmap="YlOrRd", norm=norm)
    ax.set_xticks(range(data.shape[1]))
    ax.set_xticklabels(
        [f"{int(c):,}" if isinstance(c, (int, float, np.integer, np.floating))
         else str(c) for c in pivot.columns],
        rotation=45, ha="right",
    )
    ax.set_yticks(range(data.shape[0]))
    ax.set_yticklabels(pivot.index)
    ax.set_title(title, fontsize=10)

    for i in range(data.shape[0]):
        for j in range(data.shape[1]):
            val = data[i, j]
            txt = f"{val:.4f}" if val >= 0.001 else f"{val:.1e}"
            clr = "white" if val > norm.vmax * 0.3 else "black"
            ax.text(j, i, txt, ha="center", va="center", fontsize=7, color=clr)

    cbar = ax.figure.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label(cbar_label, fontsize=8)
    return im


def plot_heatmap_safe(
    pivot: pd.DataFrame,
    title: str,
    ax: plt.Axes,
    cbar_label: str = "|ΔE| (Ha)",
) -> Optional[object]:
    """Like ``plot_heatmap`` but handles NaN-heavy pivots gracefully."""
    data  = pivot.values.astype(float)
    valid = data[np.isfinite(data) & (data > 0)]
    if valid.size == 0:
        ax.set_title(title + " (no data)", fontsize=10)
        ax.set_visible(False)
        return None

    norm        = mcolors.LogNorm(vmin=max(valid.min(), 1e-8), vmax=valid.max())
    data_masked = np.ma.masked_invalid(data)
    im          = ax.imshow(data_masked, aspect="auto", cmap="YlOrRd", norm=norm)
    ax.set_xticks(range(data.shape[1]))
    ax.set_xticklabels([str(c) for c in pivot.columns], rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(data.shape[0]))
    ax.set_yticklabels(pivot.index)
    ax.set_title(title, fontsize=10)

    for i in range(data.shape[0]):
        for j in range(data.shape[1]):
            val = data[i, j]
            if not np.isfinite(val) or val <= 0:
                txt, clr = "—", "grey"
            else:
                txt = f"{val:.4f}" if val >= 0.001 else f"{val:.1e}"
                clr = "white" if norm(val) > 0.55 else "black"
            ax.text(j, i, txt, ha="center", va="center", fontsize=7, color=clr)

    cbar = ax.figure.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label(cbar_label, fontsize=8)
    return im


def bin_dims_coarse(
    dim_series: pd.Series,
    n_bins: int = 5,
) -> Tuple[pd.Series, List[str]]:
    """Create coarse log-spaced bins for heatmap x-axis."""
    valid = dim_series.dropna()
    if valid.empty:
        return dim_series, []
    lo, hi = max(valid.min(), 1), valid.max()
    edges  = np.geomspace(lo * 0.9, hi * 1.1, n_bins + 1)
    labels = [f"{int(edges[i])}–{int(edges[i+1])}" for i in range(n_bins)]
    return pd.cut(dim_series, bins=edges, labels=labels, include_lowest=True), labels


# ╔═══════════════════════════════════════════════════════════════════════════════╗
# ║  3.  ADAPTIVE COMBO STYLES  (benchmarks_0-9)                                ║
# ╚═══════════════════════════════════════════════════════════════════════════════╝

def build_adaptive_combo_styles(
    df: pd.DataFrame,
) -> Tuple[dict, List[str]]:
    """Build per-hyperparameter-combo visual styles for adaptive methods.

    Each (scorer × n_rounds) group gets its own sequential colour ramp so
    different round counts are visually distinct within the same scorer.

    Parameters
    ----------
    df : qsense_df — must contain ``adaptive_sampling`` bool column.

    Returns
    -------
    (styles, hp_cols)
    - styles  : tuple_key → {color, marker, ls, label}
    - hp_cols : ordered list of column names making up the tuple key
    """
    _SCORER_CMAPS = {
        "en_n_adaptive_smallest": ["Greens",  "YlGn",   "BuGn",   "Greys"],
        "en_n_adaptive_larger":   ["Purples", "BuPu",   "RdPu",   "PuRd"],
        "diagonal":               ["Oranges", "YlOrBr", "OrRd",   "Wistia"],
        "string_novelty":         ["Reds",    "RdPu",   "YlOrRd", "hot_r"],
    }
    _DEFAULT_CMAPS = ["Blues", "BuPu", "GnBu", "PuBu"]

    hp_cols = [c for c in [
        "adaptive_sampling_scorer", "exploration", "adaptation",
        "adaptive_n_rounds", "num_adaptive",
    ] if c in df.columns]

    adaptive_df = df[df["adaptive_sampling"].astype(bool)].copy()
    combos = (
        adaptive_df[hp_cols]
        .drop_duplicates()
        .sort_values(hp_cols)
        .reset_index(drop=True)
    )

    styles: dict = {}
    for scorer, scorer_combos in combos.groupby("adaptive_sampling_scorer"):
        cmap_pool  = _SCORER_CMAPS.get(scorer, _DEFAULT_CMAPS)
        base       = CSF_METHOD_STYLES.get(scorer, {"marker": "o", "ls": "-", "label": scorer})
        rounds_vals = (
            sorted(scorer_combos["adaptive_n_rounds"].dropna().unique())
            if "adaptive_n_rounds" in scorer_combos.columns
            else [None]
        )

        for ri, rounds_val in enumerate(rounds_vals):
            cmap  = plt.colormaps[cmap_pool[ri % len(cmap_pool)]]
            group = (
                scorer_combos[scorer_combos["adaptive_n_rounds"] == rounds_val]
                if (rounds_val is not None and "adaptive_n_rounds" in scorer_combos.columns)
                else scorer_combos
            )
            shades = np.linspace(0.4, 0.85, max(len(group), 1))
            for i, (_, row) in enumerate(group.iterrows()):
                key   = tuple(row[c] for c in hp_cols)
                parts = [base["label"]]
                for col, fmt in [
                    ("adaptive_n_rounds", "rounds={:g}"),
                    ("exploration",       "exp={:.2f}"),
                    ("adaptation",        "ada={:.2f}"),
                    ("num_adaptive",      "n_ada={:g}"),
                ]:
                    if col in row.index and pd.notna(row[col]):
                        parts.append(fmt.format(row[col]))
                styles[key] = {
                    "color":  cmap(shades[i]),
                    "marker": base["marker"],
                    "ls":     base["ls"],
                    "label":  " | ".join(parts),
                }
    return styles, hp_cols


# ╔═══════════════════════════════════════════════════════════════════════════════╗
# ║  4.  PANEL-LEVEL DRAWING PRIMITIVES                                         ║
# ╚═══════════════════════════════════════════════════════════════════════════════╝

def _draw_panel(
    ax: plt.Axes,
    qsense_df: pd.DataFrame,
    ucj_df: Optional[pd.DataFrame],
    df_hci: Optional[pd.DataFrame],
    geom_full_path: str,
    ref_energy: float,
    stretch: Optional[float],
    x_mode: str,                    # "shots" | "dim"
    split_spins_value: bool,
    methods_to_plot: List[str],
    ucj_reps: List[int],
    hci_eps: Optional[float],
    legend_entries: dict,
    hilbert_space_size: Optional[int] = None,
    adaptive_combo_styles: Optional[dict] = None,
    adaptive_hp_cols: Optional[List[str]] = None,
) -> None:
    """Draw one energy-error panel (geometry × x_mode × split_spins)."""
    sd_col   = ("Total SDs (post-split-spins)" if split_spins_value
                else "Total SDs (pre-split-spins)")
    basename = os.path.basename(geom_full_path)

    csf_geom = qsense_df[
        (qsense_df["input_molecule"] == geom_full_path)
        & (qsense_df["split_spins"]  == split_spins_value)
    ]
    _non_adaptive = [m for m in methods_to_plot if m not in _ADAPTIVE_KEYS]
    _adaptive     = [m for m in methods_to_plot if m in _ADAPTIVE_KEYS]

    def _plot_csf_agg(method_df, sty, label_prefix):
        agg = (
            method_df.groupby("shots")
            .agg({sd_col: "mean",
                  "calculated_ground_state_energy": ["mean", "std", "count"]})
            .reset_index()
        )
        x_vals = agg["shots"] if x_mode == "shots" else agg[sd_col]
        e_mean = agg[("calculated_ground_state_energy", "mean")]
        e_std  = agg[("calculated_ground_state_energy", "std")]
        n_reps = int(agg[("calculated_ground_state_energy", "count")].min())
        lbl = f"{label_prefix} (n={n_reps})"
        h = ax.errorbar(
            x_vals, abs(e_mean - ref_energy), yerr=e_std,
            fmt=f"{sty['marker']}{sty['ls']}",
            markersize=4, linewidth=1.2, capsize=3,
            color=sty["color"], alpha=0.85, label=lbl,
        )
        legend_entries.setdefault(lbl, h)

    # ── Non-adaptive: one curve per scorer label ───────────────────────────
    for method_key in _non_adaptive:
        sty = CSF_METHOD_STYLES[method_key]
        method_df = csf_geom[csf_geom["adaptive_sampling_scorer"] == method_key]
        if not method_df.empty:
            _plot_csf_agg(method_df, sty, sty["label"])

    # ── Adaptive: per-hyperparameter-combo curves (or fallback aggregate) ──
    if adaptive_combo_styles and adaptive_hp_cols and _adaptive:
        for combo_key, sty in adaptive_combo_styles.items():
            combo_dict = dict(zip(adaptive_hp_cols, combo_key))
            if combo_dict.get("adaptive_sampling_scorer") not in _adaptive:
                continue
            mask = pd.Series(True, index=csf_geom.index)
            for col, val in combo_dict.items():
                if col not in csf_geom.columns:
                    continue
                mask &= (csf_geom[col].isna() if pd.isna(val) else (csf_geom[col] == val))
            method_df = csf_geom[mask]
            if not method_df.empty:
                _plot_csf_agg(method_df, sty, sty["label"])
    elif _adaptive:
        for method_key in _adaptive:
            sty = CSF_METHOD_STYLES[method_key]
            method_df = csf_geom[csf_geom["adaptive_sampling_scorer"] == method_key]
            if not method_df.empty:
                _plot_csf_agg(method_df, sty, sty["label"])

    # ── UCJ ───────────────────────────────────────────────────────────────
    if ucj_df is not None:
        ucj_geom = ucj_df[
            (ucj_df["molecule"]       == basename)
            & (ucj_df["split_spins"] == split_spins_value)
        ].copy()
        if not ucj_geom.empty:
            if "SDs_final" in ucj_geom.columns and "SDs final" not in ucj_geom.columns:
                ucj_geom = ucj_geom.rename(columns={"SDs_final": "SDs final"})
            for c in ["E", "SDs final", "shots", "reps"]:
                if c in ucj_geom.columns:
                    ucj_geom[c] = pd.to_numeric(ucj_geom[c], errors="coerce")
            ucj_agg = (
                ucj_geom.groupby(["shots", "reps"])
                .agg({"E": ["mean", "std", "count"], "SDs final": "mean"})
                .reset_index()
            )
            for reps_val in sorted(ucj_reps):
                if reps_val not in UCJ_REP_STYLES:
                    continue
                sty     = UCJ_REP_STYLES[reps_val]
                rep_sub = ucj_agg[ucj_agg["reps"] == reps_val]
                if rep_sub.empty:
                    continue
                x_vals = (rep_sub["shots"] if x_mode == "shots"
                          else rep_sub[("SDs final", "mean")])
                e_mean = rep_sub[("E", "mean")]
                e_std  = rep_sub[("E", "std")]
                n_reps = int(rep_sub[("E", "count")].min())
                lbl = f"{sty['label']} (n={n_reps})"
                h = ax.errorbar(
                    x_vals, abs(e_mean - ref_energy), yerr=e_std,
                    fmt=f"{sty['marker']}{sty['ls']}",
                    markersize=4, linewidth=1.2, capsize=3,
                    color=sty["color"], alpha=0.85, label=lbl,
                )
                legend_entries.setdefault(lbl, h)

    # ── HCI reference (dim mode only) ─────────────────────────────────────
    if df_hci is not None and x_mode == "dim" and stretch is not None:
        hci_geom = df_hci[df_hci["stretch_distance"] == stretch]
        if not hci_geom.empty:
            lbl = f"HCI (ε={hci_eps:.0e})" if hci_eps is not None else "HCI"
            (h,) = ax.plot(
                hci_geom["num_sds"], abs(hci_geom["energy"] - ref_energy),
                marker="D", linestyle=":", markersize=4, linewidth=1.2,
                alpha=0.85, color="black", label=lbl,
            )
            legend_entries.setdefault(lbl, h)

    # ── Full Hilbert space vertical line (dim mode only) ──────────────────
    if x_mode == "dim" and hilbert_space_size is not None:
        ax.axvline(x=hilbert_space_size, color=CB_VERMIL, linestyle=":", linewidth=1.0, zorder=2)
        legend_entries.setdefault(
            "Full Hilbert space",
            Line2D([], [], color=CB_VERMIL, linestyle=":", linewidth=1.0,
                   label="Full Hilbert space"),
        )

    # ── Chemical accuracy ─────────────────────────────────────────────────
    ax.axhline(y=CHEMICAL_ACCURACY, color="grey", linestyle="--", linewidth=0.6, zorder=1)
    legend_entries.setdefault(
        "Chem. accuracy",
        Line2D([], [], color="grey", linestyle="--", linewidth=0.6,
               label="Chem. accuracy"),
    )
    ax.set_xscale("log")
    ax.set_yscale("log")


def _draw_dim_vs_shots_panel(
    ax: plt.Axes,
    qsense_df: pd.DataFrame,
    ucj_df: Optional[pd.DataFrame],
    geom_full_path: str,
    split_spins_value: bool,
    methods_to_plot: List[str],
    ucj_reps: List[int],
    legend_entries: dict,
    hilbert_space_size: Optional[int] = None,
    adaptive_combo_styles: Optional[dict] = None,
    adaptive_hp_cols: Optional[List[str]] = None,
) -> None:
    """Draw one subspace-dimension vs shots panel."""
    sd_col   = ("Total SDs (post-split-spins)" if split_spins_value
                else "Total SDs (pre-split-spins)")
    basename = os.path.basename(geom_full_path)

    csf_geom = qsense_df[
        (qsense_df["input_molecule"] == geom_full_path)
        & (qsense_df["split_spins"]  == split_spins_value)
    ]
    _non_adaptive = [m for m in methods_to_plot if m not in _ADAPTIVE_KEYS]
    _adaptive     = [m for m in methods_to_plot if m in _ADAPTIVE_KEYS]

    def _plot_dim(method_df, sty, label_prefix):
        agg = (
            method_df.groupby("shots")
            .agg({sd_col: ["mean", "std", "count"]})
            .reset_index()
        )
        n_reps = int(agg[(sd_col, "count")].min())
        lbl = f"{label_prefix} (n={n_reps})"
        h = ax.errorbar(
            agg["shots"], agg[(sd_col, "mean")], yerr=agg[(sd_col, "std")],
            fmt=f"{sty['marker']}{sty['ls']}",
            markersize=4, linewidth=1.2, capsize=3,
            color=sty["color"], alpha=0.85, label=lbl,
        )
        legend_entries.setdefault(lbl, h)

    for method_key in _non_adaptive:
        sty = CSF_METHOD_STYLES[method_key]
        method_df = csf_geom[csf_geom["adaptive_sampling_scorer"] == method_key]
        if not method_df.empty:
            _plot_dim(method_df, sty, sty["label"])

    if adaptive_combo_styles and adaptive_hp_cols and _adaptive:
        for combo_key, sty in adaptive_combo_styles.items():
            combo_dict = dict(zip(adaptive_hp_cols, combo_key))
            if combo_dict.get("adaptive_sampling_scorer") not in _adaptive:
                continue
            mask = pd.Series(True, index=csf_geom.index)
            for col, val in combo_dict.items():
                if col not in csf_geom.columns:
                    continue
                mask &= (csf_geom[col].isna() if pd.isna(val) else (csf_geom[col] == val))
            method_df = csf_geom[mask]
            if not method_df.empty:
                _plot_dim(method_df, sty, sty["label"])
    elif _adaptive:
        for method_key in _adaptive:
            sty = CSF_METHOD_STYLES[method_key]
            method_df = csf_geom[csf_geom["adaptive_sampling_scorer"] == method_key]
            if not method_df.empty:
                _plot_dim(method_df, sty, sty["label"])

    # ── UCJ ───────────────────────────────────────────────────────────────
    if ucj_df is not None:
        ucj_geom = ucj_df[
            (ucj_df["molecule"]       == basename)
            & (ucj_df["split_spins"] == split_spins_value)
        ].copy()
        if not ucj_geom.empty:
            if "SDs_final" in ucj_geom.columns and "SDs final" not in ucj_geom.columns:
                ucj_geom = ucj_geom.rename(columns={"SDs_final": "SDs final"})
            for c in ["SDs final", "shots", "reps"]:
                if c in ucj_geom.columns:
                    ucj_geom[c] = pd.to_numeric(ucj_geom[c], errors="coerce")
            ucj_agg = (
                ucj_geom.groupby(["shots", "reps"])
                .agg({"SDs final": ["mean", "std", "count"]})
                .reset_index()
            )
            for reps_val in sorted(ucj_reps):
                if reps_val not in UCJ_REP_STYLES:
                    continue
                sty     = UCJ_REP_STYLES[reps_val]
                rep_sub = ucj_agg[ucj_agg["reps"] == reps_val]
                if rep_sub.empty:
                    continue
                n_reps = int(rep_sub[("SDs final", "count")].min())
                lbl = f"{sty['label']} (n={n_reps})"
                h = ax.errorbar(
                    rep_sub["shots"],
                    rep_sub[("SDs final", "mean")],
                    yerr=rep_sub[("SDs final", "std")],
                    fmt=f"{sty['marker']}{sty['ls']}",
                    markersize=4, linewidth=1.2, capsize=3,
                    color=sty["color"], alpha=0.85, label=lbl,
                )
                legend_entries.setdefault(lbl, h)

    # ── Full Hilbert space horizontal reference line ───────────────────────
    if hilbert_space_size is not None:
        ax.axhline(y=hilbert_space_size, color=CB_VERMIL, linestyle=":", linewidth=1.0, zorder=2)
        legend_entries.setdefault(
            "Full Hilbert space",
            Line2D([], [], color=CB_VERMIL, linestyle=":", linewidth=1.0,
                   label="Full Hilbert space"),
        )
    ax.set_xscale("log")
    ax.set_yscale("log")


# ╔═══════════════════════════════════════════════════════════════════════════════╗
# ║  5.  FIGURE COMPOSERS                                                       ║
# ╚═══════════════════════════════════════════════════════════════════════════════╝

def plot_single_geometry(
    qsense_df: pd.DataFrame,
    ucj_df: pd.DataFrame,
    df_hci: Optional[pd.DataFrame],
    fci_energies: Dict[str, float],
    geometry: str,
    hci_eps: Optional[float] = None,
    ucj_reps: Optional[List[int]] = None,
    csf_methods: Optional[List[str]] = None,
    show_split_spins: bool = True,
    save_dir: Optional[str] = None,
    hilbert_space_size: Optional[int] = None,
) -> List[Tuple[plt.Figure, np.ndarray]]:
    """Two-panel (shots | dim) figure for one N₂ geometry.

    Parameters
    ----------
    geometry : full path to the FCIDUMP file for this geometry.
    show_split_spins : if False, only produces the split_spins=False figure.

    Returns
    -------
    list of (fig, axes) — one entry per split_spins value shown.
    Call ``for fig, _ in plot_single_geometry(...): plt.show()``.
    """
    apply_style()

    if ucj_reps is None:
        ucj_reps = [1, 2, 3]

    basename = os.path.basename(geometry)
    stretch  = _extract_stretch(basename)
    ref      = fci_energies[basename]

    if csf_methods is None:
        csf_methods = sorted(qsense_df["adaptive_sampling_scorer"].dropna().unique())
    methods_to_plot = [m for m in csf_methods if m in CSF_METHOD_STYLES]

    _acs, _ahp = build_adaptive_combo_styles(qsense_df)
    ss_values  = [False, True] if show_split_spins else [False]
    results: List[Tuple[plt.Figure, np.ndarray]] = []

    for ss in ss_values:
        fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.2))
        legend_entries: dict = {}

        for col_idx, x_mode in enumerate(["shots", "dim"]):
            ax = axes[col_idx]
            _draw_panel(
                ax, qsense_df, ucj_df, df_hci,
                geometry, ref, stretch,
                x_mode, ss,
                methods_to_plot, ucj_reps,
                hci_eps, legend_entries,
                hilbert_space_size=hilbert_space_size,
                adaptive_combo_styles=_acs,
                adaptive_hp_cols=_ahp,
            )
            ax.set_xlabel("Shots" if x_mode == "shots"
                          else "Final problem size (total SDs)")
            ax.set_ylabel("Abs. energy error (Ha)")
            ax.set_title("shots" if x_mode == "shots" else "dim", fontsize=10)
            panel_label(ax, "ab"[col_idx])

        ss_tag = "split spins" if ss else "no split spins"
        fig.suptitle(ss_tag, fontsize=11, y=1.02)
        handles = list(legend_entries.values())
        labels  = list(legend_entries.keys())
        fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, -0.08),
                   ncol=min(len(handles), 4), fontsize=9, frameon=False,
                   handlelength=2.0, columnspacing=1.5)
        fig.tight_layout()

        if save_dir is not None:
            sp = Path(save_dir)
            sp.mkdir(parents=True, exist_ok=True)
            stem = f"method_comparison_N2_{stretch}_{'ss_true' if ss else 'ss_false'}"
            fig.savefig(sp / f"{stem}.pdf", dpi=300, bbox_inches="tight")
            fig.savefig(sp / f"{stem}.png", dpi=300, bbox_inches="tight")

        results.append((fig, axes))

    return results


def plot_benchmark_grid(
    qsense_df: pd.DataFrame,
    ucj_df: pd.DataFrame,
    df_hci: Optional[pd.DataFrame],
    fci_energies: Dict[str, float],
    geometries: List[str],
    x_mode: str = "shots",
    split_spins_value: bool = True,
    save_dir: Optional[str] = None,
    hci_eps: Optional[float] = None,
    ucj_reps: Optional[List[int]] = None,
    csf_methods: Optional[List[str]] = None,
    hilbert_space_size: Optional[int] = None,
) -> Tuple[plt.Figure, np.ndarray]:
    """Multiple N₂ geometries side-by-side in a 1 × n_geom figure."""
    apply_style()

    if ucj_reps is None:
        ucj_reps = [1, 2, 3]

    n_geom = len(geometries)
    fig, axes = plt.subplots(
        1, n_geom,
        figsize=(max(3.5 * n_geom, 3.5), 3.2),
        squeeze=False,
    )
    axes = axes[0]

    if csf_methods is None:
        csf_methods = sorted(qsense_df["adaptive_sampling_scorer"].dropna().unique())
    methods_to_plot = [m for m in csf_methods if m in CSF_METHOD_STYLES]

    _acs, _ahp      = build_adaptive_combo_styles(qsense_df)
    legend_entries: dict = {}
    panel_letters = "abcdefghij"

    for col_idx, geom_full_path in enumerate(geometries):
        ax         = axes[col_idx]
        basename   = os.path.basename(geom_full_path)
        stretch    = _extract_stretch(basename)
        ref_energy = fci_energies[basename]

        if n_geom > 1:
            panel_label(ax, panel_letters[col_idx])

        ax.set_title(f"$\\mathrm{{N}}_2$  stretch = {stretch} Å")
        ax.set_xlabel("Shots" if x_mode == "shots"
                      else "Final problem size (total SDs)")
        ax.set_ylabel("Abs. energy error (Ha)")

        _draw_panel(
            ax, qsense_df, ucj_df, df_hci,
            geom_full_path, ref_energy, stretch,
            x_mode, split_spins_value,
            methods_to_plot, ucj_reps,
            hci_eps, legend_entries,
            hilbert_space_size=hilbert_space_size,
            adaptive_combo_styles=_acs,
            adaptive_hp_cols=_ahp,
        )

    handles = list(legend_entries.values())
    labels  = list(legend_entries.keys())
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, -0.16),
               ncol=min(len(handles), 5), fontsize=9.5 if n_geom > 1 else 8,
               frameon=False, handlelength=2.0, columnspacing=1.5)
    fig.tight_layout()

    if save_dir is not None:
        sp = Path(save_dir)
        sp.mkdir(parents=True, exist_ok=True)
        stem = f"benchmark_{x_mode}_ss{split_spins_value}"
        fig.savefig(sp / f"{stem}.pdf", dpi=300, bbox_inches="tight")
        fig.savefig(sp / f"{stem}.png", dpi=300, bbox_inches="tight")

    return fig, axes


def plot_dim_vs_shots_grid(
    qsense_df: pd.DataFrame,
    ucj_df: Optional[pd.DataFrame],
    geometries: List[str],
    split_spins_value: bool = True,
    save_dir: Optional[str] = None,
    ucj_reps: Optional[List[int]] = None,
    csf_methods: Optional[List[str]] = None,
    hilbert_space_size: Optional[int] = None,
) -> Tuple[plt.Figure, np.ndarray]:
    """Subspace dimension vs shots for all geometries (1 × n_geom figure)."""
    apply_style()

    if ucj_reps is None:
        ucj_reps = [1, 2, 3]

    n_geom = len(geometries)
    fig, axes = plt.subplots(
        1, n_geom,
        figsize=(max(3.5 * n_geom, 3.5), 3.2),
        squeeze=False,
    )
    axes = axes[0]

    if csf_methods is None:
        csf_methods = sorted(qsense_df["adaptive_sampling_scorer"].dropna().unique())
    methods_to_plot = [m for m in csf_methods if m in CSF_METHOD_STYLES]

    _acs, _ahp      = build_adaptive_combo_styles(qsense_df)
    legend_entries: dict = {}
    panel_letters = "abcdefghij"

    for col_idx, geom_full_path in enumerate(geometries):
        ax       = axes[col_idx]
        basename = os.path.basename(geom_full_path)
        stretch  = _extract_stretch(basename)

        if n_geom > 1:
            panel_label(ax, panel_letters[col_idx])

        ax.set_title(f"$\\mathrm{{N}}_2$  stretch = {stretch} Å")
        ax.set_xlabel("Shots")
        ax.set_ylabel("Final problem size (SDs)")

        _draw_dim_vs_shots_panel(
            ax, qsense_df, ucj_df,
            geom_full_path, split_spins_value,
            methods_to_plot, ucj_reps, legend_entries,
            hilbert_space_size=hilbert_space_size,
            adaptive_combo_styles=_acs,
            adaptive_hp_cols=_ahp,
        )

    handles = list(legend_entries.values())
    labels  = list(legend_entries.keys())
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, -0.16),
               ncol=min(len(handles), 5), fontsize=9.5 if n_geom > 1 else 8,
               frameon=False, handlelength=2.0, columnspacing=1.5)
    fig.tight_layout()

    if save_dir is not None:
        sp = Path(save_dir)
        sp.mkdir(parents=True, exist_ok=True)
        stem = f"dim_vs_shots_ss{split_spins_value}"
        fig.savefig(sp / f"{stem}.pdf", dpi=300, bbox_inches="tight")
        fig.savefig(sp / f"{stem}.png", dpi=300, bbox_inches="tight")

    return fig, axes


def plot_three_panel_comparison(
    qsense_df: pd.DataFrame,
    ucj_df: pd.DataFrame,
    df_hci: Optional[pd.DataFrame],
    fci_energies: Dict[str, float],
    geometries: List[str],
    split_spins_value: bool = True,
    save_dir: Optional[str] = None,
    hci_eps: Optional[float] = None,
    ucj_reps: Optional[List[int]] = None,
    csf_methods: Optional[List[str]] = None,
    hilbert_space_size: Optional[int] = None,
) -> Tuple[plt.Figure, np.ndarray]:
    """3 × n_geom figure: (i) error-vs-shots, (ii) dim-vs-shots, (iii) error-vs-dim."""
    apply_style()

    if ucj_reps is None:
        ucj_reps = [1, 2, 3]
    if csf_methods is None:
        csf_methods = sorted(qsense_df["adaptive_sampling_scorer"].dropna().unique())
    methods_to_plot = [m for m in csf_methods if m in CSF_METHOD_STYLES]

    _acs, _ahp = build_adaptive_combo_styles(qsense_df)
    n_geom = len(geometries)
    fig, axes = plt.subplots(
        3, n_geom,
        figsize=(3.5 * n_geom, 3.0 * 3),
        squeeze=False,
    )

    row_ylabels = ["Abs. energy error (Ha)", "Final problem size (SDs)", "Abs. energy error (Ha)"]
    row_xlabels = ["Shots", "Shots", "Final problem size (SDs)"]
    row_xmodes  = ["shots", None, "dim"]   # None → dim-vs-shots panel

    legend_entries: dict = {}
    letter_idx    = 0
    letters       = "abcdefghijklmnopqrstuvwxyz"

    for col_idx, geom_full_path in enumerate(geometries):
        basename   = os.path.basename(geom_full_path)
        stretch    = _extract_stretch(basename)
        ref_energy = fci_energies[basename]

        for row_idx in range(3):
            ax = axes[row_idx, col_idx]
            panel_label(ax, letters[letter_idx]); letter_idx += 1
            ax.set_xlabel(row_xlabels[row_idx])
            ax.set_ylabel(row_ylabels[row_idx])
            if row_idx == 0:
                ax.set_title(f"$\\mathrm{{N}}_2$  {stretch} Å")

            if row_xmodes[row_idx] is not None:
                _draw_panel(
                    ax, qsense_df, ucj_df, df_hci,
                    geom_full_path, ref_energy, stretch,
                    row_xmodes[row_idx], split_spins_value,
                    methods_to_plot, ucj_reps,
                    hci_eps, legend_entries,
                    hilbert_space_size=hilbert_space_size,
                    adaptive_combo_styles=_acs,
                    adaptive_hp_cols=_ahp,
                )
            else:
                _draw_dim_vs_shots_panel(
                    ax, qsense_df, ucj_df,
                    geom_full_path, split_spins_value,
                    methods_to_plot, ucj_reps, legend_entries,
                    hilbert_space_size=hilbert_space_size,
                    adaptive_combo_styles=_acs,
                    adaptive_hp_cols=_ahp,
                )

    for row_idx, rtitle in enumerate([
        "(i) Energy error vs Shots",
        "(ii) Subspace dimension vs Shots",
        "(iii) Energy error vs Dimension",
    ]):
        axes[row_idx, 0].annotate(
            rtitle, xy=(-0.35, 0.5), xycoords="axes fraction",
            fontsize=9, rotation=90, va="center", ha="center", color="dimgray",
        )

    handles = list(legend_entries.values())
    labels  = list(legend_entries.keys())
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, -0.04),
               ncol=min(len(handles), 5), fontsize=9,
               frameon=False, handlelength=2.0, columnspacing=1.5)
    fig.tight_layout(rect=[0, 0.0, 1, 1])

    if save_dir is not None:
        sp = Path(save_dir)
        sp.mkdir(parents=True, exist_ok=True)
        stem = f"three_panel_comparison_ss{split_spins_value}"
        fig.savefig(sp / f"{stem}.pdf", dpi=300, bbox_inches="tight")
        fig.savefig(sp / f"{stem}.png", dpi=300, bbox_inches="tight")
        print(f"Saved → {sp / stem}.pdf / .png")

    return fig, axes


# ╔═══════════════════════════════════════════════════════════════════════════════╗
# ║  6.  QUANTITATIVE TABLE FUNCTIONS  (benchmarks_0-9, parameterised)          ║
# ╚═══════════════════════════════════════════════════════════════════════════════╝

# Canonical method-key → display-name mapping for benchmarks_0-9.
# Override TBL_LABELS / TBL_ORDER in the notebook if experimental names differ.
TBL_LABELS: Dict[str, str] = {
    "clairvoyant":            "Clairvoyant",
    "uniform_sen4":           "Uniform (sen≤4)",
    "en_n_adaptive_smallest": "QSense [en] (n_ada=4)",
    "en_n_adaptive_larger":   "QSense [en] (n_ada=20)",
    "UCJ reps=1":             "UCJ (reps=1)",
    "UCJ reps=2":             "UCJ (reps=2)",
    "UCJ reps=3":             "UCJ (reps=3)",
}
TBL_ORDER: List[str] = list(TBL_LABELS.keys())


def geom_labels(all_geometries: List[str]) -> Dict[str, str]:
    """Map geometry basename → short stretch label (e.g. '1.20 Å')."""
    return {
        os.path.basename(g): f"{_extract_stretch(os.path.basename(g))} Å"
        for g in all_geometries
    }


def gather_stats(
    qsense_df: pd.DataFrame,
    ucj_df: Optional[pd.DataFrame],
    fci_energies: Dict[str, float],
    all_geometries: List[str],
    split_spins_value: bool,
) -> dict:
    """Aggregate per-method × per-geometry × per-shots statistics.

    Returns a nested dict:
      ``method_key  →  geom_basename  →  shots  →  stats_dict``

    stats_dict keys: e_mean, e_std, sds_mean, sds_std, n.
    Method keys follow TBL_ORDER (UCJ uses ``"UCJ reps=N"`` keys).
    """
    sd_col = ("Total SDs (post-split-spins)" if split_spins_value
              else "Total SDs (pre-split-spins)")
    out = {m: {} for m in TBL_ORDER}

    for geom_full in all_geometries:
        bn  = os.path.basename(geom_full)
        ref = fci_energies[bn]

        csf = qsense_df[
            (qsense_df["input_molecule"] == geom_full)
            & (qsense_df["split_spins"]  == split_spins_value)
        ].copy()
        csf["_aerr"] = (csf["calculated_ground_state_energy"] - ref).abs()

        for scorer in csf["adaptive_sampling_scorer"].dropna().unique():
            if scorer not in out:
                continue
            mdf = csf[csf["adaptive_sampling_scorer"] == scorer]
            agg = mdf.groupby("shots").agg(
                e_mean=("_aerr",  "mean"), e_std=("_aerr",   "std"),
                sds_mean=(sd_col, "mean"), sds_std=(sd_col,   "std"),
                n=("_aerr",       "count"),
            ).reset_index()
            out[scorer][bn] = {
                int(r["shots"]): r.drop("shots").to_dict() for _, r in agg.iterrows()
            }

        if ucj_df is not None:
            ucj = ucj_df[
                (ucj_df["molecule"]       == bn)
                & (ucj_df["split_spins"] == split_spins_value)
            ].copy()
            if not ucj.empty:
                if "SDs_final" in ucj.columns and "SDs final" not in ucj.columns:
                    ucj = ucj.rename(columns={"SDs_final": "SDs final"})
                for c in ["E", "SDs final", "shots", "reps"]:
                    if c in ucj.columns:
                        ucj[c] = pd.to_numeric(ucj[c], errors="coerce")
                ucj["_aerr"] = (ucj["E"] - ref).abs()

                for reps_val in sorted(ucj["reps"].dropna().unique()):
                    key = f"UCJ reps={int(reps_val)}"
                    if key not in out:
                        continue
                    rdf = ucj[ucj["reps"] == reps_val]
                    agg = rdf.groupby("shots").agg(
                        e_mean=("_aerr", "mean"),       e_std=("_aerr", "std"),
                        sds_mean=("SDs final", "mean"), sds_std=("SDs final", "std"),
                        n=("_aerr", "count"),
                    ).reset_index()
                    out[key][bn] = {
                        int(r["shots"]): r.drop("shots").to_dict() for _, r in agg.iterrows()
                    }
    return out


def _multiindex_cols(
    all_geometries: List[str],
    selected_shots: tuple,
    geom_labels_dict: Dict[str, str],
) -> pd.MultiIndex:
    bns = [os.path.basename(g) for g in all_geometries]
    return pd.MultiIndex.from_tuples(
        [(geom_labels_dict[bn], f"{s:,.0f}") for bn in bns for s in selected_shots],
        names=["Geometry", "Shots"],
    )


def make_shots_to_accuracy_table(
    stats: dict,
    all_geometries: List[str],
    geom_labels_dict: Dict[str, str],
    threshold: float = CHEMICAL_ACCURACY,
) -> pd.DataFrame:
    """Minimum shots to first reach mean |ΔE| < threshold for each method."""
    geom_bns = [os.path.basename(g) for g in all_geometries]
    rows = []
    for mk in TBL_ORDER:
        row = {}
        for bn in geom_bns:
            col = geom_labels_dict[bn]
            gd  = stats.get(mk, {}).get(bn, {})
            if not gd:
                row[col] = "—"
                continue
            shots_s = sorted(gd)
            found   = next((s for s in shots_s if gd[s]["e_mean"] < threshold), None)
            row[col] = f"{found:,.0f}" if found is not None else f"> {max(shots_s):,.0f}"
        rows.append(row)
    return pd.DataFrame(
        rows,
        index=pd.Index([TBL_LABELS[mk] for mk in TBL_ORDER], name="Method"),
    )


def make_energy_table(
    stats: dict,
    all_geometries: List[str],
    geom_labels_dict: Dict[str, str],
    selected_shots: tuple,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Energy error (mHa, mean ± std) and raw Ha values as paired DataFrames."""
    midx     = _multiindex_cols(all_geometries, selected_shots, geom_labels_dict)
    geom_bns = [os.path.basename(g) for g in all_geometries]
    rows_fmt, rows_raw = [], []
    for mk in TBL_ORDER:
        row_fmt, row_raw = {}, {}
        for bn in geom_bns:
            gd = stats.get(mk, {}).get(bn, {})
            for s in selected_shots:
                key = (geom_labels_dict[bn], f"{s:,.0f}")
                d   = gd.get(int(s))
                if d is None:
                    row_fmt[key] = "—";  row_raw[key] = np.nan
                else:
                    mha = d["e_mean"] * 1000;  shd = (d["e_std"] or 0) * 1000
                    row_fmt[key] = f"{mha:.3f} ± {shd:.3f}";  row_raw[key] = d["e_mean"]
        rows_fmt.append(row_fmt);  rows_raw.append(row_raw)
    idx     = pd.Index([TBL_LABELS[mk] for mk in TBL_ORDER], name="Method")
    df_fmt  = pd.DataFrame(rows_fmt, index=idx)
    df_raw  = pd.DataFrame(rows_raw, index=idx)
    df_fmt.columns = df_raw.columns = midx
    return df_fmt, df_raw


def make_dim_table(
    stats: dict,
    all_geometries: List[str],
    geom_labels_dict: Dict[str, str],
    selected_shots: tuple,
    full_hilbert_size: int,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Subspace size as 'N (X% of Hilbert space)' and raw SDs DataFrames."""
    midx     = _multiindex_cols(all_geometries, selected_shots, geom_labels_dict)
    geom_bns = [os.path.basename(g) for g in all_geometries]
    rows_fmt, rows_raw = [], []
    for mk in TBL_ORDER:
        row_fmt, row_raw = {}, {}
        for bn in geom_bns:
            gd = stats.get(mk, {}).get(bn, {})
            for s in selected_shots:
                key = (geom_labels_dict[bn], f"{s:,.0f}")
                d   = gd.get(int(s))
                if d is None:
                    row_fmt[key] = "—";  row_raw[key] = np.nan
                else:
                    sds = d["sds_mean"];  pct = 100.0 * sds / full_hilbert_size
                    row_fmt[key] = f"{int(round(sds)):,}  ({pct:.1f}%)";  row_raw[key] = sds
        rows_fmt.append(row_fmt);  rows_raw.append(row_raw)
    idx     = pd.Index([TBL_LABELS[mk] for mk in TBL_ORDER], name="Method")
    df_fmt  = pd.DataFrame(rows_fmt, index=idx)
    df_raw  = pd.DataFrame(rows_raw, index=idx)
    df_fmt.columns = df_raw.columns = midx
    return df_fmt, df_raw


def make_dim_growth_rate_table(
    stats: dict,
    all_geometries: List[str],
    geom_labels_dict: Dict[str, str],
) -> pd.DataFrame:
    """Log-log OLS slope β (SDs ~ shots^β) per method × geometry."""
    geom_bns = [os.path.basename(g) for g in all_geometries]
    rows = []
    for mk in TBL_ORDER:
        row = {}
        for bn in geom_bns:
            col = geom_labels_dict[bn]
            gd  = stats.get(mk, {}).get(bn, {})
            pts = [(s, gd[s]["sds_mean"]) for s in sorted(gd)
                   if gd.get(s) and gd[s]["sds_mean"] > 0]
            if len(pts) < 2:
                row[col] = "—"
            else:
                xs = np.log10([p[0] for p in pts])
                ys = np.log10([p[1] for p in pts])
                b, _, r, _, _ = _linreg(xs, ys)
                row[col] = f"{b:.2f}  (R²={r**2:.2f})"
        rows.append(row)
    return pd.DataFrame(
        rows,
        index=pd.Index([TBL_LABELS[mk] for mk in TBL_ORDER], name="Method"),
    )


# ── Display helpers ───────────────────────────────────────────────────────────

TBL_CSS: List[dict] = [
    {"selector": "th",      "props": [("text-align", "center"), ("padding", "6px 14px"),
                                       ("border-bottom", "1px solid #ccc")]},
    {"selector": "td",      "props": [("padding", "4px 14px"), ("white-space", "nowrap")]},
    {"selector": "caption", "props": [("font-weight", "bold"), ("font-size", "1.05em"),
                                       ("text-align", "left"), ("padding-bottom", "8px")]},
]


def energy_cell_css(val: float) -> str:
    """Per-cell CSS for energy-error tables (apply to raw Ha column values)."""
    if pd.isna(val):
        return ""
    if val < CHEMICAL_ACCURACY:
        return "background-color: #c3efc3; font-weight: bold"
    if val > 10 * CHEMICAL_ACCURACY:
        return "background-color: #fde8e8"
    return ""
