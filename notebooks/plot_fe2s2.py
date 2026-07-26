"""
plot_fe2s2.py
─────────────
Plotting functions for Fe₂S₂ (10e, 10o) SQD analysis notebooks.

Extracted from fe2s2_0-9.ipynb so notebooks contain only configuration,
data loading, and narrative — not plotting implementation.

Public API
----------
    plot_main_comparison_2x2(...)   →  (fig, axes)
    plot_per_seniority(...)         →  list[(fig, axes)]
    build_ranking_table(...)        →  pd.DataFrame
"""

from __future__ import annotations

from math import comb as _comb
from pathlib import Path
from typing import List, Optional, Tuple

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import gmean

from plot_style import (
    apply_style,
    CB_BLUE, CB_ORANGE, CB_GREEN, CB_VERMIL, CB_PURPLE, CB_SKY, CB_YELLOW,
    panel_label,
    CHEM_ACCURACY_HA,
)

# ── Alias so internal code stays readable ────────────────────────────────────
CHEMICAL_ACCURACY = CHEM_ACCURACY_HA


# ╔═══════════════════════════════════════════════════════════════════════════════╗
# ║  CONSTANTS                                                                  ║
# ╚═══════════════════════════════════════════════════════════════════════════════╝

# Full Hilbert space dimension for Fe₂S₂ (10e, 10o): C(10,5)² Slater determinants
_NORB, _NALPHA, _NBETA = 10, 5, 5
HILBERT_DIM: int = _comb(_NORB, _NALPHA) * _comb(_NORB, _NBETA)  # 63 504

# ── Method style maps ─────────────────────────────────────────────────────────
# Color encodes n_rounds (orange=4r, green=20r).
# Line style encodes post-processing CSF completion (solid=no completion,
# dashed=+symmetry-based CSF completion — filling in the spin-permutation
# partners so each sampled UCSF becomes a symmetry-complete CSF).
# n=3 replicates for all CSF methods.
CSF_METHOD_STYLES: dict = {
    "en_r4":     {"color": CB_ORANGE, "marker": "o", "ls": "-",  "label": "Adaptive [en, 4r] (n=3)"},
    "en_r4_enr": {"color": CB_ORANGE, "marker": "^", "ls": "--", "label": "Adaptive [en, 4r, +CSF-complete] (n=3)"},
    "en_r20":    {"color": CB_GREEN,  "marker": "s", "ls": "-",  "label": "Adaptive [en, 20r] (n=3)"},
    "en_r20_enr":{"color": CB_GREEN,  "marker": "D", "ls": "--", "label": "Adaptive [en, 20r, +CSF-complete] (n=3)"},
    # sidecar orbital energies — improved pair-excitation orbital energies
    "en_r4_sc":     {"color": CB_YELLOW, "marker": "o", "ls": "-",  "label": "Adaptive [en, 4r, sidecar] (n=3)"},
    "en_r4_enr_sc": {"color": CB_YELLOW, "marker": "^", "ls": "--", "label": "Adaptive [en, 4r, +CSF-complete, sidecar] (n=3)"},
    # post-sampling seniority filter (--sen-greater-than 6): diagonalizes only
    # SDs with seniority > 6, a different subspace than the unfiltered runs above
    "en_r4_enr_sengt6":  {"color": CB_PURPLE, "marker": "v", "ls": ":", "label": "Adaptive [en, 4r, +CSF-complete, sen>6] (n=3)"},
    "en_r20_enr_sengt6": {"color": CB_VERMIL, "marker": "P", "ls": ":", "label": "Adaptive [en, 20r, +CSF-complete, sen>6] (n=3)"},
    # Uniform (oblivious) baseline sampling — no adaptive scorer, keyed only by
    # max_seniority. Grey tones + dotted line distinguish "no adaptivity" from
    # the colored adaptive methods above.
    "uniform_sen0":  {"color": "#BBBBBB", "marker": "x", "ls": ":", "label": "Uniform (sen = 0)"},
    "uniform_sen2":  {"color": "#999999", "marker": "x", "ls": ":", "label": "Uniform (sen ≤ 2)"},
    "uniform_sen4":  {"color": "#777777", "marker": "x", "ls": ":", "label": "Uniform (sen ≤ 4)"},
    "uniform_sen6":  {"color": "#555555", "marker": "x", "ls": ":", "label": "Uniform (sen ≤ 6)"},
    "uniform_sen8":  {"color": "#333333", "marker": "x", "ls": ":", "label": "Uniform (sen ≤ 8)"},
    "uniform_sen10": {"color": "#111111", "marker": "x", "ls": ":", "label": "Uniform (sen ≤ 10)"},
    # Pre-sampling explicit seniority-target restriction (main.py --seniorities
    # 8,10): ONLY seniority-8 and seniority-10 dets are ever generated — a
    # different, non-contiguous subspace from the ordinary max_seniority=10
    # sweep above, even though it shares the same nominal seniority. Purple/red
    # tones + dash-dot line distinguish this restriction mechanism from the
    # grey uniform baselines and from the post-sampling sen>6 filter (dotted).
    "uniform_sen10_senset8-10":            {"color": "#5B2C6F", "marker": "x", "ls": "-.", "label": "Uniform (sen ∈ {8,10}) (n=3)"},
    "en_r4_enr_senset8-10":                {"color": "#8E44AD", "marker": "*", "ls": "-.", "label": "Adaptive [en, 4r, +CSF-complete, sen∈{8,10}] (n=3)"},
    "en_bandit_block_r4_enr_senset8-10":   {"color": "#C0392B", "marker": "h", "ls": "-.", "label": "Adaptive [en_bandit_block, 4r, +CSF-complete, sen∈{8,10}] (n=3)"},
    "en_bandit_loo_b0_r4_enr_senset8-10":  {"color": "#E74C3C", "marker": "d", "ls": "-.", "label": "Adaptive [en_bandit_loo, β=0, 4r, +CSF-complete, sen∈{8,10}] (n=3)"},
    # Same (active-space, seniority) subspace as the four entries directly
    # above, but with UCSFs built via variationally-optimized (AVO) pair
    # selection (main.py --avo) instead of MP2-amplitude-ranked pair
    # selection — a different UCSF construction, not a different subspace.
    # Same hues, lighter tint + dashed line (vs. dash-dot) so AVO variants
    # read as "same family, different pair-selection method" at a glance.
    "uniform_sen10_senset8-10_avo":            {"color": "#A569BD", "marker": "x", "ls": "--", "label": "Uniform (sen ∈ {8,10}, AVO) (n=3)"},
    "en_r4_enr_senset8-10_avo":                {"color": "#BB8FCE", "marker": "*", "ls": "--", "label": "Adaptive [en, 4r, +CSF-complete, sen∈{8,10}, AVO] (n=3)"},
    "en_bandit_block_r4_enr_senset8-10_avo":   {"color": "#EC7063", "marker": "h", "ls": "--", "label": "Adaptive [en_bandit_block, 4r, +CSF-complete, sen∈{8,10}, AVO] (n=3)"},
    "en_bandit_loo_b0_r4_enr_senset8-10_avo":  {"color": "#F1948A", "marker": "d", "ls": "--", "label": "Adaptive [en_bandit_loo, β=0, 4r, +CSF-complete, sen∈{8,10}, AVO] (n=3)"},
}

UCJ_REP_STYLES: dict = {
    1: {"color": "#6BAED6", "marker": "s", "ls": "--", "label": "UCJ (reps=1, n=5)"},
    2: {"color": "#2171B5", "marker": "D", "ls": "--", "label": "UCJ (reps=2, n=5)"},
    3: {"color": CB_BLUE,   "marker": "o", "ls": "--", "label": "UCJ (reps=3, n=5)"},
}

SEN_MARKERS: dict = {2: "o", 4: "s", 6: "^"}

# ── MO 2–8 method styles (different scorer keys, same Fe₂S₂ system) ──────────
CSF_METHOD_STYLES_2_8: dict = {
    "en":               {"color": CB_GREEN,  "marker": "o", "ls": "-",  "label": "Adaptive [en]"},
    "string_novelty":   {"color": CB_VERMIL, "marker": "v", "ls": "-",  "label": "Adaptive [string_novelty]"},
    "product_space_en": {"color": CB_YELLOW, "marker": "P", "ls": "-",  "label": "Adaptive [product_space_en]"},
    "uniform_sen6":     {"color": CB_SKY,    "marker": "D", "ls": "-.", "label": "Uniform (sen ≤ 6)"},
    "uniform_sen0":     {"color": "#888888", "marker": "p", "ls": "-.", "label": "Uniform (sen = 0)"},
    "clairvoyant":      {"color": CB_PURPLE, "marker": "*", "ls": "-",  "label": "Clairvoyant"},
}


# ╔═══════════════════════════════════════════════════════════════════════════════╗
# ║  INTERNAL HELPERS                                                           ║
# ╚═══════════════════════════════════════════════════════════════════════════════╝

def _draw_panel(
    ax: plt.Axes,
    qsense_df: pd.DataFrame,
    ucj_df: Optional[pd.DataFrame],
    hci_dfs: Optional[list],
    ref_energy: float,
    x_mode: str,               # "shots" | "dim"
    split_spins_value: bool,
    methods_to_plot: List[str],
    ucj_reps: List[int],
    legend_entries: dict,
    csf_method_styles: Optional[dict] = None,
) -> None:
    """Draw one panel: energy error vs shots (x_mode='shots') or subspace dim (x_mode='dim').

    Parameters
    ----------
    ax : target Axes.
    qsense_df : pre-filtered QSENSE DataFrame (already filtered by seniority / CSF completion).
    ucj_df : UCJ DataFrame, or None to skip.
    hci_dfs : list of (df, label, marker, color) tuples, or None.  Used only in dim mode.
    ref_energy : FCI reference energy (Ha).
    x_mode : "shots" or "dim" (subspace dimension).
    split_spins_value : which split_spins group to plot.
    methods_to_plot : method_key strings to include (must be in CSF_METHOD_STYLES).
    ucj_reps : list of UCJ rep counts to include.
    legend_entries : dict updated in-place with {label: handle} for the shared legend.
    """
    sd_col = (
        "Total SDs (post-split-spins)" if split_spins_value
        else "Total SDs (pre-split-spins)"
    )

    # ── Adaptive CSF methods ─────────────────────────────────────────────
    csf_sub = qsense_df[qsense_df["split_spins"] == split_spins_value]

    _styles = csf_method_styles if csf_method_styles is not None else CSF_METHOD_STYLES
    for method_key in methods_to_plot:
        if method_key not in _styles:
            continue
        sty = _styles[method_key]
        method_df = csf_sub[csf_sub["method_key"] == method_key]
        if method_df.empty:
            continue

        agg = (
            method_df.groupby("shots")
            .agg({sd_col: "mean",
                  "calculated_ground_state_energy": ["mean", "std"]})
            .reset_index()
        )
        x_vals = agg["shots"] if x_mode == "shots" else agg[sd_col]
        e_mean = agg[("calculated_ground_state_energy", "mean")]
        e_std  = agg[("calculated_ground_state_energy", "std")]

        h = ax.errorbar(
            x_vals, abs(e_mean - ref_energy), yerr=e_std,
            fmt=f"{sty['marker']}{sty['ls']}",
            markersize=4, linewidth=1.2, capsize=3,
            color=sty["color"], alpha=0.85, label=sty["label"],
        )
        legend_entries.setdefault(sty["label"], h)

    # ── UCJ ──────────────────────────────────────────────────────────────
    if ucj_df is not None:
        ucj_sub = ucj_df[ucj_df["split_spins"] == split_spins_value].copy()
        if not ucj_sub.empty:
            ucj_agg = (
                ucj_sub.groupby(["shots", "reps"])
                .agg({"E": ["mean", "std"], "SDs_final": "mean"})
                .reset_index()
            )
            for reps_val in sorted(ucj_reps):
                if reps_val not in UCJ_REP_STYLES:
                    continue
                sty = UCJ_REP_STYLES[reps_val]
                rep_sub = ucj_agg[ucj_agg["reps"] == reps_val]
                if rep_sub.empty:
                    continue
                x_vals = (rep_sub["shots"] if x_mode == "shots"
                          else rep_sub[("SDs_final", "mean")])
                e_mean = rep_sub[("E", "mean")]
                e_std  = rep_sub[("E", "std")]
                h = ax.errorbar(
                    x_vals, abs(e_mean - ref_energy), yerr=e_std,
                    fmt=f"{sty['marker']}{sty['ls']}",
                    markersize=4, linewidth=1.2, capsize=3,
                    color=sty["color"], alpha=0.85, label=sty["label"],
                )
                legend_entries.setdefault(sty["label"], h)

    # ── HCI reference curves (dim mode only) ─────────────────────────────
    if hci_dfs and x_mode == "dim":
        for hci_df, hci_label, hci_marker, hci_color in hci_dfs:
            hci_copy = hci_df.copy()
            hci_copy["energy_error"] = (hci_copy["energy"] - ref_energy).abs()
            (h,) = ax.plot(
                hci_copy["num_sds"], hci_copy["energy_error"],
                marker=hci_marker, linestyle=":", markersize=4, linewidth=1.2,
                alpha=0.85, color=hci_color, label=hci_label,
            )
            legend_entries.setdefault(hci_label, h)

    # ── Full Hilbert space vertical line (dim mode only) ─────────────────
    if x_mode == "dim":
        ax.axvline(x=HILBERT_DIM, color="black", linestyle=":", linewidth=0.8, zorder=1)
        legend_entries.setdefault(
            "Full Hilbert space",
            Line2D([], [], color="black", linestyle=":", linewidth=0.8,
                   label="Full Hilbert space"),
        )

    # ── Chemical accuracy reference ───────────────────────────────────────
    ax.axhline(y=CHEMICAL_ACCURACY, color="grey", linestyle="--",
               linewidth=0.6, zorder=1)
    legend_entries.setdefault(
        "Chem. accuracy",
        Line2D([], [], color="grey", linestyle="--", linewidth=0.6,
               label="Chem. accuracy"),
    )

    ax.set_xscale("log")
    ax.set_yscale("log")


# ╔═══════════════════════════════════════════════════════════════════════════════╗
# ║  PUBLIC PLOTTING FUNCTIONS                                                  ║
# ╚═══════════════════════════════════════════════════════════════════════════════╝

def plot_main_comparison_2x2(
    qsense_df: pd.DataFrame,
    ucj_df: pd.DataFrame,
    hci_series: list,
    fci_energy: float,
    methods_to_plot: List[str],
    ucj_reps: List[int],
    show_split_spins: bool = True,
    suptitle: str = "",
    save_stem: Optional[str] = None,
    csf_method_styles: Optional[dict] = None,
) -> Tuple[plt.Figure, np.ndarray]:
    """Energy-error comparison: rows = (shots, dim), columns = split-spins variants.

    Parameters
    ----------
    qsense_df : pre-filtered QSENSE DataFrame.
    ucj_df : UCJ DataFrame.
    hci_series : list of (df, label, marker, color) for HCI reference curves.
    fci_energy : FCI reference energy (Ha).
    methods_to_plot : method_key strings to include.
    ucj_reps : UCJ rep counts to include.
    show_split_spins : if False, only the no-split-spins column is shown (2×1 grid).
    suptitle : figure super-title.
    save_stem : if given, saves ``{save_stem}.pdf`` and ``{save_stem}.png``.

    Returns
    -------
    (fig, axes)
    """
    apply_style()

    ss_values = [False, True] if show_split_spins else [False]
    n_cols = len(ss_values)
    x_modes = ["shots", "dim"]
    n_rows = len(x_modes)

    fig, axes = plt.subplots(
        n_rows, n_cols,
        figsize=(4.0 * n_cols + 0.5 * (n_cols - 1), 6.0),
        squeeze=False,
    )
    legend_entries: dict = {}

    panel_chars = "abcdefgh"
    panel_idx = 0
    for row_idx, x_mode in enumerate(x_modes):
        for col_idx, ss in enumerate(ss_values):
            ax = axes[row_idx, col_idx]
            _draw_panel(
                ax, qsense_df, ucj_df, hci_series,
                fci_energy,
                x_mode, ss,
                methods_to_plot, ucj_reps,
                legend_entries,
                csf_method_styles=csf_method_styles,
            )
            x_label = "Shots" if x_mode == "shots" else "Final problem size (total SDs)"
            ax.set_xlabel(x_label)
            ax.set_ylabel("Abs. energy error (Ha)")
            ss_tag  = "split spins" if ss else "no split spins"
            mode_tag = "shots" if x_mode == "shots" else "dim"
            ax.set_title(f"{mode_tag} — {ss_tag}", fontsize=10)
            panel_label(ax, panel_chars[panel_idx])
            panel_idx += 1

    handles = list(legend_entries.values())
    labels  = list(legend_entries.keys())
    fig.legend(
        handles, labels,
        loc="lower center", bbox_to_anchor=(0.5, -0.12),
        ncol=min(len(handles), 4), fontsize=9,
        frameon=False, handlelength=2.0, columnspacing=1.5,
    )
    if suptitle:
        fig.suptitle(suptitle, fontsize=12)
    fig.tight_layout()

    if save_stem:
        stem = Path(save_stem)
        stem.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(stem.with_suffix(".pdf"), dpi=300, bbox_inches="tight")
        fig.savefig(stem.with_suffix(".png"), dpi=300, bbox_inches="tight")

    return fig, axes


def plot_per_seniority(
    all_csf_df: pd.DataFrame,
    ucj_df: pd.DataFrame,
    fci_energy: float,
    all_methods_to_plot: List[str],
    show_split_spins: bool = True,
    save_stem_prefix: Optional[str] = None,
) -> List[Tuple[plt.Figure, np.ndarray]]:
    """Per-seniority breakdown: one figure per (split_spins × x_mode) combination.

    Parameters
    ----------
    all_csf_df : combined QSENSE DataFrame (may contain multiple max_seniority values).
    ucj_df : UCJ DataFrame.
    fci_energy : FCI reference energy (Ha).
    all_methods_to_plot : method_key strings to include.
    show_split_spins : if False, only produces figures for split_spins=False.
    save_stem_prefix : if given, figures are saved as
        ``{save_stem_prefix}_{ss_str}.pdf/png`` and
        ``{save_stem_prefix}_dim_{ss_str}.pdf/png``.

    Returns
    -------
    List of (fig, axes) tuples in the order they were created.
    """
    apply_style()

    ss_values = [False, True] if show_split_spins else [False]
    figures = []

    for ss in ss_values:
        ss_tag = "split spins" if ss else "no split spins"
        ss_str = "ss" if ss else "nss"
        sd_col = "Total SDs (post-split-spins)" if ss else "Total SDs (pre-split-spins)"

        _csf_df = all_csf_df if not ss else all_csf_df[all_csf_df["split_spins"] == ss]
        sen_values = sorted(
            _csf_df[_csf_df["split_spins"] == ss]["max_seniority"].dropna().unique()
        )
        n_sen = len(sen_values)
        if n_sen == 0:
            continue

        for x_mode in ["shots", "dim"]:
            fig, axes = plt.subplots(
                1, n_sen,
                figsize=(4.5 * n_sen, 4.0),
                sharey=True,
                squeeze=False,
            )
            axes_flat = axes[0]
            legend_entries: dict = {}

            for ax, sen in zip(axes_flat, sen_values):
                csf_sub = _csf_df[
                    (_csf_df["split_spins"] == ss) &
                    (_csf_df["max_seniority"] == sen)
                ]
                for method_key in all_methods_to_plot:
                    if method_key not in CSF_METHOD_STYLES:
                        continue
                    sty = CSF_METHOD_STYLES[method_key]
                    method_df = csf_sub[csf_sub["method_key"] == method_key]
                    if method_df.empty:
                        continue
                    agg = (
                        method_df.groupby("shots")
                        .agg({sd_col: "mean",
                              "calculated_ground_state_energy": ["mean", "std"]})
                        .reset_index()
                    )
                    e_mean = agg[("calculated_ground_state_energy", "mean")]
                    e_std  = agg[("calculated_ground_state_energy", "std")]
                    x_vals = agg["shots"] if x_mode == "shots" else agg[sd_col]
                    h = ax.errorbar(
                        x_vals, abs(e_mean - fci_energy), yerr=e_std,
                        fmt=f"{sty['marker']}{sty['ls']}",
                        markersize=4, linewidth=1.2, capsize=3,
                        color=sty["color"], alpha=0.85, label=sty["label"],
                    )
                    legend_entries.setdefault(sty["label"], h)

                # UCJ overlay (no seniority dimension)
                ucj_sub = ucj_df[ucj_df["split_spins"] == ss].copy()
                if not ucj_sub.empty:
                    ucj_agg = (
                        ucj_sub.groupby(["shots", "reps"])
                        .agg({"E": ["mean", "std"], "SDs_final": "mean"})
                        .reset_index()
                    )
                    for reps_val in [1, 2, 3]:
                        if reps_val not in UCJ_REP_STYLES:
                            continue
                        sty = UCJ_REP_STYLES[reps_val]
                        rep_sub = ucj_agg[ucj_agg["reps"] == reps_val]
                        if rep_sub.empty:
                            continue
                        e_mean = rep_sub[("E", "mean")]
                        e_std  = rep_sub[("E", "std")]
                        x_vals = (rep_sub["shots"] if x_mode == "shots"
                                  else rep_sub[("SDs_final", "mean")])
                        h = ax.errorbar(
                            x_vals, abs(e_mean - fci_energy), yerr=e_std,
                            fmt=f"{sty['marker']}{sty['ls']}",
                            markersize=4, linewidth=1.2, capsize=3,
                            color=sty["color"], alpha=0.85, label=sty["label"],
                        )
                        legend_entries.setdefault(sty["label"], h)

                if x_mode == "dim":
                    ax.axvline(x=HILBERT_DIM, color="black", linestyle=":",
                               linewidth=0.8, zorder=1)
                    legend_entries.setdefault(
                        "Full Hilbert space",
                        Line2D([], [], color="black", linestyle=":", linewidth=0.8,
                               label="Full Hilbert space"),
                    )

                ax.axhline(y=CHEMICAL_ACCURACY, color="grey", linestyle="--",
                           linewidth=0.6, zorder=1)
                legend_entries.setdefault(
                    "Chem. accuracy",
                    Line2D([], [], color="grey", linestyle="--", linewidth=0.6,
                           label="Chem. accuracy"),
                )
                ax.set_xscale("log")
                ax.set_yscale("log")
                x_label = "Shots" if x_mode == "shots" else "Final problem size (total SDs)"
                ax.set_xlabel(x_label)
                ax.set_ylabel("Abs. energy error (Ha)")
                ax.set_title(f"max seniority = {int(sen)}", fontsize=10)

            handles = list(legend_entries.values())
            labels  = list(legend_entries.keys())
            fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, -0.14),
                       ncol=min(len(handles), 4), fontsize=9, frameon=False)
            dim_tag = ", dim" if x_mode == "dim" else ""
            fig.suptitle(
                fr"Fe$_2$S$_2$ (10e, 10o, MO 0–9) — Per-seniority{dim_tag} ({ss_tag})",
                fontsize=12,
            )
            fig.tight_layout()

            if save_stem_prefix:
                prefix = Path(save_stem_prefix)
                prefix.parent.mkdir(parents=True, exist_ok=True)
                suffix = f"_dim_{ss_str}" if x_mode == "dim" else f"_{ss_str}"
                fig.savefig(prefix.parent / (prefix.name + suffix + ".pdf"),
                            dpi=300, bbox_inches="tight")
                fig.savefig(prefix.parent / (prefix.name + suffix + ".png"),
                            dpi=300, bbox_inches="tight")

            figures.append((fig, axes))

    return figures


# ╔═══════════════════════════════════════════════════════════════════════════════╗
# ║  RANKING                                                                    ║
# ╚═══════════════════════════════════════════════════════════════════════════════╝

def build_ranking_table(
    df: pd.DataFrame,
    split_spins_val: bool,
    seniority_val: Optional[int] = None,
) -> pd.DataFrame:
    """Build ranking DataFrame for a given split_spins and (optionally) seniority.

    CSF rows are restricted to ``seniority_val`` when provided; UCJ rows
    (nan seniority) are always included as a baseline.

    Each method is ranked at its OWN maximum available shot count, not a
    single shot count shared across every method in ``df``. Different sources
    reach different max shots (e.g. UCJ tops out at 1e7, some CSF sweeps reach
    1e8, the seniority-restricted sweeps only reach 1e7) — pre-filtering to one
    global max shots before calling this function silently drops every method
    that never reaches it (which used to be most of them, including UCJ).

    Parameters
    ----------
    df : unified error table with columns
         method, split_spins, shots, abs_error, max_seniority, final_dim.
         Pass the FULL table (all shot counts) — do not pre-filter to a single
         shots value.
    split_spins_val : which split_spins group to analyse.
    seniority_val : restrict CSF rows to this seniority; None = all seniorities.

    Returns
    -------
    DataFrame sorted by arithmetic mean rank, with columns
    method, shots, arith_mean, geom_mean, mean_final_dim, rank_arith, rank_geom.
    'shots' is the shot count each row's numbers were computed at (may differ
    row to row).
    """
    if seniority_val is not None:
        sub = df[
            (df["split_spins"] == split_spins_val) &
            (df["abs_error"] > 0) &
            (df["max_seniority"].isna() | (df["max_seniority"] == seniority_val))
        ]
    else:
        sub = df[(df["split_spins"] == split_spins_val) & (df["abs_error"] > 0)]

    _top_shots_per_method = sub.groupby("method")["shots"].transform("max")
    sub = sub[sub["shots"] == _top_shots_per_method]

    agg = (
        sub.groupby("method")
        .agg(
            shots=("shots", "first"),
            arith_mean=("abs_error", "mean"),
            geom_mean=("abs_error", lambda x: gmean(x)),
            mean_final_dim=("final_dim", "mean"),
        )
        .reset_index()
    )
    agg["rank_arith"] = agg["arith_mean"].rank()
    agg["rank_geom"]  = agg["geom_mean"].rank()
    return agg.sort_values("rank_arith")
