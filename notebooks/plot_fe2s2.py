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
    PANEL_WIDTH_2X2, PANEL_HEIGHT_2X2,
    PANEL_WIDTH_PERSEN, PANEL_HEIGHT_PERSEN,
)

# ── Alias so internal code stays readable ────────────────────────────────────
CHEMICAL_ACCURACY = CHEM_ACCURACY_HA


# ╔═══════════════════════════════════════════════════════════════════════════════╗
# ║  CONSTANTS                                                                  ║
# ╚═══════════════════════════════════════════════════════════════════════════════╝

# Full Hilbert space dimension for Fe₂S₂ (10e, 10o): C(10,5)² Slater determinants
_NORB, _NALPHA, _NBETA = 10, 5, 5
HILBERT_DIM: int = _comb(_NORB, _NALPHA) * _comb(_NORB, _NBETA)  # 63 504


def seniority_sector_dim(
    omegas,
    norb: int = _NORB,
    nalpha: int = _NALPHA,
    nbeta: int = _NBETA,
) -> int:
    """Exact number of Slater determinants whose seniority is in ``omegas``.

    Seniority Ω = number of singly-occupied spatial orbitals. For a fixed Ω,
    the number of doubly-occupied orbitals is nd = (nalpha+nbeta-Ω)/2, and
    the Ω singly-occupied orbitals must split into (nalpha-nd) holding an
    alpha electron and (nbeta-nd) holding a beta electron — spin is NOT a
    free choice, it's fixed by Sz = nalpha-nbeta, contributing a binomial
    factor C(Ω, nalpha-nd) on top of "which orbitals are unpaired". Summing
    over every Ω in {0,2,...,norb} reproduces C(norb,nalpha)*C(norb,nbeta)
    (== HILBERT_DIM for the default norb/nalpha/nbeta) exactly, which is how
    this formula was verified.
    """
    nelec = nalpha + nbeta
    total = 0
    for omega in omegas:
        if omega < 0 or omega > norb or (nelec - omega) % 2 != 0:
            continue
        nd = (nelec - omega) // 2
        ne = norb - nd - omega
        ns_a = nalpha - nd
        if ne < 0 or ns_a < 0 or ns_a > omega:
            continue
        total += _comb(norb, nd) * _comb(norb - nd, omega) * _comb(omega, ns_a)
    return total

# ── Method style maps ─────────────────────────────────────────────────────────
# Color/marker/ls ONLY — legend text is not stored here. Labels are generated
# by fe2s2_0-9.ipynb's _build_method_label() (mirrors _build_method_key) and
# merged in at plot time via the csf_method_styles= override param, so the
# human-readable text always tracks the same row fields that built the key
# instead of living in a second, hand-maintained copy.
#
# Color encodes n_rounds (orange=4r, green=20r).
# Line style encodes post-processing CSF completion (solid=no completion,
# dashed=+symmetry-based CSF completion — filling in the spin-permutation
# partners so each sampled UCSF becomes a symmetry-complete CSF).
# n=3 replicates for all CSF methods.
CSF_METHOD_STYLES: dict = {
    "en_r4":     {"color": CB_ORANGE, "marker": "o", "ls": "-"},
    "en_r4_enr": {"color": CB_ORANGE, "marker": "^", "ls": "--"},
    "en_r20":    {"color": CB_GREEN,  "marker": "s", "ls": "-"},
    "en_r20_enr":{"color": CB_GREEN,  "marker": "D", "ls": "--"},
    # sidecar orbital energies — improved pair-excitation orbital energies
    "en_r4_sc":     {"color": CB_YELLOW, "marker": "o", "ls": "-"},
    "en_r4_enr_sc": {"color": CB_YELLOW, "marker": "^", "ls": "--"},
    # post-sampling seniority filter (--sen-greater-than 6): diagonalizes only
    # SDs with seniority > 6, a different subspace than the unfiltered runs above
    "en_r4_enr_sengt6":  {"color": CB_PURPLE, "marker": "v", "ls": ":"},
    "en_r20_enr_sengt6": {"color": CB_VERMIL, "marker": "P", "ls": ":"},
    # Uniform (oblivious) baseline sampling — no adaptive scorer, keyed only by
    # max_seniority. Grey tones + dotted line distinguish "no adaptivity" from
    # the colored adaptive methods above.
    "uniform_sen0":  {"color": "#BBBBBB", "marker": "x", "ls": ":"},
    "uniform_sen2":  {"color": "#999999", "marker": "x", "ls": ":"},
    "uniform_sen4":  {"color": "#777777", "marker": "x", "ls": ":"},
    "uniform_sen6":  {"color": "#555555", "marker": "x", "ls": ":"},
    "uniform_sen8":  {"color": "#333333", "marker": "x", "ls": ":"},
    "uniform_sen10": {"color": "#111111", "marker": "x", "ls": ":"},
    # Pre-sampling explicit seniority-target restriction (main.py --seniorities
    # 8,10): ONLY seniority-8 and seniority-10 dets are ever generated — a
    # different, non-contiguous subspace from the ordinary max_seniority=10
    # sweep above, even though it shares the same nominal seniority. Purple/red
    # tones + dash-dot line distinguish this restriction mechanism from the
    # grey uniform baselines and from the post-sampling sen>6 filter (dotted).
    "uniform_sen10_senset8-10":            {"color": "#5B2C6F", "marker": "x", "ls": "-."},
    "en_r4_enr_senset8-10":                {"color": "#8E44AD", "marker": "*", "ls": "-."},
    # en_bandit_* keys now carry an explicit window (w1/w3) suffix — this
    # source only ever ran window=3, so these are just the old keys renamed
    # to match _build_method_key's fixed collision (window=1 vs 3 used to
    # silently pool together; see fe2s2_0-9.ipynb's _build_method_key).
    "en_bandit_block_w3_r4_enr_senset8-10":   {"color": "#C0392B", "marker": "h", "ls": "-."},
    "en_bandit_loo_b0_w3_r4_enr_senset8-10":  {"color": "#E74C3C", "marker": "d", "ls": "-."},
    # Same (active-space, seniority) subspace as the four entries directly
    # above, but with UCSFs built via variationally-optimized (AVO) pair
    # selection (main.py --avo) instead of MP2-amplitude-ranked pair
    # selection — a different UCSF construction, not a different subspace.
    # Same hues, lighter tint + dashed line (vs. dash-dot) so AVO variants
    # read as "same family, different pair-selection method" at a glance.
    "uniform_sen10_senset8-10_avo":            {"color": "#A569BD", "marker": "x", "ls": "--"},
    "en_r4_enr_senset8-10_avo":                {"color": "#BB8FCE", "marker": "*", "ls": "--"},
    "en_bandit_block_w3_r4_enr_senset8-10_avo":   {"color": "#EC7063", "marker": "h", "ls": "--"},
    "en_bandit_loo_b0_w3_r4_enr_senset8-10_avo":  {"color": "#F1948A", "marker": "d", "ls": "--"},
}

def _rotated_basis_family_styles(senset_tag: str) -> dict:
    """CSF_METHOD_STYLES entries (color/marker/ls only) for one --seniorities
    target set sampled on the seniority-ROTATED basis (orbene_source=sidecar
    always set for this experiment, hence the fixed '_sc' infix). Colors
    encode method/scorer (teal=en, indigo=en_bandit_block, pink=en_bandit_loo,
    dark teal=uniform) so the three seniority-set families below are visually
    IDENTICAL except for the '_senset...' key suffix — deliberately, since
    each is plotted on its own axes (one per seniority set) rather than
    overlaid together, and only the dedicated cross-senset comparison plot
    needs to tell them apart (which it does by a separate senset->color
    mapping, not these entries). Marker shape encodes rounds (o=4r, s=12r);
    line style encodes bandit window (solid=w3, dashed=w1), matching the AVO
    solid/dashed convention used elsewhere in this dict.
    """
    tag = senset_tag
    return {
        f"uniform_sen10_sc_senset{tag}":  {"color": "#2C7873", "marker": "x", "ls": ":"},
        f"en_r4_enr_sc_senset{tag}":      {"color": CB_SKY,    "marker": "o", "ls": "-"},
        f"en_r12_enr_sc_senset{tag}":     {"color": CB_SKY,    "marker": "s", "ls": "-"},
        f"en_bandit_block_w3_r4_enr_sc_senset{tag}":   {"color": "#7570B3", "marker": "o", "ls": "-"},
        f"en_bandit_block_w1_r4_enr_sc_senset{tag}":   {"color": "#7570B3", "marker": "o", "ls": "--"},
        f"en_bandit_block_w3_r12_enr_sc_senset{tag}":  {"color": "#7570B3", "marker": "s", "ls": "-"},
        f"en_bandit_block_w1_r12_enr_sc_senset{tag}":  {"color": "#7570B3", "marker": "s", "ls": "--"},
        f"en_bandit_loo_b0_w3_r4_enr_sc_senset{tag}":  {"color": "#E7298A", "marker": "o", "ls": "-"},
        f"en_bandit_loo_b0_w1_r4_enr_sc_senset{tag}":  {"color": "#E7298A", "marker": "o", "ls": "--"},
        f"en_bandit_loo_b0_w3_r12_enr_sc_senset{tag}": {"color": "#E7298A", "marker": "s", "ls": "-"},
        f"en_bandit_loo_b0_w1_r12_enr_sc_senset{tag}": {"color": "#E7298A", "marker": "s", "ls": "--"},
    }

# Three explicit --seniorities target sets sampled on the rotated basis:
# two TRUNCATED sweeps run earlier, plus the FULL/untruncated sweep.
for _tag in ["8-10", "6-8-10", "0-2-4-6-8-10"]:
    CSF_METHOD_STYLES.update(_rotated_basis_family_styles(_tag))


def _dmrg_rotated_basis_family_styles(senset_tag: str) -> dict:
    """Same shape as _rotated_basis_family_styles, for the newer DMRG-cost-
    optimized rotation (attempt5, hamiltonians/Fe2S2/with_orbital_rotations_
    dmrg_ref/) used by notebooks/fe2s2_0-9_dmrg_rotated.ipynb. That sweep's
    round grid is {3, 9}, not the {4, 12} the earlier FCI-cost rotation
    (attempt4) used -- kept as a separate function (rather than
    parameterizing rounds into _rotated_basis_family_styles) so the original
    attempt4 entries stay valid for fe2s2_0-9.ipynb, which still reads them.
    Distinct hues from the attempt4 family so the two are never visually
    ambiguous if ever inspected side by side.
    """
    tag = senset_tag
    return {
        f"uniform_sen10_sc_senset{tag}":  {"color": "#1B4D3E", "marker": "x", "ls": ":"},
        f"en_r3_enr_sc_senset{tag}":      {"color": CB_VERMIL, "marker": "o", "ls": "-"},
        f"en_r9_enr_sc_senset{tag}":      {"color": CB_VERMIL, "marker": "s", "ls": "-"},
        f"en_r15_enr_sc_senset{tag}":     {"color": CB_VERMIL, "marker": "D", "ls": "-"},
        f"en_bandit_block_w3_r3_enr_sc_senset{tag}":  {"color": "#4C72B0", "marker": "o", "ls": "-"},
        f"en_bandit_block_w1_r3_enr_sc_senset{tag}":  {"color": "#4C72B0", "marker": "o", "ls": "--"},
        f"en_bandit_block_w3_r9_enr_sc_senset{tag}":  {"color": "#4C72B0", "marker": "s", "ls": "-"},
        f"en_bandit_block_w1_r9_enr_sc_senset{tag}":  {"color": "#4C72B0", "marker": "s", "ls": "--"},
        f"en_bandit_block_w3_r15_enr_sc_senset{tag}": {"color": "#4C72B0", "marker": "D", "ls": "-"},
        f"en_bandit_block_w1_r15_enr_sc_senset{tag}": {"color": "#4C72B0", "marker": "D", "ls": "--"},
        f"en_bandit_loo_b0_w3_r3_enr_sc_senset{tag}": {"color": "#DD8452", "marker": "o", "ls": "-"},
        f"en_bandit_loo_b0_w1_r3_enr_sc_senset{tag}": {"color": "#DD8452", "marker": "o", "ls": "--"},
        f"en_bandit_loo_b0_w3_r9_enr_sc_senset{tag}": {"color": "#DD8452", "marker": "s", "ls": "-"},
        f"en_bandit_loo_b0_w1_r9_enr_sc_senset{tag}": {"color": "#DD8452", "marker": "s", "ls": "--"},
        f"en_bandit_loo_b0_w3_r15_enr_sc_senset{tag}": {"color": "#DD8452", "marker": "D", "ls": "-"},
        f"en_bandit_loo_b0_w1_r15_enr_sc_senset{tag}": {"color": "#DD8452", "marker": "D", "ls": "--"},
    }

# Same three seniority target sets, swept on the DMRG-cost-rotated basis.
for _tag in ["8-10", "6-8-10", "0-2-4-6-8-10"]:
    CSF_METHOD_STYLES.update(_dmrg_rotated_basis_family_styles(_tag))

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
        label = sty.get("label", method_key)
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
            color=sty["color"], alpha=0.85, label=label,
        )
        legend_entries.setdefault(label, h)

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
        figsize=(PANEL_WIDTH_2X2 * n_cols + 0.5 * (n_cols - 1), PANEL_HEIGHT_2X2),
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
    csf_method_styles: Optional[dict] = None,
    hci_series: Optional[list] = None,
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
    csf_method_styles : optional {method_key: {color, marker, ls, label}}
        override map (e.g. with generated legend labels merged in). Falls
        back to module-level CSF_METHOD_STYLES when not given.
    hci_series : optional list of (df, label, marker, color) tuples, each df
        having "energy" and "num_sds" columns — drawn identically on every
        seniority panel (dim mode only, same convention as _draw_panel).

    Returns
    -------
    List of (fig, axes) tuples in the order they were created.
    """
    apply_style()
    _styles = csf_method_styles if csf_method_styles is not None else CSF_METHOD_STYLES

    ss_values = [False, True] if show_split_spins else [False]
    figures = []

    for ss in ss_values:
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
                figsize=(PANEL_WIDTH_PERSEN * n_sen, PANEL_HEIGHT_PERSEN),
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
                    if method_key not in _styles:
                        continue
                    sty = _styles[method_key]
                    label = sty.get("label", method_key)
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
                        color=sty["color"], alpha=0.85, label=label,
                    )
                    legend_entries.setdefault(label, h)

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
                    if hci_series:
                        for hci_df, hci_label, hci_marker, hci_color in hci_series:
                            hci_copy = hci_df.copy()
                            hci_copy["energy_error"] = (hci_copy["energy"] - fci_energy).abs()
                            (h,) = ax.plot(
                                hci_copy["num_sds"], hci_copy["energy_error"],
                                marker=hci_marker, linestyle=":", markersize=4, linewidth=1.2,
                                alpha=0.85, color=hci_color, label=hci_label,
                            )
                            legend_entries.setdefault(hci_label, h)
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


# ╔═══════════════════════════════════════════════════════════════════════════════╗
# ║  ROUNDS × SCORER FIGURES (rotated-basis Fe₂S₂)                             ║
# ╚═══════════════════════════════════════════════════════════════════════════════╝
#
# Two figures for the rounds × scorer effect (Fe₂S₂, rotated basis).
#
# Figure 1 (fig_rounds_convergence): convergence curves — one panel per
#     seniority set, color = scorer, line style = R.  Shows the crossover
#     directly.
#
# Figure 2 (fig_rounds_forest): forest plot — one row per scorer, showing
#     the R=12/R=4 multiplicative fold change with 95% CI from an OLS
#     interaction model.  Vertical line at 1 = no effect.
#
# Both reuse this module's style infra (apply_style, panel_label, the Wong
# palette, CHEMICAL_ACCURACY) rather than redefining it.

def fig_rounds_convergence(csv_path="Fe2S2_Adaptive_Sampling_rotated.csv",
                           save_stem="Fe2S2_rounds_by_scorer",
                           rounds=(4, 12)):
    """Convergence curves faceted by seniority set; color = scorer, ls = R.

    Reads the SUMMARY CSV (geometric means already computed) rather than
    a per-replicate DataFrame.

    rounds : adaptive_n_rounds values to contrast, 2 or more, low to high --
        defaults to the FCI-cost-rotation sweep's grid; pass (3, 9, 15) for
        the DMRG-cost-rotation sweep (notebooks/fe2s2_0-9_dmrg_rotated.ipynb).
    """
    apply_style()
    rot = pd.read_csv(csv_path)

    SCORER_STYLE = {
        "en":              dict(color=CB_VERMIL, marker="D", label="Exact PT"),
        "en_bandit_block": dict(color=CB_BLUE,   marker="o", label="Full Batch Leave-out rediagonalization"),
        "en_bandit_loo":   dict(color=CB_GREEN,  marker="s", label="deflated PT estimator"),
    }
    _LS_CYCLE = ["-", "--", ":", "-."]
    if len(rounds) > len(_LS_CYCLE):
        raise ValueError(f"fig_rounds_convergence supports up to {len(_LS_CYCLE)} "
                          f"round values, got {len(rounds)}: {rounds}")
    ROUND_LS = {R: ls for R, ls in zip(rounds, _LS_CYCLE)}
    W = 3  # fix window for oracle-free

    sen_specs = [
        ("0-2-4-6-8-10", r"sen $\in \{0,2,\dots,10\}$"),
        ("6-8-10",       r"sen $\in \{6,8,10\}$"),
        ("8-10",         r"sen $\in \{8,10\}$"),
    ]

    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.2), sharey=True)

    for ci, (sen_tag, sen_title) in enumerate(sen_specs):
        ax = axes[ci]
        panel_label(ax, chr(ord("a") + ci))
        ax.set_title(sen_title, fontsize=10)

        for scorer_key, sty in SCORER_STYLE.items():
            for R, ls in ROUND_LS.items():
                # Filter
                m = ((rot["adaptive_sampling_scorer"] == scorer_key) &
                     (rot["adaptive_n_rounds"] == R) &
                     (rot["seniorities"] == sen_tag))
                if scorer_key != "en":
                    m &= rot["en_bandit_window"] == W
                sub = rot[m].sort_values("shots")
                if sub.empty:
                    continue

                ax.plot(sub["shots"], sub["geom_mean"],
                        color=sty["color"], marker=sty["marker"],
                        ls=ls, ms=4, lw=1.2, alpha=0.9)

        ax.axhline(CHEMICAL_ACCURACY, color="grey", ls="--", lw=0.8)
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_xlabel("Shots")

    axes[0].set_ylabel("Abs. energy error (Ha)")

    # Build legend: scorer colors + R line styles
    handles = []
    for scorer_key, sty in SCORER_STYLE.items():
        handles.append(Line2D([], [], color=sty["color"], marker=sty["marker"],
                              ls="-", ms=4, lw=1.2, label=sty["label"]))
    for R, ls in ROUND_LS.items():
        handles.append(Line2D([], [], color="dimgray", ls=ls, lw=1.2,
                              label=f"$R = {R}$"))
    handles.append(Line2D([], [], color="grey", ls="--", lw=0.8,
                          label="Chem. accuracy"))

    fig.legend(handles=handles, loc="lower center",
               bbox_to_anchor=(0.5, -0.13), ncol=len(handles),
               fontsize=8, frameon=False, handlelength=2.0)

    fig.suptitle(r"[2Fe–2S] — effect of round count by scorer"
                 f" ($W = {W}$ for oracle-free)",
                 fontsize=12, y=1.02)
    fig.tight_layout(rect=[0, 0.06, 1, 0.98])
    fig.savefig(f"{save_stem}_shots.pdf", dpi=300, bbox_inches="tight")
    fig.savefig(f"{save_stem}_shots.png", dpi=300, bbox_inches="tight")
    plt.show()
    print(f"Saved {save_stem}_shots.{{pdf,png}}")


# ═══════════════════════════════════════════════════════════════════════
# FIGURE 2: Forest plot of per-scorer R=12/R=4 fold change
# ═══════════════════════════════════════════════════════════════════════
#
# Reads the PER-REPLICATE DataFrame and fits the OLS interaction model
# internally, then plots the total rounds effect per scorer with 95% CI.

def fig_rounds_forest(per_replicate_df,
                      save_stem="Fe2S2_rounds_forest",
                      rounds=(4, 12)):
    """
    per_replicate_df: the raw per-replicate DataFrame (e.g. qsense_rotated_df)
        with columns: energy_error, adaptive_sampling_scorer,
        adaptive_n_rounds, en_bandit_window, method_key, shots
    rounds: adaptive_n_rounds values to contrast, 2 or more, low to high --
        the first (lowest) is the reference every other level is compared
        against. Defaults to the FCI-cost-rotation sweep's grid; pass
        (3, 9, 15) for the DMRG-cost-rotation sweep
        (notebooks/fe2s2_0-9_dmrg_rotated.ipynb).
    """
    import statsmodels.formula.api as smf

    apply_style()

    SCORERS = ["en", "en_bandit_block", "en_bandit_loo"]
    ROUNDS  = list(rounds)
    r_ref   = ROUNDS[0]
    r_others = ROUNDS[1:]
    W       = 3
    SENSETS = ["0-2-4-6-8-10", "6-8-10"]

    SCORER_LABELS = {
        "en":              "Exact PT",
        "en_bandit_block": "Full Batch Leave-out rediagonalization",
        "en_bandit_loo":   "deflated PT estimator",
    }
    SCORER_COLORS = {
        "en":              CB_VERMIL,
        "en_bandit_block": CB_BLUE,
        "en_bandit_loo":   CB_GREEN,
    }

    # ── Assemble analysis data ────────────────────────────────────────
    frames = []
    for scorer in SCORERS:
        m = ((per_replicate_df["adaptive_sampling_scorer"] == scorer) &
             (per_replicate_df["adaptive_n_rounds"].isin(ROUNDS)) &
             (per_replicate_df["energy_error"] > 0))
        if scorer != "en":
            m &= per_replicate_df["en_bandit_window"] == W
        frames.append(per_replicate_df[m].copy())

    rdf = pd.concat(frames, ignore_index=True)
    rdf["senset"] = rdf["method_key"].str.extract(r"_senset([\d\-]+)$")[0]
    rdf = rdf[rdf["senset"].isin(SENSETS)].copy()

    rdf["log_error"] = np.log(rdf["energy_error"])
    rdf["log_shots"] = np.log(rdf["shots"])
    rdf["scorer"]    = rdf["adaptive_sampling_scorer"].astype("category")
    rdf["rounds"]    = rdf["adaptive_n_rounds"].astype(int).astype("category")
    rdf["senset_f"]  = rdf["senset"].astype("category")

    # ── Fit interaction model ─────────────────────────────────────────
    # Patsy handles any number of non-reference `rounds` levels natively --
    # one dummy (and one scorer-interaction dummy) per level in r_others,
    # all relative to the same reference r_ref.
    formula = ("log_error ~ C(scorer, Treatment(reference='en'))"
               f" * C(rounds, Treatment(reference={r_ref}))"
               " + C(senset_f) + log_shots")
    model = smf.ols(formula, data=rdf).fit()

    # Use the model's variance-covariance matrix to get proper CIs
    # for the linear combination (main + interaction)
    vcov = model.cov_params()

    # ── Extract, per scorer AND per non-reference round level, the total
    # fold change vs the reference round -- one row per (scorer, r_other)
    # pair, so e.g. R=15/R=3 and R=9/R=3 are both visible per scorer. ─────
    plot_data = []
    for scorer in SCORERS:
        for r_other in r_others:
            rounds_main = f"C(rounds, Treatment(reference={r_ref}))[T.{r_other}]"
            base_gamma = model.params[rounds_main]
            if scorer == "en":
                gamma_total = base_gamma
                # CI from the main effect alone
                se = np.sqrt(vcov.loc[rounds_main, rounds_main])
            else:
                int_name = (f"C(scorer, Treatment(reference='en'))[T.{scorer}]"
                            f":C(rounds, Treatment(reference={r_ref}))[T.{r_other}]")
                gamma_int = model.params.get(int_name, 0.0)
                gamma_total = base_gamma + gamma_int
                # SE of the sum: Var(a+b) = Var(a) + Var(b) + 2Cov(a,b)
                var_sum = (vcov.loc[rounds_main, rounds_main]
                           + vcov.loc[int_name, int_name]
                           + 2 * vcov.loc[rounds_main, int_name])
                se = np.sqrt(var_sum)

            fold = np.exp(gamma_total)
            ci_lo = np.exp(gamma_total - 1.96 * se)
            ci_hi = np.exp(gamma_total + 1.96 * se)

            plot_data.append(dict(
                scorer=scorer, r_other=r_other,
                label=f"{SCORER_LABELS[scorer]} (R={r_other})",
                color=SCORER_COLORS[scorer],
                fold=fold, ci_lo=ci_lo, ci_hi=ci_hi,
            ))

    # ── Plot ──────────────────────────────────────────────────────────
    fig, ax = plt.subplots(figsize=(5, max(3, 0.6 * len(plot_data))))

    y_positions = list(range(len(plot_data)))[::-1]  # top to bottom
    for yi, d in zip(y_positions, plot_data):
        ax.errorbar(d["fold"], yi,
                    xerr=[[d["fold"] - d["ci_lo"]], [d["ci_hi"] - d["fold"]]],
                    fmt="o", color=d["color"], ms=7, capsize=4,
                    elinewidth=1.5, capthick=1.5, zorder=3)

    ax.axvline(1.0, color="grey", ls="--", lw=0.8, zorder=1)

    # Shade regions
    xlims = ax.get_xlim()
    ax.axvspan(xlims[0], 1.0, alpha=0.04, color=CB_GREEN, zorder=0)
    ax.axvspan(1.0, xlims[1], alpha=0.04, color=CB_VERMIL, zorder=0)
    ax.set_xlim(xlims)

    ax.text(0.98, -0.6, "more rounds help", ha="right", fontsize=7,
            color=CB_GREEN, style="italic", transform=ax.get_xaxis_transform())
    ax.text(1.02, -0.6, "more rounds hurt", ha="left", fontsize=7,
            color=CB_VERMIL, style="italic", transform=ax.get_xaxis_transform())

    ax.set_yticks(y_positions)
    ax.set_yticklabels([d["label"] for d in plot_data])
    ax.set_xlabel(rf"Energy error fold change vs.\ $R{{=}}{r_ref}$")
    ax.set_title(r"[2Fe–2S] — rounds effect by scorer", fontsize=11)

    # Annotate with numeric values
    for yi, d in zip(y_positions, plot_data):
        ax.annotate(f"{d['fold']:.2f}×",
                    xy=(d["ci_hi"] + 0.02, yi), va="center", fontsize=8,
                    color=d["color"])

    fig.tight_layout()
    fig.savefig(f"{save_stem}.pdf", dpi=300, bbox_inches="tight")
    fig.savefig(f"{save_stem}.png", dpi=300, bbox_inches="tight")
    plt.show()
    print(f"Saved {save_stem}.{{pdf,png}}")
