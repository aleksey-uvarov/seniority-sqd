"""
plot_adaptive.py
────────────────
Pure rendering for adaptive-sampling convergence figures.

This module receives *pre-aggregated* data (from data_prep.aggregate_for_plot)
and style configuration (from plot_style) — it does zero data wrangling.

Public API
----------
    plot_convergence_faceted(agg_df, ...)   →  (fig, axes)
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from plot_style import (
    apply_style,
    BASELINE_STYLES,
    ADAPTIVE_FAMILY_STYLES,
    method_style,
    panel_label,
    chem_accuracy_handle,
    CHEM_ACCURACY_HA,
    CB_VERMIL,
    COL_WIDTH,
    ROW_HEIGHT,
)


# ═══════════════════════════════════════════════════════════════════════════════
# Style lookup  (maps the structured columns to visual properties)
# ═══════════════════════════════════════════════════════════════════════════════

def _get_style(row) -> dict:
    """Resolve visual style for a single aggregated row."""
    label = row["method_label"]
    if label in BASELINE_STYLES:
        return BASELINE_STYLES[label]
    return method_style(row["scorer"], row["approx_type"])


# ═══════════════════════════════════════════════════════════════════════════════
# Main faceted convergence plot
# ═══════════════════════════════════════════════════════════════════════════════

def plot_convergence_faceted(
    agg_df,
    x_label: str = "Slater determinants (post-split)",
    y_label: str = r"|$\Delta E$| (Ha)",
    suptitle: str = "",
    save_stem: Optional[str] = None,
    error_bar: str = "std",          # "std" | "sem"
    show_chem_accuracy: bool = True,
) -> Tuple[plt.Figure, np.ndarray]:
    """Render an n_rounds × geometry faceted convergence plot.

    Parameters
    ----------
    agg_df : DataFrame
        Output of ``data_prep.aggregate_for_plot``.  Must contain:
        x_mean, y_mean, y_std, y_sem, geometry_label, pretty_title,
        adaptive_n_rounds, method_label, scorer, approx_type, is_baseline.
    x_label, y_label : str
        Axis labels (LaTeX OK via raw strings).
    suptitle : str
        Figure super-title.
    save_stem : str or None
        If provided, saves ``{save_stem}.pdf`` and ``{save_stem}.png``.
    error_bar : str
        Which uncertainty column to use for y error bars.
    show_chem_accuracy : bool
        Whether to draw the 1 kcal/mol reference line.

    Returns
    -------
    (fig, axes)  so callers can further customize.
    """
    apply_style()

    # ── Determine grid dimensions ─────────────────────────────────────────
    geometries = sorted(agg_df["geometry_label"].unique())
    n_rounds_vals = sorted(
        agg_df.loc[agg_df["adaptive_n_rounds"].notna(), "adaptive_n_rounds"]
        .unique()
    )
    if not n_rounds_vals:
        raise ValueError("No adaptive_n_rounds values found in data.")

    n_cols = len(geometries)
    n_rows = len(n_rounds_vals)

    # ── Pretty-title lookup ───────────────────────────────────────────────
    title_map = (
        agg_df[["geometry_label", "pretty_title"]]
        .drop_duplicates()
        .set_index("geometry_label")["pretty_title"]
        .to_dict()
    )

    # ── Separate baselines (injected into every row) ──────────────────────
    df_baselines = agg_df[agg_df["is_baseline"]].copy()
    df_adaptive  = agg_df[~agg_df["is_baseline"]].copy()

    # ── Method ordering: baselines first, then adaptive sorted ────────────
    method_order = (
        sorted(df_baselines["method_label"].unique())
        + sorted(df_adaptive["method_label"].unique())
    )

    # ── Create figure ─────────────────────────────────────────────────────
    fig, axes = plt.subplots(
        n_rows, n_cols,
        figsize=(COL_WIDTH * n_cols, ROW_HEIGHT * n_rows),
        sharey=True,
        squeeze=False,
    )

    # Track unique legend entries (method_label → handle)
    legend_entries = {}
    yerr_col = "y_sem" if error_bar == "sem" else "y_std"

    for row_idx, n_rounds in enumerate(n_rounds_vals):
        df_round = df_adaptive[
            df_adaptive["adaptive_n_rounds"] == n_rounds
        ]
        # Each panel sees this round's adaptive data + all baselines
        df_panel_pool = pd.concat([df_round, df_baselines], ignore_index=True)

        for col_idx, geom in enumerate(geometries):
            ax = axes[row_idx, col_idx]
            df_geom = df_panel_pool[df_panel_pool["geometry_label"] == geom]

            # Panel label: (a), (b), (c), …
            if n_rows * n_cols > 1:
                idx = row_idx * n_cols + col_idx
                panel_label(ax, chr(ord("a") + idx))

            for meth in method_order:
                sub = df_geom[df_geom["method_label"] == meth].sort_values("x_mean")
                if sub.empty:
                    continue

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

            # ── Chemical accuracy reference ───────────────────────────────
            if show_chem_accuracy:
                ax.axhline(
                    y=CHEM_ACCURACY_HA,
                    color=CB_VERMIL,
                    linestyle=":",
                    linewidth=0.9,
                    zorder=1,
                )

            # ── Axis formatting ───────────────────────────────────────────
            ax.set_xscale("log")
            ax.set_yscale("log")

            # Bottom row gets x-label
            if row_idx == n_rows - 1:
                ax.set_xlabel(x_label)

            # Left column gets y-label with n_rounds annotation
            if col_idx == 0:
                rounds_tag = f"$n_{{\\mathrm{{rounds}}}}={int(n_rounds)}$\n"
                ax.set_ylabel(rounds_tag + y_label)

            # Top row gets geometry title
            if row_idx == 0:
                ax.set_title(title_map.get(geom, geom))

    # ── Shared figure legend ──────────────────────────────────────────────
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
        fontsize=8,
        frameon=False,
        handlelength=2.0,
        columnspacing=1.5,
    )

    if suptitle:
        fig.suptitle(suptitle, fontweight="bold")

    fig.tight_layout()

    # ── Save ──────────────────────────────────────────────────────────────
    if save_stem:
        stem = Path(save_stem)
        fig.savefig(stem.with_suffix(".pdf"), dpi=300, bbox_inches="tight")
        fig.savefig(stem.with_suffix(".png"), dpi=300, bbox_inches="tight")

    return fig, axes
