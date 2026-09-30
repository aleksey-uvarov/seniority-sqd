"""
Compare the pair-rotation angles theta of different angle sources on N2 10o/10e.

Reads main.py's --export_pair_amplitudes CSVs (csf_pair_selection_*.csv) and
draws, per geometry:
  (a) a box plot of theta per source,
  (b) one log-count histogram of theta per source, with its tier split.
Outputs: pair_amplitude_comparison_<mol>.{png,pdf} and pair_amplitude_comparison_summary.csv
(the older pair_amplitude_investigation_summary_* files are left untouched).

To add a source, add a line to SOURCES: label -> (glob relative to this folder,
colour, hatch). Sources whose CSV is missing are skipped with a message; the
CSVs only exist after a warm-up run that MISSED the UCSF cache.

The previous (six-panel) version of this script is kept as
visualize_pair_amplitudes_n2_legacy.py.
"""

import glob
import os
import sys

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "notebooks"))
from plot_style import apply_style, panel_label, CB_PURPLE, CB_VERMIL, CB_BLUE, CB_GREEN  # noqa: E402

WARMUP = "../_cache_warmup"
GEOMETRIES = {"n2_1_10": "1.10 Å", "n2_1_50": "1.50 Å", "n2_2_50": "2.50 Å"}

SOURCES = {
    "MP2":                    (f"{WARMUP}/HF_orbitals_{{mol}}/Results_*/csf_pair_selection_*.csv", CB_PURPLE, "xx"),
    "EN-CSF, 09-22 export":   ("csf_pair_selection_{mol}_*ampen-csf*.csv", CB_VERMIL, ""),
    "EN-CSF, current":        (f"{WARMUP}/HF_orbitals_en_csf_sen0_ref_{{mol}}/Results_*/csf_pair_selection_*.csv", CB_BLUE, "//"),
    "EN-CSF, current, stable RHF": (f"{WARMUP}/stable_HF_orbitals_en_csf_sen0_ref_{{mol}}/Results_*/csf_pair_selection_*.csv", CB_GREEN, ".."),
}


def load(pattern, mol):
    hits = sorted(glob.glob(os.path.join(HERE, pattern.format(mol=mol))))
    return pd.read_csv(hits[-1]) if hits else None


def tier_text(df):
    counts = df["tier"].value_counts()
    return " / ".join(f"{t} {counts[t]}" for t in ["direct", "donor", "discarded", "pool"] if t in counts)


apply_style()
plt.rcParams.update({"font.size": 9, "axes.labelsize": 10, "xtick.labelsize": 8, "ytick.labelsize": 8})
summary = []

for mol, geom in GEOMETRIES.items():
    tables = {}
    for label, (pattern, _c, _h) in SOURCES.items():
        df = load(pattern, mol)
        if df is None:
            print(f"[skip] {mol}: no CSV for '{label}'")
        else:
            tables[label] = df
    if not tables:
        continue

    n = len(tables)
    fig = plt.figure(figsize=(7.0, 1.3 * n + 1.6))
    gs = fig.add_gridspec(n, 2, width_ratios=[1, 1.15], hspace=0.2, wspace=0.3)
    ax_box = fig.add_subplot(gs[:, 0])
    ax_hist = [fig.add_subplot(gs[k, 1]) for k in range(n)]
    panel_label(ax_box, "a")
    panel_label(ax_hist[0], "b", x=-0.2, y=1.3)

    # (a) box plot
    bp = ax_box.boxplot([df["theta"] for df in tables.values()], widths=0.55, patch_artist=True,
                        flierprops=dict(marker="o", ms=2.5, alpha=0.4, markeredgewidth=0),
                        medianprops=dict(color="k", lw=1))
    for box, fl, label in zip(bp["boxes"], bp["fliers"], tables):
        _p, color, hatch = SOURCES[label]
        box.set(facecolor=color, alpha=0.55, hatch=hatch, edgecolor=color)
        fl.set_markerfacecolor(color)
    ax_box.set_xticks(range(1, n + 1), [lab.replace(", ", "\n") for lab in tables], fontsize=7.5)
    ax_box.tick_params(axis="x", which="minor", bottom=False)
    ax_box.axhline(0, color="grey", ls="--", lw=0.6)
    ax_box.set_ylabel(r"$\theta$ (rad)")

    # (b) one histogram per source
    bins = np.linspace(-np.pi / 2, np.pi / 2, 73)
    for ax, (label, df) in zip(ax_hist, tables.items()):
        _p, color, hatch = SOURCES[label]
        ax.hist(df["theta"].clip(-np.pi / 2, np.pi / 2), bins=bins, histtype="stepfilled",
                alpha=0.45, color=color, edgecolor=color, hatch=hatch, lw=0.6)
        ax.set_yscale("log")
        ax.set_ylim(0.7, 5e3)
        ax.set_xlim(-np.pi / 2, np.pi / 2)
        ax.minorticks_off()
        ax.text(0.02, 0.95, f"{label}  (mean |θ| = {df['theta'].abs().mean():.3f})\n{tier_text(df)}",
                transform=ax.transAxes, fontsize=7, va="top")
        if ax is not ax_hist[-1]:
            ax.tick_params(labelbottom=False)
        summary.append({"geometry": mol, "source": label, "n_rows": len(df),
                        **df["tier"].value_counts().to_dict(),
                        "mean_abs_theta": df["theta"].abs().mean(),
                        "max_abs_theta": df["theta"].abs().max()})
    ax_hist[-1].set_xlabel(r"$\theta$ (rad)")
    ax_hist[n // 2].set_ylabel("count of (CSF, $i$, $a$)")

    fig.suptitle(f"Pair-rotation angles, N$_2$ 10o10e at {geom} (seniorities 0–6)", fontsize=10, y=0.995)
    out = os.path.join(HERE, f"pair_amplitude_comparison_{mol}")
    fig.savefig(out + ".png", dpi=300, bbox_inches="tight")
    fig.savefig(out + ".pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out}.png / .pdf")

summary = pd.DataFrame(summary).fillna(0)
summary.to_csv(os.path.join(HERE, "pair_amplitude_comparison_summary.csv"), index=False)
print(summary.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
