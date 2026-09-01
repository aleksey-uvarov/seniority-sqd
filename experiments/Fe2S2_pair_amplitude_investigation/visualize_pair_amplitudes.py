"""
Visualize the CSF/pair-excitation coverage and rotation-angle (theta) landscape
captured by main.py's --export_pair_amplitudes, for the ROHF5/BROKEN/EN/
FFP_SIDECAR Fe2S2 10e/10o comparison (all_sectors senset: seniority 0..10).

Reads the CSVs written by the investigation run in this same directory
(experiments/Fe2S2_pair_amplitude_investigation/{rohf5,broken,en,ffp_sidecar}/all_sectors/)
and produces one 3-panel figure:
  (a) number of CSFs per seniority
  (b) number of selected pair-excitations per seniority, by condition
      (ROHF5/BROKEN/FFP_SIDECAR select identical pairs -- coverage is
      orbene-independent, see the investigation writeup -- so the three MP2
      conditions are combined into a single series; EN is shown separately)
  (c) |theta| distribution per seniority, by condition, all four shown
      separately (log scale -- amplitudes span 7+ orders of magnitude, and
      this is where the conditions actually diverge)

ffp_recompute (an FCI-based generalized-Fock proxy, orbene_source="recompute")
was deliberately removed from the codebase and this comparison: it paid the
same "uses exact FCI" cost as a real sidecar while measurably underperforming
one (~87% vs ~97% sign agreement with an independent legitimate source; see
the investigation writeup). ffp_sidecar (the true-CASSCF-1RDM-based
generalized Fock diagonal, loaded from an actual saved sidecar) replaces it
here as the fourth condition.
"""

import sys
import os

sys.path.insert(0, os.path.abspath("../../notebooks"))
sys.path.insert(0, os.path.abspath("../.."))

import glob
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from plot_style import apply_style, CB_SKY, CB_VERMIL, CB_BLUE, CB_GREEN, panel_label
from main import CSFs

apply_style()

BASE = os.path.dirname(os.path.abspath(__file__))
SENSET = "all_sectors"
SENIORITIES = [0, 2, 4, 6, 8, 10]


def load(cond):
    f = glob.glob(f"{BASE}/{cond}/{SENSET}/csf_pair_selection_*.csv")[0]
    return pd.read_csv(f)


rohf5 = load("rohf5")
broken = load("broken")
en = load("en")
ffp_sidecar = load("ffp_sidecar")

# Panel (a): CSFs per seniority. NOT derived from the selection CSVs -- a CSF
# with zero selected pairs never appears as a row there at all (true for the
# single seniority-10 CSF even under MP2, which has zero applicable pairs --
# see the coverage table earlier in this investigation), which would silently
# undercount it. Get the authoritative count straight from CSFs() instead.
n_csf_by_sen = pd.Series(
    {sen: len(CSFs(10, 10, 0, 9, max_seniority=sen, l_pair_ex=False,
                   l_single_spin_coupling=True, seniorities=[sen])[0])
     for sen in SENIORITIES}
).reindex(SENIORITIES, fill_value=0)

# Panel (b): selected pair-excitation counts per seniority. MP2 coverage is
# orbene-independent (confirmed: ROHF5/BROKEN/FFP_SIDECAR select identical
# (csf,i,a) triples), so any one of the three MP2 conditions represents all
# three here.
mp2_pairs_by_sen = rohf5.groupby("seniority").size().reindex(SENIORITIES, fill_value=0)
en_pairs_by_sen = en.groupby("seniority").size().reindex(SENIORITIES, fill_value=0)

# Panel (c): |theta| by seniority and condition -- all four, since this is
# exactly where they diverge (coverage doesn't).
rohf5["condition"] = "ROHF5"
broken["condition"] = "BROKEN"
en["condition"] = "EN"
ffp_sidecar["condition"] = "gen Fock diagonal(CASSCF-1RDM)"
all_theta = pd.concat([rohf5, broken, en, ffp_sidecar], ignore_index=True)
all_theta["abs_theta"] = all_theta["theta"].abs().clip(lower=1e-14)  # avoid log(0)

fig, axes = plt.subplots(1, 3, figsize=(16, 4.2))

# --- Panel (a) ---
ax = axes[0]
panel_label(ax, "a")
ax.bar([str(s) for s in SENIORITIES], n_csf_by_sen.values, color=CB_SKY, edgecolor="black", linewidth=0.6)
for x, v in enumerate(n_csf_by_sen.values):
    ax.text(x, v, f"{v}", ha="center", va="bottom", fontsize=8)
ax.set_xlabel("seniority")
ax.set_ylabel("# CSFs")
ax.set_title("CSFs per seniority (full 0-10 space)")

# --- Panel (b) ---
ax = axes[1]
panel_label(ax, "b")
x = np.arange(len(SENIORITIES))
w = 0.35
ax.bar(x - w / 2, mp2_pairs_by_sen.values, width=w, color=CB_VERMIL, edgecolor="black",
       linewidth=0.6, label="MP2 (ROHF5 = BROKEN = gen Fock diagonal(CASSCF-1RDM) )")
ax.bar(x + w / 2, en_pairs_by_sen.values, width=w, color=CB_BLUE, edgecolor="black",
       linewidth=0.6, label="EN")
ax.set_xticks(x)
ax.set_xticklabels([str(s) for s in SENIORITIES])
ax.set_xlabel("seniority")
ax.set_ylabel("# selected pair-excitations")
ax.set_title("Selected pairs per seniority, by condition")
ax.legend(fontsize=8, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=1)

# --- Panel (c) ---
ax = axes[2]
panel_label(ax, "c")
condition_colors = {"ROHF5": CB_VERMIL, "BROKEN": "grey", "gen Fock diagonal(CASSCF-1RDM)": CB_GREEN, "EN": CB_BLUE}
box_w = 0.19
n_cond = len(condition_colors)
offsets = {name: (i - (n_cond - 1) / 2) * box_w for i, name in enumerate(condition_colors)}
for cond, color in condition_colors.items():
    data = []
    positions = []
    for i, sen in enumerate(SENIORITIES):
        vals = all_theta.loc[(all_theta.condition == cond) & (all_theta.seniority == sen), "abs_theta"]
        if len(vals):
            data.append(vals.values)
            positions.append(i + offsets[cond])
    if data:
        bp = ax.boxplot(data, positions=positions, widths=box_w * 0.9, patch_artist=True,
                         showfliers=False, whis=(5, 95))
        for box in bp["boxes"]:
            box.set(facecolor=color, alpha=0.6, edgecolor="black", linewidth=0.6)
        for med in bp["medians"]:
            med.set(color="black", linewidth=1.1)
ax.set_yscale("log")
ax.set_xticks(range(len(SENIORITIES)))
ax.set_xticklabels([str(s) for s in SENIORITIES])
ax.set_xlabel("seniority")
ax.set_ylabel("|theta| (rotation angle, rad)")
ax.set_title("Selected-pair |theta| distribution")
legend_handles = [plt.Rectangle((0, 0), 1, 1, facecolor=c, alpha=0.6, edgecolor="black", linewidth=0.6)
                   for c in condition_colors.values()]
ax.legend(legend_handles, condition_colors.keys(), fontsize=8, frameon=False,
          loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=2)

fig.suptitle("Fe$_2$S$_2$ 10e/10o pair-amplitude investigation -- all_sectors senset (seniority 0-10)",
              fontsize=12, y=1.03)
fig.tight_layout()

out_stem = os.path.join(BASE, "pair_amplitude_investigation_summary")
fig.savefig(out_stem + ".png", dpi=200, bbox_inches="tight")
fig.savefig(out_stem + ".pdf", bbox_inches="tight")
print(f"Saved {out_stem}.png / .pdf")
