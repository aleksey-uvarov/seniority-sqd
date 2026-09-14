"""
Visualize the CSF/pair-excitation coverage and rotation-angle (theta) landscape
captured by main.py's --export_pair_amplitudes, for the ROHF5/BROKEN/EN/
FFP_SIDECAR/EN-CSF Fe2S2 10e/10o comparison (all_sectors senset: seniority
0..10).

Reads the CSVs written by the investigation run in this same directory
(experiments/Fe2S2_pair_amplitude_investigation/{rohf5,broken,en,ffp_sidecar,en_csf}/all_sectors/).
All five are on the same Hamiltonian, fe2s2_10e10o_casscf_FCIDUMP_20260827.

en_csf/ was added later than the other four and its table is dated in the
filename (..._20260909.csv); it originates from
export_fe2s2_CASSCF_orbitals_en_per_csf_orbene_theta_diagnostics_local.sh,
copied here so every condition this figure needs lives in one tree.

EN-CSF (--pair_amplitude_source en-csf, see per_csf_thetas.py) is the only
condition whose theta is BOUNDED: it computes a separate angle per (CSF,i,a)
from two Epstein-Nesbet coefficients and passes the ratio through arctan, so
|theta| < pi/2 by construction. Every MP2-based condition here feeds the raw
amplitude to expm() as an angle with nothing capping it -- which is why ROHF5
reaches 541 rad and FFP_SIDECAR 30 rad in panel (c), values that are
meaningless modulo 2*pi. That contrast is the main thing panel (c) now shows.

Schema note: the four original CSVs carry 7 columns; the EN-CSF one carries 15
(c1, c2, tier and four energies were added with the en-csf work). Everything
here reads by column NAME, so both load unchanged.

Produces one 3-panel figure:
  (a) number of CSFs per seniority
  (b) number of selected pair-excitations per seniority, by condition
      (ROHF5/BROKEN/FFP_SIDECAR select identical pairs -- coverage is
      orbene-independent, see the investigation writeup -- so the three MP2
      conditions are combined into a single series; EN is shown separately)
  (c) |theta| distribution per seniority, by condition, all five shown
      separately (log scale -- amplitudes span 7+ orders of magnitude, and
      this is where the conditions actually diverge), with the pi/2 line
      marked since only EN-CSF is bounded by it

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
    """The all_sectors selection table for one condition.

    Fails loudly on a missing condition rather than silently dropping it from
    the figure -- a five-condition comparison that quietly renders four is
    worse than no figure.
    """
    hits = sorted(glob.glob(f"{BASE}/{cond}/{SENSET}/csf_pair_selection_*.csv"))
    if not hits:
        raise FileNotFoundError(
            f"No selection CSV for condition '{cond}' under "
            f"{BASE}/{cond}/{SENSET}/. Expected csf_pair_selection_*.csv.")
    return pd.read_csv(hits[-1])


rohf5 = load("rohf5")
broken = load("broken")
en = load("en")
ffp_sidecar = load("ffp_sidecar")
en_csf = load("en_csf")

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
# EN-CSF draws from the MP2 pool (only pool MEMBERSHIP matters to it -- the
# amplitudes are re-derived per CSF), so its coverage is identical to the MP2
# series. Plotted anyway to make that agreement visible rather than asserted.
encsf_pairs_by_sen = en_csf.groupby("seniority").size().reindex(SENIORITIES, fill_value=0)

# Panel (c): |theta| by seniority and condition -- all four, since this is
# exactly where they diverge (coverage doesn't).
rohf5["condition"] = "ROHF5"
broken["condition"] = "BROKEN"
en["condition"] = "EN"
ffp_sidecar["condition"] = "gen Fock diagonal(CASSCF-1RDM)"
en_csf["condition"] = "EN-CSF"
all_theta = pd.concat([rohf5, broken, en, ffp_sidecar, en_csf], ignore_index=True)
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
_series = [("MP2 (ROHF5 = BROKEN = gen Fock diagonal(CASSCF-1RDM) )", mp2_pairs_by_sen, CB_VERMIL),
           ("EN", en_pairs_by_sen, CB_BLUE),
           ("EN-CSF", encsf_pairs_by_sen, "black")]
w = 0.8 / len(_series)
for _i, (_lab, _vals, _col) in enumerate(_series):
    ax.bar(x + (_i - (len(_series) - 1) / 2) * w, _vals.values, width=w * 0.92,
           color=_col, edgecolor="black", linewidth=0.6, label=_lab)
ax.set_xticks(x)
ax.set_xticklabels([str(s) for s in SENIORITIES])
ax.set_xlabel("seniority")
ax.set_ylabel("# selected pair-excitations")
ax.set_title("Selected pairs per seniority, by condition")
ax.legend(fontsize=8, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=1)

# --- Panel (c) ---
ax = axes[2]
panel_label(ax, "c")
condition_colors = {"ROHF5": CB_VERMIL, "BROKEN": "grey",
                    "gen Fock diagonal(CASSCF-1RDM)": CB_GREEN, "EN": CB_BLUE,
                    "EN-CSF": "black"}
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
# pi/2 is EN-CSF's hard bound (arctan); every other condition uses the raw
# amplitude as an angle and is unbounded -- ROHF5 reaches 541 rad here.
ax.axhline(np.pi / 2, ls="--", lw=0.9, color="red", zorder=0)
ax.text(0.01, np.pi / 2 * 1.25, r"$\pi/2$  (EN-CSF bound)", fontsize=7, color="red",
        transform=ax.get_yaxis_transform())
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

# Numbers behind the figure, so the caption never has to be trusted blind.
print("\n|theta| summary (rad):")
for _c in condition_colors:
    _a = all_theta.loc[all_theta.condition == _c, "abs_theta"]
    print(f"  {_c:32s} n={len(_a):5d}  p50={_a.median():.4g}  p99={_a.quantile(.99):.4g}  max={_a.max():.4g}")

fig.suptitle("Fe$_2$S$_2$ 10e/10o pair-amplitude investigation -- all_sectors senset "
             "(seniority 0-10), 5 conditions",
              fontsize=12, y=1.03)
fig.tight_layout()

out_stem = os.path.join(BASE, "pair_amplitude_investigation_summary")
fig.savefig(out_stem + ".png", dpi=200, bbox_inches="tight")
fig.savefig(out_stem + ".pdf", bbox_inches="tight")
print(f"Saved {out_stem}.png / .pdf")
