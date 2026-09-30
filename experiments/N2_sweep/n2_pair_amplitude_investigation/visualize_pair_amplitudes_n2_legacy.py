"""
Visualize the CSF/pair-excitation coverage and rotation-angle (theta) landscape
captured by main.py's --export_pair_amplitudes, for N2 10o/10e's en-csf
psi_ref condition -- the diagonalized full-seniority-0 CSF space
(--theta_ref_seniority 0, "sen0-diag") -- vs. plain MP2
(pair_amplitude_source=mp2, main.py's default) as the reference-free baseline
en-csf is ultimately being compared against.

Sibling of experiments/Fe2S2_pair_amplitude_investigation/visualize_pair_amplitudes.py
(same panel layout, same column schema), adapted for:
  - 2 conditions instead of 5 (no separate ROHF5/BROKEN/FFP_SIDECAR/EN split
    -- this is specifically about en-csf vs. its reference-free baseline, not
    a full orbene_source sweep). The former 3rd condition here, the literal
    HF/Aufbau determinant (--theta_ref_hf), is DROPPED: the self-reference
    fix (per_csf_thetas.py, see docs/en_csf_theta_selfref_investigation_handoff.md)
    made --theta_ref_hf numerically IDENTICAL to --theta_ref_seniority 0 for
    canonical-HF-ordered orbitals, so it is redundant with sen0-diag and
    --theta_ref_hf is now deprecated in main.py.
  - seniorities 0,2,4,6 instead of 0..10 (this active space's CSFs were only
    ever generated up to --max-seniority 6, matching every other N2 script
    in this family).
  - 3 geometries (n2_1_10, n2_1_50, n2_2_50) instead of one Hamiltonian --
    one figure PER geometry, since (unlike the Fe2S2 investigation) the
    comparison here is also about how en-csf's tier split diverges as N2
    dissociates.

Reads the CSVs written by warmup_n2_HF_orbitals_{cache,en_csf_sen0_ref_cache}_local.sh
(both baked in --export-pair-amplitudes; see those scripts' comments on why
this only works on a cache MISS, i.e. only from a from-scratch warm-up run):

    experiments/N2_sweep/_cache_warmup/HF_orbitals_en_csf_sen0_ref_<mol>/Results_*/csf_pair_selection_*.csv
    experiments/N2_sweep/_cache_warmup/HF_orbitals_<mol>/Results_*/csf_pair_selection_*.csv

The two sources do NOT share one fixed column count: en-csf's export carries
c1/c2/their zero-reasons/four energies/readable occupation strings that MP2's
export leaves out (MP2 has no psi_ref, no per-CSF tier ladder -- every row is
tier="pool", meaning "the shared pool amplitude was used", a different sense
of "pool" than en-csf's own pool/discarded tiers -- see per_csf_thetas.py's
TIER_POOL vs TIER_DISCARDED). Both still share seniority/i/a/theta/c1/c2/tier
by NAME, which is all this script reads, so pd.concat's NaN-padding of the
columns one side lacks is harmless.

Like Fe2S2's en-csf condition, theta here is BOUNDED (|theta| < pi/2 by
construction: it is atan2 of an EN-coefficient ratio, see per_csf_thetas.py),
so there is no multi-order-of-magnitude/unbounded-amplitude story here the
way there is for the MP2-fed conditions in the Fe2S2 investigation -- the
interesting contrast for N2 is in the direct/donor/leftover TIER split
(panel b) and how the theta distributions differ once psi_ref actually
couples to most of the space.

Six panels per geometry: (a) CSFs per seniority, (b) direct/donor tier split
(against a "considered" ceiling -- see panel b's own comment for why the
leftover tier isn't its own bar), (c) |theta| distribution, (d)/(e) |c1|/|c2|
distribution (DIRECT tier only -- donor/leftover carry c1=c2=0 by
construction, see per_csf_thetas.py's tier ladder, so including them would
just be a delta spike at zero), and (f) pair-excitation coverage: the actual
(CSF,i,a) triples selected vs. the theoretical maximum (pool size x total
CSFs) -- most of that maximum is never reached, since a given pool pair only
applies to a CSF where i is doubly-occupied and a is empty in THAT CSF's own
occupation pattern.
"""

import sys
import os

sys.path.insert(0, os.path.abspath("../../../notebooks"))
sys.path.insert(0, os.path.abspath("../../.."))

import glob
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from plot_style import apply_style, CB_SKY, CB_VERMIL, CB_BLUE, CB_GREEN, panel_label
from main import CSFs

apply_style()

BASE = os.path.dirname(os.path.abspath(__file__))
WARMUP_DIR = os.path.abspath(os.path.join(BASE, "..", "_cache_warmup"))
GEOMETRIES = ["n2_1_10", "n2_1_50", "n2_2_50"]
SENIORITIES = [0, 2, 4, 6]
# "pool" and "discarded" are BOTH "leftover, no direct/donor signal" tiers,
# just from different sources with different meanings (see per_csf_thetas.py:
# TIER_POOL is "used the shared pool amplitude" -- always true for MP2, only
# true for en-csf when --supplement_en_by_mp2 is opted in; TIER_DISCARDED is
# en-csf's actual default leftover, theta=0.0, no rotation applied at all).
# Both are listed here so the final numeric summary's tier_counts reindex
# below counts whichever one a given condition actually uses, rather than
# silently dropping en-csf's "discarded" rows because only "pool" was listed.
TIERS = ["direct", "donor", "pool", "discarded"]
INFORMED_TIERS = ("direct", "donor")
# Display-only relabeling for panel b's legend (which only ever looks up
# "direct"/"donor" -- see INFORMED_TIERS -- so the other two entries here are
# unused in practice, kept only for completeness/documentation).
TIER_DISPLAY = {"direct": "direct", "donor": "donor",
                 "pool": "pool (MP2-amplitude-sourced)", "discarded": "discarded"}

# Each condition's warm-up output dir, as a template with a {mol} placeholder.
# sen0-diag (pair_amplitude_source=en-csf, --theta_ref_seniority 0) uses
# warmup_n2_HF_orbitals_en_csf_sen0_ref_cache_local.sh's naming scheme
# ("HF_orbitals_en_csf_sen0_ref_<mol>"); plain MP2 (pair_amplitude_source=mp2,
# main.py's default -- no psi_ref at all, no per-CSF tier ladder) uses the
# UNRELATED, older naming scheme from warmup_n2_HF_orbitals_cache_local.sh
# ("HF_orbitals_<mol>", no "en_csf" infix). MP2 is included here as the
# reference-free baseline en-csf's angles are ultimately being compared
# against -- see docs/full_rant_on_PT_angles.tex.
CONDITIONS = {
    "sen0-diag":   ("HF_orbitals_en_csf_sen0_ref_{mol}", CB_BLUE),
    "MP2":         ("HF_orbitals_{mol}", CB_GREEN),
}


def load(mol_name, dir_template):
    """The exported selection table for one (geometry, condition) pair.

    Fails loudly on a missing file rather than silently dropping it -- a
    multi-condition comparison that quietly renders a subset is worse than no
    figure. Re-run the corresponding warm-up script (with the UCSF cache
    entry cleared, so --export-pair-amplitudes actually fires) if this raises
    -- warmup_n2_HF_orbitals_en_csf_*_ref_cache_local.sh for the two en-csf
    conditions, warmup_n2_HF_orbitals_export_pair_amplitudes_local.sh for MP2.
    """
    dir_name = dir_template.format(mol=mol_name)
    hits = sorted(glob.glob(f"{WARMUP_DIR}/{dir_name}/Results_*/csf_pair_selection_*.csv"))
    if not hits:
        raise FileNotFoundError(
            f"No selection CSV for geometry '{mol_name}' under {WARMUP_DIR}/{dir_name}/. "
            "Expected csf_pair_selection_*.csv from a from-scratch "
            "--export-pair-amplitudes warm-up run.")
    return pd.read_csv(hits[-1])


def load_pool_size(mol_name, dir_template):
    """# of distinct (i,a) pairs in the global MP2-derived candidate pool
    (pair_amplitude_pool_*.csv, one row per pair) for one (geometry,
    condition). This is the "how many excitations could a CSF possibly
    select from" denominator -- NOT the number of (CSF,i,a) triples actually
    selected (that's len(the selection CSV), always << n_csf * pool_size,
    since a given (i,a) only applies to a CSF where i is doubly-occupied and
    a is empty in THAT CSF's own occupation -- see select_ia_pairs_for_CSF_E0_with_sym_CSF).
    Identical across both conditions here (confirmed: 45 pairs each) --
    Filter A and the MP2 pool itself never depend on pair_amplitude_source or
    psi_ref, only on the active space/orbital energies.
    """
    dir_name = dir_template.format(mol=mol_name)
    hits = sorted(glob.glob(f"{WARMUP_DIR}/{dir_name}/Results_*/pair_amplitude_pool_*.csv"))
    if not hits:
        raise FileNotFoundError(
            f"No pool CSV for geometry '{mol_name}' under {WARMUP_DIR}/{dir_name}/.")
    return len(pd.read_csv(hits[-1]))


# CSFs per seniority: identical for every geometry/condition (same active
# space, same --max-seniority 6 target) -- computed once, straight from
# CSFs() rather than derived from a selection CSV, since a CSF with zero
# selected pairs (possible for high-seniority CSFs with few doubly-occupied
# orbitals to pair from) never appears as a row there at all.
n_csf_by_sen = pd.Series(
    {sen: len(CSFs(10, 10, 0, 9, max_seniority=sen, l_pair_ex=False,
                   l_single_spin_coupling=True, seniorities=[sen])[0])
     for sen in SENIORITIES}
).reindex(SENIORITIES, fill_value=0)

summary_rows = []

for mol_name in GEOMETRIES:
    tables = {}
    for cond_label, (dirtag, _color) in CONDITIONS.items():
        df = load(mol_name, dirtag)
        df["condition"] = cond_label
        tables[cond_label] = df

    all_theta = pd.concat(tables.values(), ignore_index=True)
    all_theta["abs_theta"] = all_theta["theta"].abs().clip(lower=1e-14)

    fig, axes = plt.subplots(2, 3, figsize=(16, 8.4))
    axes = axes.ravel()

    # --- Panel (a): CSFs per seniority (condition-independent) ---
    ax = axes[0]
    panel_label(ax, "a")
    ax.bar([str(s) for s in SENIORITIES], n_csf_by_sen.values,
           color=CB_SKY, edgecolor="black", linewidth=0.6)
    for x, v in enumerate(n_csf_by_sen.values):
        ax.text(x, v, f"{v}", ha="center", va="bottom", fontsize=8)
    ax.set_xlabel("seniority")
    ax.set_ylabel("# CSFs")
    ax.set_title("CSFs per seniority (max-seniority 6 space)")

    # --- Panel (b): tier split (direct/donor) per seniority, by condition,
    # against a horizontal "considered" ceiling ---
    # This -- not pair COVERAGE, which is identical across both conditions
    # since they both draw candidate (i,a) pairs from the same MP2 pool via
    # the same psi_ref-blind Filter A -- is where the conditions actually
    # diverge structurally: which tier each (CSF,i,a) theta comes from. The
    # leftover tier (MP2's "pool" / en-csf's "discarded") gets no bar of its
    # own: for MP2 that bar would be 100% of the total at every seniority
    # (MP2 has no per-CSF tier ladder at all), and even for sen0-diag it's
    # just "everything direct and donor aren't" -- a bar with no information
    # beyond what the total height already carries. Instead, a horizontal
    # tick per condition marks that total (direct+donor+leftover, i.e.
    # everything SELECTED by Filter A at that seniority) -- direct/donor bars
    # now visibly poke up out of that ceiling rather than sitting inside a
    # third bar for the leftover.
    ax = axes[1]
    panel_label(ax, "b")
    x = np.arange(len(SENIORITIES))
    tier_hatch = {"direct": "", "donor": "//"}
    n_conds = len(CONDITIONS)
    group_w = 0.8 / n_conds
    cond_offset = {cond_label: (i - (n_conds - 1) / 2) * group_w
                   for i, cond_label in enumerate(CONDITIONS)}

    for cond_label, (_dirtag, color) in CONDITIONS.items():
        df = tables[cond_label]
        slot_lo, slot_hi = (cond_offset[cond_label] - group_w / 2,
                            cond_offset[cond_label] + group_w / 2)

        cond_tiers = [t for t in ("direct", "donor") if (df["tier"] == t).any()]
        if cond_tiers:
            sub_w = group_w / len(cond_tiers)
            for k, tier in enumerate(cond_tiers):
                counts = (df[df.tier == tier].groupby("seniority").size()
                          .reindex(SENIORITIES, fill_value=0))
                sub_x = slot_lo + sub_w * (k + 0.5)
                ax.bar(x + sub_x, counts.values, width=sub_w * 0.9,
                       color=color, hatch=tier_hatch[tier],
                       edgecolor="black", linewidth=0.5,
                       label=f"{cond_label} / {TIER_DISPLAY[tier]}")

        # Horizontal "considered" ceiling: total selected (any tier) for this
        # condition at this seniority.
        totals = df.groupby("seniority").size().reindex(SENIORITIES, fill_value=0)
        for i, sen in enumerate(SENIORITIES):
            if totals.loc[sen] > 0:
                ax.hlines(totals.loc[sen], x[i] + slot_lo, x[i] + slot_hi,
                          color=color, linewidth=2.2, zorder=5)

    ax.set_xticks(x)
    ax.set_xticklabels([str(s) for s in SENIORITIES])
    ax.set_xlabel("seniority")
    ax.set_ylabel("# (CSF, i, a) triples")
    ax.set_title(f"Theta tier by seniority -- {mol_name}")
    considered_handle = plt.Line2D([0], [0], color="black", linewidth=2.2,
                                    label="considered (any tier, per condition)")
    handles, labels = ax.get_legend_handles_labels()
    ax.legend(handles + [considered_handle], labels + [considered_handle.get_label()],
              fontsize=6.5, frameon=False, loc="upper center",
              bbox_to_anchor=(0.5, -0.18), ncol=2)

    # --- Panel (c): |theta| distribution per seniority, by condition ---
    ax = axes[2]
    panel_label(ax, "c")
    box_w = 0.28
    offsets = {cond_label: (i - (len(CONDITIONS) - 1) / 2) * box_w
               for i, cond_label in enumerate(CONDITIONS)}
    for cond_label, (_dirtag, color) in CONDITIONS.items():
        data, positions = [], []
        for i, sen in enumerate(SENIORITIES):
            vals = all_theta.loc[(all_theta.condition == cond_label)
                                  & (all_theta.seniority == sen), "abs_theta"]
            if len(vals):
                data.append(vals.values)
                positions.append(i + offsets[cond_label])
        if data:
            bp = ax.boxplot(data, positions=positions, widths=box_w * 0.9,
                             patch_artist=True, showfliers=False, whis=(5, 95))
            for box in bp["boxes"]:
                box.set(facecolor=color, alpha=0.6, edgecolor="black", linewidth=0.6)
            for med in bp["medians"]:
                med.set(color="black", linewidth=1.1)
    # Only the en-csf condition is atan2-bounded by pi/2 -- MP2's
    # "theta" is main.py's raw, UNBOUNDED pair amplitude fed to expm()
    # directly (see docs/full_rant_on_PT_angles.tex and the Fe2S2
    # investigation's ROHF5/BROKEN conditions, which reach hundreds of
    # radians the same way). This line is a bound for sen0-diag
    # only, not a universal ceiling -- MP2 can and does exceed it.
    ax.axhline(np.pi / 2, ls="--", lw=0.9, color="red", zorder=0)
    ax.text(0.01, np.pi / 2 * 1.15, r"$\pi/2$ (en-csf bound only -- MP2 is unbounded)",
            fontsize=7, color="red", transform=ax.get_yaxis_transform())
    ax.set_yscale("log")
    ax.set_xticks(range(len(SENIORITIES)))
    ax.set_xticklabels([str(s) for s in SENIORITIES])
    ax.set_xlabel("seniority")
    ax.set_ylabel("|theta| (rotation angle, rad)")
    ax.set_title("Selected-pair |theta| distribution")
    legend_handles = [plt.Rectangle((0, 0), 1, 1, facecolor=c, alpha=0.6,
                                     edgecolor="black", linewidth=0.6)
                       for _l, (_d, c) in CONDITIONS.items()]
    ax.legend(legend_handles, CONDITIONS.keys(), fontsize=8, frameon=False,
              loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=2)

    # --- Panels (d)/(e): |c1| / |c2| distribution per seniority, by condition ---
    # DIRECT tier only: donor/pool rows carry c1=c2=0 by construction (no
    # per-CSF EN coefficients were ever computed for them -- see
    # per_csf_thetas.py's tier ladder), so including them would just be a
    # delta spike at zero swamping the one tier where c1/c2 are real,
    # informative numbers. c1 = H_ref_csf/(E_ref-E_csf) (psi_ref's own
    # coupling to the CSF, same for every pair on that CSF); c2 =
    # H_ref_csf_ia/(E_ref-E_csf_ia) (psi_ref's coupling to the pair-excited
    # partner, one value per pair) -- theta = atan2(c2*sign(c1), |c1|) is
    # their ratio, so these panels show the raw magnitudes theta collapses
    # into an angle, including the near-degenerate-denominator blowups (e.g.
    # sen0-diag's c1 ~ 1e3 for CSFs almost degenerate with E_ref) that theta
    # alone hides.
    direct_all = all_theta[all_theta.tier == "direct"].copy()
    for col, ax_idx, panel_letter in [("c1", 3, "d"), ("c2", 4, "e")]:
        ax = axes[ax_idx]
        panel_label(ax, panel_letter)
        direct_all[f"abs_{col}"] = direct_all[col].abs().clip(lower=1e-14)
        for cond_label, (_dirtag, color) in CONDITIONS.items():
            data, positions = [], []
            for i, sen in enumerate(SENIORITIES):
                vals = direct_all.loc[(direct_all.condition == cond_label)
                                       & (direct_all.seniority == sen), f"abs_{col}"]
                if len(vals):
                    data.append(vals.values)
                    positions.append(i + offsets[cond_label])
            if data:
                bp = ax.boxplot(data, positions=positions, widths=box_w * 0.9,
                                 patch_artist=True, showfliers=False, whis=(5, 95))
                for box in bp["boxes"]:
                    box.set(facecolor=color, alpha=0.6, edgecolor="black", linewidth=0.6)
                for med in bp["medians"]:
                    med.set(color="black", linewidth=1.1)
        ax.set_yscale("log")
        ax.set_xticks(range(len(SENIORITIES)))
        ax.set_xticklabels([str(s) for s in SENIORITIES])
        ax.set_xlabel("seniority")
        ax.set_ylabel(f"|{col}| (direct tier only)")
        ax.set_title(f"Direct-tier |{col}| distribution")
        ax.legend(legend_handles, CONDITIONS.keys(), fontsize=8, frameon=False,
                  loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=2)

    # --- Panel (f): psi_ref-INFORMED coverage -- direct+donor triples (the
    # only tiers carrying any psi_ref-derived signal) vs. the pool x CSF
    # theoretical maximum, by condition. Left as a simple annotated axis (not
    # a full plot) since it's a handful of numbers, not a distribution.
    #
    # Deliberately EXCLUDES the leftover tier from the numerator: Filter A
    # (which (CSF,i,a) triples get selected at all, i.e. `selected` below) is
    # the SAME for both conditions by construction -- it never looks at
    # psi_ref, only at whether the pair is structurally applicable to that
    # CSF (see select_ia_pairs_for_CSF_E0_with_sym_CSF) -- so a coverage
    # metric built from `selected` alone says nothing about the psi_ref
    # choice; MP2 has no psi_ref at all and would still show the same
    # `selected` count. The leftover tier carries theta=0.0 for en-csf (no
    # psi_ref signal, by default) or the MP2-sourced pool angle for MP2
    # itself (never psi_ref-derived either), so "informed" (direct+donor,
    # via INFORMED_TIERS rather than "not the leftover tier" -- the leftover
    # tier's NAME differs by condition, "pool" for MP2 vs "discarded" for
    # en-csf's default, so excluding by name only works for one of them) is
    # the metric that actually differs between conditions.
    ax = axes[5]
    panel_label(ax, "f")
    ax.axis("off")
    n_csf_total = int(n_csf_by_sen.sum())
    lines = [f"CSFs (all seniorities): {n_csf_total}"]
    for cond_label, (dirtag, _color) in CONDITIONS.items():
        n_pool = load_pool_size(mol_name, dirtag)
        df = tables[cond_label]
        n_selected = len(df)
        n_informed = int(df.tier.isin(INFORMED_TIERS).sum())
        n_max = n_pool * n_csf_total
        lines.append(f"\n{cond_label}:")
        lines.append(f"  pool pairs: {n_pool}")
        lines.append(f"  max possible (pool x CSFs): {n_max}")
        lines.append(f"  selected (any tier): {n_selected}  ({n_selected/n_max:.1%})")
        lines.append(f"  psi_ref-informed (direct+donor): {n_informed}  ({n_informed/n_max:.1%})")
    ax.text(0.02, 0.98, "\n".join(lines), transform=ax.transAxes,
            fontsize=9, va="top", family="monospace")
    ax.set_title("Pair-excitation coverage (psi_ref-informed)")

    fig.suptitle(f"N2 10e/10o pair-amplitude comparison -- {mol_name} "
                 "(seniority 0-6, en-csf sen0-diag psi_ref vs. plain MP2)",
                 fontsize=12, y=1.03)
    fig.tight_layout()

    out_stem = os.path.join(BASE, f"pair_amplitude_investigation_summary_{mol_name}")
    fig.savefig(out_stem + ".png", dpi=200, bbox_inches="tight")
    fig.savefig(out_stem + ".pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_stem}.png / .pdf")

    # Numbers behind the figure, so the caption never has to be trusted blind.
    n_csf_total = int(n_csf_by_sen.sum())
    for cond_label, (dirtag, _color) in CONDITIONS.items():
        df = tables[cond_label]
        tier_counts = df["tier"].value_counts().reindex(TIERS, fill_value=0)
        a = all_theta.loc[all_theta.condition == cond_label, "abs_theta"]
        n_pool = load_pool_size(mol_name, dirtag)
        n_max = n_pool * n_csf_total
        n_informed = int(tier_counts["direct"] + tier_counts["donor"])
        direct_c = direct_all.loc[direct_all.condition == cond_label]
        row = {
            "geometry": mol_name, "condition": cond_label,
            "n_csf": n_csf_total, "n_pool_pairs": n_pool,
            "max_possible_triples": n_max, "n_pairs": len(df),
            "selected_frac": len(df) / n_max if n_max else float("nan"),
            # psi_ref-informed = direct + donor only, EXCLUDING the leftover
            # tier (theta=0.0 for en-csf's "discarded", or the MP2-sourced
            # pool angle for MP2's "pool" -- neither is psi_ref-derived)
            # -- unlike selected_frac, this differs between conditions since
            # it's about what psi_ref actually knows, not about Filter A
            # (which is psi_ref-blind).
            "coverage_frac": n_informed / n_max if n_max else float("nan"),
            "direct": int(tier_counts["direct"]), "donor": int(tier_counts["donor"]),
            "pool": int(tier_counts["pool"]), "discarded": int(tier_counts["discarded"]),
            "donor_frac": tier_counts["donor"] / len(df) if len(df) else float("nan"),
            "theta_p50": a.median(), "theta_p99": a.quantile(.99), "theta_max": a.max(),
            "c1_p50_direct": direct_c["c1"].abs().median() if len(direct_c) else float("nan"),
            "c2_p50_direct": direct_c["c2"].abs().median() if len(direct_c) else float("nan"),
        }
        summary_rows.append(row)

summary_df = pd.DataFrame(summary_rows)
summary_path = os.path.join(BASE, "pair_amplitude_investigation_summary.csv")
summary_df.to_csv(summary_path, index=False)
print(f"\nSaved summary table to {summary_path}\n")
print(summary_df.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
