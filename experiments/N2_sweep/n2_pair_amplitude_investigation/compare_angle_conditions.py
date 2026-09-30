"""
compare_angle_conditions.py
===========================

Explicit comparison of the per-(CSF, i, a) rotation angles produced by
different angle schemes, from the CSVs written by generate_angle_conditions.py
(angle_conditions/<orbitals>/<condition>/<orbitals>_<mol>_<condition>.csv).

Per (orbital set, geometry) it draws
  (a) box plot of theta per condition,
  (b) one log-count histogram of theta per condition, annotated with the tier
      split (direct / donor / discarded / pool),
and a second figure of theta per condition vs. theta_MP2 on the SAME
(CSF, i, a) rows (rows are keyed by occ_csf, i, a), which shows directly where
two schemes agree and where they disagree.

It also writes angle_condition_summary.csv (one row per orbital set x geometry
x condition: row count, tier split, |theta| quantiles, fraction theta == 0).

Usage (from the repo root, after generate_angle_conditions.py):

    python experiments/N2_sweep/n2_pair_amplitude_investigation/compare_angle_conditions.py
    python .../compare_angle_conditions.py --orbitals stable --conditions mp2 en_csf en_selfref

Conditions missing on disk are skipped with a message (run the generator for
them); nothing is recomputed here. The `en` condition has fewer rows than the
others (its EN pool only proposes pairs that are occupied->empty in the Aufbau
determinant), which the panel labels state.
"""

from __future__ import annotations

import argparse
import csv
import os
import string
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(REPO, "notebooks"))

from plot_style import (apply_style, panel_label, CB_BLUE, CB_ORANGE, CB_GREEN,  # noqa: E402
                        CB_VERMIL, CB_PURPLE, CB_SKY, CB_YELLOW)

IN_ROOT = os.path.join(HERE, "angle_conditions")
GEOMETRIES = ["n2_1_10", "n2_1_50", "n2_2_50"]
GEOM_LABEL = {"n2_1_10": "1.10 Å", "n2_1_50": "1.50 Å", "n2_2_50": "2.50 Å"}
ORBITAL_LABEL = {"saddle": "saddle-point RHF orbitals", "stable": "stable RHF orbitals"}

# condition -> (display label, colour, hatch). Order = plotting order.
# TICK: short two-line labels for the box-plot axis.
TICK = {"mp2": "MP2", "en": "EN\n(Aufbau)", "en_csf_prefix": "EN-CSF\nold",
        "en_csf": "EN-CSF\nnew", "en_selfref": "EN\nself-ref", "zero": "θ = 0",
        "en_csf_hfdet": "EN-CSF\nHF det.", "en_csf_selfrow_raw": "EN-CSF\nraw self-row", "oracle_raw": "oracle\nraw",
        "oracle_cap": "oracle\ncap", "oracle_joint": "oracle\njoint",
        "en_csf_selfrow_rule_raw": "raw\neverywhere", "en_csf_selfrow_rule_raw_seedcap": "raw,\nseed cap",
        "en_csf_selfrow_rule_mp2": "MP2\nself-row", "en_csf_selfrow_rule_mp2_seedcap": "MP2 direct,\nseed cap",
        "en_csf_selfrow_rule_e0_hf_mp2": "e0\nHF+MP2", "en_csf_selfrow_rule_e0_fci": "e0\nE_FCI",
        "en_csf_selfrow_rule_e0_fci_plus_0p1": "e0\nE_FCI+0.1", "en_csf_selfrow_rule_e0_fci_plus_0p3": "e0\nE_FCI+0.3"}
STYLE = {
    "mp2":           ("MP2", CB_PURPLE, "xx"),
    "en":            ("EN (Aufbau det.)", CB_SKY, "\\\\"),
    "en_csf_prefix": ("EN-CSF, old", CB_VERMIL, ""),
    "en_csf":        ("EN-CSF, current (self-row clipped)", CB_BLUE, "//"),
    "en_csf_selfrow_raw": ("EN-CSF, pre-fix (raw self-row c2)", "#882255", "xx"),
    "en_selfref":    ("EN, CSF as own ref.", CB_GREEN, ".."),
    "zero":          ("θ = 0", "grey", ""),
    "en_csf_hfdet":  ("EN-CSF, literal HF det. (--theta_ref_hf)", "#332288", "++"),
    "oracle_raw":    ("oracle (FCI), raw", CB_ORANGE, "--"),
    "oracle_cap":    ("oracle (FCI), |θ| ≤ π/4", CB_YELLOW, "||"),
    "oracle_joint":  ("oracle (FCI), joint optimum", "0.15", "oo"),
    "en_csf_selfrow_rule_raw":         ("self-row raw $c_2$ (direct rows + seeding)", "#882255", "xx"),
    "en_csf_selfrow_rule_raw_seedcap": ("self-row raw $c_2$, seeding capped (SQD arm A)", "#AA4499", "xx"),
    "en_csf_selfrow_rule_mp2":         ("self-row MP2 amplitude", CB_GREEN, ".."),
    "en_csf_selfrow_rule_mp2_seedcap": ("self-row MP2, direct rows only", CB_SKY, "\\\\"),
    "en_csf_selfrow_rule_e0_hf_mp2":   ("self-row e0, $E_{est}=E_{HF}+$MP2", CB_VERMIL, "++"),
    "en_csf_selfrow_rule_e0_fci":      ("self-row e0, $E_{est}=E_{FCI}$ (diagnostic)", CB_ORANGE, "--"),
    "en_csf_selfrow_rule_e0_fci_plus_0p1": ("self-row e0, $E_{FCI}+0.1$", CB_YELLOW, "||"),
    "en_csf_selfrow_rule_e0_fci_plus_0p3": ("self-row e0, $E_{FCI}+0.3$", "0.5", "oo"),
}
SELFROW_RULES = ["en_csf", "en_csf_selfrow_rule_raw_seedcap", "en_csf_selfrow_rule_raw", "en_csf_selfrow_rule_mp2",
                 "en_csf_selfrow_rule_mp2_seedcap", "en_csf_selfrow_rule_e0_hf_mp2", "en_csf_selfrow_rule_e0_fci",
                 "en_csf_selfrow_rule_e0_fci_plus_0p1", "en_csf_selfrow_rule_e0_fci_plus_0p3"]
ORACLE_FOCUS = ["mp2", "en_csf_selfrow_raw", "en_csf", "oracle_raw", "oracle_cap", "oracle_joint"]
DEFAULT_CONDITIONS = ["mp2", "en", "en_csf_prefix", "en_csf", "en_selfref"]


def load(orbitals: str, cond: str, mol: str):
    """{(occ_csf, i, a): (theta, tier)} or None if the CSV is not there."""
    path = os.path.join(IN_ROOT, orbitals, cond, f"{orbitals}_{mol}_{cond}.csv")   # as generate_angle_conditions writes them
    if not os.path.exists(path):
        return None
    with open(path) as f:
        return {(r["occ_csf"], int(r["i"]), int(r["a"])): (float(r["theta"]), r["tier"])
                for r in csv.DictReader(f)}


def tier_line(table) -> str:
    counts = {}
    for _t, tier in table.values():
        counts[tier] = counts.get(tier, 0) + 1
    order = ["direct", "donor", "discarded", "pool", "zero", "oracle", "oracle-degenerate"]
    return " / ".join(f"{t} {counts[t]}" for t in order if t in counts)


def figure_distributions(orbitals, mol, tables, out_stem):
    conds = list(tables)
    n = len(conds)
    fig = plt.figure(figsize=(7.0, 1.25 * n + 1.6))
    gs = fig.add_gridspec(n, 2, width_ratios=[1.0, 1.15], hspace=0.2, wspace=0.3)
    ax_box = fig.add_subplot(gs[:, 0])
    axh = [fig.add_subplot(gs[k, 1]) for k in range(n)]
    for ax in axh[1:]:
        ax.sharex(axh[0])
    panel_label(ax_box, "a")
    panel_label(axh[0], "b", x=-0.2, y=1.3)

    data = [np.array([t for t, _ in tables[c].values()]) for c in conds]
    bp = ax_box.boxplot(data, widths=0.55, patch_artist=True, showfliers=True,
                        flierprops=dict(marker="o", ms=2.5, alpha=0.4, markeredgewidth=0),
                        medianprops=dict(color="k", lw=1))
    for patch, fl, c in zip(bp["boxes"], bp["fliers"], conds):
        _lab, col, hatch = STYLE[c]
        patch.set(facecolor=col, alpha=0.55, hatch=hatch, edgecolor=col)
        fl.set_markerfacecolor(col)
    ax_box.set_xticks(range(1, n + 1), [TICK[c] for c in conds],
                      fontsize=8)
    ax_box.axhline(0, color="grey", ls="--", lw=0.6)
    ax_box.set_ylabel(r"$\theta$ (rad)")
    ax_box.tick_params(axis="x", which="minor", bottom=False)

    bins = np.linspace(-np.pi / 2, np.pi / 2, 73)
    for ax, c, d in zip(axh, conds, data):
        lab, col, hatch = STYLE[c]
        ax.hist(np.clip(d, -np.pi / 2, np.pi / 2), bins=bins, histtype="stepfilled", alpha=0.45,
                color=col, edgecolor=col, hatch=hatch, lw=0.6)
        ax.set_yscale("log")
        ax.set_ylim(0.7, 5e3)
        ax.set_xlim(-np.pi / 2, np.pi / 2)
        ax.minorticks_off()
        ax.text(0.02, 0.95, f"{lab}  (n = {len(d)}, mean |θ| = {np.abs(d).mean():.3f})\n{tier_line(tables[c])}",
                transform=ax.transAxes, fontsize=7, va="top")
    for ax in axh[:-1]:
        plt.setp(ax.get_xticklabels(), visible=False)
    axh[-1].set_xlabel(r"$\theta$ (rad)")
    axh[n // 2].set_ylabel("count of (CSF, $i$, $a$)")
    fig.suptitle(f"Pair-rotation angles, N$_2$ 10o10e at {GEOM_LABEL.get(mol, mol)} "
                 f"({ORBITAL_LABEL[orbitals]}; seniorities 0–6)", fontsize=10, y=0.995)
    for ext in ("png", "pdf"):
        fig.savefig(f"{out_stem}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def figure_vs_reference(orbitals, mol, tables, ref, out_stem):
    others = [c for c in tables if c != ref]
    if ref not in tables or not others:
        return
    fig, axes = plt.subplots(1, len(others), figsize=(1.9 * len(others) + 0.6, 2.3),
                             sharex=True, sharey=True, squeeze=False)
    axes = axes[0]
    r = tables[ref]
    for k, (ax, c) in enumerate(zip(axes, others)):
        panel_label(ax, string.ascii_lowercase[k], x=-0.18, y=1.12)
        keys = [key for key in tables[c] if key in r]
        x = np.array([r[key][0] for key in keys])
        y = np.array([tables[c][key][0] for key in keys])
        lab, col, _h = STYLE[c]
        ax.scatter(x, y, s=6, color=col, alpha=0.35, linewidths=0, rasterized=True)
        ax.plot([-np.pi / 2, np.pi / 2], [-np.pi / 2, np.pi / 2], color="grey", ls="--", lw=0.6)
        ax.set_title(f"{lab}\n(n = {len(keys)})", fontsize=8)
        ax.set_xlim(-np.pi / 2, np.pi / 2)
        ax.set_ylim(-np.pi / 2, np.pi / 2)
        ax.set_xlabel(rf"$\theta_{{\mathrm{{{STYLE[ref][0]}}}}}$", fontsize=9)
        ax.minorticks_off()
    axes[0].set_ylabel(r"$\theta$ (rad)")
    fig.suptitle(f"Same (CSF, $i$, $a$) rows vs {STYLE[ref][0]}: {GEOM_LABEL.get(mol, mol)}, "
                 f"{ORBITAL_LABEL[orbitals]}", fontsize=9, y=1.08)
    for ext in ("png", "pdf"):
        fig.savefig(f"{out_stem}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def _aufbau_occ(tables):
    """occ_csf string of the sampled HF (seniority-0) CSF: the only seniority-0 row set."""
    for table in tables.values():
        occs = {k[0] for k in table if "1" not in k[0]}
        if occs:
            return sorted(occs)[0]
    return None


def figure_oracle_focus(orbitals, mol, tables, out_stem):
    """Where do the perturbative angles disagree with the FCI-derived (oracle) ones?

    (a) theta_EN-CSF vs theta_oracle-raw on the same rows, the HF CSF's own rows in red;
    (b) the HF CSF's own pair angles per condition (the rows that carry the FCI weight at
        stretched geometries);  (c) ECDF of |theta|;  (d) composition of |theta|.
    """
    conds = [c for c in ORACLE_FOCUS if c in tables]
    if "oracle_raw" not in tables or "en_csf" not in tables:
        print(f"[skip] {orbitals}/{mol}: needs en_csf and oracle_raw for the focus figure")
        return
    common = set.intersection(*(set(tables[c]) for c in ("en_csf", "oracle_raw")))
    keys = sorted(common)
    hf_occ = "2" * 5 + "0" * 5                       # Aufbau string of the 10o/10e active space
    is_hf = np.array([k[0] == hf_occ for k in keys])
    x = np.array([tables["oracle_raw"][k][0] for k in keys])
    y = np.array([tables["en_csf"][k][0] for k in keys])
    both = (x != 0) & (y != 0)

    fig, axs = plt.subplots(2, 2, figsize=(8.6, 7.4))
    ax = axs[0][0]; panel_label(ax, "a")
    ax.scatter(x[~is_hf], y[~is_hf], s=6, color=STYLE["en_csf"][1], alpha=0.35, linewidths=0,
               rasterized=True, label=f"other CSFs (n={int((~is_hf).sum())})")
    ax.scatter(x[is_hf], y[is_hf], s=22, color=CB_VERMIL, marker="D", label="HF CSF's own pairs")
    lim = np.pi / 2
    ax.plot([-lim, lim], [-lim, lim], color="grey", ls="--", lw=0.6)
    ax.axhline(0, color="grey", lw=0.4); ax.axvline(0, color="grey", lw=0.4)
    for v in (np.pi / 4, -np.pi / 4):
        ax.axhline(v, color="grey", ls=":", lw=0.5)
    r = float(np.corrcoef(x[both], y[both])[0, 1]) if both.sum() > 2 else float("nan")
    sg = float((np.sign(x[both]) == np.sign(y[both])).mean()) if both.any() else float("nan")
    ax.set_title(f"EN-CSF vs oracle: corr {r:.2f}, sign agreement {sg:.0%}\n"
                 f"(rows with both nonzero: {int(both.sum())}/{len(keys)})", fontsize=8)
    ax.set_xlabel(r"$\theta_{\mathrm{oracle,\,raw}}$ (rad)"); ax.set_ylabel(r"$\theta_{\mathrm{EN\text{-}CSF}}$ (rad), current")
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.legend(fontsize=7, frameon=False, loc="lower right")

    ax = axs[0][1]; panel_label(ax, "b")
    hf_keys = [k for k in keys if k[0] == hf_occ]
    hf_keys.sort(key=lambda k: -abs(tables["oracle_raw"][k][0]))
    bar_conds = [c for c in ("en_csf_selfrow_raw", "en_csf", "oracle_raw", "oracle_cap") if c in tables]
    w = 0.8 / max(len(bar_conds), 1)
    for j, c in enumerate(bar_conds):
        vals = [tables[c].get(k, (np.nan, ""))[0] for k in hf_keys]
        ax.bar(np.arange(len(hf_keys)) + j * w - 0.4 + w / 2, vals, w, color=STYLE[c][1],
               hatch=STYLE[c][2], edgecolor="k", linewidth=0.3, label=STYLE[c][0], alpha=0.85)
    ax.set_xticks(np.arange(len(hf_keys)), [f"{k[1]}→{k[2]}" for k in hf_keys], rotation=90, fontsize=6)
    ax.axhline(0, color="k", lw=0.5)
    for v in (np.pi / 4, -np.pi / 4):
        ax.axhline(v, color="grey", ls=":", lw=0.5)
    ax.set_ylabel(r"$\theta$ (rad)"); ax.set_title(f"the HF CSF's own {len(hf_keys)} pairs", fontsize=8)
    ax.legend(fontsize=6, frameon=False)

    ax = axs[1][0]; panel_label(ax, "c")
    for c in conds:
        a = np.sort(np.abs([t for t, _ in tables[c].values()]))
        ax.step(a, np.arange(1, len(a) + 1) / len(a), where="post", color=STYLE[c][1], lw=1.4, label=STYLE[c][0])
    ax.axvline(np.pi / 4, color="grey", ls=":", lw=0.6)
    ax.set_xscale("symlog", linthresh=1e-3); ax.set_xlim(0, np.pi / 2)
    ax.set_xlabel(r"$|\theta|$ (rad)"); ax.set_ylabel("cumulative fraction of rows")
    ax.legend(fontsize=6, frameon=False, loc="lower right")

    ax = axs[1][1]; panel_label(ax, "d")
    edges = [0.0, 1e-12, 0.1, np.pi / 4 - 1e-12, np.inf]
    names = ["θ = 0", "0 < |θ| < 0.1", "0.1 ≤ |θ| < π/4", "|θ| ≥ π/4"]
    cols = ["0.85", CB_SKY, CB_ORANGE, CB_VERMIL]
    bottoms = np.zeros(len(conds))
    for lo, hi, nm, col in zip(edges[:-1], edges[1:], names, cols):
        frac = []
        for c in conds:
            a = np.abs([t for t, _ in tables[c].values()])
            frac.append(float(np.mean((a >= lo) & (a < hi) if lo > 0 else (a < hi))))
        ax.bar(range(len(conds)), frac, bottom=bottoms, color=col, edgecolor="k", linewidth=0.3, label=nm)
        bottoms += np.array(frac)
    ax.set_xticks(range(len(conds)), [TICK[c] for c in conds], fontsize=7)
    ax.set_ylabel("fraction of rows"); ax.legend(fontsize=6, frameon=False, ncol=2, loc="upper center",
                                                 bbox_to_anchor=(0.5, 1.28))
    fig.suptitle(f"{GEOM_LABEL.get(mol, mol)}, {ORBITAL_LABEL[orbitals]}: perturbative vs FCI-derived angles",
                 fontsize=9, y=1.0)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(f"{out_stem}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def figure_selfref_rules(orbitals, mol, tables, out_stem):
    """The HF CSF's own pair angles under each self-reference rule, against the oracle.

    (a) theta per pair (the 25 rows, ordered by |theta_oracle|): bars = rules, black diamonds = oracle;
    (b) mean |sin^2 theta - sin^2 theta_oracle| per rule on the HF rows and on all rows with oracle weight
        c1^2 + c2^2 > 1e-4 (the other rows carry no information);
    (c) theta_rule vs theta_oracle on the HF rows (the identity line is a perfect rule).
    """
    conds = [c for c in SELFROW_RULES if c in tables]
    if "oracle_raw" not in tables or "en_csf" not in tables or len(conds) < 2:
        print(f"[skip] {orbitals}/{mol}: needs en_csf, oracle_raw and >= 1 self-row rule for the self-row figure")
        return
    with open(os.path.join(IN_ROOT, orbitals, "oracle_raw", f"{orbitals}_{mol}_oracle_raw.csv")) as f:
        weight = {(r["occ_csf"], int(r["i"]), int(r["a"])): float(r["c1"]) ** 2 + float(r["c2"]) ** 2
                  for r in csv.DictReader(f)}
    orc = {k: v[0] for k, v in tables["oracle_raw"].items()}
    hf_occ = "2" * 5 + "0" * 5
    hf = sorted((k for k in orc if k[0] == hf_occ), key=lambda k: -abs(orc[k]))
    wtd = [k for k in orc if weight[k] > 1e-4]
    d = lambda c, ks: np.array([abs(np.sin(tables[c][k][0]) ** 2 - np.sin(orc[k]) ** 2) for k in ks])

    fig, axs = plt.subplots(1, 3, figsize=(13.0, 4.1), gridspec_kw={"width_ratios": [1.9, 1.15, 1.0]})
    ax = axs[0]; panel_label(ax, "a")
    w = 0.8 / len(conds)
    for j, c in enumerate(conds):
        ax.bar(np.arange(len(hf)) + j * w - 0.4 + w / 2, [tables[c][k][0] for k in hf], w, color=STYLE[c][1],
               hatch=STYLE[c][2], edgecolor="k", linewidth=0.25, alpha=0.85, label=STYLE[c][0])
    ax.plot(np.arange(len(hf)), [orc[k] for k in hf], "kD", ms=3.5, label="oracle (FCI), raw")
    ax.set_xticks(np.arange(len(hf)), [f"{k[1]}→{k[2]}" for k in hf], rotation=90, fontsize=6)
    ax.axhline(0, color="k", lw=0.5)
    for v in (np.pi / 4, -np.pi / 4):
        ax.axhline(v, color="grey", ls=":", lw=0.5)
    ax.set_ylabel(r"$\theta$ (rad)"); ax.set_title(f"the HF CSF's own {len(hf)} pairs", fontsize=8)
    ax.legend(fontsize=5.5, frameon=False, ncol=2, loc="lower right")

    ax = axs[1]; panel_label(ax, "b")
    y = np.arange(len(conds))
    ax.barh(y - 0.2, [d(c, hf).mean() for c in conds], 0.38, color=CB_BLUE, edgecolor="k", linewidth=0.3,
            label=f"HF CSF's own rows (n={len(hf)})")
    ax.barh(y + 0.2, [d(c, wtd).mean() for c in conds], 0.38, color=CB_ORANGE, edgecolor="k", linewidth=0.3,
            label=f"rows with oracle weight (n={len(wtd)})")
    ax.set_yticks(y, [TICK[c].replace("\n", " ") for c in conds], fontsize=7); ax.invert_yaxis()
    ax.set_xlabel(r"mean $|\sin^2\theta-\sin^2\theta_{\mathrm{oracle}}|$"); ax.legend(fontsize=6, frameon=False, loc="lower right")

    ax = axs[2]; panel_label(ax, "c")
    for c in conds:
        ax.scatter([orc[k] for k in hf], [tables[c][k][0] for k in hf], s=14, color=STYLE[c][1], alpha=0.8,
                   linewidths=0.3, edgecolors="k", label=None)
    lim = np.pi / 2
    ax.plot([-lim, lim], [-lim, lim], color="grey", ls="--", lw=0.6)
    ax.axhline(0, color="grey", lw=0.4); ax.axvline(0, color="grey", lw=0.4)
    ax.set_xlim(-0.7, 0.1); ax.set_ylim(-1.5, 1.5)
    ax.set_xlabel(r"$\theta_{\mathrm{oracle}}$ (rad)"); ax.set_ylabel(r"$\theta_{\mathrm{rule}}$ (rad)")
    fig.suptitle(f"Self-reference angle rules: N$_2$ {GEOM_LABEL.get(mol, mol)}, {ORBITAL_LABEL[orbitals]}", fontsize=9)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(f"{out_stem}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def summary_rows(orbitals, mol, tables):
    rows = []
    for c, table in tables.items():
        th = np.array([t for t, _ in table.values()])
        a = np.abs(th)
        counts = {}
        for _t, tier in table.values():
            counts[tier] = counts.get(tier, 0) + 1
        rows.append({"orbitals": orbitals, "geometry": mol, "condition": c, "n_rows": len(th),
                     "direct": counts.get("direct", 0), "donor": counts.get("donor", 0),
                     "discarded": counts.get("discarded", 0), "pool": counts.get("pool", 0),
                     "frac_theta_zero": float(np.mean(th == 0.0)),
                     "abs_theta_mean": float(a.mean()), "abs_theta_p50": float(np.median(a)),
                     "abs_theta_p95": float(np.quantile(a, 0.95)), "abs_theta_max": float(a.max())})
    return rows


def main():
    ap = argparse.ArgumentParser(description="Compare angle conditions from generate_angle_conditions.py")
    ap.add_argument("--orbitals", nargs="+", default=["saddle", "stable"])
    ap.add_argument("--geometries", nargs="+", default=GEOMETRIES)
    ap.add_argument("--conditions", nargs="+", default=DEFAULT_CONDITIONS, choices=list(STYLE))
    ap.add_argument("--oracle", action="store_true",
                    help="also draw the theta_distributions/theta_vs_* figures for the oracle conditions, "
                         "with the *_oracle_* stem (default figures are unchanged)")
    ap.add_argument("--selfref", action="store_true",
                    help="draw ONLY the self-reference-rule figures (theta_selfref_rules_*, theta_distributions_selfref_*): "
                         "en_csf (= rule cap) and the en_csf_selfrow_rule_* conditions against the oracle. Leaves the "
                         "default figures and angle_condition_summary.csv untouched")
    ap.add_argument("--reference", default="mp2", choices=list(STYLE),
                    help="condition on the x axis of the paired scatter figure")
    args = ap.parse_args()

    conditions = list(args.conditions)
    if args.oracle:
        conditions += [c for c in ORACLE_FOCUS if c not in conditions]

    apply_style()
    plt.rcParams.update({"font.size": 9, "axes.labelsize": 10, "xtick.labelsize": 8,
                         "ytick.labelsize": 8, "legend.fontsize": 8})
    out_dir = os.path.join(HERE, "angle_condition_figures")
    os.makedirs(out_dir, exist_ok=True)

    if args.selfref:
        for orb in args.orbitals:
            for mol in args.geometries:
                sub = {c: t for c in SELFROW_RULES + ["oracle_raw"] if (t := load(orb, c, mol)) is not None}
                if len(sub) < 3:
                    print(f"[skip] {orb}/{mol}: self-row conditions not generated")
                    continue
                figure_selfref_rules(orb, mol, sub, os.path.join(out_dir, f"theta_selfref_rules_{orb}_{mol}"))
                figure_distributions(orb, mol, {c: t for c, t in sub.items() if c != "oracle_raw"},
                                     os.path.join(out_dir, f"theta_distributions_selfref_{orb}_{mol}"))
                print(f"[done] selfref {orb}/{mol}: {', '.join(sub)}")
        return

    all_rows = []
    for orb in args.orbitals:
        for mol in args.geometries:
            tables = {}
            for c in conditions:
                t = load(orb, c, mol)
                if t is None:
                    print(f"[skip] {orb}/{c}/{mol}: not generated (run generate_angle_conditions.py)")
                    continue
                tables[c] = t
            if not tables:
                continue
            stem = os.path.join(out_dir, f"theta_distributions_{orb}_{mol}")
            figure_distributions(orb, mol, tables, stem)
            figure_vs_reference(orb, mol, tables, args.reference,
                                os.path.join(out_dir, f"theta_vs_{args.reference}_{orb}_{mol}"))
            figure_oracle_focus(orb, mol, tables, os.path.join(out_dir, f"theta_oracle_focus_{orb}_{mol}"))
            if args.oracle:
                sub = {c: tables[c] for c in ORACLE_FOCUS if c in tables}
                if "oracle_raw" in sub:
                    figure_distributions(orb, mol, sub, os.path.join(out_dir, f"theta_distributions_oracle_{orb}_{mol}"))
                    figure_vs_reference(orb, mol, sub, "oracle_raw",
                                        os.path.join(out_dir, f"theta_vs_oracle_raw_{orb}_{mol}"))
            all_rows += summary_rows(orb, mol, tables)
            print(f"[done] {orb}/{mol}: {', '.join(tables)}")

    if all_rows:
        path = os.path.join(HERE, "angle_condition_summary.csv")
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(all_rows[0]))
            w.writeheader()
            w.writerows(all_rows)
        print(f"summary -> {path}")


if __name__ == "__main__":
    main()
