"""
Fe2S2 10e/10o -- compare the en-csf (per-CSF perturbative theta) condition
against the pair-amplitude conditions in
experiments/Fe2S2_pair_amplitude_investigation/visualize_pair_amplitudes.py,
on BOTH axes:

  (1) amplitudes -- the rotation angles theta themselves, per seniority
  (2) energies   -- what those angles are worth after SQD diagonalization

Extends the original 4-condition figure (ROHF5 / BROKEN / EN /
genFock(CASSCF-1RDM)) with EN-CSF as a fifth, and adds the energy panels the
original never had (it predates any pp/diagonalization run for these).

TWO COMPARABILITY CAVEATS, both load-bearing:

  * All five AMPLITUDE conditions are on the same Hamiltonian
    (fe2s2_10e10o_casscf_FCIDUMP_20260827), so panel (a)-(c) are like-for-like.
  * For ENERGIES only four conditions qualify. Fe2S2_sweep also contains
    `casscf_orbitals_sample-only` (built on the older _20260805 FCIDUMP) and
    `dmrg_ref_rotated_sample-only` (a rotated orbital frame entirely). Those
    are DIFFERENT Hamiltonians -- their absolute energies are not comparable
    to these and they are deliberately excluded.

The old investigation CSVs carry 7 columns; the en-csf ones carry 17 (c1, c2,
their zero-reasons, tier, four energies, and readable CSF occupation strings
were added with the en-csf work). Everything here reads by column NAME, so
both schemas load unchanged.
"""

import os
import sys
import glob
import json
import re

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
for _p in (_HERE, _ROOT):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from plot_style import apply_style, CB_SKY, CB_VERMIL, CB_BLUE, CB_GREEN, panel_label  # noqa: E402

apply_style()

INVEST = os.path.join(_ROOT, "experiments/Fe2S2_pair_amplitude_investigation")
SWEEP = os.path.join(_ROOT, "experiments/Fe2S2_sweep")
ENCSF_DIAG = os.path.join(SWEEP, "casscf_orbitals_en_per_csf_orbene_theta_diagnostics")
SENIORITIES = [0, 2, 4, 6, 8, 10]

AMP_SOURCES = {
    "ROHF5": f"{INVEST}/rohf5/all_sectors/csf_pair_selection_*.csv",
    "BROKEN": f"{INVEST}/broken/all_sectors/csf_pair_selection_*.csv",
    "genFock(CASSCF-1RDM)": f"{INVEST}/ffp_sidecar/all_sectors/csf_pair_selection_*.csv",
    "EN": f"{INVEST}/en/all_sectors/csf_pair_selection_*.csv",
    "EN-CSF": f"{ENCSF_DIAG}/csf_pair_selection*sen10_*.csv",
}

# Energy conditions: same Hamiltonian only (see the module docstring).
ENERGY_DIRS = {
    "MP2/ROHF5": "casscf_orbitals_rohf_orbenes_sample-only",
    "MP2/BROKEN": "casscf_orbitals_broken_orbenes_sample-only",
    "EN": "casscf_orbitals_en_pair_source_sample-only",
    "EN-CSF": "casscf_orbitals_en_per_csf_orbene_sample-only",
}

COND_COLORS = {
    "ROHF5": CB_VERMIL, "BROKEN": "grey",
    "genFock(CASSCF-1RDM)": CB_GREEN, "EN": CB_BLUE, "EN-CSF": "black",
}


def load_amplitudes():
    out = {}
    for cond, pat in AMP_SOURCES.items():
        hits = glob.glob(pat)
        if not hits:
            print(f"  WARNING: no amplitude CSV for {cond} ({pat})")
            continue
        df = pd.read_csv(hits[0])
        df["cond"] = cond
        out[cond] = df
    return out


def load_energies():
    recs = []
    for cond, d in ENERGY_DIRS.items():
        for f in glob.glob(f"{SWEEP}/{d}/**/*.jsonl", recursive=True):
            m = re.search(r"sample-only/([^/]+)/replicate_(\d+)/([^/]+)/", f)
            if not m:
                continue
            for line in open(f):
                r = json.loads(line)
                c = r["config"]
                ri = r.get("rotation_info") or {}
                recs.append(dict(
                    cond=cond, branch=m.group(1), rep=int(m.group(2)), meth=m.group(3),
                    spec=str(c.get("seniorities") or c["max_seniority"]),
                    shots=c["shots"], rot=bool(c.get("rotate_orbitals")),
                    E=r.get("calculated_ground_state_energy"),
                    E_after=ri.get("E_after"),
                    SDs=r.get("Total SDs (pre-enrichment)"),
                ))
    return pd.DataFrame(recs)


def report(amps, en):
    fmt = lambda x: f"{x:.6f}"  # noqa: E731

    print("\n" + "=" * 78)
    print("AMPLITUDES -- selected (CSF,i,a) rows per seniority")
    print("=" * 78)
    cov = pd.DataFrame({k: d.groupby("seniority").size() for k, d in amps.items()}).fillna(0).astype(int)
    cov.loc["TOTAL"] = cov.sum()
    print(cov.to_string())

    print("\n" + "=" * 78)
    print("AMPLITUDES -- |theta| distribution (rad).  NOTE: only EN-CSF is BOUNDED")
    print("(it passes the ratio through arctan); the MP2 conditions feed the raw")
    print("amplitude to expm() as an angle, so nothing caps them.")
    print("=" * 78)
    rows = []
    for k, d in amps.items():
        a = d.theta.abs()
        rows.append(dict(cond=k, n=len(a), p50=a.median(), p90=a.quantile(.9),
                         p99=a.quantile(.99), max=a.max(),
                         frac_gt_1rad=(a > 1.0).mean()))
    print(pd.DataFrame(rows).set_index("cond").to_string(float_format=lambda x: f"{x:.4g}"))

    print("\n" + "=" * 78)
    print("AMPLITUDES -- reference-CSF weight retained, prod(cos theta) per CSF")
    print("=" * 78)
    rows = []
    for k, d in amps.items():
        pc = d.groupby("occ_csf").theta.apply(lambda t: np.cos(t).prod())
        rows.append(dict(cond=k, n_csf=len(pc), median=pc.median(),
                         frac_under_10pct=(pc.abs() < 0.1).mean()))
    print(pd.DataFrame(rows).set_index("cond").to_string(float_format=lambda x: f"{x:.4g}"))

    pre = en[(~en.rot) & en.E.notna()]
    print("\n" + "=" * 78)
    print("ENERGIES -- SQD energy, no orbital rotation (median over replicates x methods)")
    print("=" * 78)
    print(pre.pivot_table(index=["spec", "shots"], columns="cond", values="E",
                          aggfunc="median").to_string(float_format=fmt))

    ro = en[en.E_after.notna()]
    print("\n" + "=" * 78)
    print("ENERGIES -- after orbital rotation (E_after, median)")
    print("=" * 78)
    print(ro.pivot_table(index=["spec", "shots"], columns="cond", values="E_after",
                         aggfunc="median").to_string(float_format=fmt))

    sd = en[en.SDs.notna()].assign(SDs=lambda d: d.SDs.astype(int))
    print("\n" + "=" * 78)
    print("SAMPLING -- unique determinants reached (median)")
    print("=" * 78)
    print(sd.pivot_table(index=["spec", "shots"], columns="cond", values="SDs",
                         aggfunc="median").to_string(float_format=lambda x: f"{x:,.0f}"))

    piv = pre.pivot_table(index=["spec", "shots"], columns="cond", values="E", aggfunc="median")
    if {"EN-CSF", "MP2/ROHF5"} <= set(piv.columns):
        print("\n" + "=" * 78)
        print("EN-CSF minus MP2/ROHF5 (mHa; negative = EN-CSF lower)")
        print("=" * 78)
        print(((piv["EN-CSF"] - piv["MP2/ROHF5"]) * 1000).to_string(float_format=lambda x: f"{x:+.3f}"))


def figure(amps, en, out_stem):
    fig, axes = plt.subplots(1, 3, figsize=(17, 4.4))

    # (a) selected pairs per seniority
    ax = axes[0]
    panel_label(ax, "a")
    x = np.arange(len(SENIORITIES))
    w = 0.8 / max(len(amps), 1)
    for i, (cond, d) in enumerate(amps.items()):
        vals = d.groupby("seniority").size().reindex(SENIORITIES, fill_value=0)
        ax.bar(x + (i - (len(amps) - 1) / 2) * w, vals.values, width=w * 0.92,
               color=COND_COLORS.get(cond, "C0"), edgecolor="black", linewidth=0.5, label=cond)
    ax.set_xticks(x); ax.set_xticklabels(map(str, SENIORITIES))
    ax.set_xlabel("seniority"); ax.set_ylabel("# selected pair-excitations")
    ax.set_title("Pair coverage per seniority")
    ax.legend(fontsize=7, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=2)

    # (b) |theta| by seniority
    ax = axes[1]
    panel_label(ax, "b")
    box_w = 0.8 / max(len(amps), 1)
    for i, (cond, d) in enumerate(amps.items()):
        data, pos = [], []
        for j, sen in enumerate(SENIORITIES):
            v = d.loc[d.seniority == sen, "theta"].abs().clip(lower=1e-14)
            if len(v):
                data.append(v.values); pos.append(j + (i - (len(amps) - 1) / 2) * box_w)
        if data:
            bp = ax.boxplot(data, positions=pos, widths=box_w * 0.85, patch_artist=True,
                            showfliers=False, whis=(5, 95))
            for b in bp["boxes"]:
                b.set(facecolor=COND_COLORS.get(cond, "C0"), alpha=0.65, edgecolor="black", linewidth=0.5)
            for mline in bp["medians"]:
                mline.set(color="black", linewidth=1.0)
    ax.axhline(np.pi / 2, ls="--", lw=0.9, color="red")
    ax.text(0.02, np.pi / 2 * 1.15, r"$\pi/2$ (EN-CSF bound)", fontsize=7, color="red",
            transform=ax.get_yaxis_transform())
    ax.set_yscale("log")
    ax.set_xticks(range(len(SENIORITIES))); ax.set_xticklabels(map(str, SENIORITIES))
    ax.set_xlabel("seniority"); ax.set_ylabel(r"$|\theta|$ (rad)")
    ax.set_title("Rotation-angle distribution")

    # (c) energy vs shots
    ax = axes[2]
    panel_label(ax, "c")
    pre = en[(~en.rot) & en.E.notna()]
    sub = pre[pre.spec == "10"]
    for cond, g in sub.groupby("cond"):
        m = g.groupby("shots").E.median().sort_index()
        ax.plot(m.index, m.values, marker="o", ms=4,
                color=COND_COLORS.get(cond.split("/")[-1], None), label=cond)
    ax.set_xscale("log")
    ax.set_xlabel("shots"); ax.set_ylabel("SQD energy (Ha)")
    ax.set_title("Energy vs shots (seniority 0-10, no orb. rotation)")
    ax.legend(fontsize=7, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=2)

    fig.suptitle(r"Fe$_2$S$_2$ 10e/10o -- pair-amplitude conditions incl. EN-CSF (per-CSF $\theta$)",
                 fontsize=12, y=1.04)
    fig.tight_layout()
    fig.savefig(out_stem + ".png", dpi=200, bbox_inches="tight")
    fig.savefig(out_stem + ".pdf", bbox_inches="tight")
    print(f"\nSaved {out_stem}.png / .pdf")


if __name__ == "__main__":
    amps = load_amplitudes()
    en = load_energies()
    print(f"loaded amplitude conditions: {list(amps)}")
    print(f"loaded energy rows: {len(en)}  "
          f"({en.cond.value_counts().to_dict() if len(en) else 'none'})")
    report(amps, en)
    figure(amps, en, os.path.join(SWEEP, "en_per_csf_vs_other_conditions"))
