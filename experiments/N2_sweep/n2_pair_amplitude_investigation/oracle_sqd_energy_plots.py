"""
oracle_sqd_energy_plots.py
==========================

Energy-error plots for the oracle-angle SQD runs (study_amplitudes/oracle_fci_experiment.py),
in the conventions of experiments/N2_sweep/qsense_amp_ablation_plots.py: absolute energy error
in Ha, log-log axes, geometric mean with log-SEM bars, chemical-accuracy line, PNG + PDF.

Panels: N2 1.10 A (both orbital frames are byte-identical there), N2 2.50 A with the saddle-point
RHF orbitals, N2 2.50 A with the stable RHF orbitals.

Figures (-> angle_condition_figures/):
  oracle_sqd_energy_error_vs_shots   top: |E - E_FCI| vs shots, one line per arm;
                                     bottom: fraction of seeds whose SQD ground state is a singlet
  oracle_sqd_energy_error_vs_dim     |E - E_FCI| vs subspace dimension (post spin-completion, distinct
                                     determinants). Colour = arm, marker = shots group; small markers are
                                     single seeds (hollow = ground state is NOT a singlet), large markers
                                     the per-(arm, shots) geometric mean with log-SEM bars in both
                                     directions, joined across shots.

Arms: A en-csf --theta_ref_seniority 0 (psi_ref = Aufbau HF) | B oracle raw | C oracle cap |
D theta = 0 | E oracle joint optimum | F en-csf --theta_ref_hf | A0 arm A on the old (v1) UCSF cache.
The dimension and energy come from stage 2 of the experiment driver, which deduplicates determinants
on (alpha, beta) -- see docs/21_CODE__BUG_LEDGER.md O-1 for why main.py's own printed dimension is not used.

    python experiments/N2_sweep/n2_pair_amplitude_investigation/oracle_sqd_energy_plots.py
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(REPO, "notebooks"))
from plot_style import (apply_style, panel_label, CHEM_ACCURACY_HA, CB_BLUE, CB_ORANGE,  # noqa: E402
                        CB_GREEN, CB_VERMIL, CB_PURPLE, CB_SKY)

EXP = os.path.join(REPO, "experiments/N2_sweep/oracle_fci_angles")
SOURCES = {  # (frame, geometry) -> (results.jsonl, panel title)
    ("saddle", "n2_1_10"): (os.path.join(EXP, "results.jsonl"), "N$_2$ 1.10 Å (both frames identical)"),
    ("saddle", "n2_2_50"): (os.path.join(EXP, "results.jsonl"), "N$_2$ 2.50 Å, saddle-point RHF orbitals"),
    ("stable", "n2_2_50"): (os.path.join(EXP, "stable_HF", "results.jsonl"), "N$_2$ 2.50 Å, stable RHF orbitals"),
}
ARM = {  # arm -> (colour, label, linestyle)
    "A": (CB_BLUE, "A  EN-CSF, sen-0 ref. (HF det.), raw self-row $c_2$ [pre-fix baseline]", "-"),
    "F": (CB_PURPLE, "F  EN-CSF, literal HF det. (self-row clipped = current en-csf)", "-"),
    "B": (CB_VERMIL, "B  oracle, raw", "-"),
    "C": (CB_ORANGE, "C  oracle, $|\\theta|\\leq\\pi/4$", "-"),
    "E": (CB_GREEN, "E  oracle, joint optimum", "-"),
    "D": ("0.4", "D  $\\theta = 0$ (no rotations)", "-"),
    "A0": (CB_SKY, "A0 arm A on the old UCSF cache", "--"),
}
SHOT_MARKER = {10_000: "o", 100_000: "s", 1_000_000: "^", 10_000_000: "D"}


def load():
    data = {}
    for key, (path, _title) in SOURCES.items():
        if not os.path.exists(path):
            continue
        frame, geom = key
        rows = [json.loads(l) for l in open(path)]
        data[key] = [r for r in rows if r["geom"] == geom]
    return data


def log_sem(values):
    v = np.asarray([x for x in values if x > 0], dtype=float)
    if len(v) == 0:
        return np.nan, 0.0, 0.0
    if len(v) == 1:
        return float(v[0]), 0.0, 0.0
    lv = np.log(v)
    c, sem = np.exp(lv.mean()), lv.std(ddof=1) / np.sqrt(len(lv))
    return c, c - np.exp(lv.mean() - sem), np.exp(lv.mean() + sem) - c


def agg(rows, arm, shots):
    sel = [r for r in rows if r["arm"] == arm and r["shots"] == shots]
    err = [abs(r["err_mHa"]) * 1e-3 for r in sel]          # Ha
    dim = [r["n_dets"] for r in sel]
    return sel, err, dim


def _panels(data):
    keys = [k for k in SOURCES if k in data]
    fig_w = 4.3 * len(keys)
    return keys, fig_w


def _legend(fig, arms_present, extra=()):
    handles = [Line2D([], [], color=ARM[a][0], ls=ARM[a][2], marker="o", label=ARM[a][1]) for a in arms_present]
    handles += list(extra)
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=2, fontsize=8, frameon=False)


def plot_vs_shots(data, out):
    keys, w = _panels(data)
    fig, axes = plt.subplots(2, len(keys), figsize=(w, 7.6), squeeze=False, sharex=True,
                             gridspec_kw={"height_ratios": [3, 1.1]})
    seen = []
    for col, key in enumerate(keys):
        rows, ax, ax2 = data[key], axes[0][col], axes[1][col]
        shots_all = sorted({r["shots"] for r in rows})
        for arm in ARM:
            pts = []
            for n in shots_all:
                sel, err, _dim = agg(rows, arm, n)
                if sel:
                    c, lo, hi = log_sem(err)
                    pts.append((n, c, lo, hi, np.mean([r["S2"] is not None and r["S2"] < 0.1 for r in sel])))
            if not pts:
                continue
            seen.append(arm)
            x = [p[0] for p in pts]
            ax.errorbar(x, [p[1] for p in pts], yerr=[[p[2] for p in pts], [p[3] for p in pts]], fmt="o",
                        ls=ARM[arm][2], capsize=3, color=ARM[arm][0])
            ax2.plot(x, [p[4] for p in pts], marker="o", ms=4, ls=ARM[arm][2], color=ARM[arm][0])
        ax.axhline(CHEM_ACCURACY_HA, color="grey", ls="--", lw=0.6)
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_title(SOURCES[key][1], fontsize=9)
        ax2.set_xscale("log"); ax2.set_ylim(-0.05, 1.05); ax2.set_xlabel("Shots")
        if col == 0:
            ax.set_ylabel("Abs. energy error (Ha)")
            ax2.set_ylabel("singlet fraction")
        panel_label(ax, "abc"[col])
    ax_l = axes[0][0]
    _legend(fig, [a for a in ARM if a in seen],
            [Line2D([], [], color="grey", ls="--", lw=0.8, label=f"chemical accuracy ({CHEM_ACCURACY_HA} Ha)")])
    fig.suptitle("N$_2$ SQD, uniform shot allocation, en-csf pipeline (5 seeds; geometric mean, log-SEM)", y=1.0, fontsize=10)
    fig.tight_layout(rect=(0, 0.21, 1, 0.97))
    for ext in ("png", "pdf"):
        fig.savefig(f"{out}.{ext}", dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_vs_dim(data, out):
    keys, w = _panels(data)
    fig, axes = plt.subplots(1, len(keys), figsize=(w, 6.0), squeeze=False, sharey=True)
    seen = []
    for col, key in enumerate(keys):
        rows, ax = data[key], axes[0][col]
        shots_all = sorted({r["shots"] for r in rows})
        for arm in ARM:
            centers = []
            for n in shots_all:
                sel, err, dim = agg(rows, arm, n)
                if not sel:
                    continue
                mk = SHOT_MARKER.get(n, "x")
                for r, e in zip(sel, err):
                    single = r["S2"] is not None and r["S2"] < 0.1
                    ax.scatter(r["n_dets"], e, s=14, marker=mk, alpha=0.55, linewidths=0.8,
                               facecolors=ARM[arm][0] if single else "none", edgecolors=ARM[arm][0])
                ec, elo, ehi = log_sem(err)
                dc, dlo, dhi = log_sem(dim)
                centers.append((dc, ec))
                ax.errorbar(dc, ec, yerr=[[elo], [ehi]], xerr=[[dlo], [dhi]], fmt=mk, ms=8, capsize=2,
                            color=ARM[arm][0], mec="k", mew=0.6)
            if centers:
                seen.append(arm)
                ax.plot(*zip(*centers), ls=ARM[arm][2], lw=0.9, color=ARM[arm][0], alpha=0.8)
        # label each shots group once, at the geometric-mean position of arm A (or the first arm present)
        ref_arm = "A" if any(r["arm"] == "A" for r in rows) else next(iter(ARM))
        for n in shots_all:
            sel, err, dim = agg(rows, ref_arm, n)
            if sel:
                ax.annotate(f"$10^{{{int(round(np.log10(n)))}}}$ shots", (log_sem(dim)[0], log_sem(err)[0]),
                            textcoords="offset points", xytext=(6, 8), fontsize=7, color="0.25")
        ax.axhline(CHEM_ACCURACY_HA, color="grey", ls="--", lw=0.6)
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_title(SOURCES[key][1], fontsize=9)
        ax.set_xlabel("Final problem size (distinct determinants)")
        if col == 0:
            ax.set_ylabel("Abs. energy error (Ha)")
        panel_label(ax, "abc"[col])
    shot_handles = [Line2D([], [], marker=m, color="k", ls="", mfc="k", label=f"$10^{{{int(round(np.log10(n)))}}}$ shots")
                    for n, m in SHOT_MARKER.items()]
    shot_handles.append(Line2D([], [], marker="o", color="k", ls="", mfc="none", label="single seed, ground state not a singlet"))
    shot_handles.append(Line2D([], [], color="grey", ls="--", lw=0.8, label=f"chemical accuracy ({CHEM_ACCURACY_HA} Ha)"))
    _legend(fig, [a for a in ARM if a in seen], shot_handles)
    fig.suptitle("N$_2$ SQD: energy error vs final subspace dimension, grouped by shots", y=1.0, fontsize=10)
    fig.tight_layout(rect=(0, 0.21, 1, 0.97))
    for ext in ("png", "pdf"):
        fig.savefig(f"{out}.{ext}", dpi=200, bbox_inches="tight")
    plt.close(fig)


def main():
    apply_style()
    plt.rcParams.update({"font.size": 9, "axes.labelsize": 10, "xtick.labelsize": 8, "ytick.labelsize": 8})
    data = load()
    if not data:
        raise SystemExit("no results.jsonl found; run study_amplitudes/oracle_fci_experiment.py first")
    out_dir = os.path.join(HERE, "angle_condition_figures")
    os.makedirs(out_dir, exist_ok=True)
    plot_vs_shots(data, os.path.join(out_dir, "oracle_sqd_energy_error_vs_shots"))
    plot_vs_dim(data, os.path.join(out_dir, "oracle_sqd_energy_error_vs_dim"))
    print("panels:", [f"{k[0]}/{k[1]}" for k in data], "->", out_dir)


if __name__ == "__main__":
    main()
