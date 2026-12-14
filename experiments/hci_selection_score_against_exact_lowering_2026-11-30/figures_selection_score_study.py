"""Figures and printed tables of the selection-score study, from results/<system>/*.npz. Writes figures/*.png."""
from __future__ import annotations

import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker  # noqa: E402
import numpy as np  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

HERE = Path(__file__).resolve().parent
FIGURES = HERE / "figures"
SYSTEMS = {"n2_1_10": "N$_2$ 1.10 Å", "n2_2_50": "N$_2$ 2.50 Å", "fe2s2": "[2Fe-2S]"}
CHEMICAL_ACCURACY_HA = 1.6e-3
NOT_SINGLET_S2 = 0.1                       # hollow markers above this <S^2>

SQUAD = dict(color="#1F51FF", marker="o")  # repo headline style (sqdlab/plots.HEADLINE_STYLES)
HCI_COLOR = {"hf": "#CC79A7", "af": "#7F7F7F"}
CIPSI_COLOR, EXACT_COLOR = "#D55E00", "#009E73"
ORDER_STYLE = {  # (order, completed) -> label, colour, marker, line style
    (0, True): ("HCI score max$_i|H_{ai}c_i|$, completed, singlet", "#CC79A7", "P", "-"),
    (0, False): ("HCI score, not completed, any spin", "#CC79A7", "X", "--"),
    (1, True): ("EN-PT2 (CIPSI), completed, singlet", CIPSI_COLOR, "s", "-"),
    (1, False): ("EN-PT2 (CIPSI), not completed, any spin", CIPSI_COLOR, "D", "--"),
    (2, True): ("exact single lowering, completed, singlet", EXACT_COLOR, "^", "-"),
    (2, False): ("exact single lowering, not completed, any spin", EXACT_COLOR, "v", "--"),
}
PAIR_KINDS = {0: ("same spatial configuration", "#1F51FF", "-"), 1: ("other, $H_{ij} \\neq 0$", CIPSI_COLOR, "--"),
              2: ("other, $H_{ij} = 0$", EXACT_COLOR, ":")}

plt.rcParams.update({"font.size": 10, "axes.titlesize": 11, "legend.fontsize": 8, "lines.markersize": 6,
                     "axes.grid": True, "grid.alpha": 0.25, "savefig.dpi": 200})


def references(system: str) -> list[tuple[str, dict]]:
    """(label, arrays) of the reference states: SQuAD rounds, then HCI iterates."""
    out = []
    for path in sorted((HERE / "results" / system).glob("reference_squad_round_*.npz")):
        out.append((f"SQuAD round {path.stem.rsplit('_', 1)[1]}", dict(np.load(path))))
    hci = sorted((HERE / "results" / system).glob("reference_hci_*.npz"), key=lambda p: int(p.stem.rsplit("_", 1)[1]))
    for path in hci:
        seed, iteration = re.match(r"reference_hci_(\w+)_iteration_(\d+)", path.stem).groups()
        out.append((f"singlet HCI ({seed.upper()} seed) it. {iteration}", dict(np.load(path))))
    return out


def error_mha(energy: np.ndarray, fci: float) -> np.ndarray:
    return 1e3 * (np.asarray(energy) - fci)


SCORES = (  # key, label, colour, marker: max or sum over parents, with or without the denominator H_aa - E_0
    ("hci_score", "HCI score: max$_i|H_{ai}c_i|$", "#CC79A7", "P"),
    ("hci_pt2", "max, with denominator", "#7F7F7F", "X"),
    ("coupling_magnitude", "|Σ$_i H_{ai}c_i$|, no denominator", "#56B4E9", "D"),
    ("en_pt2", "EN-PT2 (CIPSI): sum, with denominator", CIPSI_COLOR, "s"),
    ("en_pt2_plus_pt3", "EN-PT2 + PT3", EXACT_COLOR, "^"),
)


def score_values(r: dict) -> dict[str, np.ndarray]:
    """Every score of SCORES for the candidates of one reference state."""
    return {"hci_score": r["hci_score"], "hci_pt2": r["hci_pt2"], "coupling_magnitude": np.abs(r["coupling"]),
            "en_pt2": r["en_pt2"], "en_pt2_plus_pt3": r["en_pt2"] - r["pt3"]}


def ranking(values: np.ndarray, exact: np.ndarray, count: int) -> tuple[float, float, float]:
    """(Spearman rho on resolved lowerings, recall of the exact top count, exact lowering captured by the score's top count)."""
    top, best = np.argsort(-values, kind="stable")[:count], np.argsort(-exact, kind="stable")[:count]
    return (resolved_spearman(values, exact), len(np.intersect1d(top, best)) / count,
            float(exact[top].sum() / exact[best].sum()))


def resolved_spearman(values: np.ndarray, exact: np.ndarray) -> float:
    """Spearman rho over candidates with a resolved exact lowering (> 1e-18 Ha; N2's symmetry-forbidden ones are 0)."""
    resolved = exact > 0
    return float(spearmanr(values[resolved], exact[resolved]).statistic)


def plain_log_ticks(axis: matplotlib.axis.Axis) -> None:
    """Ticks at 1, 2, 5 x 10^k with plain labels; no minor labels (they overlap below a decade)."""
    axis.set_major_locator(matplotlib.ticker.LogLocator(subs=(1, 2, 5)))
    axis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:,.0f}" if v >= 1 else f"{v:g}"))
    axis.set_minor_formatter(matplotlib.ticker.NullFormatter())


def chemical_accuracy_line(axis: plt.Axes) -> None:
    """Chemical accuracy, named on the line."""
    axis.axhline(1e3 * CHEMICAL_ACCURACY_HA, color="0.4", lw=0.8, ls=":")
    axis.annotate("chemical accuracy", (0.99, 1e3 * CHEMICAL_ACCURACY_HA), xycoords=("axes fraction", "data"),
                  ha="right", va="bottom", fontsize=7, color="0.35")


def plot_points(axis: plt.Axes, x: np.ndarray, y: np.ndarray, spins: np.ndarray, color: str, marker: str, ls: str,
                label: str) -> None:
    """Line with filled markers; hollow where the root is not a singlet."""
    axis.plot(x, y, color=color, ls=ls, lw=1.2, label=label, marker=marker, mfc=color, mec=color)
    hollow = np.asarray(spins) > NOT_SINGLET_S2
    if hollow.any():
        axis.plot(np.asarray(x)[hollow], np.asarray(y)[hollow], ls="none", marker=marker, mfc="white", mec=color)


def figure_trajectories() -> None:
    """Error against dimension of every growth: SQuAD's rounds, HCI and CIPSI with and without completion."""
    panels = [(s, seed) for s in SYSTEMS for seed in (("hf", "af") if s == "fe2s2" else ("hf",))]
    fig, axes = plt.subplots(1, len(panels), figsize=(4.2 * len(panels), 4.2), squeeze=False)
    for axis, (system, seed) in zip(axes[0], panels):
        t = np.load(HERE / "results" / system / "trajectories.npz")
        fci = float(t["fci_energy"])
        plot_points(axis, t["squad__sizes"], error_mha(t["squad__energies"], fci), t["squad__spins"], SQUAD["color"],
                    "o", "-", "SQuAD (before rotation)")
        for method, color, markers in (("hci", HCI_COLOR[seed], ("X", "P")), ("cipsi", CIPSI_COLOR, ("D", "s"))):
            for completed, marker, ls in ((False, markers[0], "--"), (True, markers[1], "-")):
                key = f"{method}_{seed}_{'singlet_completed' if completed else 'any_spin'}"
                label = f"{'HCI' if method == 'hci' else 'CIPSI'} ({seed.upper()} seed), " + \
                        ("completed, singlet" if completed else "not completed, any spin")
                plot_points(axis, t[f"{key}__sizes"], error_mha(t[f"{key}__energies"], fci), t[f"{key}__spins"],
                            color, marker, ls, label)
        chemical_accuracy_line(axis)
        axis.set(xscale="log", yscale="log", title=SYSTEMS[system], xlabel="determinants", ylabel="E − E$_{FCI}$ (mHa)")
        axis.legend(loc="lower left")
    fig.tight_layout()
    fig.savefig(FIGURES / "trajectories_error_against_dimension.png")
    plt.close(fig)


def figure_predicted_against_actual() -> None:
    """Per step: actual lowering and the predicted lowerings of the added determinants; raw HCI score below."""
    for system in SYSTEMS:
        t = np.load(HERE / "results" / system / "trajectories.npz")
        seeds = ("af", "hf") if system == "fe2s2" else ("hf",)
        keys = ["squad"] + [f"{m}_{s}_{c}" for s in seeds for m in ("hci", "cipsi") for c in ("any_spin", "singlet_completed")]
        fig, axes = plt.subplots(2, len(keys), figsize=(3.3 * len(keys), 5.6), sharex="col",
                                 gridspec_kw={"height_ratios": (2, 1)}, squeeze=False)
        for column, key in enumerate(keys):
            energies = t[f"{key}__energies"]
            actual = -np.diff(energies)
            step = np.arange(1, len(actual) + 1)
            top, bottom = axes[0, column], axes[1, column]
            top.plot(step, 1e3 * np.abs(actual), "k-o", ms=4, label="actual lowering")
            top.plot(step, 1e3 * t[f"{key}__predicted_en_pt2"], color=CIPSI_COLOR, marker="s", ms=4, ls="--",
                     label="Σ EN-PT2 of the added")
            top.plot(step, 1e3 * t[f"{key}__predicted_hci_pt2"], color="#CC79A7", marker="P", ms=4, ls=":",
                     label="Σ EN-PT2 of the largest parent")
            negative = actual < 0
            if negative.any():
                top.plot(step[negative], 1e3 * np.abs(actual[negative]), "o", mfc="white", mec="k", ms=4)
            bottom.plot(step, 1e3 * t[f"{key}__raw_hci_score"], color="#CC79A7", marker="P", ms=4)
            title = "SQuAD" if key == "squad" else key.replace("_", " ").replace("hci", "HCI").replace("cipsi", "CIPSI") \
                .replace(" hf", " (HF)").replace(" af", " (AF)").replace("singlet completed", "completed")
            top.set(yscale="log", title=title)
            bottom.set(yscale="log", xlabel="step (round or iteration)")
            if column == 0:
                top.set_ylabel("lowering in the step (mHa)")
                bottom.set_ylabel("Σ max$_i|H_{ai}c_i|$ (mHa)")
                top.legend(loc="lower left")
        fig.suptitle(SYSTEMS[system])
        fig.tight_layout()
        fig.savefig(FIGURES / f"{system}_predicted_against_actual_lowering_per_step.png")
        plt.close(fig)


def figure_selection_curves() -> None:
    """From each reference state: error after adding the top n of each order, against n; SQuAD's own next round."""
    for system in SYSTEMS:
        refs = references(system)
        rows = 2
        columns = int(np.ceil(len(refs) / rows))
        fig, axes = plt.subplots(rows, columns, figsize=(4.3 * columns, 4.0 * rows), squeeze=False)
        for axis, (label, r) in zip(axes.ravel(), refs):
            fci, step = r["scalars"][1], int(r["scalars"][2])
            curve = r["curve"]
            for (order, completed), (name, color, marker, ls) in ORDER_STYLE.items():
                rows_of = curve[(curve[:, 0] == order) & (curve[:, 1] == completed)]
                plot_points(axis, rows_of[:, 2], error_mha(rows_of[:, 3], fci), rows_of[:, 4], color, marker, ls, name)
            if label.startswith("SQuAD"):
                t = np.load(HERE / "results" / system / "trajectories.npz")
                r_number = int(label.split()[-1])
                axis.plot(step, error_mha(t["squad__energies"][r_number], fci), ls="none", markersize=9,
                          label="SQuAD's own next round", **SQUAD)
            axis.axhline(error_mha(r["scalars"][0], fci), color="0.5", lw=0.8)
            axis.annotate("start", (0.01, error_mha(r["scalars"][0], fci)), xycoords=("axes fraction", "data"),
                          va="bottom", fontsize=7, color="0.4")
            chemical_accuracy_line(axis)
            axis.set(xscale="log", yscale="log", title=f"{label} ({len(r['indices'])} dets)",
                     xlabel="determinants added", ylabel="E − E$_{FCI}$ (mHa)")
            plain_log_ticks(axis.xaxis)
        for axis in axes.ravel()[len(refs):]:
            axis.axis("off")
        handles, labels = axes[0, 0].get_legend_handles_labels()
        fig.legend(handles, labels, loc="lower center", ncol=min(columns + 1, 4), frameon=False)
        fig.suptitle(SYSTEMS[system])
        fig.tight_layout(rect=(0, 0.06 + 0.02 * (4 - min(columns + 1, 4)), 1, 1))
        fig.savefig(FIGURES / f"{system}_selection_curves_from_each_reference_state.png")
        plt.close(fig)


def figure_scores_against_exact() -> None:
    """Heat maps: each score against the exact single lowering, SQuAD round 2's candidates, every system."""
    scores = (("hci_score", "HCI score max$_i|H_{ai}c_i|$ (Ha)"), ("en_pt2", "EN-PT2 lowering (Ha)"),
              ("en_pt2_plus_pt3", "EN-PT2 + PT3 lowering (Ha)"))
    fig, axes = plt.subplots(len(SYSTEMS), len(scores), figsize=(12, 3.6 * len(SYSTEMS)), squeeze=False)
    for row, system in enumerate(SYSTEMS):
        r = dict(np.load(HERE / "results" / system / "reference_squad_round_2.npz"))
        r["en_pt2_plus_pt3"] = r["en_pt2"] - r["pt3"]
        exact = r["exact_single"]
        for column, (key, label) in enumerate(scores):
            axis = axes[row, column]
            values = r[key]
            keep = (values > 0) & (exact > 0)
            axis.hexbin(values[keep], exact[keep], xscale="log", yscale="log", bins="log", gridsize=60, cmap="Blues",
                        mincnt=1)
            if key != "hci_score":
                low, high = exact[keep].min(), exact[keep].max()
                axis.plot([low, high], [low, high], color="0.3", lw=0.8, ls="--")
                axis.annotate("y = x", (high, high), fontsize=7, color="0.3", ha="right", va="bottom")
            _, recall, captured = r[f"ranking__{key}"]
            rho = resolved_spearman(values, exact)
            axis.text(0.03, 0.97, f"Spearman ρ = {rho:.2f}\ntop-{int(r['scalars'][2])} recall = {recall:.2f}\n"
                      f"exact lowering captured = {captured:.3f}", transform=axis.transAxes, va="top", fontsize=8,
                      bbox=dict(fc="white", ec="0.8"))
            axis.set(xlabel=label, ylabel="exact single lowering (Ha)" if column == 0 else None)
            axis.set_title(f"{SYSTEMS[system]}, SQuAD round 2 state", fontsize=10)
            axis.grid(False)
    fig.tight_layout()
    fig.savefig(FIGURES / "scores_against_exact_single_lowering_squad_round_2.png")
    plt.close(fig)


def figure_ranking_summary() -> None:
    """Share of the exact top-k lowering captured by each score's top k, at every reference state."""
    fig, axes = plt.subplots(1, len(SYSTEMS), figsize=(5 * len(SYSTEMS), 4.4), squeeze=False)
    for axis, system in zip(axes[0], SYSTEMS):
        refs = references(system)
        for offset, (key, label, color, marker) in enumerate(SCORES):
            values = [ranking(score_values(r)[key], r["exact_single"], int(r["scalars"][2]))[2] for _, r in refs]
            axis.plot(np.arange(len(refs)) + 0.1 * (offset - 2), values, ls="none", marker=marker, color=color,
                      label=label)
        axis.set_xticks(range(len(refs)), [label.replace("singlet HCI", "HCI").replace(" seed", "") for label, _ in refs],
                        rotation=35, ha="right", fontsize=8)
        axis.set(title=SYSTEMS[system], ylabel="exact lowering captured by the top k\n(k = the reference's own step)")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=len(SCORES), frameon=False)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    fig.savefig(FIGURES / "ranking_summary_exact_lowering_captured.png")
    plt.close(fig)


def figure_pt_orders() -> None:
    """Variational, +PT2 and +PT2+PT3 errors at every reference state; hollow = below FCI (|error| shown)."""
    fig, axes = plt.subplots(1, len(SYSTEMS), figsize=(5 * len(SYSTEMS), 4.2), squeeze=False)
    for axis, system in zip(axes[0], SYSTEMS):
        refs = references(system)
        x = np.arange(len(refs))
        e_var = np.array([r["scalars"][0] for _, r in refs])
        fci = refs[0][1]["scalars"][1]
        e2 = np.array([-r["en_pt2"].sum() for _, r in refs])
        e3 = np.array([r["pt3"].sum() for _, r in refs])
        for values, label, color, marker in ((e_var, "variational", "k", "o"), (e_var + e2, "+ EN-PT2", CIPSI_COLOR, "s"),
                                             (e_var + e2 + e3, "+ EN-PT2 + PT3", EXACT_COLOR, "^")):
            error = error_mha(values, fci)
            axis.plot(x, np.abs(error), color=color, marker=marker, ls="-", lw=1, label=label)
            below = error < 0
            axis.plot(x[below], np.abs(error[below]), ls="none", marker=marker, mfc="white", mec=color)
        chemical_accuracy_line(axis)
        axis.set_xticks(x, [label.replace("singlet HCI", "HCI").replace(" seed", "") for label, _ in refs], rotation=35,
                        ha="right", fontsize=8)
        axis.set(yscale="log", title=SYSTEMS[system], ylabel="|E − E$_{FCI}$| (mHa)")
        axis.legend(loc="lower left")
    fig.tight_layout()
    fig.savefig(FIGURES / "pt2_against_pt3_total_energies.png")
    plt.close(fig)


def figure_pairs() -> None:
    """Distribution of pair lowering / sum of single lowerings among the 300 best candidates, SQuAD rounds 1-3."""
    fig, axes = plt.subplots(3, len(SYSTEMS), figsize=(4.6 * len(SYSTEMS), 9.5), squeeze=False, sharex=True)
    for column, system in enumerate(SYSTEMS):
        for row, (label, r) in enumerate([x for x in references(system) if x[0].startswith("SQuAD")]):
            axis = axes[row, column]
            exact = r["exact_single"]
            ratio = r["pair_lowering"] / (exact[r["pair_first"]] + exact[r["pair_second"]])
            for kind, (name, color, ls) in PAIR_KINDS.items():
                values = np.sort(ratio[r["pair_kind"] == kind])
                if len(values):
                    axis.plot(values, np.arange(1, len(values) + 1) / len(values), color=color, ls=ls,
                              label=f"{name} ({len(values)})")
            axis.axvline(1.0, color="0.4", lw=0.8)
            axis.set(xscale="log", title=f"{SYSTEMS[system]}, {label}", ylabel="fraction of pairs")
            axis.xaxis.set_major_locator(matplotlib.ticker.FixedLocator([0.8, 0.9, 1.0, 1.1, 1.25, 1.5, 2.0]))
            axis.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
            axis.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
            # Lower right is empty: every curve reaches 1 near ratio 1.
            axis.legend(loc="lower right", fontsize=7)
            if row == 2:
                axis.set_xlabel("ΔE(i and j) / (ΔE(i) + ΔE(j))")
    fig.tight_layout()
    fig.savefig(FIGURES / "pair_lowering_against_sum_of_singles.png")
    plt.close(fig)


def figure_enabling() -> None:
    """i coupled to the state, j coupled only to i: extra lowering of j once i is in, against HCI's next-step score."""
    fig, axes = plt.subplots(1, len(SYSTEMS), figsize=(4.6 * len(SYSTEMS), 4.0), squeeze=False)
    for axis, system in zip(axes[0], SYSTEMS):
        r = dict(np.load(HERE / "results" / system / "reference_squad_round_1.npz"))
        if len(r["enabling_pair"]) == 0:
            axis.axis("off")
            continue
        extra = r["enabling_pair"] - r["exact_single"][r["enabling_i"].astype(int)]
        keep = extra > 0
        axis.hexbin(r["enabling_next_hci_score"][keep], extra[keep], xscale="log", yscale="log", bins="log",
                    gridsize=50, cmap="Blues", mincnt=1)
        eps = r["scalars"][4]
        axis.axvline(eps, color=HCI_COLOR["hf"], lw=1)
        axis.annotate(f"HCI ε = {eps:.0e} Ha", (eps, 0.97), xycoords=("data", "axes fraction"), rotation=90,
                      ha="right", va="top", fontsize=7, color="0.3")
        axis.set(xscale="log", yscale="log", title=f"{SYSTEMS[system]}, SQuAD round 1 state",
                 xlabel="HCI next-step score |H$_{ji}$ c$_i'$| (Ha)", ylabel="extra lowering of j once i is in (Ha)")
        axis.grid(False)
    fig.tight_layout()
    fig.savefig(FIGURES / "enabling_pairs_against_hci_next_step.png")
    plt.close(fig)


def print_tables() -> None:
    """Markdown tables for the README."""
    print("\n### Matched step: error (mHa) after adding the reference's own step size n, from each reference state\n")
    print("| system | reference | dets | n | SQuAD next round | HCI score, compl. | EN-PT2, compl. | exact, compl. | "
          "HCI score, not compl. | EN-PT2, not compl. | exact, not compl. |")
    print("|---|---|---|---|---|---|---|---|---|---|---|")
    for system in SYSTEMS:
        t = np.load(HERE / "results" / system / "trajectories.npz")
        for label, r in references(system):
            fci, step, curve = r["scalars"][1], int(r["scalars"][2]), r["curve"]
            cells = []
            for completed in (True, False):
                for order in range(3):
                    rows = curve[(curve[:, 0] == order) & (curve[:, 1] == completed)]
                    at = rows[np.argmin(np.abs(rows[:, 2] - step))]
                    spin = "" if at[4] <= NOT_SINGLET_S2 else f" (S²={at[4]:.2f})"
                    cells.append(f"{error_mha(at[3], fci):.3f}{spin}")
            squad = f"{error_mha(t['squad__energies'][int(label.split()[-1])], fci):.3f}" if label.startswith("SQuAD") else "–"
            print(f"| {SYSTEMS[system]} | {label} | {len(r['indices'])} | {step} | {squad} | " + " | ".join(cells) + " |")

    print("\n### Ranking: Spearman ρ (resolved lowerings) / recall of the exact top n / exact lowering captured by the score's top n\n")
    print("| system | reference | HCI score (max) | max, with denominator | |sum|, no denominator | EN-PT2 (sum, with "
          "denominator) | EN-PT2 + PT3 |")
    print("|---|---|---|---|---|---|---|")
    for system in SYSTEMS:
        for label, r in references(system):
            values = score_values(r)
            cells = []
            for key, *_ in SCORES:
                rho, recall, captured = ranking(values[key], r["exact_single"], int(r["scalars"][2]))
                cells.append(f"{rho:.2f} / {recall:.2f} / {captured:.3f}")
            print(f"| {SYSTEMS[system]} | {label} | " + " | ".join(cells) + " |")

    print("\n### Total energies: errors (mHa) of variational, +PT2, +PT2+PT3\n")
    print("| system | reference | variational | + EN-PT2 | + EN-PT2 + PT3 | intruders skipped |")
    print("|---|---|---|---|---|---|")
    for system in SYSTEMS:
        for label, r in references(system):
            fci, e = r["scalars"][1], r["scalars"][0]
            e2, e3 = -r["en_pt2"].sum(), r["pt3"].sum()
            print(f"| {SYSTEMS[system]} | {label} | {error_mha(e, fci):.4f} | {error_mha(e + e2, fci):.4f} | "
                  f"{error_mha(e + e2 + e3, fci):.4f} | {int((r['denominator'] <= 1e-13).sum())} |")

    print("\n### Pairs among the 300 best single additions: median [5 %, 95 %] of ΔE(i and j) / (ΔE(i) + ΔE(j))\n")
    print("| system | reference | same configuration | other, H_ij ≠ 0 | other, H_ij = 0 |")
    print("|---|---|---|---|---|")
    for system in SYSTEMS:
        for label, r in references(system):
            exact = r["exact_single"]
            ratio = r["pair_lowering"] / (exact[r["pair_first"]] + exact[r["pair_second"]])
            cells = []
            for kind in PAIR_KINDS:
                values = ratio[r["pair_kind"] == kind]
                cells.append(f"{np.median(values):.3f} [{np.quantile(values, 0.05):.3f}, {np.quantile(values, 0.95):.3f}] "
                             f"({len(values)})" if len(values) else "–")
            print(f"| {SYSTEMS[system]} | {label} | " + " | ".join(cells) + " |")

    print("\n### Enabling pairs (j coupled only to i): count, extra lowering, share HCI would pick next step\n")
    print("| system | reference | pairs | Σ extra lowering (mHa) | largest (mHa) | share of Σ with HCI score > ε |")
    print("|---|---|---|---|---|---|")
    for system in SYSTEMS:
        for label, r in references(system):
            if len(r["enabling_pair"]) == 0:
                print(f"| {SYSTEMS[system]} | {label} | 0 | – | – | – |")
                continue
            extra = r["enabling_pair"] - r["exact_single"][r["enabling_i"].astype(int)]
            picked = r["enabling_next_hci_score"] > r["scalars"][4]
            print(f"| {SYSTEMS[system]} | {label} | {len(extra)} | {1e3 * extra.sum():.4f} | {1e3 * extra.max():.4f} | "
                  f"{extra[picked].sum() / extra.sum():.3f} |")


def squad_additions(system: str, round_number: int) -> np.ndarray:
    """FCI indices (PyCI's full-CI order, as the results) of the determinants SQuAD added after the given round."""
    import pyci
    squad = np.load(HERE / "squad_round_states" / f"{system}.npz", allow_pickle=True)
    wfn = pyci.fullci_wfn(int(squad["norb"]), 5, 5)
    wfn.add_all_dets()
    index = {(int(a), int(b)): i for i, (a, b) in enumerate(wfn.to_det_array()[:, :, 0])}
    sizes = squad["bag_size"]
    return np.array([index[(int(a), int(b))] for a, b in zip(squad["alpha_strings"][sizes[round_number - 1]:sizes[round_number]],
                                                             squad["beta_strings"][sizes[round_number - 1]:sizes[round_number]])])


def print_mechanism_tables() -> None:
    """SQuAD's own additions scored like the scores, parent interference, and predicted against actual lowering."""
    print("\n### SQuAD's next-round additions against the exact top n (n = what SQuAD added)\n")
    print("| system | round | added | recall of the exact top n | exact lowering captured | HCI score's top n captures |")
    print("|---|---|---|---|---|---|")
    for system in SYSTEMS:
        for label, r in references(system):
            if not label.startswith("SQuAD"):
                continue
            round_number = int(label.split()[-1])
            added = squad_additions(system, round_number)
            position = {c: k for k, c in enumerate(r["candidates"].tolist())}
            picked = np.array([position[a] for a in added.tolist() if a in position], dtype=int)
            exact, n = r["exact_single"], len(added)
            best = np.argsort(-exact, kind="stable")[:n]
            print(f"| {SYSTEMS[system]} | {round_number} | {n} | {len(np.intersect1d(picked, best)) / n:.2f} | "
                  f"{exact[picked].sum() / exact[best].sum():.3f} | {ranking(r['hci_score'], exact, n)[2]:.3f} |")

    print("\n### Parent interference |sum_i H_ai c_i| / max_i |H_ai c_i| over the exact top n (1 = one parent)\n")
    print("| system | reference | median [5 %, 95 %] | share < 0.5 (cancel) | share > 2 (add up) |")
    print("|---|---|---|---|---|")
    for system in SYSTEMS:
        for label, r in references(system):
            top = np.argsort(-r["exact_single"], kind="stable")[:int(r["scalars"][2])]
            ratio = np.abs(r["coupling"][top]) / r["hci_score"][top]
            q = np.quantile(ratio, (0.5, 0.05, 0.95))
            print(f"| {SYSTEMS[system]} | {label} | {q[0]:.2f} [{q[1]:.2f}, {q[2]:.2f}] | {np.mean(ratio < 0.5):.2f} | "
                  f"{np.mean(ratio > 2):.2f} |")

    print("\n### Predicted / actual lowering per step, median [min, max] over steps lowering > 1e-7 Ha\n")
    print("| system | trajectory | steps | sum of EN-PT2 of the added | sum of largest-parent EN-PT2 |")
    print("|---|---|---|---|---|")
    for system in SYSTEMS:
        t = np.load(HERE / "results" / system / "trajectories.npz")
        for name in t["names"]:
            actual = -np.diff(t[f"{name}__energies"])
            kept = actual > 1e-7
            if not kept.any():
                continue
            cells = []
            for key in ("predicted_en_pt2", "predicted_hci_pt2"):
                ratio = t[f"{name}__{key}"][kept] / actual[kept]
                cells.append(f"{np.median(ratio):.2f} [{ratio.min():.2f}, {ratio.max():.2f}]")
            print(f"| {SYSTEMS[system]} | {name} | {kept.sum()} | " + " | ".join(cells) + " |")


def main() -> None:
    FIGURES.mkdir(exist_ok=True)
    available = [s for s in SYSTEMS if (HERE / "results" / s / "provenance.json").exists()]
    for system in list(SYSTEMS):
        if system not in available:
            SYSTEMS.pop(system)
    figure_trajectories()
    figure_predicted_against_actual()
    figure_selection_curves()
    figure_scores_against_exact()
    figure_ranking_summary()
    figure_pt_orders()
    figure_pairs()
    figure_enabling()
    print_tables()
    print_mechanism_tables()


if __name__ == "__main__":
    main()
