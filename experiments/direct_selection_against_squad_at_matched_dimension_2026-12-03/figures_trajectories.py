"""Error against dimension, one replicate: SQuAD; direct EN-PT2 selection from SQuAD's round-1 set (anywhere, and inside
SQuAD's active sectors; both <= SQuAD's size after every round); CIPSI (doubling); HCI points of the grid report."""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
SYSTEMS = {"n2_1_10": ("N$_2$ 1.10 Å (10e,10o)", "n2", "1.10"), "n2_2_50": ("N$_2$ 2.50 Å (10e,10o)", "n2", "2.50"),
           "fe2s2": ("[2Fe-2S] (10e,10o)", "fe2s2", "fe2s2")}
HCI_CSV = "results/{m}/rounds_and_shots_decided_during_the_run_grid/csv/{m}_10o10e_expandingsectors_hci.csv"
HCI_STYLE = {"hf": ("HCI, HF seed", "#ff4fa3", "+"), "af": ("HCI, AF seed", "0.45", "x")}
CHEMICAL_ACCURACY_MHA = 1.6
SMALLEST_SHOWN_MHA = 1e-4      # CIPSI converges to FCI; errors below this are not drawn
X_LIMIT_FACTOR = 1.6           # x axis ends at this multiple of SQuAD's final size


def hci_points(molecule: str, system: str) -> dict[str, list[tuple[int, float]]]:
    rows = [r for r in csv.DictReader(open(REPO / HCI_CSV.format(m=molecule))) if r["system"] == system]
    points: dict[str, list[tuple[int, float]]] = {}
    for r in rows:
        points.setdefault(r["seed"], []).append((int(r["dim"]), 1e3 * float(r["err"])))
    return {seed: sorted(p) for seed, p in points.items()}


def shown(dets: list[int], errors: list[float], limit: float) -> tuple[list[int], list[float]]:
    kept = [(d, e) for d, e in zip(dets, errors) if e > SMALLEST_SHOWN_MHA and d <= limit]
    return [d for d, _ in kept], [e for _, e in kept]


def main() -> None:
    replicate = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.6), constrained_layout=True)
    for ax, (system, (title, molecule, csv_system)) in zip(axes, SYSTEMS.items()):
        d = json.loads((HERE / "results" / f"{system}_rep{replicate}.json").read_text())
        m = json.loads((HERE / "results" / f"{system}_rep{replicate}_more_arms.json").read_text())
        fci, t = d["fci_energy"], d["trajectory"]
        limit = X_LIMIT_FACTOR * t["squad_sizes"][-1]
        start = ([t["squad_sizes"][0]], [1e3 * (d["rounds"][0]["reference_energy"] - fci)])
        curves = [
            ("SQuAD", "#1f6fff", "o", "-", [r["reference_dets"] + r["squad_added"] for r in d["rounds"]],
             [r["squad_next_energy"] for r in d["rounds"]]),
            ("direct EN-PT2, any sector", "#e8590c", "s", "-", [s["dets"] for s in t["direct"]], [s["energy"] for s in t["direct"]]),
            ("direct EN-PT2, SQuAD's sectors only", "#7b2cbf", "D", "--", [s["dets"] for s in m["sector_restricted_trajectory"]],
             [s["energy"] for s in m["sector_restricted_trajectory"]]),
        ]
        for label, color, marker, style, dets, energies in curves:
            x, y = shown(start[0] + dets, start[1] + [1e3 * (e - fci) for e in energies], limit)
            ax.plot(x, y, marker=marker, ls=style, color=color, ms=3.5, lw=1.3, label=label)
        seed_name = "HF" if m["cipsi_seed"] == "hf" else "AF"
        x, y = shown([s["dets"] for s in m["cipsi"]], [1e3 * (s["energy"] - fci) for s in m["cipsi"]], limit)
        ax.plot(x, y, marker="^", ls="-", color="#2b8a3e", ms=5, lw=1.3, label=f"CIPSI, {seed_name} seed (x2 per iteration)")
        for seed, points in hci_points(molecule, csv_system).items():
            label, color, marker = HCI_STYLE[seed]
            x, y = shown([p[0] for p in points], [p[1] for p in points], limit)
            ax.plot(x, y, marker=marker, ls="none", color=color, ms=7, mew=1.5, label=label)
        ax.axhline(CHEMICAL_ACCURACY_MHA, color="0.5", ls=":", lw=1)
        ax.text(0.02, CHEMICAL_ACCURACY_MHA * 1.15, "1.6 mHa", color="0.4", fontsize=8, transform=ax.get_yaxis_transform())
        ax.set(xscale="log", yscale="log", title=title, xlabel="Determinants in the CI space",
               ylabel="Energy error relative to FCI (mHa)")
        ax.legend(loc="lower left", fontsize=7.5, frameon=False)
    fig.savefig(HERE / "figures" / f"trajectories_error_against_dimension_rep{replicate}.png", dpi=200)


if __name__ == "__main__":
    main()
