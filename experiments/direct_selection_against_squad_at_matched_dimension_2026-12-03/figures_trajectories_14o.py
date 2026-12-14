"""Error against dimension at N2 (10e,14o), one geometry and replicate: SQuAD, direct EN-PT2 (any sector / SQuAD's sectors),
CIPSI (x2 per iteration), HCI points of the 14o report. Usage: figures_trajectories_14o.py GEOMETRY [REPLICATE]."""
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
HCI_CSV = REPO / "results/n2_14o/rounds_and_shots_decided_during_the_run/csv/n2_14o10e_expandingsectors_hci.csv"
CHEMICAL_ACCURACY_MHA = 1.6
SMALLEST_SHOWN_MHA = 1e-4


def main() -> None:
    geometry = sys.argv[1]
    replicate = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    d = json.loads((HERE / "results" / f"n2_14o_{geometry}_rep{replicate}.json").read_text())
    fci = d["fci_energy"]
    err = lambda e: 1e3 * (e - fci)
    fig, ax = plt.subplots(figsize=(6.2, 4.6), constrained_layout=True)
    start = ([d["squad_sizes"][0]], [err(d["squad_energies"][0])])
    sizes, energies = d["squad_sizes"], d["squad_energies"]
    keep = [i for i in range(1, len(sizes)) if sizes[i] > sizes[i - 1]]
    curves = [
        ("SQuAD", "#1f6fff", "o", "-", [sizes[i] for i in keep], [energies[i] for i in keep]),
        ("direct EN-PT2, any sector", "#e8590c", "s", "-", [s["dets"] for s in d["direct_any_trajectory"]],
         [s["energy"] for s in d["direct_any_trajectory"]]),
        ("direct EN-PT2, SQuAD's sectors only", "#7b2cbf", "D", "--", [s["dets"] for s in d["direct_sectors_trajectory"]],
         [s["energy"] for s in d["direct_sectors_trajectory"]]),
    ]
    for label, color, marker, style, dets, es in curves:
        ax.plot(start[0] + dets, start[1] + [err(e) for e in es], marker=marker, ls=style, color=color, ms=3.5, lw=1.3, label=label)
    c = [(s["dets"], err(s["energy"])) for s in d["cipsi"] if err(s["energy"]) > SMALLEST_SHOWN_MHA]
    ax.plot([p[0] for p in c], [p[1] for p in c], marker="^", color="#2b8a3e", ms=5, lw=1.3, label="CIPSI, HF seed (x2 per iteration)")
    hci = sorted((int(r["dim"]), 1e3 * float(r["err"])) for r in csv.DictReader(open(HCI_CSV)) if r["system"] == geometry)
    ax.plot([p[0] for p in hci], [p[1] for p in hci], "+", color="#ff4fa3", ms=8, mew=1.5, label="HCI, HF seed (14o report)")
    ax.axhline(CHEMICAL_ACCURACY_MHA, color="0.5", ls=":", lw=1)
    ax.text(0.02, CHEMICAL_ACCURACY_MHA * 1.15, "1.6 mHa", color="0.4", fontsize=8, transform=ax.get_yaxis_transform())
    ax.set(xscale="log", yscale="log", title=f"N$_2$ {geometry} Å (10e,14o), SQuAD b = 10$^6$, replicate {replicate}",
           xlabel="Determinants in the CI space", ylabel="Energy error relative to FCI (mHa)")
    ax.legend(loc="lower left", fontsize=7.5, frameon=False)
    fig.savefig(HERE / "figures" / f"trajectories_error_against_dimension_n2_14o_{geometry}_rep{replicate}.png", dpi=200)


if __name__ == "__main__":
    main()
