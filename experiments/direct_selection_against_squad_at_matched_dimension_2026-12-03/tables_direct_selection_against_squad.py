"""Markdown tables from results/<system>_rep<k>.json. Usage: tables_direct_selection_against_squad.py [replicate ...]."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SYSTEMS = {"n2_1_10": "N$_2$ 1.10 Å", "n2_2_50": "N$_2$ 2.50 Å", "fe2s2": "[2Fe-2S]"}
CLASSES = ("nonzero_residual", "no_hamiltonian_connection", "zero_coefficient_parents_only", "cancellation")
MHA = 1e3


def load(system: str, replicate: int) -> dict | None:
    path = HERE / "results" / f"{system}_rep{replicate}.json"
    return json.loads(path.read_text()) if path.exists() else None


def main() -> None:
    replicates = [int(a) for a in sys.argv[1:]] or [1]
    runs = [(s, k, d) for s in SYSTEMS for k in replicates if (d := load(s, k))]

    print("### Matched step from SQuAD's own psi_0 (error after the step, mHa; direct = whole configurations in EN-PT2 order)\n")
    print("| system | rep | round | reference dets | SQuAD added | SQuAD | direct added (<= / >=) | direct (<= / >=) | SQuAD / direct(>=) |")
    print("|---|---|---|---|---|---|---|---|---|")
    for s, k, d in runs:
        f = d["fci_energy"]
        for r in d["rounds"][:3]:
            sq, dl, do = (MHA * (r[x] - f) for x in ("squad_next_energy", "direct_energy_under", "direct_energy_over"))
            print(f"| {SYSTEMS[s]} | {k} | {r['round']} | {r['reference_dets']} | {r['squad_added']} | {sq:.3f} | "
                  f"{r['direct_added_under']} / {r['direct_added_over']} | {dl:.3f} / {do:.3f} | {sq / do:.1f} |")

    print("\n### Every round: how often the direct step (<= SQuAD's count) ends lower; matched-trajectory end point\n")
    print("| system | rep | rounds | direct (<=) lower | SQuAD final dets / error (mHa) | direct trajectory (total <= SQuAD after every round) dets / error (mHa) |")
    print("|---|---|---|---|---|---|")
    for s, k, d in runs:
        f = d["fci_energy"]
        lower = sum(r["direct_energy_under"] < r["squad_next_energy"] - 1e-12 for r in d["rounds"])
        t = d["trajectory"]
        print(f"| {SYSTEMS[s]} | {k} | {len(d['rounds'])} | {lower} | {t['squad_sizes'][-1]} / "
              f"{MHA * (t['squad_energies_after_each_addition'][-1] - f):.4f} | {t['direct'][-1]['dets']} / "
              f"{MHA * (t['direct'][-1]['energy'] - f):.4f} |")

    print("\n### SQuAD's newly drawn determinants by initial residual r_a = <a|H|psi_0> (summed over rounds)\n")
    print("| system | rep | drawn new | nonzero r_a | zero: no H connection | zero: zero-coefficient parents only | zero: cancellation | completion-only dets (nonzero / zero r_a) | largest |r_a| called zero / smallest nonzero (Ha) |")
    print("|---|---|---|---|---|---|---|---|---|")
    for s, k, d in runs:
        total = {c: sum(r["drawn_classes"][c] for r in d["rounds"]) for c in CLASSES}
        comp_nz = sum(r["completion_only_classes"]["nonzero_residual"] for r in d["rounds"])
        comp_z = sum(sum(r["completion_only_classes"][c] for c in CLASSES[1:]) for r in d["rounds"])
        zmax = max((r["largest_zero_residual_ha"] or 0) for r in d["rounds"])
        nzmin = min(r["smallest_nonzero_residual_ha"] for r in d["rounds"] if r["smallest_nonzero_residual_ha"])
        print(f"| {SYSTEMS[s]} | {k} | {sum(total.values())} | " + " | ".join(str(total[c]) for c in CLASSES)
              + f" | {comp_nz} / {comp_z} | {zmax:.1e} / {nzmin:.1e} |")

    print("\n### Energy change (mHa) of each group of drawn determinants, completed to whole configurations, rounds with any zero-r_a draw\n")
    print("| system | rep | round | nonzero group: dets / ΔE | zero group: dets / ΔE | together: dets / ΔE | together − sum |")
    print("|---|---|---|---|---|---|---|")
    for s, k, d in runs:
        for r in d["rounds"]:
            g = r["groups"]
            if g["zero_residual"]["drawn"] == 0:
                continue
            e = {n: MHA * g[n]["energy_change_ha"] for n in g}
            print(f"| {SYSTEMS[s]} | {k} | {r['round']} | {g['nonzero_residual']['after_completion']} / {e['nonzero_residual']:.4f} | "
                  f"{g['zero_residual']['after_completion']} / {e['zero_residual']:.2e} | {g['both']['after_completion']} / "
                  f"{e['both']:.4f} | {e['both'] - e['nonzero_residual'] - e['zero_residual']:.4f} |")

    print("\n### Classical work per round, median [max] over rounds (same r_a vector feeds SQuAD's Eq. 9/12 and the direct ranking)\n")
    print("| system | rep | candidates scored | nonzero terms H_ai c_i | residual (s) | rank + group (s) |")
    print("|---|---|---|---|---|---|")
    for s, k, d in runs:
        w = {key: np.array([r["classical_work"][key] for r in d["rounds"]]) for key in d["rounds"][0]["classical_work"]}
        fmt = lambda a, p: f"{np.median(a):{p}} [{a.max():{p}}]"
        print(f"| {SYSTEMS[s]} | {k} | {fmt(w['candidates_scored'], '.0f')} | {fmt(w['nonzero_terms_H_ai_c_i'], '.0f')} | "
              f"{fmt(w['seconds_residual'], '.3f')} | {fmt(w['seconds_rank_and_group'], '.3f')} |")


if __name__ == "__main__":
    main()
