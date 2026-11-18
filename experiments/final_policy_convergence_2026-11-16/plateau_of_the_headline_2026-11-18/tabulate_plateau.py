"""plateau_cells.jsonl (analyze_plateau.py) as two tables: where each stored headline cell stands against the floor of its
admitted sectors, and what one looser admission step would give. <venv python> tabulate_plateau.py > plateau_cells.md"""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
rows = [json.loads(line) for line in open(HERE / "plateau_cells.jsonl")]
rows.sort(key=lambda r: (r["label"].split("|")[0], r["shots"], r["label"]))

print("Energies before the orbital rotation, in the FCIDUMP's orbitals; errors against FCI in mHa.\n")
print("| cell | shots | sectors admitted (by round) | determinants in the subspace / in the admitted sectors | error of the subspace | "
      "floor of the admitted sectors (every determinant of them) | second-order estimate: never-drawn determinants of admitted sectors | "
      "second-order estimate: not-admitted sectors | not-admitted sectors with a score; largest score (Ha²) |")
print("|---|---|---|---|---|---|---|---|---|")
for r in rows:
    floor = r["admitted_plus_sectors_above_threshold"]["1e-06"]["error_mHa"]
    print(f"| {r['label'].replace('|', ', ').replace('_', ' ')} | {r['shots']:.0e} | {r['admitted_sectors']} ({', '.join(map(str, r['admitted_by_round']))}) | "
          f"{r['subspace_determinants']:,} / {r['determinants_of_admitted_sectors']:,} | {r['error_of_subspace_mHa']:.4f} | {floor:.4f} | "
          f"{r['second_order_never_drawn_of_admitted_mHa']:.4f} | {r['second_order_not_admitted_sectors_mHa']:.4f} | "
          f"{r['not_admitted_sectors_scored']}; {r['not_admitted_largest_score_Ha2']:.2e} |")

print("\nOne looser admission step from the stored last round: every determinant of the admitted sectors plus every determinant of the "
      "not-admitted sectors whose last-round D_res is above the threshold. Entry: error in mHa (sectors; determinants).\n")
thresholds = ["1e-06", "3e-07", "1e-07", "3e-08", "1e-08", "1e-09"]
print("| cell | shots | " + " | ".join(f"> {t} Ha²" for t in thresholds) + " |")
print("|---|---|" + "---|" * len(thresholds))
for r in rows:
    cells = [r["admitted_plus_sectors_above_threshold"][t] for t in thresholds]
    print(f"| {r['label'].replace('|', ', ').replace('_', ' ')} | {r['shots']:.0e} | "
          + " | ".join(f"{c['error_mHa']:.4f} ({c['sectors']}; {c['determinants']:,})" for c in cells) + " |")

worst = max(abs(r["recorded_last_round_energy"] - r["subspace_energy_recomputed"]) for r in rows)
score = max(r["largest_difference_recorded_vs_recomputed_score_Ha2"] for r in rows)
print(f"\nChecks over the {len(rows)} cells: largest |recorded − recomputed| subspace energy {worst:.1e} Ha; largest |recorded − recomputed| "
      f"admission score of a not-admitted sector {score:.1e} Ha².")
