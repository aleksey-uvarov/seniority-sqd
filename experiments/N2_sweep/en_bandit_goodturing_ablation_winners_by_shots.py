"""
For each shot budget and reference condition, rank the
(scorer x window x rounds x geometry) configurations in the EN-bandit
Good-Turing ablation by mean diagonalized ground-state energy, and print
the winner.

N2 factorial axes:
  scorer     {en_bandit_loo, en_bandit_loo_goodturing}
  window     {1, 3}
  rounds     {3, 9}
  geometry   {n2_1_10, n2_1_50, n2_2_50}
  ref_cond   {hf_ref, sen0}                   -- separate tables

skip_unfunded is always False in these N2 runs (not swept), so it is not
an axis here.

rotate_orbitals is NOT a separate axis -- both rotated and unrotated rows
are pooled into each group (same as replicate). For a rotated row, main.py
records the PRE-rotation energy in calculated_ground_state_energy and the
real post-rotation energy in rotation_info.E_after -- every row goes
through true_energy() below.

Adapted from experiments/Fe2S2_sweep/en_bandit_goodturing_ablation_winners_by_shots.py.

Usage: python3 experiments/N2_sweep/en_bandit_goodturing_ablation_winners_by_shots.py
"""
import glob
import json
import statistics as st
from collections import defaultdict
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]

SWEEP_ROOTS = {
    "hf_ref": str(REPO_ROOT / "experiments/N2_sweep/HF_orbitals_en_csf_hf_ref_en_bandit_goodturing_ablation-sample-only"),
    "sen0": str(REPO_ROOT / "experiments/N2_sweep/HF_orbitals_en_csf_sen0_ref_en_bandit_goodturing_ablation-sample-only"),
}
SHOTS_VALUES = (10_000, 100_000, 1_000_000, 10_000_000)


def true_energy(row: dict) -> float | None:
    cfg = row["config"]
    if cfg.get("rotate_orbitals") and row.get("rotation_info"):
        return row["rotation_info"].get("E_after")
    return row.get("calculated_ground_state_energy")


def geometry_from_path(path: str, sweep_root: str) -> str:
    return path.split(sweep_root + "/", 1)[1].split("/", 1)[0]


def load_rows(sweep_root: str) -> list[dict]:
    rows = []
    for fp in glob.glob(f"{sweep_root}/**/*_full_*.jsonl", recursive=True):
        geometry = geometry_from_path(fp, sweep_root)
        with open(fp) as f:
            for line in f:
                d = json.loads(line)
                E = true_energy(d)
                if E is None:
                    continue
                cfg = d["config"]
                rows.append({
                    "geometry": geometry,
                    "shots": cfg["shots"],
                    "scorer": cfg["adaptive_sampling_scorer"],
                    "window": cfg["en_bandit_window"],
                    "rounds": cfg["adaptive_n_rounds"],
                    "E": E,
                })
    return rows


def main() -> None:
    all_keys = ("scorer", "window", "rounds", "geometry")

    for ref_cond, sweep_root in SWEEP_ROOTS.items():
        rows = load_rows(sweep_root)
        print(f"\n{'='*80}")
        print(f"  Reference condition: {ref_cond}")
        print(f"  {len(rows)} diagonalized cells loaded (pooled over replicate and rotation)")
        print(f"{'='*80}\n")

        for shots in SHOTS_VALUES:
            groups: dict[tuple, list[float]] = defaultdict(list)
            for r in rows:
                if r["shots"] != shots:
                    continue
                key = tuple(r[k] for k in all_keys)
                groups[key].append(r["E"])

            if not groups:
                print(f"=== shots={shots:>9} : no data yet ===\n")
                continue

            ranked = sorted(groups.items(), key=lambda kv: st.mean(kv[1]))

            print(f"=== shots={shots:>9} ({len(groups)} configs present) ===")
            header = f"{'scorer':<26} {'window':>6} {'rounds':>6} {'geometry':<10} {'n':>4} {'mean_E':>16} {'stdev':>10}"
            print(header)
            for rank, (key, Es) in enumerate(ranked, start=1):
                scorer, window, rounds, geometry = key
                mean = st.mean(Es)
                sd = st.stdev(Es) if len(Es) > 1 else 0.0
                marker = "  <-- WINNER" if rank == 1 else ""
                print(f"{scorer:<26} {window:>6} {rounds:>6} {geometry:<10} {len(Es):>4} {mean:>16.8f} {sd:>10.6f}{marker}")
            print()


if __name__ == "__main__":
    main()
