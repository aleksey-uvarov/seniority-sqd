"""
For each shot budget, rank the 32 (scorer x skip_unfunded x window x rounds x
branch) configurations in the EN-bandit Good-Turing ablation
(experiments/Fe2S2_sweep/casscf_orbitals_en_per_csf_orbene_en_bandit_goodturing_ablation-sample-only/)
by mean diagonalized ground-state energy, and print the winner.

32 = scorer{en_bandit_loo, en_bandit_loo_goodturing}
   x skip_unfunded{False, True}
   x window{1, 3}
   x rounds{3, 9}
   x branch{all_sectors, explicit}

rotate_orbitals is NOT a separate axis here -- both rotated and unrotated
rows are pooled into each of the 32 groups (same as replicate). For a
rotated row, main.py records the PRE-rotation energy in
calculated_ground_state_energy and the real post-rotation energy in
rotation_info.E_after -- using the wrong one silently flips comparisons in
favor of unrotated cells (this bit us once already), so every row goes
through true_energy() below.

Usage: python3 experiments/Fe2S2_sweep/en_bandit_goodturing_ablation_winners_by_shots.py
"""
import glob
import json
import statistics as st
from collections import defaultdict

SWEEP_ROOT = (
    "experiments/Fe2S2_sweep/"
    "casscf_orbitals_en_per_csf_orbene_en_bandit_goodturing_ablation-sample-only"
)
SHOTS_VALUES = (10_000, 100_000, 1_000_000, 10_000_000)


def true_energy(row: dict) -> float | None:
    """Post-rotation energy when rotated, else the plain diagonalized energy."""
    cfg = row["config"]
    if cfg.get("rotate_orbitals") and row.get("rotation_info"):
        return row["rotation_info"].get("E_after")
    return row.get("calculated_ground_state_energy")


def branch_from_path(path: str) -> str:
    # .../casscf_orbitals_..._ablation-sample-only/<branch>/replicate_N/<method>/...
    return path.split(SWEEP_ROOT + "/", 1)[1].split("/", 1)[0]


def load_rows() -> list[dict]:
    rows = []
    for fp in glob.glob(f"{SWEEP_ROOT}/**/*_full_*.jsonl", recursive=True):
        branch = branch_from_path(fp)
        with open(fp) as f:
            for line in f:
                d = json.loads(line)
                E = true_energy(d)
                if E is None:
                    continue
                cfg = d["config"]
                rows.append({
                    "branch": branch,
                    "shots": cfg["shots"],
                    "scorer": cfg["adaptive_sampling_scorer"],
                    "skip_unfunded": cfg["en_bandit_skip_unfunded"],
                    "window": cfg["en_bandit_window"],
                    "rounds": cfg["adaptive_n_rounds"],
                    "E": E,
                })
    return rows


def main() -> None:
    rows = load_rows()
    print(f"{len(rows)} diagonalized cells loaded (pooled over replicate and rotation)\n")

    for shots in SHOTS_VALUES:
        groups: dict[tuple, list[float]] = defaultdict(list)
        for r in rows:
            if r["shots"] != shots:
                continue
            key = (r["scorer"], r["skip_unfunded"], r["window"], r["rounds"], r["branch"])
            groups[key].append(r["E"])

        if not groups:
            print(f"=== shots={shots:>9} : no data yet ===\n")
            continue

        ranked = sorted(groups.items(), key=lambda kv: st.mean(kv[1]))

        print(f"=== shots={shots:>9} ({len(groups)} of 32 configs present) ===")
        header = f"{'scorer':<26} {'skip_unfunded':>13} {'window':>6} {'rounds':>6} {'branch':<12} {'n':>4} {'mean_E':>16} {'stdev':>10}"
        print(header)
        for rank, (key, Es) in enumerate(ranked, start=1):
            scorer, skip, window, rounds, branch = key
            mean = st.mean(Es)
            sd = st.stdev(Es) if len(Es) > 1 else 0.0
            marker = "  <-- WINNER" if rank == 1 else ""
            print(f"{scorer:<26} {str(skip):>13} {window:>6} {rounds:>6} {branch:<12} {len(Es):>4} {mean:>16.8f} {sd:>10.6f}{marker}")
        print()


if __name__ == "__main__":
    main()
