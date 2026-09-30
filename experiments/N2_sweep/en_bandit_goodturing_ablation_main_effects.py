"""
Isolate the marginal effect of --en-bandit-window on diagonalized ground-state
energy, per shot budget and reference condition, from the EN-bandit Good-Turing
ablation.

Holds every OTHER axis (scorer, rounds, geometry) fixed and looks at the matched
pair that differs ONLY in the axis of interest, then averages that paired
difference. This is the standard way to pull a single-factor main effect out of
a factorial design without it being confounded by the other factors.

  window effect(shots) = mean over matched (scorer, rounds, geometry)
                          combos of  E[window=3] - E[window=1]

Negative effect = that setting lowers the energy (better, since this is a
variational upper bound). win_rate is the fraction of matched pairs where the
effect went in that same (better) direction.

N2 does not sweep skip_unfunded (always False), so that axis is absent here
(contrast with the Fe2S2 version which also reports skip_unfunded effects).

Adapted from experiments/Fe2S2_sweep/en_bandit_goodturing_ablation_main_effects.py.

Usage: python3 experiments/N2_sweep/en_bandit_goodturing_ablation_main_effects.py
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


def main_effect(groups: dict, vary_key: str, fixed_keys: tuple, level_a, level_b):
    by_fixed = defaultdict(dict)
    all_keys = ("scorer", "window", "rounds", "geometry")
    for key, Es in groups.items():
        d = dict(zip(all_keys, key))
        fixed = tuple(d[k] for k in fixed_keys)
        by_fixed[fixed][d[vary_key]] = st.mean(Es)

    diffs = []
    for fixed, levels in by_fixed.items():
        if level_a in levels and level_b in levels:
            diffs.append(levels[level_b] - levels[level_a])

    if not diffs:
        return None, None, 0
    win_rate = sum(1 for d in diffs if d < 0) / len(diffs)
    return st.mean(diffs), win_rate, len(diffs)


def main() -> None:
    all_keys = ("scorer", "window", "rounds", "geometry")

    for ref_cond, sweep_root in SWEEP_ROOTS.items():
        rows = load_rows(sweep_root)
        print(f"\n{'='*80}")
        print(f"  Reference condition: {ref_cond}")
        print(f"  {len(rows)} diagonalized cells loaded")
        print(f"{'='*80}")

        for shots in SHOTS_VALUES:
            groups: dict[tuple, list[float]] = defaultdict(list)
            for r in rows:
                if r["shots"] == shots:
                    groups[tuple(r[k] for k in all_keys)].append(r["E"])
            if not groups:
                continue

            win_eff, win_rate, n = main_effect(
                groups, "window", ("scorer", "rounds", "geometry"), 1, 3)

            print(f"\n=== shots={shots:>9} ===")
            if win_eff is not None:
                print(f"  window=3 vs window=1:  mean effect = {win_eff:+.8f} Ha"
                      f"   (window=3 better in {win_rate:.0%} of {n} matched pairs)")
            else:
                print("  window effect: insufficient matched pairs")


if __name__ == "__main__":
    main()
