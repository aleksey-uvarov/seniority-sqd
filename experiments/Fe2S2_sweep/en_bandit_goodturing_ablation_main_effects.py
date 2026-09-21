"""
Isolate the marginal effect of --en-bandit-window and --en-bandit-skip-unfunded
on diagonalized ground-state energy, per shot budget, from the EN-bandit
Good-Turing ablation
(experiments/Fe2S2_sweep/casscf_orbitals_en_per_csf_orbene_en_bandit_goodturing_ablation-sample-only/).

Rather than eyeballing the full 32-row ranking, this holds every OTHER axis
(scorer, the other flag, rounds, branch) fixed and looks at the matched pair
that differs ONLY in the axis of interest, then averages that paired
difference over all 16 such matched pairs. This is the standard way to pull
a single-factor main effect out of a factorial design without it being
confounded by the other factors.

  window effect(shots)         = mean over 16 matched (scorer,skip,rounds,branch)
                                  combos of  E[window=3] - E[window=1]
  skip_unfunded effect(shots)  = mean over 16 matched (scorer,window,rounds,branch)
                                  combos of  E[skip=True] - E[skip=False]

Negative effect = that setting lowers the energy (better, since this is a
variational upper bound). win_rate is the fraction of the 16 matched pairs
where the effect went in that same (better) direction, as a robustness check
against the mean being driven by a couple of outlier pairs.

Usage: python3 experiments/Fe2S2_sweep/en_bandit_goodturing_ablation_main_effects.py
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


def main_effect(groups: dict, vary_key: str, fixed_keys: tuple, level_a, level_b):
    """Mean of E[level_b] - E[level_a] over every matched combo of fixed_keys."""
    by_fixed = defaultdict(dict)
    for key, Es in groups.items():
        d = dict(zip(("scorer", "skip_unfunded", "window", "rounds", "branch"), key))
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
    rows = load_rows()
    all_keys = ("scorer", "skip_unfunded", "window", "rounds", "branch")

    for shots in SHOTS_VALUES:
        groups: dict[tuple, list[float]] = defaultdict(list)
        for r in rows:
            if r["shots"] == shots:
                groups[tuple(r[k] for k in all_keys)].append(r["E"])
        if not groups:
            continue

        win_eff, win_rate, n = main_effect(
            groups, "window", ("scorer", "skip_unfunded", "rounds", "branch"), 1, 3)
        skip_eff, skip_rate, n2 = main_effect(
            groups, "skip_unfunded", ("scorer", "window", "rounds", "branch"), False, True)

        print(f"=== shots={shots:>9} ===")
        print(f"  window=3 vs window=1:        mean effect = {win_eff:+.8f} Ha"
              f"   (window=3 better in {win_rate:.0%} of {n} matched pairs)")
        print(f"  skip_unfunded=True vs False: mean effect = {skip_eff:+.8f} Ha"
              f"   (skip=True better in {skip_rate:.0%} of {n2} matched pairs)")
        print()


if __name__ == "__main__":
    main()
