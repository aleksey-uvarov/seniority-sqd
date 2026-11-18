"""Phase B acceptance: every run of a step against the stored record of the same cell and replicate
(PHASE_B_ACCEPTANCE_DESIGN.md next to this file). Reads run records only and prints markdown; it writes nothing.

Usage: <venv python> compare_phase_b_acceptance.py --step residual_from_generated_determinants
"""
from __future__ import annotations

import argparse
import glob
import json
from pathlib import Path

import numpy as np
import pandas as pd

from analyze_iteration1_arms import DATA as ITERATION1_DATA, GROUPS, STORED

HERE = Path(__file__).resolve().parent
REFERENCE = {
    "residual_from_generated_determinants":
        lambda family, group, replicate: STORED[family] / f"{group}_anglecap-fifth_pi" / f"replicate_{replicate}" / "en",
    "states_built_at_admission":
        lambda family, group, replicate: (ITERATION1_DATA / "end_to_end" / "tractable__fermi_level_distance" / family / group
                                          / f"replicate_{replicate}" / "en"),
}
BOUND_BEFORE_HA, BOUND_AFTER_HA = 1e-9, 1e-5


def records(run_dir: Path) -> dict:
    """{(shots, rounds): the cell's last successful post-processing record}."""
    out = {}
    for path in sorted(glob.glob(str(run_dir / "Results_*" / "Results_*" / "param_sweep_results*.jsonl"))):
        for line in open(path):
            record = json.loads(line)
            config = record["config"]
            if config.get("read_only") and record.get("status") == "success":
                out[(int(config["shots"]), int(config.get("adaptive_n_rounds") or 3))] = record
    return out


def history(run_dir: Path, shots: int, rounds: int):
    found = glob.glob(str(run_dir / "Results_*" / f"round_history_*_shots{shots}_*_rounds{rounds}_*.csv"))
    return pd.read_csv(found[0]) if len(found) == 1 else None


def round_states_identical(mine_dir: Path, theirs_dir: Path, shots: int, rounds: int):
    """Whether the two runs' exported round states (round_psi0_*.npz) are the same float64 for float64: the determinants in the
    same order, every round's E_0 and every psi_0 coefficient. None if a file is missing."""
    files = [glob.glob(str(d / "Results_*" / f"round_psi0_*_shots{shots}_*_rounds{rounds}_*.npz")) for d in (mine_dir, theirs_dir)]
    if any(len(found) != 1 for found in files):
        return None
    a, b = np.load(files[0][0]), np.load(files[1][0])
    return bool(np.array_equal(a["alpha_strings"], b["alpha_strings"]) and np.array_equal(a["beta_strings"], b["beta_strings"])
                and np.array_equal(a["round"], b["round"]) and np.array_equal(a["energy"], b["energy"])
                and all(np.array_equal(a[f"coefficients_round{int(r)}"], b[f"coefficients_round{int(r)}"]) for r in a["round"]))


def largest_relative_difference(mine: pd.Series, theirs: pd.Series) -> float:
    both = pd.concat([mine, theirs], axis=1, keys=["mine", "theirs"]).dropna()
    both = both[both["theirs"].abs() > 1e-12]
    return float(((both["mine"] - both["theirs"]).abs() / both["theirs"].abs()).max()) if len(both) else float("nan")


def compare(step: str) -> pd.DataFrame:
    rows = []
    for family, groups in GROUPS.items():
        for group in groups:
            for replicate in (1, 2, 3):
                mine_dir = HERE / "phase_b_acceptance_runs" / step / "end_to_end" / family / group / f"replicate_{replicate}" / "en"
                theirs_dir = REFERENCE[step](family, group, replicate)
                mine, theirs = records(mine_dir), records(theirs_dir)
                for cell in sorted(set(mine) | set(theirs)):
                    row = dict(family=family, group=group, replicate=replicate, shots=cell[0], rounds=cell[1],
                               ran=cell in mine, stored=cell in theirs)
                    if cell in mine and cell in theirs:
                        a, b = mine[cell], theirs[cell]
                        ha, hb = history(mine_dir, *cell), history(theirs_dir, *cell)
                        row.update(
                            round_states=round_states_identical(mine_dir, theirs_dir, *cell),
                            determinants=int(a["Total SDs (pre-split-spins)"]) == int(b["Total SDs (pre-split-spins)"]),
                            before=abs(a["rotation_info"]["E_before"] - b["rotation_info"]["E_before"]),
                            after=abs(a["rotation_info"]["E_after"] - b["rotation_info"]["E_after"]))
                        if ha is not None and hb is not None:
                            ha, hb = ha.set_index(["round", "uid"]).sort_index(), hb.set_index(["round", "uid"]).sort_index()
                            # the rows of the states that are active: a run that builds states at admission has no row for a
                            # sector it never scored, and a run over a pool has one for every state of the pool
                            active_a, active_b = ha[ha["active"] == 1], hb[hb["active"] == 1]
                            same_active = active_a.index.equals(active_b.index)
                            # a candidate one run scored and the other did not list must have no residual
                            scores = pd.concat([ha["admission_support_residual_norm"], hb["admission_support_residual_norm"]],
                                               axis=1, keys=["mine", "theirs"])
                            scores = scores[scores.notna().any(axis=1)].fillna(0.0)
                            row.update(
                                admitted=same_active,
                                shots_per_state=same_active and bool((active_a["shots_round_total"] == active_b["shots_round_total"]).all()),
                                new_determinants=same_active and bool((active_a["new_dets_this_round"] == active_b["new_dets_this_round"]).all()),
                                admission_score=largest_relative_difference(scores["mine"], scores["theirs"]),
                                largest_score_listed_by_one_run_only=float(scores.loc[(scores == 0).any(axis=1)].abs().max().max())
                                if (scores == 0).any(axis=1).any() else 0.0,
                                allocation_score=largest_relative_difference(active_a["score"], active_b["score"]),
                                scored_candidates=int(ha["admission_score"].notna().sum()) == int(hb["admission_score"].notna().sum()))
                    rows.append(row)
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--step", required=True, choices=list(REFERENCE))
    step = parser.parse_args().step
    frame = compare(step)
    both = frame[frame["ran"] & frame["stored"]]
    print(f"step `{step}`: {int(frame['stored'].sum())} stored cells, {int(frame['ran'].sum())} run, {len(both)} compared\n")
    if not len(both):
        return
    criteria = {"1 same labels admitted in every round": both["admitted"] == True,                                # noqa: E712
                "2 same shots for every state in every round": both["shots_per_state"] == True,                   # noqa: E712
                "3 same new determinants per round and final count": (both["new_determinants"] == True) & both["determinants"],  # noqa: E712
                f"4 energy before the rotation within {BOUND_BEFORE_HA:g} Ha": both["before"] <= BOUND_BEFORE_HA,
                f"4 energy after the rotation within {BOUND_AFTER_HA:g} Ha": both["after"] <= BOUND_AFTER_HA}
    print("| criterion | cells passing | of |")
    print("|---|---|---|")
    for name, passed in criteria.items():
        print(f"| {name} | {int(passed.sum())} | {len(both)} |")
    print(f"\nLargest energy difference: before the rotation {both['before'].max():.1e} Ha, after {both['after'].max():.1e} Ha "
          f"(the records keep these energies to 1e-10 Ha). Equal at that precision: before {int((both['before'] == 0).sum())}, "
          f"after {int((both['after'] == 0).sum())} of {len(both)}.")
    print(f"Exported round states (determinants in order, E_0 and every psi_0 coefficient of every round) identical as float64: "
          f"{int((both['round_states'] == True).sum())} of {len(both)}"                                             # noqa: E712
          + (f"; no exported file in {int(both['round_states'].isna().sum())}" if both['round_states'].isna().any() else "") + ".")
    print(f"Largest relative score difference (information): admission {both['admission_score'].max():.1e}, "
          f"allocation {both['allocation_score'].max():.1e}. Same number of scored candidates: "
          f"{int((both['scored_candidates'] == True).sum())} of {len(both)}; largest admission score of a candidate that "   # noqa: E712
          f"only one of the two runs lists: {both['largest_score_listed_by_one_run_only'].max():.1e} Ha^2.")
    failed = both[~np.logical_and.reduce([passed.to_numpy() for passed in criteria.values()])]
    if len(failed):
        print("\nCells failing a criterion:\n")
        print(failed.drop(columns=["ran", "stored"]).to_string(index=False))
    missing = frame[frame["stored"] & ~frame["ran"]]
    if len(missing):
        print(f"\nStored cells not run yet: {len(missing)}")


if __name__ == "__main__":
    main()
