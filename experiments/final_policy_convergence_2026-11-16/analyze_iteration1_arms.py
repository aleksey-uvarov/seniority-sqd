"""Tables for the iteration-1 arms (DECLARED_DESIGN.md next to this file, section 2). Reads run records only and prints
markdown; it writes nothing.

Reference: the stored pi/5 headline records (replicates 1-3, R = 3 and 5) and, for the seed spread at R = 3, the R0 reruns of
the pair-order study (replicates 1-5). Errors are against FCI, in mHa, after the orbital rotation unless a column says before.

Usage: <venv python> analyze_iteration1_arms.py [--reference-only]
"""
from __future__ import annotations

import argparse
import glob
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EXPERIMENTS = HERE.parent
DATA = HERE / "iteration1_runs"
HEADLINE = "spin_admission_support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates"
STORED = {
    "n2_10o": EXPERIMENTS / "N2_sweep_angle_cap_magnitudes_2026-11-11" /
    f"n2_10o_angle_cap_magnitudes_HF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20_{HEADLINE}",
    "fe2s2_10o": EXPERIMENTS / "Fe2S2_sweep_angle_cap_magnitudes_2026-11-11" /
    f"fe2s2_10o_angle_cap_magnitudes_CASSCF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20_{HEADLINE}",
}
PAIR_STUDY = EXPERIMENTS / "cheap_pair_excitation_orders_2026-11-15" / "end_to_end"
GROUPS = {"n2_10o": ["1.10", "1.50", "2.50"], "fe2s2_10o": ["fe2s2"]}
# FCI energies (Ha) from sqdlab's reference caches, as listed in the pair-order study's analysis script
FCI_HA = {("n2_10o", "1.10"): -109.04823164388019, ("n2_10o", "1.50"): -108.92301971830987,
          ("n2_10o", "2.50"): -108.75703369194126, ("fe2s2_10o", "fe2s2"): -116.51718030417177}
ARMS = ["fixed_reference", "admitted_only_rebuild", "tractable__two_state_lowering_vs_own_csf",
        "tractable__fermi_level_distance", "uniform_shots_over_active_states"]
BOUND = 1.05


def cells_in(run_dir: Path, family: str, group: str, replicate: int) -> list:
    """One row per post-processed (shots, R) cell of one replicate directory (.../replicate_<r>/<method>)."""
    rows = []
    for path in glob.glob(str(run_dir / "Results_*" / "Results_*" / "param_sweep_results*.jsonl")):
        for line in open(path):
            record = json.loads(line)
            config = record["config"]
            if not config.get("read_only") or record.get("status") != "success":
                continue
            rounds, shots = int(config.get("adaptive_n_rounds") or 3), int(config["shots"])
            rotation = record.get("rotation_info") or {}
            admitted = None
            history = glob.glob(str(run_dir / "Results_*" / f"round_history_*_shots{shots}_*_rounds{rounds}_*.csv"))
            if history:
                frame = pd.read_csv(history[0])
                admitted = tuple(frozenset(str(u).split("|")[0] for u in part.loc[part["active"] == 1, "uid"])
                                 for _, part in frame.groupby("round"))
            fci = FCI_HA[(family, group)]
            rows.append(dict(family=family, group=group, replicate=replicate, shots=shots, rounds=rounds,
                             error=(rotation["E_after"] - fci) * 1e3, error_before=(rotation["E_before"] - fci) * 1e3,
                             E_after=rotation["E_after"], E_before=rotation["E_before"],
                             dimension=int(record["Total SDs (pre-split-spins)"]), seed=config.get("seed"),
                             admitted=admitted, seconds=record.get("execution_time"),
                             rotation_converged=rotation.get("converged")))
    return rows


def load(layout) -> pd.DataFrame:
    rows = []
    for family, groups in GROUPS.items():
        for group in groups:
            for replicate in range(1, 6):
                run_dir = layout(family, group, replicate)
                if run_dir is not None and run_dir.is_dir():
                    rows += cells_in(run_dir, family, group, replicate)
    frame = pd.DataFrame(rows)
    if len(frame):
        # a cell post-processed twice keeps its last record
        frame = frame.drop_duplicates(["family", "group", "replicate", "shots", "rounds"], keep="last")
    return frame


def reference() -> pd.DataFrame:
    """Replicates 1-3 from the stored headline (R = 3 and 5); replicates 4-5 at R = 3 from the pair-order study's R0 reruns."""
    stored = load(lambda f, g, r: STORED[f] / f"{g}_anglecap-fifth_pi" / f"replicate_{r}" / "en" if r <= 3 else None)
    rerun = load(lambda f, g, r: PAIR_STUDY / f"{f}__fifth_pi__global_energy_lowering" / g / f"replicate_{r}" / "en"
                 if r >= 4 else None)
    return pd.concat([stored, rerun[rerun["rounds"] == 3]], ignore_index=True)


def arm(name: str) -> pd.DataFrame:
    method = "uniform_sectors" if name == "uniform_shots_over_active_states" else "en"
    return load(lambda f, g, r: DATA / "end_to_end" / name / f / g / f"replicate_{r}" / method)


def seed_spread(ref: pd.DataFrame) -> pd.DataFrame:
    """Per cell: the largest error ratio between two reference replicates (all ordered pairs), and how many replicates."""
    rows = []
    for key, part in ref.groupby(["family", "group", "shots", "rounds"]):
        errors = part["error"].to_numpy()
        ratios = [a / b for a, b in itertools.permutations(errors, 2)]
        rows.append(dict(zip(["family", "group", "shots", "rounds"], key), reference_replicates=len(errors),
                         reference_largest_self_ratio=max(ratios) if ratios else np.nan))
    return pd.DataFrame(rows)


def interpolated_reference_error(ref: pd.DataFrame, family, group, rounds, dimension):
    """The reference's error at ``dimension`` determinants (log-log between its budgets' means), nan outside its range."""
    part = ref[(ref.family == family) & (ref.group == group) & (ref.rounds == rounds) & (ref.replicate <= 3)]
    curve = part.groupby("shots").agg(dimension=("dimension", "mean"), error=("error", lambda e: np.exp(np.log(e).mean())))
    curve = curve.sort_values("dimension")
    if len(curve) < 2 or not curve["dimension"].min() <= dimension <= curve["dimension"].max():
        return np.nan
    return float(np.exp(np.interp(np.log(dimension), np.log(curve["dimension"]), np.log(curve["error"]))))


def compare(runs: pd.DataFrame, ref: pd.DataFrame) -> pd.DataFrame:
    on = ["family", "group", "replicate", "shots", "rounds"]
    paired = runs.merge(ref[ref.replicate <= 3], on=on, suffixes=("", "_ref"))
    assert (paired["seed"] == paired["seed_ref"]).all(), "an arm run and its reference differ in seed"
    paired["ratio"] = paired["error"] / paired["error_ref"]
    paired["ratio_before"] = paired["error_before"] / paired["error_before_ref"]
    paired["dimension_ratio"] = paired["dimension"] / paired["dimension_ref"]
    paired["same_admitted_labels"] = [a == b for a, b in zip(paired["admitted"], paired["admitted_ref"])]
    spread = seed_spread(ref)
    rows = []
    for key, part in paired.groupby(["family", "group", "rounds", "shots"]):
        family, group, rounds, shots = key
        bound = spread[(spread.family == family) & (spread.group == group) & (spread.shots == shots)
                       & (spread.rounds == rounds)]["reference_largest_self_ratio"].iloc[0]
        mean_error = float(np.exp(np.log(part["error"]).mean()))
        at_equal = interpolated_reference_error(ref, family, group, rounds, part["dimension"].mean())
        median = float(part["ratio"].median())
        rows.append(dict(family=family, group=group, rounds=rounds, shots=shots, replicates=len(part), median_ratio=median,
                         below_reference=int((part["ratio"] < 1).sum()), median_ratio_before=float(part["ratio_before"].median()),
                         dimension_ratio=float(part["dimension_ratio"].mean()), error_mHa=mean_error,
                         reference_error_mHa=float(np.exp(np.log(part["error_ref"]).mean())),
                         reference_largest_self_ratio=bound, worse_rule_i=median > BOUND, worse_rule_ii=median > bound,
                         better_than_seed_spread=median < 1 / bound,
                         ratio_at_equal_determinants=mean_error / at_equal if np.isfinite(at_equal) else np.nan,
                         same_admitted_labels=int(part["same_admitted_labels"].sum())))
    return pd.DataFrame(rows)


def markdown(frame: pd.DataFrame, floatfmt: str = ".3f") -> str:
    """A markdown table (pandas' to_markdown needs the tabulate package, which this environment does not have)."""
    def cell(value):
        if isinstance(value, (float, np.floating)):
            return "" if np.isnan(value) else format(value, floatfmt)
        return str(value)
    lines = ["| " + " | ".join(str(c) for c in frame.columns) + " |", "|" + "---|" * len(frame.columns)]
    lines += ["| " + " | ".join(cell(v) for v in row) + " |" for row in frame.itertuples(index=False)]
    return "\n".join(lines)


def show(frame: pd.DataFrame, title: str) -> None:
    print(f"\n### {title}\n")
    print(markdown(frame))


def control(ref: pd.DataFrame) -> None:
    runs = load(lambda f, g, r: DATA / "end_to_end" / "reference_rerun" / f / g / f"replicate_{r}" / "en")
    print("\n## Control: today's code state against the stored reference (replicate 1)\n")
    if not len(runs):
        print("no record yet")
        return
    paired = runs.merge(ref, on=["family", "group", "replicate", "shots", "rounds"], suffixes=("", "_ref"))
    paired["dE_after_Ha"] = (paired["E_after"] - paired["E_after_ref"]).abs()
    paired["dE_before_Ha"] = (paired["E_before"] - paired["E_before_ref"]).abs()
    paired["same_dimension"] = paired["dimension"] == paired["dimension_ref"]
    table = paired.groupby(["family", "group", "rounds"]).agg(cells=("shots", "size"), max_dE_after_Ha=("dE_after_Ha", "max"),
                                                              max_dE_before_Ha=("dE_before_Ha", "max"),
                                                              same_dimension=("same_dimension", "sum")).reset_index()
    print(markdown(table, floatfmt=".2e"))


def code_changes() -> None:
    print("\n## Code state during the runs\n")
    hashes = DATA / "logs" / "code_hashes.log"
    print("```\n" + (hashes.read_text() if hashes.is_file() else "no code_hashes.log yet\n") + "```")
    ledger = DATA / "logs" / "jobs.jsonl"
    if ledger.is_file():
        jobs = pd.DataFrame(json.loads(line) for line in ledger.open())
        print(f"\njobs finished: {len(jobs)}; failed: {int((jobs['exit'] != 0).sum())}; "
              f"sum of job wall time: {jobs['wall_s'].sum() / 3600:.2f} h; first end {jobs['end'].min()}, last end {jobs['end'].max()}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--reference-only", action="store_true", help="print the reference's seed spread and stop")
    args = parser.parse_args()
    ref = reference()
    spread = seed_spread(ref)
    print("# Iteration-1 arms against the stored pi/5 headline (10 orbitals)\n")
    print("Ratios: error (arm) / error (reference), same seed, after the orbital rotation; median of the replicates. "
          "Rule (i): worse if the median exceeds 1.05. Rule (ii): worse if it exceeds the largest ratio between two "
          "reference replicates in that cell. dimension_ratio: determinants (arm) / determinants (reference).")
    show(spread.pivot_table(index=["family", "group", "rounds"], columns="shots", values="reference_largest_self_ratio")
         .reset_index(), "Reference against itself: largest error ratio between two replicates (5 replicates at R = 3, 3 at R = 5)")
    if args.reference_only:
        return
    control(ref)
    for name in ARMS:
        runs = arm(name)
        print(f"\n## {name}\n")
        if not len(runs):
            print("no record yet")
            continue
        table = compare(runs, ref)
        columns = ["family", "group", "rounds", "shots", "replicates", "median_ratio", "below_reference", "median_ratio_before",
                   "dimension_ratio", "error_mHa", "reference_error_mHa", "reference_largest_self_ratio", "worse_rule_i",
                   "worse_rule_ii", "better_than_seed_spread", "ratio_at_equal_determinants", "same_admitted_labels"]
        show(table[columns], "per cell")
        summary = table.groupby(["family", "rounds"]).agg(
            cells=("shots", "size"), worse_rule_i=("worse_rule_i", "sum"), worse_rule_ii=("worse_rule_ii", "sum"),
            better_than_seed_spread=("better_than_seed_spread", "sum"),
            geometric_mean_of_medians=("median_ratio", lambda r: float(np.exp(np.log(r).mean()))),
            mean_dimension_ratio=("dimension_ratio", "mean")).reset_index()
        show(summary, "summary (cells = geometries x budgets)")
        print(f"\nrotations that stopped unconverged: {int((runs['rotation_converged'] == False).sum())} of {len(runs)}; "  # noqa: E712
              f"median seconds of a post-processing record: {runs['seconds'].median():.0f}")
    code_changes()


if __name__ == "__main__":
    main()
