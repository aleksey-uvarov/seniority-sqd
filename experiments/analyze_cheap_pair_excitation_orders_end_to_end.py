"""End-to-end comparison of the UCSF pair-excitation orders with R0 (Phase 3 of
docs/handoff_2026-11-15_cheap_pair_excitation_orders.md; gate G3 of DECLARED_DESIGN.md in the data directory).

Runs: the data directory's end_to_end/<arm>/<geometry>/replicate_<r>/en (experiments/run_cheap_pair_excitation_orders.py) and the
stored R0 headline records (run_cheap_pair_excitation_orders.STORED), paired by (family, cap, geometry, replicate, shots). Without
the CSF-span screen (n2_14o_unscreened) the reference is R0-exact-fast's own unscreened arm; every unscreened arm is also paired
with the stored screened R0 (the screen question). Per run, from the post-processing record: the error after the orbital rotation
(and before it), E - E_FCI in mHa against the FCI energies of sqdlab's reference caches; the final dimension; <S^2> after the
rotation; the labels active in the last round (round_history); the sampling and post-processing wall times.

Per cell (arm, geometry, shots): the paired ratios error_rule / error_R0 of the n replicates (design_replicates) and their median;
k/n, the replicates where the rule's error is below R0's; the smallest admitted-label Jaccard against R0. G3 for an arm and pool:
every cell complete, every cell's median ratio in [0.95, 1.05], k/n not 0/n in every cell nor n/n in every cell, every Jaccard
>= 0.9.

Outputs (data directory, end_to_end_analysis/): runs.csv (one row per run), cells.csv, gates.csv, null_distribution.csv (per cell
the five random seeds' median ratios).
Usage: .venv/bin/python experiments/analyze_cheap_pair_excitation_orders_end_to_end.py
"""
from __future__ import annotations

import glob
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))
from run_cheap_pair_excitation_orders import DATA, MAIN_FOLDER_EXPERIMENTS, STORED  # noqa: E402

OUT = DATA / "end_to_end_analysis"
# FCI energies (Ha) from sqdlab's reference caches (results/*/cache/fci/*.npz, main folder; listed 2026-11-15)
FCI_HA = {
    ("n2_10o", "1.10"): -109.04823164388019, ("n2_10o", "1.50"): -108.92301971830987, ("n2_10o", "2.50"): -108.75703369194126,
    ("fe2s2_10o", "fe2s2"): -116.51718030417177,
    ("n2_14o", "1.10"): -109.1147362994588, ("n2_14o", "1.50"): -108.99221111838293, ("n2_14o", "2.50"): -108.82052344375998,
}
RATIO_BAND = (0.95, 1.05)
JACCARD_MIN = 0.9
FAST = "global_energy_lowering_from_secular_equation"


def system_of(family: str) -> str:
    return "n2_14o" if family.startswith("n2_14o") else family


def _int_or_none(value):
    try:
        return int(value)
    except (TypeError, ValueError):
        return None


_PATTERNS = {}


def label_patterns(family: str, cap: str, rule: str, seed: str, geometry: str) -> list:
    """The open-shell pattern of every UCSF of the run's cache entry, by UCSF index (uids are "ucsf_<index>|..."), so that
    admitted labels compare across pools of different size (screened against unscreened)."""
    key = (family, cap, rule, seed, geometry)
    if key not in _PATTERNS:
        from compare_cheap_pair_excitation_orders_offline import find_entry
        from run_cheap_pair_excitation_orders import FAMILIES
        entry = find_entry(DATA / FAMILIES[family]["cache"], geometry, cap, rule, int(seed[4:]) if seed else None,
                           family == "n2_14o_screened")
        manifest = json.loads((entry / "manifest.json").read_text())
        dets = np.load(entry / "dets.npy", mmap_mode="r")
        patterns = []
        for start in manifest["offsets"][:-1]:
            occupation = np.asarray(dets[start])
            patterns.append("-".join(map(str, np.flatnonzero(occupation[0::2] + occupation[1::2] == 1))))
        _PATTERNS[key] = patterns
    return _PATTERNS[key]


def runs_in(run_dir: Path) -> list:
    """One row per post-processed (shots, R = 3) cell of one replicate directory (…/replicate_<r>/en)."""
    rows = []
    samples = {}
    for path in glob.glob(str(run_dir / "Results_*" / "param_sweep_results*.jsonl")):
        for line in open(path):
            record = json.loads(line)
            c = record["config"]
            if c.get("read_only") or record.get("status") != "success":
                continue
            samples[(c.get("shots"), c.get("adaptive_n_rounds"))] = record
    for path in glob.glob(str(run_dir / "Results_*" / "Results_*" / "param_sweep_results*.jsonl")):
        for line in open(path):
            record = json.loads(line)
            c = record["config"]
            if not c.get("read_only") or record.get("status") != "success":
                continue
            rounds = c.get("adaptive_n_rounds") or 3
            if rounds != 3:
                continue
            rotation = record.get("rotation_info") or {}
            sample = samples.get((c.get("shots"), 3), {})
            history = glob.glob(str(run_dir / "Results_*" / f"round_history_*_shots{c.get('shots')}_*_rounds3_*.csv"))
            labels = None
            if history:
                frame = pd.read_csv(history[0])
                last = frame[frame["round"] == frame["round"].max()]
                labels = frozenset(str(u).split("|")[0] for u in last.loc[last["active"] == 1, "uid"])      # "ucsf_<index>"
            rows.append(dict(shots=int(c["shots"]), E_after=rotation.get("E_after", record.get("calculated_ground_state_energy")),
                             E_before=rotation.get("E_before"), S2_after=rotation.get("S2_after"),
                             dimension=_int_or_none(record.get("Total SDs (pre-split-spins)")),      # split spins off
                             admitted_labels=labels, sampling_s=sample.get("execution_time"),
                             postprocessing_s=record.get("execution_time")))
    return rows


def collect() -> pd.DataFrame:
    rows = []
    for arm_dir in sorted((DATA / "end_to_end").glob("*__*__*")):
        family, cap, rule, *seed = arm_dir.name.split("__")
        for run_dir in arm_dir.glob("*/replicate_*/en"):
            geometry, replicate = run_dir.parts[-3], int(run_dir.parts[-2].split("_")[1])
            for row in runs_in(run_dir):
                rows.append(dict(source="this study", family=family, cap=cap, rule=rule, seed=seed[0] if seed else "",
                                 geometry=geometry, replicate=replicate, **row))
    for (family, cap), (root, experiment) in STORED.items():
        base = MAIN_FOLDER_EXPERIMENTS / root / experiment
        for run_dir in base.glob("*/replicate_*/en"):
            group = run_dir.parts[-3]
            if "_anglecap-" in group:
                group, group_cap = group.split("_anglecap-")
                if group_cap != cap:
                    continue
            replicate = int(run_dir.parts[-2].split("_")[1])
            for row in runs_in(run_dir):
                rows.append(dict(source="stored", family=family, cap=cap, rule="global_energy_lowering", seed="",
                                 geometry=group, replicate=replicate, **row))
    for row in rows:
        if row["admitted_labels"] is not None:
            patterns = label_patterns(row["family"], row["cap"], row["rule"], row["seed"], row["geometry"])
            row["admitted_labels"] = frozenset(patterns[int(u.split("_")[1])] for u in row["admitted_labels"])
    frame = pd.DataFrame(rows)
    frame["E_FCI"] = [FCI_HA[(system_of(f), g)] for f, g in zip(frame["family"], frame["geometry"])]
    frame["error_after_mHa"] = 1e3 * (frame["E_after"] - frame["E_FCI"])
    frame["error_before_mHa"] = 1e3 * (frame["E_before"] - frame["E_FCI"])
    return frame


def jaccard(a, b):
    if a is None or b is None:
        return np.nan
    return len(a & b) / len(a | b) if (a | b) else 1.0


def references_for(frame: pd.DataFrame, family: str, cap: str, rule: str) -> list:
    """(name, runs) of every reference a (family, cap, rule) arm is compared with, the primary one first.
    10o and screened 14o at pi/4: R0 rerun through the runner (this study; the stored records span several commits, so the rerun is
    the reference) and the stored R0 records. Screened 14o at pi/5 (no R0 exists): R0-exact-fast at pi/5. Unscreened 14o:
    R0-exact-fast unscreened, then the screened reference of the same cap (the screen question)."""
    ours = frame[frame["source"] == "this study"]
    stored = frame[frame["source"] == "stored"].drop_duplicates(["family", "cap", "geometry", "replicate", "shots"], keep="last")

    def arm(f, r):
        return ours[(ours["family"] == f) & (ours["cap"] == cap) & (ours["rule"] == r)]

    def screened(f):
        out = []
        if rule != "global_energy_lowering" and len(arm(f, "global_energy_lowering")):
            out.append(("R0 rerun", arm(f, "global_energy_lowering")))
        if len(stored[(stored["family"] == f) & (stored["cap"] == cap)]):
            out.append(("stored R0", stored[(stored["family"] == f) & (stored["cap"] == cap)]))
        if not out and rule != FAST:
            out.append(("R0-exact-fast", arm(f, FAST)))
        return out

    if family == "n2_14o_unscreened":
        refs = [] if rule == FAST else [("R0-exact-fast unscreened", arm(family, FAST))]
        return refs + [(name + " screened", runs) for name, runs in screened("n2_14o_screened")]
    return screened(family)


def compare(frame: pd.DataFrame) -> pd.DataFrame:
    """One row per paired run: each rule arm against each of its references (references_for). The pairing is by seed, but a
    rule whose pair order differs builds its UCSFs' determinant lists in another order, so the same seed draws other
    determinants: the pairs are matched in conditions, not common random numbers."""
    key = ["cap", "geometry", "replicate", "shots"]
    out = []
    ours = frame[frame["source"] == "this study"]
    for (family, cap, rule, seed), arm in ours.groupby(["family", "cap", "rule", "seed"]):
        for name, reference in references_for(frame, family, cap, rule):
            merged = arm.merge(reference, on=key, suffixes=("", "_ref"))
            for _, r in merged.iterrows():
                out.append(dict(family=family, cap=cap, rule=rule, seed=r["seed"], reference=name, geometry=r["geometry"],
                                shots=r["shots"], replicate=r["replicate"], error_after_mHa=r["error_after_mHa"],
                                error_after_ref_mHa=r["error_after_mHa_ref"],
                                ratio_after=r["error_after_mHa"] / r["error_after_mHa_ref"],
                                ratio_before=r["error_before_mHa"] / r["error_before_mHa_ref"],
                                identical_energy=bool(r["E_after"] == r["E_after_ref"]),
                                jaccard=jaccard(r["admitted_labels"], r["admitted_labels_ref"]),
                                dimension=r["dimension"], dimension_ref=r["dimension_ref"], S2_after=r["S2_after"]))
    return pd.DataFrame(out)


def design_replicates(family: str, rule: str, reference: str) -> int:
    """Replicates per cell by design: 5 for the 10o orders against the R0 rerun (owner, 2026-11-15 afternoon: the N2 10o seed
    noise is too large for 3), 3 for the random seeds, for the stored R0 records (replicates 1-3 only) and at 14o."""
    if family.endswith("_10o") and rule != "uniform_random" and reference == "R0 rerun":
        return 5
    return 3


def cells_and_gates(pairs: pd.DataFrame) -> tuple:
    cells = []
    for keys, part in pairs.groupby(["family", "cap", "rule", "seed", "reference", "geometry", "shots"]):
        cells.append(dict(zip(["family", "cap", "rule", "seed", "reference", "geometry", "shots"], keys),
                          n_replicates=len(part), median_ratio_after=float(part["ratio_after"].median()),
                          ratios_after=" / ".join(f"{x:.3f}" for x in part.sort_values("replicate")["ratio_after"]),
                          k_below_reference=int((part["error_after_mHa"] < part["error_after_ref_mHa"]).sum()),
                          all_energies_identical=bool(part["identical_energy"].all()),
                          min_jaccard=float(part["jaccard"].min()), max_S2_after=float(part["S2_after"].max())))
    cells = pd.DataFrame(cells)
    gates = []
    for keys, part in cells.groupby(["family", "cap", "rule", "seed", "reference"]):
        in_band = part["median_ratio_after"].between(*RATIO_BAND)
        complete = part["n_replicates"] == design_replicates(keys[0], keys[2], keys[4])
        # identical energies give k = 0 everywhere without any sign: not systematic
        systematic = bool(((part["k_below_reference"] == 0).all() or (part["k_below_reference"] == part["n_replicates"]).all())
                          and not part["all_energies_identical"].all())
        gates.append(dict(zip(["family", "cap", "rule", "seed", "reference"], keys), n_cells=len(part),
                          n_cells_complete=int(complete.sum()), n_cells_in_band=int(in_band.sum()),
                          worst_median_ratio=float(part["median_ratio_after"].iloc[np.argmax(np.abs(np.log(part["median_ratio_after"])))]),
                          systematic_sign=systematic, min_jaccard=float(part["min_jaccard"].min()),
                          passes_G3=bool(in_band.all() and complete.all() and not systematic and part["min_jaccard"].min() >= JACCARD_MIN)))
    return cells, pd.DataFrame(gates)


def seed_noise(frame: pd.DataFrame) -> pd.DataFrame:
    """R0 against itself at other seeds, per cell: the ratios error(replicate a) / error(replicate b) for the cyclic pairs of the
    replicates present (1/2, 2/3, ..., n/1) and their median. That is the spread of a paired ratio between independent runs, which
    a rule's ratios approach when its order changes a heavily drawn state's determinant order (the same seed then draws other
    determinants)."""
    ours = frame[(frame["source"] == "this study") & (frame["rule"] == "global_energy_lowering")]
    rows = []
    for keys, part in ours.groupby(["family", "cap", "geometry", "shots"]):
        err = dict(zip(part["replicate"], part["error_after_mHa"]))
        replicates = sorted(err)
        if replicates[:3] != [1, 2, 3]:
            continue
        ratios = [err[a] / err[b] for a, b in zip(replicates, replicates[1:] + replicates[:1])]
        rows.append(dict(zip(["family", "cap", "geometry", "shots"], keys), ratios=" / ".join(f"{x:.3f}" for x in ratios),
                         median_ratio=float(np.median(ratios)), max_abs_log_ratio=float(np.max(np.abs(np.log(ratios))))))
    return pd.DataFrame(rows)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    frame = collect()
    frame.drop(columns=["admitted_labels"]).to_csv(OUT / "runs.csv", index=False)
    pairs = compare(frame)
    pairs.to_csv(OUT / "pairs.csv", index=False)
    cells, gates = cells_and_gates(pairs)
    cells.to_csv(OUT / "cells.csv", index=False)
    gates.to_csv(OUT / "gates.csv", index=False)
    seed_noise(frame).to_csv(OUT / "r0_seed_noise.csv", index=False)
    null = cells[cells["rule"] == "uniform_random"]
    if len(null):
        spread = null.groupby(["family", "cap", "reference", "geometry", "shots"])["median_ratio_after"].agg(["min", "median", "max", "count"])
        spread.to_csv(OUT / "null_distribution.csv")
    with pd.option_context("display.width", 250, "display.max_rows", 400):
        print(gates.to_string(index=False))


if __name__ == "__main__":
    main()
