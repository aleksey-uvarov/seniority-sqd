"""Offline test of --ucsf_pair_excitation_order two_state_lowering_vs_angle_reference (R3b-psi_0) on the rebuilt states, the
states it actually changes (docs/handoff_2026-11-15_cheap_pair_excitation_orders.md, decision 5; DECLARED_DESIGN.md, data
directory).

Under psi_0-referenced angles a candidate is rebuilt at every admission round r >= 2 against psi_0 of round r - 1, and only the
rebuilt state is ever sampled (the round-1 state of a non-seed label never is). For every stored R0 headline run that exported its
rounds (--export_subspace_ground_states), and every round r in 2..R: the round's candidates (round_history rows with an admission
score), the bag, psi_0 and E_0 of round r - 1 (round_psi0_*.npz), rebuilt twice with the R0 entry's pair selection (no cache
read or written): in R0's order, and reordered against psi_0 (Psi0ReferencedUcsfBuilder(reorder_pairs_against_psi0=True)).
Per candidate: |<U_psi0|U_R0>|^2 and the TV distance of |U|^2; flagged whether the candidate was admitted that round (newly
active in round r), i.e. sampled. The seed sector's round-1 state comes from the offline cache comparison (label 0 for N2).

Outputs (data directory, offline_two_state_lowering_vs_angle_reference/): per_candidate.csv, summary.csv.
Usage: .venv/bin/python experiments/compare_two_state_lowering_vs_angle_reference_on_exported_rounds.py --families n2_10o fe2s2_10o
       --caps quarter_pi fifth_pi [--workers 8]
"""
from __future__ import annotations

import argparse
import glob
import os
import pickle
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "experiments"))
from run_cheap_pair_excitation_orders import DATA, FAMILIES, MAIN_FOLDER_EXPERIMENTS, STORED  # noqa: E402
from compare_cheap_pair_excitation_orders_offline import find_entry, label_metrics  # noqa: E402

OUT = DATA / "offline_two_state_lowering_vs_angle_reference"
FCIDUMPS = {"1.10": "n2_1_10", "1.50": "n2_1_50", "2.50": "n2_2_50"}


def runs(family: str, cap: str):
    """(geometry, replicate, round_psi0 file, round_history file) of every stored R0 R = 3 run that exported its rounds."""
    root, experiment = STORED[(family, cap)]
    base = MAIN_FOLDER_EXPERIMENTS / root / experiment
    for path in sorted(glob.glob(str(base / "*" / "replicate_*" / "en" / "Results_*" / "round_psi0_*_rounds3_*.npz"))):
        if "Results_" in Path(path).parent.parent.name:
            continue
        group = Path(path).parts[-5].split("_anglecap-")[0]
        if "_anglecap-" in Path(path).parts[-5] and Path(path).parts[-5].split("_anglecap-")[1] != cap:
            continue
        replicate = int(Path(path).parts[-4].split("_")[1])
        name = Path(path).name      # the directory names contain "round_psi0_" too (angleref_previous_round_psi0_donors_...)
        history = str(Path(path).parent / name.replace("round_psi0_", "round_history_", 1).replace(".npz", ".csv"))
        if os.path.isfile(history):
            yield group, replicate, path, history


def one_run(job):
    import main
    from psi0_referenced_angles import Psi0ReferencedUcsfBuilder
    from en_csf_angle_options import EN_CSF_ANGLE_CAP_MAGNITUDES
    from sqdlab.ucsf_states import interleaved_occupations

    family, cap, group, replicate, psi0_path, history_path = job
    fcidump = (ROOT / "hamiltonians/Fe2S2/FFP/fe2s2_10e10o_casscf_FCIDUMP_20260805" if family == "fe2s2_10o" else
               ROOT / f"hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes/{FCIDUMPS[group]}_ccpvdz_10o10e_FCIDUMP")
    _, Enuc, obt, tbt, _, nelec, obt_spatial = main.load_molecular_data(
        str(fcidump), orbene_source="diag_h1" if family == "fe2s2_10o" else "sidecar",
        mo_energy_file=None if family == "fe2s2_10o" else str(fcidump) + "_mo_energy.npy")
    entry = find_entry(DATA / FAMILIES[family]["cache"], group, cap, "global_energy_lowering", None, False)
    ucsfs = main.cache_load_entries(str(entry.parent), entry.name)[0]
    uids = [f"ucsf_{i}|ndets={len(u[0])}|lead_sen={main.seniority(u[0][np.argmax(np.abs(u[2]))])}" for i, u in enumerate(ucsfs)]
    index = {u: i for i, u in enumerate(uids)}
    selection = pickle.load(open(entry / "pair_selection.pkl", "rb"))
    cap_radians = None if cap == "quarter_pi" else EN_CSF_ANGLE_CAP_MAGNITUDES[cap].radians
    builders = {reorder: Psi0ReferencedUcsfBuilder(
        pair_selection=selection, uids=uids, Enuc=Enuc, obt=obt, tbt=tbt, n_spatialmo=obt_spatial.shape[0], nelec=nelec,
        actmo_start=0, actmo_end=9, fcidump_path=str(fcidump), nparal=1, cache_dir=None, verbose=False,
        donors_from_rebuilt_candidates=True, angle_cap=cap_radians, reorder_pairs_against_psi0=reorder) for reorder in (False, True)}
    exported = np.load(psi0_path, allow_pickle=True)
    history = pd.read_csv(history_path)
    occupations = interleaved_occupations(exported["alpha_strings"], exported["beta_strings"], int(exported["norb"]))
    rounds = [int(r) for r in exported["round"]]
    shots = int(re.search(r"_shots(\d+)_", Path(psi0_path).name).group(1))
    rows = []
    for r in range(2, max(rounds) + 1):
        if r - 1 not in rounds:
            continue
        k = rounds.index(r - 1)
        candidates = sorted(history.loc[(history["round"] == r) & history["admission_score"].notna(), "uid"].astype(str),
                            key=index.__getitem__)
        active_before = set(history.loc[(history["round"] == r - 1) & (history["active"] == 1), "uid"].astype(str))
        admitted = set(history.loc[(history["round"] == r) & (history["active"] == 1), "uid"].astype(str)) - active_before
        if not candidates:
            continue
        bag = [[[occupation]] for occupation in occupations[:int(exported["bag_size"][k])]]
        psi0 = exported[f"coefficients_round{r - 1}"]
        energy = float(exported["energy"][k])
        states = {reorder: builders[reorder](candidates, bag, energy, psi0)[0] for reorder in (False, True)}
        for uid in candidates:
            a = dict(zip(map(int, states[True][uid][1]), states[True][uid][2]))
            b = dict(zip(map(int, states[False][uid][1]), states[False][uid][2]))
            rows.append(dict(family=family, cap=cap, geometry=group, replicate=replicate, shots=shots, round=r, uid=uid,
                             admitted=uid in admitted, **label_metrics(a, b)))
    return rows


def main_() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--families", nargs="+", required=True, choices=["n2_10o", "fe2s2_10o"])
    parser.add_argument("--caps", nargs="+", required=True)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    jobs = [(family, cap, *run) for family in args.families for cap in args.caps for run in runs(family, cap)]
    print(f"{len(jobs)} exported runs", flush=True)
    with ProcessPoolExecutor(args.workers) as pool:
        rows = [row for result in pool.map(one_run, jobs) for row in result]
    OUT.mkdir(parents=True, exist_ok=True)
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "per_candidate.csv", index=False)
    summary = []
    for keys, part in frame.groupby(["family", "cap", "geometry"]):
        for subset, sub in (("all candidates", part), ("admitted (sampled)", part[part["admitted"]])):
            if len(sub):
                summary.append(dict(zip(["family", "cap", "geometry"], keys), subset=subset, n_states=len(sub),
                                    n_runs=sub[["replicate", "shots"]].drop_duplicates().shape[0],
                                    overlap_min=sub["overlap"].min(), overlap_median=sub["overlap"].median(),
                                    n_overlap_below_0p99=int((sub["overlap"] < 0.99).sum()), tv_max=sub["tv_distance"].max()))
    pd.DataFrame(summary).to_csv(OUT / "summary.csv", index=False)
    print(pd.DataFrame(summary).to_string(index=False))


if __name__ == "__main__":
    main_()
