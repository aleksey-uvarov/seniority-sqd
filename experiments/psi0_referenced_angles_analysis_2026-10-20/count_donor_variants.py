"""Offline count of the EN-CSF angle tiers under donor-table variants, on the captured round-2/3 rebuild inputs.

For each admission round captured by capture_rounds.py: one residual r(d) = <d|H|psi_0> over every determinant any variant
needs, c1/c2 for every candidate row and every donor-sector row, then the tier split of the candidate rows under
  current          donors: canonical CSFs of the sectors s+-2, s+-4 of psi_0's seniorities (the shipped code)
  sector_clean     same sectors plus psi_0's own, minus donor rows whose Phi or Phi^(ia) has a determinant in the bag
  candidates       donors: the direct rows of this round's rebuilt candidates (all of them)
  admitted         donors: the direct rows of the candidates admitted this round (D_res > 1e-6)
Counted over all rebuilt candidates and over the admitted ones; the non-direct rows split by which coefficient vanished.
The 'current' split is meant to equal the run's own rebuild summary; compare `run_summary` with `split_all_candidates.current`
in the output (they agreed in all six rebuilds of 2026-10-20).

usage: count_donor_variants.py <rounds.pkl> <out.json> [nparal]
"""
import json
import os
import pickle
import sys
import time
from collections import Counter, defaultdict

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))   # experiments/<this folder>/<script>
ADMISSION_THRESHOLD = 1e-6


def main():
    rounds_path, out_path = sys.argv[1], sys.argv[2]
    nparal = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    sys.path.insert(0, REPO)
    import per_csf_thetas as T
    import psi0_referenced_angles as P
    from utilcsf import occupation_decimals
    from utils_sample_reallocation_optimized import InterleavedDeterminantVector

    def occupation_decimal(occupation):
        return int(occupation_decimals(np.asarray(occupation)[None, :])[0])

    with open(rounds_path, "rb") as f:
        rounds = pickle.load(f)
    results = []
    for round_number, rnd in enumerate(rounds, start=2):
        b = rnd["builder"]
        entry = os.path.join(b["cache_dir"], b["ucsf_cache_key"])
        selection = P.read_pickle(os.path.join(entry, P.PAIR_SELECTION_FILE))
        builder = P.Psi0ReferencedUcsfBuilder(
            pair_selection=selection, uids=[None] * len(selection["list_CSF"]), Enuc=b["Enuc"], obt=b["obt"], tbt=b["tbt"],
            n_spatialmo=b["n_spatialmo"], nelec=b["nelec"], actmo_start=b["actmo_start"], actmo_end=b["actmo_end"],
            fcidump_path=b["fcidump_path"])
        bag = rnd["bag_occupations"].astype(float)
        psi0, E0 = rnd["psi0"], rnd["E0"]
        kept = np.abs(psi0) >= T_COEFF_CUTOFF()
        ref_sens = tuple(sorted({P.Psi0ReferencedUcsfBuilder._seniority(o) for o in bag[kept]}))
        uids = rnd["uids"]
        # uid 'ucsf_<k>|...' is the k-th UCSF, the pair selection's order (checked: 'current' reproduces the run's split)
        index_of_uid = {u: int(u.split("|")[0].split("_")[1]) for u in uids}
        cand_idx = [index_of_uid[u] for u in uids]
        admitted = {u for u, s in rnd["scores"].items() if s["support_residual_norm"] > ADMISSION_THRESHOLD}
        bag_decimals = {occupation_decimal(o) for o in bag}

        # requests: candidates; donor sectors of the shipped code; plus psi_0's own seniorities (sector_clean)
        cand_requests = builder._coupling_requests(cand_idx, ())  # () -> no donor sectors
        current_sens = T.donor_seniorities_for(ref_sens)
        clean_sens = sorted(set(current_sens) | set(ref_sens))
        sector_items = {}
        for sen in clean_sens:
            sector = T.donor_csf_items(b["n_spatialmo"], b["nelec"], b["actmo_start"], b["actmo_end"], sen, builder.pool_pairs)
            if sector is not None:
                sector_items[sen] = sector[1]
        donor_requests = [(CSF, pairs) for sen in clean_sens for _t, CSF, pairs in sector_items.get(sen, [])]
        t0 = time.perf_counter()
        needed_candidates = builder._needed_occupations(cand_requests, ref_sens)
        needed_current = builder._needed_occupations(
            cand_requests + [(CSF, pairs) for sen in current_sens for _t, CSF, pairs in sector_items.get(sen, [])], ref_sens)
        needed_all = builder._needed_occupations(cand_requests + donor_requests, ref_sens)
        t1 = time.perf_counter()
        residual = InterleavedDeterminantVector.from_pyci(
            needed_all, P.pyci_residual_on_determinants(needed_all, bag, psi0, b["fcidump_path"], b["nelec"]))
        t2 = time.perf_counter()

        T._theta_worker_init(None, E0, min(ref_sens), b["Enuc"], b["obt"], b["tbt"], residual, ref_sens)
        cand_items = []
        for k, u in zip(cand_idx, uids):
            pairs = [(int(g[0][0]), int(g[0][1])) for g in selection["list_list_ia"][k]]
            cand_items.append((u, selection["list_CSF"][k], pairs))
        cand_eval = T._map_csfs(cand_items, nparal)
        t_cand = time.perf_counter()
        donor_eval = {sen: T._map_csfs(sector_items.get(sen, []), nparal) for sen in clean_sens}
        t3 = time.perf_counter()

        # candidate determinants never lie in the bag (supports partition by open-shell pattern): check
        cand_in_bag = sum(occupation_decimal(o) in bag_decimals for _u, CSF, _p in cand_items for o in np.asarray(CSF[0]))

        def direct(rec):
            return abs(rec["c1"]) > T.THETA_COEF_THRSH and abs(rec["c2"]) > T.THETA_COEF_THRSH

        def touches_bag(CSF, i, a):
            dets = np.asarray(CSF[0], dtype=float)
            if any(occupation_decimal(o) in bag_decimals for o in dets):
                return True
            return any(occupation_decimal(o) in bag_decimals for o in P.pair_moved_occupations(dets, i, a))

        csf_of_tag = {(sen, k): CSF for sen in clean_sens for (sen_, k), CSF, _p in sector_items.get(sen, []) if sen_ == sen}

        tables = {name: defaultdict(list) for name in ("current", "sector_clean", "candidates", "admitted")}
        n_excluded_bag = 0
        for sen in clean_sens:
            for tag, _occ, _E, _H, recs in donor_eval[sen]:
                for rec in recs:
                    if not rec["applicable"] or not direct(rec):
                        continue
                    entry_ = (T.theta_from_coefs(rec["c1"], rec["c2"]), abs(rec["c1"]))
                    if sen in current_sens:
                        tables["current"][(rec["i"], rec["a"])].append(entry_)
                    if touches_bag(csf_of_tag[tag], rec["i"], rec["a"]):
                        n_excluded_bag += 1
                    else:
                        tables["sector_clean"][(rec["i"], rec["a"])].append(entry_)
        for u, _occ, _E, _H, recs in cand_eval:
            for rec in recs:
                if direct(rec):
                    entry_ = (T.theta_from_coefs(rec["c1"], rec["c2"]), abs(rec["c1"]))
                    tables["candidates"][(rec["i"], rec["a"])].append(entry_)
                    if u in admitted:
                        tables["admitted"][(rec["i"], rec["a"])].append(entry_)

        def split(name, subset):
            counts = Counter()
            for u, _occ, _E, _H, recs in cand_eval:
                if u not in subset:
                    continue
                for rec in recs:
                    if direct(rec):
                        counts["direct"] += 1
                        continue
                    c1_zero = abs(rec["c1"]) <= T.THETA_COEF_THRSH
                    c2_zero = abs(rec["c2"]) <= T.THETA_COEF_THRSH
                    why = "c1_and_c2_zero" if c1_zero and c2_zero else ("c1_zero" if c1_zero else "c2_zero")
                    counts["nondirect_" + why] += 1
                    tier = "donor" if T.donor_theta(tables[name], rec["i"], rec["a"]) is not None else "discarded"
                    counts[tier] += 1
            return dict(counts)

        def angle_shift(name):
            """|delta theta| (after the pi/4 cap) of the admitted candidates' donor rows, this variant against 'current'."""
            shifts, entries = [], []
            for u, _occ, _E, _H, recs in cand_eval:
                if u not in admitted:
                    continue
                for rec in recs:
                    if direct(rec):
                        continue
                    key = (rec["i"], rec["a"])
                    ref = T.donor_theta(tables["current"], *key)
                    new = T.donor_theta(tables[name], *key)
                    if ref is None or new is None:
                        continue
                    shifts.append(abs(T.clip_to_quarter_pi(new) - T.clip_to_quarter_pi(ref)))
                    entries.append(len(tables[name][key]))
            shifts = np.array(shifts)
            return {"rows": int(len(shifts)), "median": float(np.median(shifts)) if len(shifts) else None,
                    "p90": float(np.quantile(shifts, 0.9)) if len(shifts) else None,
                    "max": float(shifts.max()) if len(shifts) else None,
                    "above_0.05_rad": int((shifts > 0.05).sum()), "above_0.2_rad": int((shifts > 0.2).sum()),
                    "median_donor_entries_per_row": float(np.median(entries)) if entries else None}

        all_set, adm_set = set(uids), admitted
        row = {
            "round": round_number, "reference_seniorities": list(ref_sens), "candidates": len(uids),
            "admitted": len(admitted), "candidate_dets_in_bag": int(cand_in_bag),
            "run_summary": {k: rnd["summary"].get(k) for k in ("direct", "donor", "discarded", "residual_determinants",
                                                                "seconds_residual", "seconds_total", "cache")},
            "residual_determinants": {"candidates_only": len(needed_candidates), "current": len(needed_current),
                                      "with_own_seniorities": len(needed_all)},
            "donor_sector_rows_excluded_bag": n_excluded_bag,
            "donor_pairs": {name: len(t) for name, t in tables.items()},
            "split_all_candidates": {name: split(name, all_set) for name in tables if name != "admitted"},
            "split_admitted": {name: split(name, adm_set) for name in tables},
            "angle_shift_vs_current": {name: angle_shift(name) for name in tables},
            "run_seconds": {k: rnd["summary"].get(k) for k in ("seconds_residual", "seconds_angles", "seconds_ucsfs_and_energies",
                                                                "seconds_total")},
            "seconds": {"needed": round(t1 - t0, 1), "residual": round(t2 - t1, 1),
                        "coefficients_candidates": round(t_cand - t2, 1), "coefficients_donor_sectors": round(t3 - t_cand, 1)},
        }
        results.append(row)
        print(json.dumps(row, indent=1), flush=True)
    with open(out_path, "w") as f:
        json.dump(results, f, indent=1)


def T_COEFF_CUTOFF():
    from utils_sample_reallocation_optimized import COEFF_CUTOFF
    return COEFF_CUTOFF


if __name__ == "__main__":
    main()
