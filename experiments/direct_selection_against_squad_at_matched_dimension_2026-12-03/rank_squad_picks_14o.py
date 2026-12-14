"""Where SQuAD's connected picks sit in the EN-PT2 order (owner, 2026-12-04), N2 (10e,14o) rounds 1-3, from SQuAD's psi_0.

Per round: EN-PT2 term e_a = r_a^2 / (H_aa - E_0) of every candidate; share of the total captured by SQuAD's addition
and by the direct set of the same count; overlap; EN-PT2 rank quantiles of SQuAD's connected picks; the missed top
candidates inside / outside SQuAD's active sectors. Also: direct with the count of SQuAD's connected addition only
(the not-connected share removed). Usage: rank_squad_picks_14o.py GEOMETRY REPLICATE. Writes results/n2_14o_<g>_rep<k>_ranks.json.
"""
from __future__ import annotations

import json
import sys
import time

import numpy as np

from run_14o_direct_selection_against_squad import (FCI_ENERGY, HERE, RESIDUAL_ZERO_HA, RUN_GLOB, RUNS, Space,
                                                     admitted_open_masks, keys, log, ranked_configurations,
                                                     residual_outside, solve, take_up_to)

ROUNDS = 3                     # default; argv[3] = number of rounds (all: 99)
HF = np.uint64(31)             # 5 lowest orbitals per spin


def describe(res: dict, idx: np.ndarray, term: np.ndarray, denominator: np.ndarray, rank: np.ndarray) -> dict:
    """Medians of |r|, denominator, EN-PT2 term, rank; seniority and excitation level from HF (shares)."""
    if not len(idx):
        return {"count": 0}
    a, b = res["alpha"][idx], res["beta"][idx]
    popcount = lambda x: np.array([bin(int(v)).count("1") for v in x])
    seniority = popcount(a ^ b)
    excitation = popcount(a & ~HF) + popcount(b & ~HF)
    return {"count": int(len(idx)), "median_abs_r_ha": float(np.median(np.abs(res["r"][idx]))),
            "median_denominator_ha": float(np.median(denominator[idx])), "median_term_ha": float(np.median(term[idx])),
            "median_rank": int(np.median(rank[idx])),
            "seniority_shares": {int(v): float((seniority == v).mean()) for v in np.unique(seniority)},
            "excitation_shares": {int(v): float((excitation == v).mean()) for v in np.unique(excitation)}}


def main() -> None:
    geometry, replicate = sys.argv[1], int(sys.argv[2])
    n_rounds = int(sys.argv[3]) if len(sys.argv) > 3 else ROUNDS
    (path,) = sorted(RUNS.glob(RUN_GLOB.format(g=geometry, k=replicate)))
    squad = np.load(path, allow_pickle=True)
    space = Space(str(squad["fcidump"]))
    fci = FCI_ENERGY[geometry]
    A, B, first_drawn = squad["alpha_strings"], squad["beta_strings"], squad["first_drawn_round"]
    rounds, sizes, energies = squad["round"], squad["bag_size"], squad["energy"]
    out = []
    for p in [p for p in range(len(rounds) - 1) if sizes[p + 1] > sizes[p]][:n_rounds]:
        r_number = int(rounds[p])
        a0, b0 = A[:sizes[p]], B[:sizes[p]]
        vector = squad[f"coefficients_round{r_number}"]
        vector = vector / np.linalg.norm(vector)
        e0_bare = float(energies[p]) - space.ham.ecore
        res = residual_outside(space, a0, b0, vector)
        denominator = res["diagonal"] - e0_bare
        ok = (np.abs(res["r"]) > RESIDUAL_ZERO_HA) & (denominator > 1e-12)
        term = np.where(ok, res["r"] ** 2 / np.where(ok, denominator, 1.0), 0.0)
        order = np.argsort(-term, kind="stable")
        rank = np.empty(len(term), np.int64); rank[order] = np.arange(len(term))
        cand_keys = keys(res["alpha"], res["beta"])
        sort_idx = np.argsort(cand_keys)
        def locate(a, b):
            k = keys(a, b); pos = np.searchsorted(cand_keys[sort_idx], k)
            pos = np.minimum(pos, len(sort_idx) - 1); hit = cand_keys[sort_idx][pos] == k
            return sort_idx[pos[hit]], hit
        added = slice(sizes[p], sizes[p + 1])
        drawn = first_drawn[added] == r_number + 1
        sq_all, _ = locate(A[added], B[added])
        sq_drawn, _ = locate(A[added][drawn], B[added][drawn])
        sq_drawn_conn = sq_drawn[ok[sq_drawn]]
        n_added = int(sizes[p + 1] - sizes[p])
        groups = ranked_configurations(res, e0_bare, keys(a0, b0), None)
        da, db = take_up_to(groups, n_added)
        direct_idx, _ = locate(da, db)
        total = term.sum()
        masks = admitted_open_masks(squad, int(rounds[p + 1]), path)
        top = order[:len(direct_idx)]
        missed_top = np.setdiff1d(top, sq_all)
        in_sector = np.isin((res["alpha"][missed_top] ^ res["beta"][missed_top]).astype(np.int64),
                            np.fromiter(masks, dtype=np.int64))
        sq_ranks = rank[sq_drawn_conn]
        n_connected_added = int(len(sq_all[ok[sq_all]]))
        da2, db2 = take_up_to(groups, n_connected_added)
        e_conn = solve(space, np.concatenate([a0, da2]), np.concatenate([b0, db2]))[0]
        rec = {"round": r_number, "candidates": int(len(term)), "candidates_with_term": int(ok.sum()),
               "total_en_pt2_ha": float(total), "squad_added": n_added, "squad_added_connected": n_connected_added,
               "squad_share_of_en_pt2": float(term[sq_all].sum() / total),
               "direct_added": int(len(da)), "direct_share_of_en_pt2": float(term[direct_idx].sum() / total),
               "overlap_squad_direct": int(len(np.intersect1d(sq_all, direct_idx))),
               "squad_drawn_connected": int(len(sq_drawn_conn)),
               "squad_drawn_connected_rank_quantiles": {q: int(np.quantile(sq_ranks, q / 100)) for q in (10, 25, 50, 75, 90)},
               "squad_drawn_connected_beyond_direct_count": float((sq_ranks >= len(direct_idx)).mean()),
               "top_direct_count_missed_by_squad": int(len(missed_top)),
               "missed_top_share_of_en_pt2": float(term[missed_top].sum() / total),
               "missed_top_in_squad_active_sectors": int(in_sector.sum()),
               "missed_top_in_active_sectors_share_of_en_pt2": float(term[missed_top[in_sector]].sum() / total),
               "direct_with_connected_count_added": int(len(da2)), "direct_with_connected_count_error_mha": 1e3 * (e_conn - fci),
               "squad_error_mha": 1e3 * (float(energies[p + 1]) - fci),
               "describe_squad_drawn_connected": describe(res, sq_drawn_conn, term, denominator, rank),
               "describe_direct": describe(res, direct_idx, term, denominator, rank),
               "describe_missed_top": describe(res, missed_top, term, denominator, rank)}
        out.append(rec)
        log(json.dumps(rec))
    (HERE / "results" / f"n2_14o_{geometry}_rep{replicate}_ranks{'' if n_rounds == ROUNDS else '_all_rounds'}.json").write_text(json.dumps(
        {"squad_round_states": str(path), "rounds": out}, indent=1))


if __name__ == "__main__":
    main()
