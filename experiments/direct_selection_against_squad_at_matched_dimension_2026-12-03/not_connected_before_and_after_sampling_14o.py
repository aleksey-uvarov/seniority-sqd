"""Not-connected determinants before and after sampling (owner, 2026-12-07), N2 (10e,14o).

For SQuAD's addition in each round (drawn + completion partners): (a) no H element to any determinant of the set
before the round; of those, (b) still no H element to any other determinant of the set after the round
(an isolated block: its coefficient in the new psi_0 is zero). Also |c| in the new psi_0 and r' = sum_{J != a} H_aJ c_J.
Usage: not_connected_before_and_after_sampling_14o.py GEOMETRY REPLICATE. Writes results/n2_14o_<g>_rep<k>_not_connected.json.
"""
from __future__ import annotations

import json
import sys

import numpy as np
import pyci

from run_14o_direct_selection_against_squad import (COEFFICIENT_ZERO, HERE, RUN_GLOB, RUNS, Space, classify,
                                                     couplings_to_set, keys, log, wavefunction)


def main() -> None:
    geometry, replicate = sys.argv[1], int(sys.argv[2])
    (path,) = sorted(RUNS.glob(RUN_GLOB.format(g=geometry, k=replicate)))
    squad = np.load(path, allow_pickle=True)
    space = Space(str(squad["fcidump"]))
    A, B = squad["alpha_strings"], squad["beta_strings"]
    rounds, sizes = [int(r) for r in squad["round"]], squad["bag_size"]
    out = []
    for p in [p for p in range(len(rounds) - 1) if sizes[p + 1] > sizes[p]]:
        old = slice(0, sizes[p]); new = slice(0, sizes[p + 1]); added = np.arange(sizes[p], sizes[p + 1])
        c_old = squad[f"coefficients_round{rounds[p]}"]; c_old = c_old / np.linalg.norm(c_old)
        r, conn, live = couplings_to_set(space, A[old], B[old], c_old, A[added], B[added])
        a_idx = added[classify(r, conn, live) == 1]
        rec = {"round_added": rounds[p + 1], "added": int(len(added)), "not_connected_before": int(len(a_idx))}
        if len(a_idx):
            c_new = squad[f"coefficients_round{rounds[p + 1]}"]; c_new = c_new / np.linalg.norm(c_new)
            rest = np.setdiff1d(np.arange(sizes[p + 1]), a_idx)
            order = np.concatenate([a_idx, rest])          # the (a) determinants first: their rows
            wfn = wavefunction(A[new][order], B[new][order])
            assert len(wfn) == len(order)
            op = pyci.sparse_op(space.ham, wfn, nrow=len(a_idx), ncol=len(order), symmetric=False)
            data, cols, row_start = op.data(), op.indices(), op.indptr()
            del op, wfn
            c_ordered = c_new[order]
            others, r_excl = np.zeros(len(a_idx), int), np.zeros(len(a_idx))
            for i in range(len(a_idx)):
                sl = slice(row_start[i], row_start[i + 1])
                keep = (cols[sl] != i) & (data[sl] != 0)
                others[i] = int(keep.sum())
                r_excl[i] = float(data[sl][keep] @ c_ordered[cols[sl][keep]])
            to_other_a = np.zeros(len(a_idx), int)
            for i in range(len(a_idx)):
                sl = slice(row_start[i], row_start[i + 1])
                to_other_a[i] = int(((cols[sl] < len(a_idx)) & (cols[sl] != i) & (data[sl] != 0)).sum())
            drawn = squad["first_drawn_round"][a_idx] == rounds[p + 1]
            b = others == 0
            rec.update({"not_connected_after": int(b.sum()),
                        "not_connected_after_drawn": int((b & drawn).sum()),
                        "connected_after_only_through_other_not_connected": int(((others > 0) & (others == to_other_a)).sum()),
                        "connected_after_to_previously_absent_dets": int(((others > 0) & (others > to_other_a)).sum()),
                        "median_abs_c_new": float(np.median(np.abs(c_ordered[:len(a_idx)]))),
                        "share_abs_c_new_above_1e-6": float((np.abs(c_ordered[:len(a_idx)]) > 1e-6).mean()),
                        "weight_in_new_psi0": float((c_ordered[:len(a_idx)] ** 2).sum()),
                        "max_abs_c_new_of_isolated": float(np.abs(c_ordered[:len(a_idx)][b]).max()) if b.any() else None,
                        "median_abs_r_excluding_self_ha": float(np.median(np.abs(r_excl)))})
        out.append(rec)
        log(json.dumps(rec))
    (HERE / "results" / f"n2_14o_{geometry}_rep{replicate}_not_connected.json").write_text(json.dumps(
        {"squad_round_states": str(path), "rounds": out}, indent=1))


if __name__ == "__main__":
    main()
