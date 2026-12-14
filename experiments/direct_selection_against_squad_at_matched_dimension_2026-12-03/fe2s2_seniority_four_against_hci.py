"""[2Fe-2S] (10e,10o): SQuAD's set (rep 1, before rotation) against HCI from the AF seed at a similar size (owner, 2026-12-08).
Per seniority: determinants, open-shell patterns (sectors) touched, fill per sector, overlap. HCI = PyCI add_hci criterion
max_i |H_ai c_i| > eps, plain (any spin) and with configuration completion + singlet. Usage: ... EPS [EPS ...]."""
from __future__ import annotations

import json
import sys

import numpy as np

from run_direct_selection_against_squad import HERE, squad_file
from run_sector_restricted_and_cipsi import admitted_masks
from selection_scores import build_fci_space, fci_indices, grow, hci_chooser
from fe2s2_hci_seed_comparison import af_seed_bits


def profile(space, indices: np.ndarray, sen: np.ndarray, opn: np.ndarray) -> dict:
    out = {}
    for s in range(0, 11, 2):
        sel = indices[sen[indices] == s]
        patterns, counts = np.unique(opn[sel], return_counts=True)
        size = (sen == s) & np.isin(opn, patterns)
        out[s] = {"dets": int(len(sel)), "sectors": int(len(patterns)),
                  "mean_fill": float(len(sel) / max(size.sum(), 1))}
    return out


def main() -> None:
    path = squad_file("fe2s2", 1)
    squad = np.load(path, allow_pickle=True)
    space = build_fci_space(str(squad["fcidump"]))
    opn = (space.alpha ^ space.beta).astype(np.int64)
    sen = np.array([bin(int(m)).count("1") for m in opn])
    sq = fci_indices(space, squad["alpha_strings"], squad["beta_strings"])
    masks = np.fromiter(admitted_masks(squad, int(squad["round"][-1]), path, 10), dtype=np.int64)
    a_up, b_dn, a_dn, b_up = af_seed_bits()
    seed = fci_indices(space, np.array([a_up, a_dn]), np.array([b_dn, b_up]))
    res = {"squad": {"dets": int(len(sq)), "error_mha": 1e3 * (float(squad["energy"][-1]) - space.fci_energy),
                     "profile": profile(space, sq, sen, opn)}}
    for eps in map(float, sys.argv[1:]):
        for complete in (False, True):
            t = grow(space, f"HCI {eps}", seed, hci_chooser(eps), complete)
            h = t.states[-1].indices
            name = f"hci_{eps:g}_{'completed_singlet' if complete else 'plain'}"
            s4 = h[sen[h] == 4]
            res[name] = {"dets": int(len(h)), "error_mha": 1e3 * (t.states[-1].energy - space.fci_energy),
                         "profile": profile(space, h, sen, opn),
                         "overlap_with_squad": int(np.isin(h, sq).sum()),
                         "sen4_in_squad_admitted_sectors": int(np.isin(opn[s4], masks).sum()),
                         "sen4_in_squad_set": int(np.isin(s4, sq).sum())}
            print(name, json.dumps(res[name]), flush=True)
    print("squad", json.dumps(res["squad"]))
    (HERE / "results" / "fe2s2_rep1_seniority_against_hci.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
