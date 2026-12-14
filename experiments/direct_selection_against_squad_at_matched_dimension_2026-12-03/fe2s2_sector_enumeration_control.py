"""Reviewer item 3 (Figs. 4-5): does enumerating the admitted sectors explain [2Fe-2S]? (owner, 2026-12-05)

[2Fe-2S] (10e,10o), SQuAD headline replicate k (exact PT, eps1 1e-12, eps2 1e-3 Ha, b 1e3), before orbital rotation.
A sector = an open-shell pattern; its determinants = pair arrangements (closed/empty orbitals) x M_s = 0 spin
assignments. Seniority 10: 1 x 252, 8: 2 x 70, 6: 6 x 20, 4: 20 x 6, 2: 70 x 2, 0: 252 x 1.
After every round: SQuAD's set (stored), its fill fraction per admitted seniority, and the enumeration control = every
determinant of every sector SQuAD had active in that round (and SQuAD's set), lowest singlet (H + 1 Ha S^2).
Usage: fe2s2_sector_enumeration_control.py REPLICATE. Writes results/fe2s2_rep<k>_sector_enumeration.json.
"""
from __future__ import annotations

import json
import sys
import time

import numpy as np

from pathlib import Path

from run_direct_selection_against_squad import log, solve, squad_file
from run_sector_restricted_and_cipsi import admitted_masks
from selection_scores import build_fci_space, fci_indices

HERE = Path(__file__).resolve().parent


def main() -> None:
    replicate = int(sys.argv[1])
    wall = time.perf_counter()
    path = squad_file("fe2s2", replicate)
    squad = np.load(path, allow_pickle=True)
    space = build_fci_space(str(squad["fcidump"]))
    norb = int(squad["norb"])
    fci = space.fci_energy
    bag = fci_indices(space, squad["alpha_strings"], squad["beta_strings"])
    rounds, sizes, energies = [int(r) for r in squad["round"]], squad["bag_size"], squad["energy"]
    open_shell = (space.alpha ^ space.beta).astype(np.int64)
    seniority = np.array([bin(int(m)).count("1") for m in open_shell])
    steps = []
    for p, r in enumerate(rounds):
        masks = np.fromiter(admitted_masks(squad, r, path, norb), dtype=np.int64)
        in_admitted = np.isin(open_shell, masks)
        current = bag[:sizes[p]]
        enumeration = np.union1d(np.flatnonzero(in_admitted), current)
        e_enum = solve(space, enumeration)[0]
        e_squad = solve(space, current)[0]
        assert abs(e_squad - energies[p]) < 1e-7, (r, e_squad, energies[p])
        by_seniority = {}
        mask_seniority = np.array([bin(int(m)).count("1") for m in masks])
        in_current = np.zeros(len(open_shell), bool); in_current[current] = True
        for s in np.unique(mask_seniority):
            sector_dets = in_admitted & (seniority == s)
            by_seniority[int(s)] = {"sectors": int((mask_seniority == s).sum()), "sector_dets": int(sector_dets.sum()),
                                    "squad_dets": int((sector_dets & in_current).sum())}
        outside = int((~in_admitted[current]).sum())
        steps.append({"round": r, "admitted_sectors": int(len(masks)), "squad_dets": int(len(current)),
                      "squad_error_mha": 1e3 * (float(energies[p]) - fci), "enumeration_dets": int(len(enumeration)),
                      "enumeration_error_mha": 1e3 * (e_enum - fci), "squad_dets_outside_these_sectors": outside,
                      "by_seniority": by_seniority})
        log(f"round {r}: {len(masks)} sectors; SQuAD {len(current)} dets {steps[-1]['squad_error_mha']:.4f} mHa; "
            f"enumeration {len(enumeration)} dets {steps[-1]['enumeration_error_mha']:.4f} mHa; {by_seniority}")
    out = {"squad_round_states": str(path), "replicate": replicate, "fci_energy": fci, "steps": steps,
           "note": "active sectors of round r = the sectors SQuAD sampled from to build its set after round r",
           "wall_seconds": time.perf_counter() - wall}
    (HERE / "results" / f"fe2s2_rep{replicate}_sector_enumeration.json").write_text(json.dumps(out, indent=1))
    log(f"done in {out['wall_seconds']:.0f} s")


if __name__ == "__main__":
    main()
