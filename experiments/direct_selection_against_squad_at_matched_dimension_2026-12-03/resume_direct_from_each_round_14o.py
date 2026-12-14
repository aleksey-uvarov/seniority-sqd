"""Direct EN-PT2 resumed from SQuAD's state after round k (owner, 2026-12-05), N2 (10e,14o), one arm per process.

From SQuAD's set after round k (its own psi_0), the direct arm (any sector, or SQuAD's active sectors of each round) adds
whole configurations in EN-PT2 order while the total stays <= SQuAD's total after every later round, to SQuAD's last
round (where SQuAD stopped). k = 1 is the trajectory of run_14o_direct_selection_against_squad.py (same procedure).
Usage: resume_direct_from_each_round_14o.py {any,sectors} GEOMETRY REPLICATE --starts 2 3 4 5.
Writes results/n2_14o_<g>_rep<k>_resume_<arm>.json after every start.
"""
from __future__ import annotations

import argparse
import json
import time

import numpy as np

from run_14o_direct_selection_against_squad import (FCI_ENERGY, HERE, RUN_GLOB, RUNS, Space, admitted_open_masks, log,
                                                     trajectory)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("arm", choices=("any", "sectors"))
    parser.add_argument("geometry", choices=sorted(FCI_ENERGY))
    parser.add_argument("replicate", type=int)
    parser.add_argument("--starts", type=int, nargs="+", required=True, help="SQuAD rounds to resume from")
    args = parser.parse_args()
    (path,) = sorted(RUNS.glob(RUN_GLOB.format(g=args.geometry, k=args.replicate)))
    squad = np.load(path, allow_pickle=True)
    space = Space(str(squad["fcidump"]))
    fci = FCI_ENERGY[args.geometry]
    A, B = squad["alpha_strings"], squad["beta_strings"]
    rounds, sizes, energies = [int(r) for r in squad["round"]], squad["bag_size"], squad["energy"]
    out_path = HERE / "results" / f"n2_14o_{args.geometry}_rep{args.replicate}_resume_{args.arm}.json"
    out = json.loads(out_path.read_text()) if out_path.exists() else {"squad_round_states": str(path), "arm": args.arm,
                                                                         "fci_energy": fci, "starts": {}}
    for k in args.starts:
        p = rounds.index(k)
        later = [q for q in range(p, len(rounds) - 1) if sizes[q + 1] > sizes[q]]
        targets = [int(sizes[q + 1]) for q in later]
        masks = [admitted_open_masks(squad, rounds[q + 1], path) if args.arm == "sectors" else None for q in later]
        wall = time.perf_counter()
        steps = trajectory(space, A[:sizes[p]], B[:sizes[p]], targets, masks, fci, f"{args.arm} from round {k}")
        out["starts"][str(k)] = {"start_dets": int(sizes[p]), "start_error_mha": 1e3 * (float(energies[p]) - fci),
                                 "squad_rounds": [rounds[q + 1] for q in later], "steps": steps,
                                 "wall_seconds": time.perf_counter() - wall}
        out_path.write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
