"""Two more arms for the direct-selection comparison (owner, 2026-12-03).

Arm 3, direct selection inside SQuAD's sectors: as the direct arm (EN-PT2 order, whole configurations, singlet solve),
but a candidate counts only if its open-shell pattern (sector) is among the sectors SQuAD had active in that round
(active_uids_round<r+1>). One step from SQuAD's psi_0 per round, and a trajectory from SQuAD's round-1 set whose total
stays <= SQuAD's after every round.
Arm 4, CIPSI: from HF (N2) or the AF determinant pair ([2Fe-2S]), each iteration adds whole configurations in EN-PT2
order until the set has doubled (GROWTH_FACTOR), singlet solve; stops past 1.5x SQuAD's final size.
(Arm 5, HCI, is read from the grid report's HCI CSV by the figure script.)

Usage: run_sector_restricted_and_cipsi.py {n2_1_10,n2_2_50,fe2s2} REPLICATE. Writes results/<system>_rep<k>_more_arms.json.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "experiments"))
from run_direct_selection_against_squad import (configurations_in_order, direct_bracket, en_pt2_order, log,  # noqa: E402
                                                residual_terms, solve, squad_file)
from selection_scores import FciSpace, build_fci_space, fci_indices, solve_lowest  # noqa: E402
from open_shell_sectors import sector_at_rank  # noqa: E402
from fe2s2_hci_seed_comparison import af_seed_bits  # noqa: E402

GROWTH_FACTOR = 2.0            # CIPSI: each iteration doubles the determinant count
CIPSI_STOP_FACTOR = 1.5        # CIPSI stops once past this multiple of SQuAD's final size
CIPSI_SEED = {"n2_1_10": "hf", "n2_2_50": "hf", "fe2s2": "af"}   # [2Fe-2S] aufbau det is 11.2 Ha above FCI (11-30 study)


def admitted_masks(squad, round_number: int, path: Path, norb: int) -> set[int]:
    """Open-shell masks of the sectors SQuAD had active in that round (uid ucsf_<rank> -> mask, open_shell_sectors)."""
    lo, hi = map(int, re.search(r"_csf(\d+)-(\d+)_", path.name).groups())
    seniorities = [int(s) for s in re.search(r"_sen([0-9-]+)_angles", str(path)).group(1).split("-")]
    ranks = [int(u.split("|")[0].removeprefix("ucsf_")) for u in squad[f"active_uids_round{round_number}"]]
    return {sector_at_rank(k, norb, 10, lo, hi, seniorities) for k in ranks}


def restricted_order(space: FciSpace, indices: np.ndarray, energy: float, vector: np.ndarray, masks: set[int]) -> np.ndarray:
    coupling = np.asarray(space.hamiltonian[indices].T @ vector).ravel()
    order, _, _ = en_pt2_order(space, indices, energy, coupling)
    open_shell = (space.alpha ^ space.beta)[order].astype(np.int64)
    return order[np.isin(open_shell, np.fromiter(masks, dtype=np.int64))]


def cipsi(space: FciSpace, seed: np.ndarray, stop_size: int) -> list[dict]:
    indices = np.sort(np.union1d(seed, np.concatenate([space.configuration_members[c] for c in np.unique(space.configuration[seed])])))
    energy, vector, _ = solve_lowest(space, indices, singlet=True)
    steps = [{"dets": int(len(indices)), "energy": energy}]
    while len(indices) < stop_size:
        coupling = np.asarray(space.hamiltonian[indices].T @ vector).ravel()
        order, _, _ = en_pt2_order(space, indices, energy, coupling)
        groups = configurations_in_order(space, order, indices)
        if not groups:
            break
        under, over = direct_bracket(space, indices, groups, int((GROWTH_FACTOR - 1) * len(indices)))
        added = under if len(under) else over
        indices = np.sort(np.concatenate([indices, added]))
        energy, vector, _ = solve_lowest(space, indices, singlet=True)
        steps.append({"dets": int(len(indices)), "energy": energy})
        log(f"CIPSI {len(indices)} dets: {1e3 * (energy - space.fci_energy):.4f} mHa")
    return steps


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("system", choices=sorted(CIPSI_SEED))
    parser.add_argument("replicate", type=int)
    args = parser.parse_args()
    wall = time.perf_counter()
    path = squad_file(args.system, args.replicate)
    squad = np.load(path, allow_pickle=True)
    space = build_fci_space(str(squad["fcidump"]))
    norb = int(squad["norb"])
    bag = fci_indices(space, squad["alpha_strings"], squad["beta_strings"])
    rounds, sizes, energies = squad["round"], squad["bag_size"], squad["energy"]
    open_shell = (space.alpha ^ space.beta).astype(np.int64)

    one_step, trajectory = [], []
    indices = np.sort(bag[:sizes[0]])
    t_energy, t_vector, _ = solve_lowest(space, indices, singlet=True)
    for p in range(len(rounds) - 1):
        if sizes[p + 1] == sizes[p]:
            continue
        masks = admitted_masks(squad, int(rounds[p + 1]), path, norb)
        added = bag[sizes[p]:sizes[p + 1]]
        assert np.isin(open_shell[added], list(masks)).all(), "SQuAD added a determinant outside its active sectors"
        # one step from SQuAD's own psi_0
        ref = bag[:sizes[p]]
        vector = squad[f"coefficients_round{rounds[p]}"]
        vector = vector / np.linalg.norm(vector)
        order = restricted_order(space, ref, float(energies[p]), vector, masks)
        under, over = direct_bracket(space, ref, configurations_in_order(space, order, ref), len(added))
        e_under = solve(space, np.concatenate([ref, under]))[0]
        one_step.append({"round": int(rounds[p]), "active_sectors": len(masks), "squad_added": int(len(added)),
                         "restricted_added_under": int(len(under)), "restricted_energy_under": e_under,
                         "restricted_candidates": int(len(order))})
        # trajectory from SQuAD's round-1 set, total <= SQuAD's after this round
        order = restricted_order(space, indices, t_energy, t_vector, masks)
        under, _ = direct_bracket(space, indices, configurations_in_order(space, order, indices), int(sizes[p + 1]) - len(indices))
        if len(under):
            indices = np.sort(np.concatenate([indices, under]))
            t_energy, t_vector, _ = solve_lowest(space, indices, singlet=True)
        trajectory.append({"target_dets": int(sizes[p + 1]), "dets": int(len(indices)), "energy": t_energy})
        log(f"round {rounds[p]}: {len(masks)} active sectors; one step {1e3 * (e_under - space.fci_energy):.4f} mHa; "
            f"trajectory {len(indices)} dets {1e3 * (t_energy - space.fci_energy):.4f} mHa")

    if CIPSI_SEED[args.system] == "hf":
        seed = fci_indices(space, np.array([31]), np.array([31]))
    else:
        alpha_up, beta_dn, alpha_dn, beta_up = af_seed_bits()
        seed = fci_indices(space, np.array([alpha_up, alpha_dn]), np.array([beta_dn, beta_up]))
    cipsi_steps = cipsi(space, seed, int(CIPSI_STOP_FACTOR * sizes[-1]))

    out = {"system": args.system, "replicate": args.replicate, "squad_round_states": str(path), "fci_energy": space.fci_energy,
           "growth_factor": GROWTH_FACTOR, "cipsi_seed": CIPSI_SEED[args.system], "sector_restricted_one_step": one_step,
           "sector_restricted_trajectory": trajectory, "cipsi": cipsi_steps, "wall_seconds": time.perf_counter() - wall}
    (HERE / "results" / f"{args.system}_rep{args.replicate}_more_arms.json").write_text(json.dumps(out, indent=1))
    log(f"done in {out['wall_seconds']:.0f} s")


if __name__ == "__main__":
    main()
