"""Direct classical selection (EN-PT2 top determinants, CIPSI-like) against SQuAD's own next round, from identical CI references.

Reviewer's decisive comparison (SQuAD_Scientific_Assessment, item 2). For one system and one SQuAD replicate, and for every
round r of the stored run with a next round that added determinants:
  1. matched step: from SQuAD's psi_0 of round r, add whole spatial configurations in EN-PT2 order until the count
     brackets SQuAD's own addition n (largest count <= n, smallest >= n); singlet solve; compare with SQuAD's round r+1;
  2. residual split of the determinants SQuAD drew in round r+1 (new ones): r_a = <a|H|psi_0> nonzero, or zero because
     no H_ai != 0 with i in the set, because every such parent has c_i = 0, or because nonzero terms H_ai c_i cancel;
  3. energy change of each group (completed to whole configurations, singlet solve) alone and together;
  4. classical work: candidates scored, nonzero terms H_ai c_i, wall time of scoring, sorting and the solve.
Also one trajectory: from SQuAD's round-1 state, direct selection with SQuAD's per-round counts (same final dimensions).

Usage: run_direct_selection_against_squad.py {n2_1_10,n2_2_50,fe2s2} REPLICATE. Writes results/<system>_rep<k>.json.
"""
from __future__ import annotations

import argparse
import json
import platform
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pyci
import scipy

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "experiments" / "hci_selection_score_against_exact_lowering_2026-11-30"))
from selection_scores import FciSpace, build_fci_space, complete_configurations, fci_indices, solve_lowest  # noqa: E402

GRID = (REPO / "experiments" / "number_of_rounds_from_the_energy_lowering_per_round_2026-11-19"
        / "energy_lowering_threshold_1e-12_on_the_grid_2026-11-25")
RUN_GLOB = {  # owner's headline: exact PT, eps1 1e-12 Ha, eps2 1e-3 Ha; b = 1e4 (N2), 1e3 ([2Fe-2S])
    "n2_1_10": ("sweep_root_n2/*gets_b_exact_pt_energy_lowering_threshold_1e-12/1.10/replicate_{k}/en/*/round_psi0_*shotsbmax10000_*admitDres1e-06_*.npz"),
    "n2_2_50": ("sweep_root_n2/*gets_b_exact_pt_energy_lowering_threshold_1e-12/2.50/replicate_{k}/en/*/round_psi0_*shotsbmax10000_*admitDres1e-06_*.npz"),
    "fe2s2": ("sweep_root_fe2s2/*gets_b_exact_pt_energy_lowering_threshold_1e-12/fe2s2/replicate_{k}/en/*/round_psi0_*shotsbmax1000_*admitDres1e-06_*.npz"),
}
RESIDUAL_ZERO_HA = 1e-12        # |r_a| at or below this counts as zero (gap to the nonzero ones is logged)
COEFFICIENT_ZERO = 1e-12        # |c_i| at or below this: parent with zero coefficient
ENERGY_CHECK_HA = 1e-7


def log(message: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {message}", flush=True)


def squad_file(system: str, replicate: int) -> Path:
    matches = sorted(GRID.glob(RUN_GLOB[system].format(k=replicate)))
    if len(matches) != 1:
        raise FileNotFoundError(f"{system} replicate {replicate}: {len(matches)} round_psi0 files")
    return matches[0]


def solve(space: FciSpace, indices: np.ndarray) -> tuple[float, float]:
    """(energy with ecore, wall seconds) of the lowest singlet of H + lambda S^2 on the set (SQuAD's convention)."""
    start = time.perf_counter()
    energy = solve_lowest(space, np.sort(indices), singlet=True)[0]
    return energy, time.perf_counter() - start


def residual_terms(space: FciSpace, indices: np.ndarray, vector: np.ndarray) -> dict[str, np.ndarray]:
    """Per FCI determinant: r_a, count of H_ai != 0 with i in the set, count of those with |c_i| > COEFFICIENT_ZERO. Rows of the set are taken from the FCI matrix (explicit zeros removed)."""
    rows = space.hamiltonian[indices].tocsr()
    rows.eliminate_zeros()
    coupling = np.asarray(rows.T @ vector).ravel()
    connected = np.asarray((rows != 0).sum(axis=0)).ravel()
    live = abs(vector) > COEFFICIENT_ZERO
    live_rows = rows[live]
    connected_live = np.asarray((live_rows != 0).sum(axis=0)).ravel()
    return {"coupling": coupling, "connected": connected, "connected_live": connected_live}


def classify(terms: dict[str, np.ndarray], dets: np.ndarray) -> np.ndarray:
    """0 nonzero r_a; 1 no H connection to the set; 2 connected only to zero-coefficient parents; 3 cancellation."""
    r = np.abs(terms["coupling"][dets])
    kind = np.full(len(dets), 3)
    kind[r > RESIDUAL_ZERO_HA] = 0
    zero = r <= RESIDUAL_ZERO_HA
    kind[zero & (terms["connected"][dets] == 0)] = 1
    kind[zero & (terms["connected"][dets] > 0) & (terms["connected_live"][dets] == 0)] = 2
    return kind


def configurations_in_order(space: FciSpace, ranked: np.ndarray, present: np.ndarray) -> list[np.ndarray]:
    """New members of each spatial configuration, configurations ordered by their best-ranked determinant."""
    configurations = space.configuration[ranked]
    _, first = np.unique(configurations, return_index=True)
    return [np.setdiff1d(space.configuration_members[c], present) for c in configurations[np.sort(first)]]


def direct_bracket(space: FciSpace, present: np.ndarray, groups: list[np.ndarray], n: int) -> tuple[np.ndarray, np.ndarray]:
    """Additions of whole configurations in order: the largest count <= n and the smallest count >= n."""
    sizes = np.cumsum([len(g) for g in groups])
    under = int(np.searchsorted(sizes, n, side="right"))      # configurations whose cumulative size <= n
    over = min(int(np.searchsorted(sizes, n, side="left")) + 1, len(groups))
    pick = lambda k: np.concatenate(groups[:k]) if k else np.array([], dtype=np.int64)
    return pick(under), pick(over)


def en_pt2_order(space: FciSpace, indices: np.ndarray, energy: float, coupling: np.ndarray) -> tuple[np.ndarray, np.ndarray, int]:
    """Candidates outside the set with r_a != 0 and H_aa - E_0 > 0, best EN-PT2 first; (order, en_pt2 per FCI det, terms)."""
    outside = np.ones(len(space.diagonal), bool)
    outside[indices] = False
    denominator = space.diagonal - (energy - space.ecore)
    trusted = outside & (np.abs(coupling) > RESIDUAL_ZERO_HA) & (denominator > 1e-12)
    en_pt2 = np.zeros(len(coupling))
    en_pt2[trusted] = coupling[trusted] ** 2 / denominator[trusted]
    candidates = np.flatnonzero(trusted)
    return candidates[np.argsort(-en_pt2[candidates], kind="stable")], en_pt2, int(trusted.sum())


def study_round(space: FciSpace, bag: np.ndarray, first_drawn: np.ndarray, size: int, next_size: int,
                vector: np.ndarray, energy: float, next_energy: float, round_number: int) -> dict:
    indices = bag[:size]
    added = bag[size:next_size]
    drawn = added[first_drawn[size:next_size] == round_number + 1]
    completion_only = np.setdiff1d(added, drawn)
    t0 = time.perf_counter()
    terms = residual_terms(space, indices, vector / np.linalg.norm(vector))
    t_score = time.perf_counter() - t0
    t0 = time.perf_counter()
    order, en_pt2, n_candidates = en_pt2_order(space, indices, energy, terms["coupling"])
    groups = configurations_in_order(space, order, indices)
    t_sort = time.perf_counter() - t0
    outside = np.setdiff1d(np.arange(len(space.diagonal)), indices)
    n_terms = int(terms["connected_live"][outside].sum())

    squad_energy, t_squad_solve = solve(space, np.concatenate([indices, added]))
    under, over = direct_bracket(space, indices, groups, len(added))
    e_under, _ = solve(space, np.concatenate([indices, under]))
    e_over, t_direct_solve = solve(space, np.concatenate([indices, over]))

    kind_drawn = classify(terms, drawn)
    kind_completion = classify(terms, completion_only)
    record_groups = {}
    for name, members in (("nonzero_residual", drawn[kind_drawn == 0]), ("zero_residual", drawn[kind_drawn > 0]),
                          ("both", drawn)):
        completed = np.union1d(members, complete_configurations(space, members, indices)) if len(members) else members
        group_energy = solve(space, np.concatenate([indices, completed]))[0] if len(completed) else energy
        k = classify(terms, completed)
        record_groups[name] = {"drawn": int(len(members)), "after_completion": int(len(completed)),
                               "after_completion_nonzero_residual": int((k == 0).sum()),
                               "en_pt2_sum_ha": float(en_pt2[completed].sum()),
                               "energy_change_ha": float(group_energy - energy)}
    nonzero_r = np.abs(terms["coupling"][drawn[kind_drawn == 0]])
    zero_r = np.abs(terms["coupling"][drawn[kind_drawn > 0]])
    return {
        "round": round_number, "reference_dets": int(size), "squad_added": int(len(added)),
        "squad_drawn_new": int(len(drawn)), "squad_completion_only": int(len(completion_only)),
        "reference_energy": energy, "squad_next_energy_stored": next_energy, "squad_next_energy": squad_energy,
        "direct_added_under": int(len(under)), "direct_energy_under": e_under,
        "direct_added_over": int(len(over)), "direct_energy_over": e_over,
        "squad_added_en_pt2_sum_ha": float(en_pt2[added].sum()),
        "direct_over_en_pt2_sum_ha": float(en_pt2[over].sum()),
        "total_en_pt2_ha": float(en_pt2.sum()),
        "drawn_classes": {c: int((kind_drawn == i).sum()) for i, c in enumerate(
            ("nonzero_residual", "no_hamiltonian_connection", "zero_coefficient_parents_only", "cancellation"))},
        "completion_only_classes": {c: int((kind_completion == i).sum()) for i, c in enumerate(
            ("nonzero_residual", "no_hamiltonian_connection", "zero_coefficient_parents_only", "cancellation"))},
        "smallest_nonzero_residual_ha": float(nonzero_r.min()) if len(nonzero_r) else None,
        "largest_zero_residual_ha": float(zero_r.max()) if len(zero_r) else None,
        "groups": record_groups,
        "classical_work": {"candidates_scored": n_candidates, "nonzero_terms_H_ai_c_i": n_terms,
                           "seconds_residual": t_score, "seconds_rank_and_group": t_sort,
                           "seconds_solve_squad_set": t_squad_solve, "seconds_solve_direct_set": t_direct_solve},
    }


def direct_trajectory(space: FciSpace, seed_indices: np.ndarray, target_sizes: list[int]) -> list[dict]:
    """From SQuAD's round-1 set: each step adds whole configurations in EN-PT2 order, as many as keep the total
    <= SQuAD's total after the same round (never larger than SQuAD; slack does not accumulate)."""
    indices = np.sort(np.asarray(seed_indices))
    energy, vector, _ = solve_lowest(space, indices, singlet=True)
    steps = []
    for target in target_sizes:
        coupling = np.asarray(space.hamiltonian[indices].T @ vector).ravel()
        order, _, _ = en_pt2_order(space, indices, energy, coupling)
        under, _ = direct_bracket(space, indices, configurations_in_order(space, order, indices), target - len(indices))
        if len(under):
            indices = np.sort(np.concatenate([indices, under]))
            energy, vector, _ = solve_lowest(space, indices, singlet=True)
        steps.append({"target_dets": int(target), "added": int(len(under)), "dets": int(len(indices)), "energy": energy})
    return steps


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("system", choices=sorted(RUN_GLOB))
    parser.add_argument("replicate", type=int)
    args = parser.parse_args()
    wall = time.perf_counter()
    path = squad_file(args.system, args.replicate)
    squad = np.load(path, allow_pickle=True)
    space = build_fci_space(str(squad["fcidump"]))
    log(f"{args.system} rep {args.replicate}: FCI {len(space.diagonal)} dets, E_FCI {space.fci_energy:.10f}")
    bag = fci_indices(space, squad["alpha_strings"], squad["beta_strings"])
    rounds, sizes, energies = squad["round"], squad["bag_size"], squad["energy"]
    records = []
    for position in range(len(rounds) - 1):
        if sizes[position + 1] == sizes[position]:
            continue
        vector = squad[f"coefficients_round{rounds[position]}"]
        indices = bag[:sizes[position]]
        recomputed = vector @ (space.hamiltonian[indices][:, indices] @ vector) / (vector @ vector) + space.ecore
        assert abs(recomputed - energies[position]) < ENERGY_CHECK_HA, (recomputed, energies[position])
        record = study_round(space, bag, squad["first_drawn_round"], int(sizes[position]), int(sizes[position + 1]),
                             vector, float(energies[position]), float(energies[position + 1]), int(rounds[position]))
        records.append(record)
        log(f"round {record['round']}: SQuAD +{record['squad_added']} -> {1e3 * (record['squad_next_energy'] - space.fci_energy):.4f} mHa; "
            f"direct +{record['direct_added_under']}/{record['direct_added_over']} -> "
            f"{1e3 * (record['direct_energy_under'] - space.fci_energy):.4f}/{1e3 * (record['direct_energy_over'] - space.fci_energy):.4f} mHa; "
            f"drawn classes {record['drawn_classes']}")
    targets = [int(sizes[p + 1]) for p in range(len(rounds) - 1) if sizes[p + 1] > sizes[p]]
    trajectory = direct_trajectory(space, bag[:sizes[0]], targets)
    squad_path_energies = [float(e) for p, e in enumerate(energies[1:]) if sizes[p + 1] > sizes[p]]
    commit = subprocess.run(["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    out = {"system": args.system, "replicate": args.replicate, "squad_round_states": str(path), "git_head": commit,
           "uncommitted_working_tree": True, "fci_energy": space.fci_energy, "fci_dets": int(len(space.diagonal)),
           "python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
           "pyci": getattr(pyci, "__version__", "?"), "residual_zero_ha": RESIDUAL_ZERO_HA,
           "coefficient_zero": COEFFICIENT_ZERO, "rounds": records,
           "trajectory": {"squad_sizes": [int(s) for s in sizes], "squad_energies_after_each_addition": squad_path_energies,
                          "direct": trajectory},
           "wall_seconds": time.perf_counter() - wall}
    (HERE / "results").mkdir(exist_ok=True)
    (HERE / "results" / f"{args.system}_rep{args.replicate}.json").write_text(json.dumps(out, indent=1))
    log(f"done in {out['wall_seconds']:.0f} s")


if __name__ == "__main__":
    main()
