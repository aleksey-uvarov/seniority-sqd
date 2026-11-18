"""Why the headline (sector admission + exact PT shot allocation) stops improving with shots (owner, 2026-11-18). Exact and
offline: no sampling, no run of main.py. For one stored headline cell (its exported round states and round tables) it answers,
in the FCIDUMP's orbitals (before the orbital rotation):
  1. Is the final subspace every determinant of the admitted sectors (then more shots cannot add a determinant)?
  2. Where is the missing energy? Second-order estimate sum_D r_D^2 / (E0 - H_DD), r = H psi_0 outside the subspace, split into
     determinants of admitted sectors that were never drawn and determinants of sectors that were never admitted.
  3. Variational check: the ground-state energy of H in (a) every determinant of the admitted sectors (the floor of the
     admitted set: what infinitely many shots give), and (b) that set plus every determinant of the not-admitted sectors whose
     last-round admission score D_res is above a looser threshold (one step, no further rounds).
The (10e,10o) space has 63,504 determinants, so H is built once per FCIDUMP with PyCI and every energy is a sparse eigenvalue.

<venv python> analyze_plateau.py <Results folder of a sampling job> <shots> [<rounds>]
Prints one JSON line (a row of plateau_cells.jsonl) and appends it to the file given by --out.
"""
from __future__ import annotations

import argparse
import glob
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyci
import scipy.sparse as sparse
import scipy.sparse.linalg as sparse_linalg

THRESHOLDS = [1e-6, 3e-7, 1e-7, 3e-8, 1e-8, 1e-9, 0.0]      # Ha^2; 1e-6 is the run's own


def lowest(matrix, guess=None):
    """Lowest eigenpair of a sparse symmetric matrix (Lanczos, tolerance 1e-11 Ha)."""
    if matrix.shape[0] < 400:
        values, vectors = np.linalg.eigh(matrix.toarray())
        return float(values[0]), vectors[:, 0]
    values, vectors = sparse_linalg.eigsh(matrix, k=1, which="SA", tol=1e-11, v0=guess, ncv=60, maxiter=20000)
    return float(values[0]), vectors[:, 0]


def full_hamiltonian(fcidump: str, n_alpha: int, n_beta: int):
    ham = pyci.hamiltonian(fcidump)
    wfn = pyci.fullci_wfn(ham.nbasis, n_alpha, n_beta)
    wfn.add_all_dets()
    op = pyci.sparse_op(ham, wfn, symmetric=False)
    matrix = sparse.csr_matrix((op.data(), op.indices(), op.indptr()), shape=op.shape)
    strings = wfn.to_det_array()[:, :, 0]
    return matrix, strings[:, 0].astype(np.int64), strings[:, 1].astype(np.int64), float(ham.ecore)


def mask_of(open_shell_orbitals) -> int:
    if not isinstance(open_shell_orbitals, str):
        return 0
    return sum(1 << int(p) for p in open_shell_orbitals.split("-"))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("results")
    parser.add_argument("shots", type=int)
    parser.add_argument("rounds", type=int, nargs="?", default=5)
    parser.add_argument("--out", default=None)
    parser.add_argument("--label", default="")
    args = parser.parse_args()

    def one(kind: str) -> str:
        found = glob.glob(f"{args.results}/{kind}_*_shots{args.shots}_*_rounds{args.rounds}_*")
        assert len(found) == 1, (kind, found)
        return found[0]

    exported = np.load(one("round_psi0"), allow_pickle=True)
    states = pd.read_csv(one("ucsf_states"))
    history = pd.read_csv(one("round_history"))
    summary = pd.read_csv(one("round_summary"))
    last = int(exported["round"][-1])
    fcidump = str(exported["fcidump"])
    bag_alpha, bag_beta = exported["alpha_strings"].astype(np.int64), exported["beta_strings"].astype(np.int64)
    n_alpha, n_beta = bin(int(bag_alpha[0])).count("1"), bin(int(bag_beta[0])).count("1")
    recorded_energy = float(exported["energy"][-1])

    matrix, alpha, beta, ecore = full_hamiltonian(fcidump, n_alpha, n_beta)
    n_orbitals = int(exported["norb"])
    key = alpha * (1 << n_orbitals) + beta
    order = np.argsort(key)
    in_bag = np.zeros(len(key), dtype=bool)
    in_bag[order[np.searchsorted(key[order], bag_alpha * (1 << n_orbitals) + bag_beta)]] = True
    assert in_bag.sum() == len(bag_alpha)
    sector = alpha ^ beta
    diagonal = matrix.diagonal()

    states["mask"] = [mask_of(v) for v in states.open_shell_orbitals]
    admitted_masks = set(states.loc[states.first_active_round.notna(), "mask"])
    of_admitted = np.isin(sector, sorted(admitted_masks))
    scores = history[(history["round"] == last) & (history.active == 0)].merge(states[["uid", "mask"]], on="uid")
    scores = scores[["mask", "admission_support_residual_norm"]].dropna()
    recorded_score = dict(zip(scores["mask"], scores.admission_support_residual_norm))

    e_fci, _ = lowest(matrix)
    bag_index = np.flatnonzero(in_bag)
    e_bag, c_bag = lowest(matrix[bag_index][:, bag_index])
    residual = np.zeros(len(key))
    residual[bag_index] = 0.0
    full_vector = np.zeros(len(key)); full_vector[bag_index] = c_bag
    residual = matrix @ full_vector
    residual[bag_index] = 0.0
    with np.errstate(divide="ignore", invalid="ignore"):
        second_order = np.where(~in_bag, residual ** 2 / (e_bag - diagonal), 0.0)
    not_admitted = ~of_admitted
    missing_of_admitted = of_admitted & ~in_bag

    # the recorded last-round admission score against the same sum from this script's psi_0 (a check of the whole pipeline)
    mine = pd.Series(residual ** 2).groupby(sector).sum()
    compared = [(recorded_score[m], float(mine.get(m, 0.0))) for m in recorded_score]
    largest_difference = max((abs(a - b) for a, b in compared), default=0.0)

    row = dict(label=args.label, results=str(Path(args.results)), shots=args.shots, rounds=args.rounds, fcidump=Path(fcidump).name,
               determinants_in_space=int(len(key)), sectors_in_space=int(len(np.unique(sector))),
               fci_energy=e_fci + ecore, recorded_last_round_energy=recorded_energy, subspace_energy_recomputed=e_bag + ecore,
               subspace_determinants=int(in_bag.sum()), admitted_sectors=int(len(admitted_masks)),
               admitted_by_round=[int(v) for v in summary.n_admitted],
               determinants_of_admitted_sectors=int(of_admitted.sum()), never_drawn_determinants_of_admitted_sectors=int(missing_of_admitted.sum()),
               error_of_subspace_mHa=1e3 * (e_bag - e_fci),
               second_order_never_drawn_of_admitted_mHa=1e3 * float(second_order[missing_of_admitted].sum()),
               second_order_not_admitted_sectors_mHa=1e3 * float(second_order[not_admitted].sum()),
               not_admitted_sectors_scored=int(len(recorded_score)),
               not_admitted_largest_score_Ha2=max(recorded_score.values(), default=0.0),
               not_admitted_sum_of_scores_Ha2=float(sum(recorded_score.values())),
               largest_difference_recorded_vs_recomputed_score_Ha2=largest_difference)

    # variational: every determinant of the admitted sectors, then also the not-admitted sectors above a looser threshold
    extensions = {}
    guess = full_vector
    for threshold in THRESHOLDS:
        added = {m for m, s in recorded_score.items() if s > threshold} if threshold < 1e-6 else set()
        if threshold == 0.0:
            added = set(np.unique(sector[not_admitted]).tolist())       # every sector, scored or not: the whole space
        keep = of_admitted | np.isin(sector, sorted(added))
        index = np.flatnonzero(keep)
        energy, vector = lowest(matrix[index][:, index], guess=guess[index] if np.any(guess[index]) else None)
        extensions[f"{threshold:.0e}"] = dict(sectors=int(len(admitted_masks) + len(added)), determinants=int(keep.sum()),
                                              error_mHa=1e3 * (energy - e_fci))
    row["admitted_plus_sectors_above_threshold"] = extensions
    line = json.dumps(row)
    print(line)
    if args.out:
        with open(args.out, "a") as handle:
            handle.write(line + "\n")


if __name__ == "__main__":
    main()
