"""The rounds a run saved (its round_psi0 file and the round_history, round_summary and scorer_diagnostics files beside it),
for main.py --resume_after_the_rounds_in_round_psi0_file. adaptive_sample replays them: each round's saved states and shots
drawn again from the per-state seeds, psi_0 read instead of solved, the replayed bag checked against the saved one."""
from __future__ import annotations

import csv
import os
from dataclasses import dataclass
from typing import Any, Callable, Dict, List, Optional

import numpy as np

from utilcsf import occupation_decimals

ROUND_PSI0_PREFIX = "round_psi0"


@dataclass(frozen=True)
class SavedRounds:
    """Per saved round its E0 (Ha), eigensolver tolerance, bag size, psi_0 (PyCI convention), admitted states and shots."""
    source: str
    energies: List[float]
    eigensolver_tols: List[Optional[float]]
    bag_sizes: List[int]
    coefficients: List[np.ndarray]
    active_uids: List[List[str]]
    active_shots: List[List[int]]
    newly_admitted_masks: List[List[int]]      # open-shell masks of the sectors each round admitted; none in round 1
    bag_decimals: List[int]                    # the last saved round's bag, in order
    round_history: List[Dict[str, Any]]
    round_summary: List[Dict[str, Any]]
    scorer_diagnostics: List[Dict[str, Any]]

    @property
    def n_rounds(self) -> int:
        return len(self.energies)


def companion_file(round_psi0_file: str, prefix: str) -> str:
    """The CSV main.py wrote beside a round_psi0 file under the same stem, e.g. its round_history file."""
    directory, name = os.path.split(round_psi0_file)
    if not (name.startswith(ROUND_PSI0_PREFIX) and name.endswith(".npz")):
        raise ValueError(f"{round_psi0_file} is not a round_psi0<stem>.npz file")
    return os.path.join(directory, prefix + name[len(ROUND_PSI0_PREFIX):-len(".npz")] + ".csv")


def cell_value(cell: str) -> Any:
    """A cell of main.py's round CSVs as written: None when empty, else an int, a float or text."""
    if cell == "":
        return None
    for kind in (int, float):
        try:
            return kind(cell)
        except ValueError:
            pass
    return cell


def read_rows(path: str) -> List[Dict[str, Any]]:
    with open(path, newline="") as f:
        return [{key: cell_value(cell) for key, cell in row.items()} for row in csv.DictReader(f)]


def bag_decimals_of_strings(alpha: np.ndarray, beta: np.ndarray, norb: int) -> List[int]:
    """Determinant decimals (a bag entry's sd[1][0]) of PyCI alpha and beta strings, in their order."""
    alpha, beta = np.asarray(alpha, dtype=np.uint64), np.asarray(beta, dtype=np.uint64)
    occupations = np.zeros((len(alpha), 2 * norb), dtype=np.int8)
    for p in range(norb):
        occupations[:, 2 * p] = (alpha >> np.uint64(p)) & np.uint64(1)
        occupations[:, 2 * p + 1] = (beta >> np.uint64(p)) & np.uint64(1)
    return [int(d) for d in occupation_decimals(occupations)]


def read_saved_rounds(round_psi0_file: str, sector_mask_of_uid: Optional[Callable[[str], int]]) -> SavedRounds:
    """A saved run's rounds; ``sector_mask_of_uid`` maps an admitted sector's uid to its open-shell mask (None: no admission)."""
    saved = np.load(round_psi0_file)
    rounds = [int(r) for r in saved["round"]]
    if rounds != list(range(1, len(rounds) + 1)):
        raise ValueError(f"{round_psi0_file}: saved rounds {rounds} have a gap (a failed solve), so they cannot be replayed")
    active_uids = [[str(u) for u in saved[f"active_uids_round{r}"]] for r in rounds]
    admitted_before = [set(uids) for uids in active_uids]
    newly_admitted = [[]] + [[u for u in active_uids[i] if u not in admitted_before[i - 1]] for i in range(1, len(rounds))]
    if any(newly_admitted[1:]) and sector_mask_of_uid is None:
        raise ValueError(f"{round_psi0_file}: its rounds admitted sectors, and this run admits none")
    history = read_rows(companion_file(round_psi0_file, "round_history"))
    summary = read_rows(companion_file(round_psi0_file, "round_summary"))
    if [row["round"] for row in summary] != rounds:
        raise ValueError(f"{round_psi0_file}: its round summary lists rounds {[row['round'] for row in summary]}, not {rounds}")
    diagnostics_file = companion_file(round_psi0_file, "scorer_diagnostics")
    tols = [float(t) for t in saved["eigensolver_tol"]]
    bag_decimals = bag_decimals_of_strings(saved["alpha_strings"], saved["beta_strings"], int(saved["norb"]))
    if len(bag_decimals) != int(saved["bag_size"][-1]):
        raise ValueError(f"{round_psi0_file}: its bag holds {len(bag_decimals)} determinants, its last round {saved['bag_size'][-1]}")
    return SavedRounds(
        source=round_psi0_file,
        energies=[float(e) for e in saved["energy"]],
        eigensolver_tols=[None if np.isnan(t) else t for t in tols],
        bag_sizes=[int(n) for n in saved["bag_size"]],
        coefficients=[np.array(saved[f"coefficients_round{r}"], dtype=float) for r in rounds],
        active_uids=active_uids,
        active_shots=[[int(s) for s in saved[f"active_shots_round{r}"]] for r in rounds],
        newly_admitted_masks=[[sector_mask_of_uid(u) for u in uids] for uids in newly_admitted] if sector_mask_of_uid else
        [[] for _ in rounds],
        bag_decimals=bag_decimals,
        round_history=history,
        round_summary=summary,
        scorer_diagnostics=read_rows(diagnostics_file) if os.path.exists(diagnostics_file) else [],
    )
