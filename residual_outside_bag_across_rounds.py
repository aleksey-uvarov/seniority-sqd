"""residual_outside_bag for a bag that grows by appending (bug ledger O-67): each bag determinant's couplings H_DI to the
determinants then outside the bag are evaluated once, when it enters, and kept; a round only multiplies them by psi_0.

Equal to residual_outside_bag to the last bit: the same pyci.add_hci call picks the destinations and their order, PyCI's
operator evaluates the same H_DI, and SciPy's loop accumulates each r_D over the bag in bag order. Memory: 12 bytes per
kept nonzero coupling (1.37 GiB at 103,564 determinants of N2 (10e,14o)). Past the memory limit the bag's first rows stay
kept, and every round evaluates the later rows' couplings with residual_outside_bag's own loop, after the kept rows.
"""
from __future__ import annotations

import sys
from math import comb
from typing import Any, List, NamedTuple, Optional, Tuple

import numpy as np
from scipy.sparse import _sparsetools

from utils_sample_reallocation_optimized import (ResidualOutsideBag, _pyci_hamiltonian, _spinorb_to_ab,
                                                 add_bag_rows_to_residual, outside_bag_result, residual_outside_bag)


def string_ranks(strings: np.ndarray, nbasis: int, n_occupied: int) -> np.ndarray:
    """Combinatorial rank of each bit string with ``n_occupied`` of ``nbasis`` bits set: sum of C(p, k) over its k-th set bit p."""
    binomials = np.array([[comb(p, k) for k in range(n_occupied + 1)] for p in range(nbasis)], dtype=np.int64)
    ranks = np.zeros(len(strings), dtype=np.int64)
    below = np.zeros(len(strings), dtype=np.int64)          # set bits below orbital p
    for p in range(nbasis):
        occupied = ((strings >> np.uint64(p)) & np.uint64(1)).astype(bool)
        ranks[occupied] += binomials[p, below[occupied] + 1]
        below += occupied
    return ranks


def determinant_ranks(determinants: np.ndarray, nbasis: int, n_up: int, n_dn: int) -> np.ndarray:
    """One int64 per row of a PyCI determinant array, distinct for distinct determinants: alpha rank, then beta rank."""
    if comb(nbasis, n_up) * comb(nbasis, n_dn) >= 2 ** 63:
        raise ValueError(f"the FCI space of {n_up} + {n_dn} electrons in {nbasis} orbitals has more than 2^63 determinants")
    return (string_ranks(determinants[:, 0, 0], nbasis, n_up) * comb(nbasis, n_dn)
            + string_ranks(determinants[:, 1, 0], nbasis, n_dn))


def in_sorted(sorted_values: np.ndarray, values: np.ndarray) -> np.ndarray:
    """Whether each of ``values`` is in the ascending array ``sorted_values``."""
    if len(sorted_values) == 0:
        return np.zeros(len(values), dtype=bool)
    return sorted_values[np.minimum(np.searchsorted(sorted_values, values), len(sorted_values) - 1)] == values


class DeterminantIds:
    """A stable integer id per determinant rank, in order of first sight."""

    def __init__(self) -> None:
        self.sorted_ranks = np.zeros(0, dtype=np.int64)
        self.ids_of_sorted_ranks = np.zeros(0, dtype=np.int64)

    def __len__(self) -> int:
        return len(self.sorted_ranks)

    def add(self, ranks: np.ndarray) -> None:
        new = np.unique(ranks)
        new = new[~in_sorted(self.sorted_ranks, new)]
        where = np.searchsorted(self.sorted_ranks, new)
        self.ids_of_sorted_ranks = np.insert(self.ids_of_sorted_ranks, where, np.arange(len(self), len(self) + len(new)))
        self.sorted_ranks = np.insert(self.sorted_ranks, where, new)

    def ids(self, ranks: np.ndarray) -> np.ndarray:
        """The ids of ``ranks``; KeyError when one was never added."""
        if not in_sorted(self.sorted_ranks, ranks).all():
            raise KeyError("a determinant was never added")
        return self.ids_of_sorted_ranks[np.searchsorted(self.sorted_ranks, ranks)]


class CouplingsOfBagRows(NamedTuple):
    """H_DI of consecutive bag determinants I to the determinants D outside the bag when I entered it, row by row."""
    first_row: int                  # bag position of the first I
    row_start: np.ndarray           # int64, one entry more than the rows
    destination_ids: np.ndarray     # int32 DeterminantIds of the D
    values: np.ndarray              # H_DI, PyCI's phase convention


class ResidualOutsideBagAcrossRounds:
    """(bag, psi_0) -> residual_outside_bag(bag, psi_0, fcidump_path, nelec, orbital_window, rows_per_operator), keeping the
    couplings of the bag's rows while each bag extends the previous one; any other bag goes to residual_outside_bag. Rows are
    kept while their couplings fit in ``memory_limit_bytes``; every call evaluates the rows after them again."""

    def __init__(self, fcidump_path: str, nelec: int, orbital_window: Optional[Tuple[int, int]], rows_per_operator: int,
                 memory_limit_bytes: int) -> None:
        self.fcidump_path = fcidump_path
        self.nelec = nelec
        self.orbital_window = orbital_window
        self.rows_per_operator = rows_per_operator
        self.memory_limit_bytes = memory_limit_bytes
        self.past_memory_limit = False
        self.determinant_ids = DeterminantIds()
        self.bag_ranks = np.zeros(0, dtype=np.int64)        # the last bag that extended the one before, in bag order
        self.couplings: List[CouplingsOfBagRows] = []

    def kept_bytes(self) -> int:
        """Memory held from round to round: the couplings and the determinant ids."""
        return (sum(rows.row_start.nbytes + rows.destination_ids.nbytes + rows.values.nbytes for rows in self.couplings)
                + self.determinant_ids.sorted_ranks.nbytes + self.determinant_ids.ids_of_sorted_ranks.nbytes)

    def n_kept_rows(self) -> int:
        """The bag rows whose couplings are kept, a prefix of the bag."""
        if not self.couplings:
            return 0
        return self.couplings[-1].first_row + len(self.couplings[-1].row_start) - 1

    def __call__(self, bag: List[Any], psi0: np.ndarray) -> ResidualOutsideBag:
        import pyci

        ham = _pyci_hamiltonian(self.fcidump_path)
        if ham.nbasis > 64:
            raise ValueError(f"alpha/beta bitstrings of one word hold at most 64 spatial orbitals, got {ham.nbasis}")
        bag_occupations = np.array([sd[0][0] for sd in bag])
        n_up, n_dn = self.nelec // 2, self.nelec - self.nelec // 2
        wfn = pyci.fullci_wfn(ham.nbasis, n_up, n_dn)
        for occ in bag_occupations:
            wfn.add_det(list(_spinorb_to_ab(occ)))
        n_bag = len(wfn)
        if n_bag != len(bag_occupations):
            raise ValueError("the bag lists a determinant twice")
        psi0 = np.ascontiguousarray(psi0, dtype=float)
        if len(psi0) != n_bag:
            raise ValueError(f"bag length ({n_bag}) != ground-state vector length ({len(psi0)}): stale ground state")
        bag_determinants = wfn.to_det_array()
        bag_ranks = determinant_ranks(bag_determinants, ham.nbasis, n_up, n_dn)
        n_previous = len(self.bag_ranks)
        if n_bag < n_previous or not np.array_equal(bag_ranks[:n_previous], self.bag_ranks):
            return residual_outside_bag(bag, psi0, self.fcidump_path, self.nelec, self.orbital_window, self.rows_per_operator)
        if not self.past_memory_limit:
            self._keep_couplings(ham, bag_determinants, bag_ranks)
        self.bag_ranks = bag_ranks
        n_kept_rows = self.n_kept_rows()
        print(f"[RESIDUAL] couplings kept for {n_kept_rows} of {n_bag} bag determinants: {self.kept_bytes() / 2 ** 30:.2f} GiB",
              file=sys.stderr, flush=True)
        pyci.add_hci(ham, wfn, psi0, eps=0.0)
        generated = wfn.to_det_array()[n_bag:]
        del wfn
        generated_ranks = determinant_ranks(generated, ham.nbasis, n_up, n_dn)
        # a determinant without an id is reached only by rows not kept
        has_id = in_sorted(self.determinant_ids.sorted_ranks, generated_ranks)
        if n_kept_rows == n_bag and not has_id.all():
            raise RuntimeError("add_hci generated a determinant no kept coupling reaches")
        # the last slot takes the couplings to determinants not generated this round
        position = np.full(len(self.determinant_ids), len(generated), dtype=np.int64)
        position[self.determinant_ids.ids(generated_ranks[has_id])] = np.flatnonzero(has_id)
        values = np.zeros(len(generated) + 1)
        for rows in self.couplings:
            n_rows = len(rows.row_start) - 1
            # values[D] += H_DI c_I, one bag determinant I after another: residual_outside_bag's loop
            _sparsetools.csc_matvec(len(values), n_rows, rows.row_start, position[rows.destination_ids], rows.values,
                                    psi0[rows.first_row:rows.first_row + n_rows], values)
        # the rows not kept come after the kept ones, so each r_D still sums in bag order
        add_bag_rows_to_residual(ham, n_up, n_dn, bag_determinants[n_kept_rows:], generated, psi0[n_kept_rows:], values,
                                 self.rows_per_operator)
        return outside_bag_result(generated[:, :, 0], values[:-1], ham.nbasis, self.orbital_window, bag_occupations)

    def _keep_couplings(self, ham: Any, bag_determinants: np.ndarray, bag_ranks: np.ndarray) -> None:
        """Keep H_DI of each bag determinant I after the kept rows for every D outside the bag a single or double excitation
        reaches, block after block. The block that would pass the memory limit is undone, and no later row is kept."""
        import pyci

        n_up, n_dn = self.nelec // 2, self.nelec - self.nelec // 2
        sorted_bag_ranks = np.sort(bag_ranks)
        first_row = self.n_kept_rows()
        entering = bag_determinants[first_row:]
        for first in range(0, len(entering), self.rows_per_operator):
            block = entering[first:first + self.rows_per_operator]
            # np.insert returns new arrays, so these references keep the ids from before the block
            ids_before = self.determinant_ids.sorted_ranks, self.determinant_ids.ids_of_sorted_ranks
            wfn = pyci.fullci_wfn(ham.nbasis, n_up, n_dn, block)
            # coefficients 1: every D with H_DI != 0 is appended, whatever later psi_0 weigh I
            pyci.add_hci(ham, wfn, np.ones(len(block)), eps=0.0)
            op = pyci.sparse_op(ham, wfn, nrow=len(block), ncol=len(wfn), symmetric=False)
            data, column, row_start = op.data(), op.indices(), op.indptr()
            column_ranks = determinant_ranks(wfn.to_det_array(), ham.nbasis, n_up, n_dn)
            del op, wfn
            # a bag determinant stays in the bag, so it is never a destination again
            outside = ~in_sorted(sorted_bag_ranks, column_ranks)
            self.determinant_ids.add(column_ranks[outside])
            if len(self.determinant_ids) > np.iinfo(np.int32).max:
                raise OverflowError("more determinants than int32 ids hold")
            column_ids = np.zeros(len(column_ranks), dtype=np.int64)
            column_ids[outside] = self.determinant_ids.ids(column_ranks[outside])
            # an exact zero (symmetry-forbidden H_DI) adds nothing to r_D, to the last bit
            kept = np.flatnonzero(outside[column] & (data != 0.0))
            self.couplings.append(CouplingsOfBagRows(
                first_row=first_row + first, row_start=np.searchsorted(kept, row_start).astype(np.int64),
                destination_ids=column_ids[column[kept]].astype(np.int32),
                values=np.ascontiguousarray(data[kept], dtype=float)))
            if self.kept_bytes() > self.memory_limit_bytes:
                self.couplings.pop()
                self.determinant_ids.sorted_ranks, self.determinant_ids.ids_of_sorted_ranks = ids_before
                self.past_memory_limit = True
                print(f"[RESIDUAL] kept couplings reached {self.memory_limit_bytes / 2 ** 30:.2f} GiB at bag determinant "
                      f"{first_row + first} of {len(bag_ranks)}: later rows are evaluated every round",
                      file=sys.stderr, flush=True)
                return
