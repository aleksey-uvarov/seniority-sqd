"""EN-CSF angles referenced to the previous round's SQD ground state psi_0 (main.py --en_csf_angle_reference
previous_round_psi0).

Under sector admission, the state of a sector admitted in a round is built from that round's psi_0
(sector_states_at_admission.SectorStatesAtAdmission, a Psi0ReferencedUcsfBuilder): the same EN-CSF scheme as the
fixed-reference path (per_csf_thetas.compute_per_csf_thetas: direct, donor and discarded tiers, the same pair selection),
with psi_ref := psi_0 and E_ref := E_0, and donors among the sectors built in the same call. An admitted state keeps the
angles of the round that admitted it. The round-1 (seed) states keep the angles of the fixed reference (they are built
before any psi_0 exists). Every angle is capped, as on every EN-CSF path (per_csf_thetas.compute_per_csf_thetas).
Until 2026-11-18 the candidates were a pool of states built before round 1, and every candidate H connects to psi_0 was
rebuilt each admission round before it was scored (donors: the candidates, or the canonical CSFs of the seniority sectors
within 4 of psi_0's); the rebuilds of those runs are in the rebuild cache and are read back with ``cached_states``.

<psi_0|H|X> for every CSF X the angles need (each built sector's CSF and its pair excitations) is sum_d c^X_d r(d), with
r(d) = <d|H|psi_0> from one PyCI operator over the bag
(pyci_residual_on_determinants), carried in the interleaved convention by
utils_sample_reallocation_optimized.InterleavedDeterminantVector. A determinant in the bag gets r = 0: the bag is EN's
model space, which gets no first-order coefficient (a CSF lies wholly in or out of the bag, since the bag is closed under
S^2: spin targeting, which psi_0 angles require, implies --enrich_between_rounds).

The pair selection does not depend on the reference, so it is computed once (main.compute_pair_selection, while the UCSFs
are built), kept in the UCSF cache entry (pair_selection.pkl, written before the entry is published) and reused.
"""
from __future__ import annotations

import hashlib
import json
import os
import pickle
import tempfile
import time
from typing import Any, Dict, List, Optional, Sequence, Tuple, cast

import numpy as np

import per_csf_thetas
from csf_ucsf_cache import CacheEntryLock
from utilcsf import make_Uvec_full, occupation_decimals
from utils_sample_reallocation_optimized import COEFF_CUTOFF, InterleavedDeterminantVector, pyci_coupling_to_bag


def pair_moved_occupations(occupations: np.ndarray, i: int, a: int) -> np.ndarray:
    """The determinants of Phi^(ia): spatial orbital i's pair moved to the empty orbital a in every determinant of Phi
    (all of a CSF's determinants share its doubly occupied orbitals). Only the determinant set; the phases are the CSF
    code's (csf_pair_excitation)."""
    moved = np.array(occupations, dtype=float, copy=True)
    moved[:, [2 * i, 2 * i + 1]] = 0.0
    moved[:, [2 * a, 2 * a + 1]] = 1.0
    return moved


def pyci_residual_on_determinants(occupations: np.ndarray, bag_occupations: np.ndarray, psi0: np.ndarray,
                                  fcidump_path: str, nelec: int) -> np.ndarray:
    """r(d) = <d|H|psi_0> in PyCI's convention for every row of ``occupations`` (interleaved occupation vectors, distinct),
    and 0 for a determinant in the bag (there <d|H|psi_0> = E_0 c_d; the bag is EN's model space, which gets no first-order
    coefficient). ``psi0`` as the PyCI diagonalizer returns it, in bag order (pyci_coupling_to_bag)."""
    occupations = np.asarray(occupations)
    bag_decimals = set(occupation_decimals(bag_occupations).tolist())
    outside = np.array([d not in bag_decimals for d in occupation_decimals(occupations).tolist()], dtype=bool)
    values = np.zeros(len(occupations))
    if outside.any():
        values[outside] = pyci_coupling_to_bag(occupations[outside], bag_occupations, psi0, fcidump_path, nelec)
    return values


PAIR_SELECTION_FILE = "pair_selection.pkl"
# the rebuild cache's format: entries hold the angles and <U|H|U> of every angle capped at pi/4
REBUILD_CACHE_VERSION = 3


def _csf_fingerprint(list_CSF: Sequence[Any]) -> str:
    h = hashlib.sha256()
    for CSF in list_CSF:
        decimals = [int(d) for d in CSF[1]]
        # int64 bytes as before (the kept selections carry them); the decimals' text above 63 bits
        h.update(np.asarray(decimals, dtype=np.int64).tobytes() if max(decimals) < 2 ** 63 else repr(decimals).encode())
        h.update(np.asarray(CSF[2], dtype=float).tobytes())
    return h.hexdigest()


def stamped_pair_selection(selection: Dict[str, Any], list_CSF: Sequence[Any]) -> Dict[str, Any]:
    """main.compute_pair_selection's result with the CSF list it is for and that list's fingerprint (read_pair_selection
    uses a kept copy only for the same list)."""
    if len(selection["list_list_ia"]) != len(list_CSF):
        raise ValueError(f"pair selection for {len(selection['list_list_ia'])} CSFs, the run has {len(list_CSF)}")
    return {**selection, "list_CSF": list(list_CSF), "csf_fingerprint": _csf_fingerprint(list_CSF)}


def write_pair_selection(directory: str, selection: Dict[str, Any]) -> None:
    """Keep a stamped pair selection in ``directory``: main.py writes it into a UCSF cache entry's temporary directory,
    before csf_ucsf_cache.save_entries renames it into place, so no entry is ever visible without it."""
    atomic_pickle(selection, os.path.join(directory, PAIR_SELECTION_FILE))


def read_pair_selection(ucsf_cache_entry_dir: str, list_CSF: Sequence[Any]) -> Optional[Dict[str, Any]]:
    """The pair selection kept in a UCSF cache entry, or None when it is absent, unreadable or for another CSF list."""
    stored = read_pickle(os.path.join(ucsf_cache_entry_dir, PAIR_SELECTION_FILE))
    if not isinstance(stored, dict) or stored.get("csf_fingerprint") != _csf_fingerprint(list_CSF):
        return None
    return stored


def read_pickle(path: str) -> Optional[Any]:
    """The pickled object, or None when the file is absent or cannot be read back (a cache miss)."""
    try:
        with open(path, "rb") as f:
            return pickle.load(f)
    except FileNotFoundError:
        return None
    except Exception as error:      # truncated, stale or from other code: recompute rather than fail the run
        print(f"[cache] {path} unreadable ({error!r}); treated as a miss", flush=True)
        return None


def atomic_pickle(obj: Any, path: str) -> None:
    descriptor, tmp = tempfile.mkstemp(dir=os.path.dirname(path), prefix=os.path.basename(path) + ".")
    try:
        with os.fdopen(descriptor, "wb") as f:
            pickle.dump(obj, f, protocol=pickle.HIGHEST_PROTOCOL)
        os.replace(tmp, path)
    except BaseException:
        if os.path.exists(tmp):
            os.remove(tmp)
        raise


class Psi0ReferencedUcsfBuilder:
    """Builds UCSFs with EN-CSF angles referenced to psi_0, for the uids it is called with (SectorStatesAtAdmission calls it
    with the sectors admitted in a round); returns their states (the pair selection's supports, in its order), their
    <U|H|U>, and a summary for the round summary.

    pair_selection : main.compute_pair_selection's dict for the CSF list, in UCSF order; the MP2 pool
        (supplement_en_by_mp2's fallback) is its sorted_ia / sorted_ampld.
    uids : the UCSFs' uids, in the same order.
    cache_dir : optional; a rebuild's angles and <U|H|U> are stored under a fingerprint of its inputs (the UCSF cache entry
        key, the bag, psi_0, E_0 and the uids) and reused when the same round recurs (in practice round 2 of runs that share
        round 1: psi_0 is not bitwise reproducible after that). The states are rebuilt from the angles on a hit; storing
        them took 13 GB for the two 14o studies (bug ledger O-30).
    donors_from_rebuilt_candidates : the donor tier borrows from the direct rows of the states built in the same call
        (compute_per_csf_thetas(donors_from_these_csfs=True); bug ledger O-29). Required to build (a call). False names the
        rebuilds of runs until 2026-11-18 whose donors were the canonical CSFs of the donor seniority sectors: their
        fingerprints differ, so ``cached_states`` reads them back; that computation left with the pool of states.
    angle_cap : the largest |theta| of the rebuilt angles, radians (compute_per_csf_thetas(angle_cap=...); main.py
        --en_csf_angle_cap_magnitude). None (default): per_csf_thetas.THETA_CAP, pi/4.
    reorder_pairs_against_psi0 : main.py --ucsf_pair_excitation_order two_state_lowering_vs_angle_reference. Each rebuilt
        state's pair rotations are applied in decreasing two-state lowering of their pair-excited CSF x against psi_0,
        E_0 - lowest root of [[E_0, <x|H|psi_0>], [<x|H|psi_0>, <x|H|x>]] (the angle rows' H_ref_csf_ia and E_csf_ia; x lies
        outside the bag, so it is orthogonal to psi_0), ties by pair index. Only the (angle, generator) pairs are permuted:
        the excitation-space basis, hence the support and its order, stays the pair selection's. False (default): the pair
        selection's order.
    reorder_pairs_by_three_state_lowering_against_psi0 : main.py --ucsf_pair_excitation_order
        three_state_lowering_vs_own_csf_and_angle_reference. As reorder_pairs_against_psi0, with the lowering x adds to the
        lowest eigenvalue of H on span{psi_0, Phi_b} (ucsf_pair_excitation_orders.three_state_lowerings; Phi_b and x lie
        outside the bag, so both are orthogonal to psi_0), from the angle rows' E_csf, E_csf_ia, H_ref_csf, H_ref_csf_ia and
        the signed <Phi_b|H|x> the round-1 order stored (pair_order_record["own_csf_couplings_by_pair"]; the same Phi_b and x,
        csf_pair_excitation, so one phase convention); ties by the two-state lowering against Phi_b, then pair index.
    Every call checks that no determinant of a candidate CSF or of its pair excitations lies in the bag (each UCSF is one
    open-shell pattern and the bag holds only admitted patterns), so every rebuilt row's EN coefficients are proper ones.
    """

    # the summary every call returns (adaptive_sample writes it into the round summary as rebuild_<field>)
    SUMMARY_FIELDS = ("rebuilt", "reference_seniorities", "direct", "donor", "discarded", "intruders_direct", "capped",
                      "residual_determinants", "seconds_residual", "seconds_angles", "seconds_ucsfs_and_energies",
                      "seconds_total", "cache")

    def __init__(self, *, pair_selection: Dict[str, Any], uids: Sequence[str], Enuc: float, obt: np.ndarray,
                 tbt: np.ndarray, n_spatialmo: int, nelec: int, actmo_start: int, actmo_end: int, fcidump_path: str,
                 nparal: int = 1, cache_dir: Optional[str] = None, ucsf_cache_key: Optional[str] = None,
                 verbose: bool = True, supplement_en_by_mp2: bool = False, donors_from_rebuilt_candidates: bool = False,
                 angle_cap: Optional[float] = None, reorder_pairs_against_psi0: bool = False,
                 reorder_pairs_by_three_state_lowering_against_psi0: bool = False):
        if len(uids) != len(pair_selection["list_CSF"]):
            raise ValueError(f"{len(uids)} uids for {len(pair_selection['list_CSF'])} CSFs in the pair selection")
        if reorder_pairs_against_psi0 and reorder_pairs_by_three_state_lowering_against_psi0:
            raise ValueError("reorder_pairs_against_psi0 and reorder_pairs_by_three_state_lowering_against_psi0 are two orders")
        if reorder_pairs_by_three_state_lowering_against_psi0 and "own_csf_couplings_by_pair" not in pair_selection.get(
                "pair_order_record", {}):
            raise ValueError("reorder_pairs_by_three_state_lowering_against_psi0 needs the signed <Phi_b|H|x> of the round-1 "
                             "order (three_state_lowering_vs_own_csf_and_angle_reference's pair selection)")
        self.pair_selection = pair_selection
        self.index_of_uid = {uid: k for k, uid in enumerate(uids)}
        self.Enuc, self.obt, self.tbt = Enuc, obt, tbt
        self.n_spatialmo, self.nelec = n_spatialmo, nelec
        self.actmo_start, self.actmo_end = actmo_start, actmo_end
        self.fcidump_path = fcidump_path
        self.pool_lookup = {tuple(p): a for p, a in zip(pair_selection["sorted_ia"], pair_selection["sorted_ampld"])}
        self.nparal = nparal
        self.cache_dir, self.ucsf_cache_key = cache_dir, ucsf_cache_key
        self.verbose = verbose
        self.supplement_en_by_mp2 = supplement_en_by_mp2
        self.donors_from_rebuilt_candidates = donors_from_rebuilt_candidates
        self.angle_cap = None if angle_cap is None else float(angle_cap)
        self.reorder_pairs_against_psi0 = bool(reorder_pairs_against_psi0)
        self.reorder_pairs_by_three_state_lowering_against_psi0 = bool(reorder_pairs_by_three_state_lowering_against_psi0)
        self.reorders_pairs = self.reorder_pairs_against_psi0 or self.reorder_pairs_by_three_state_lowering_against_psi0

    # -- inputs of the angles -------------------------------------------------------------------------------------------
    @staticmethod
    def _seniority(occupation: np.ndarray) -> int:
        occupation = np.asarray(occupation)
        return int((occupation[0::2] != occupation[1::2]).sum())

    def _coupling_requests(self, candidate_indices: List[int]):
        """Every (CSF, pairs) whose <psi_0|H|.> the angles will ask for: the candidates with their selected pairs."""
        requests = []
        for k in candidate_indices:
            pairs = [(int(group[0][0]), int(group[0][1])) for group in self.pair_selection["list_list_ia"][k]]
            requests.append((self.pair_selection["list_CSF"][k], pairs))
        return requests

    def _check_candidates_outside_bag(self, candidate_indices: List[int], bag_occupations: np.ndarray) -> None:
        """Raise if a determinant of a candidate CSF Phi, or of a pair excitation Phi^(ia) of it, lies in the bag."""
        bag = set(occupation_decimals(bag_occupations).tolist())
        for k in candidate_indices:
            dets = np.asarray(self.pair_selection["list_CSF"][k][0], dtype=float)
            occ = per_csf_thetas.csf_spatial_occupation(self.pair_selection["list_CSF"][k])
            groups = [dets] + [pair_moved_occupations(dets, int(g[0][0]), int(g[0][1]))
                               for g in self.pair_selection["list_list_ia"][k]
                               if per_csf_thetas.pair_is_applicable(occ, int(g[0][0]), int(g[0][1]))]
            for group in groups:
                inside = bag.intersection(occupation_decimals(group).tolist())
                if inside:
                    raise RuntimeError(f"candidate {k}: {len(inside)} determinant(s) of its CSF or pair excitations lie in "
                                       "the bag, so their EN coefficients would not be proper ones")

    def _needed_occupations(self, requests, reference_seniorities):
        """The distinct determinants of every requested CSF H can couple to psi_0, and of their pair excitations."""
        def coupled(occupation):
            sen = self._seniority(occupation)
            return any(per_csf_thetas.seniority_coupling_possible(s, sen) for s in reference_seniorities)

        seen, rows = set(), []
        for CSF, pairs in requests:
            dets = np.asarray(CSF[0], dtype=float)
            occ = per_csf_thetas.csf_spatial_occupation(CSF)
            groups = [dets] if coupled(dets[0]) else []
            for i, a in pairs:
                if per_csf_thetas.pair_is_applicable(occ, i, a):
                    moved = pair_moved_occupations(dets, i, a)
                    if coupled(moved[0]):
                        groups.append(moved)
            for group in groups:
                for row, decimal in zip(group, occupation_decimals(group).tolist()):
                    if decimal not in seen:
                        seen.add(decimal)
                        rows.append(np.array(row, dtype=np.int8))     # a copy: a view would keep its whole group alive
        return np.array(rows, dtype=np.int8) if rows else np.zeros((0, 2 * self.n_spatialmo), dtype=np.int8)

    # -- cache ----------------------------------------------------------------------------------------------------------
    def _fingerprint(self, uids, bag_occupations, psi0, E0) -> str:
        h = hashlib.sha256()
        h.update(json.dumps({"ucsf_cache_key": self.ucsf_cache_key, "uids": list(uids), "E0": repr(float(E0)),
                             "supplement_en_by_mp2": self.supplement_en_by_mp2,
                             "theta_coef_thrsh": per_csf_thetas.THETA_COEF_THRSH, "version": REBUILD_CACHE_VERSION,
                             # only when set, so the default's fingerprints (and cached rebuilds) are unchanged
                             **({"donors_from_rebuilt_candidates": True} if self.donors_from_rebuilt_candidates else {}),
                             **({"angle_cap": repr(self.angle_cap)} if self.angle_cap is not None else {}),
                             **({"reorder_pairs_against_psi0": True} if self.reorder_pairs_against_psi0 else {}),
                             **({"reorder_pairs_by_three_state_lowering_against_psi0": True}
                                if self.reorder_pairs_by_three_state_lowering_against_psi0 else {})}
                            ).encode())
        h.update(np.ascontiguousarray(bag_occupations, dtype=np.int8).tobytes())
        h.update(np.ascontiguousarray(psi0, dtype=float).tobytes())
        return h.hexdigest()[:16]

    def _cache_path(self, fingerprint: str) -> str:
        return os.path.join(self.cache_dir, "psi0_referenced_ucsfs", fingerprint + ".pkl")

    def _load(self, fingerprint: str, uids: List[str]):
        """(angles, energies, summary) of a stored rebuild of these uids, or None."""
        entry = read_pickle(self._cache_path(fingerprint))
        if entry is None or entry.get("uids") != uids:
            return None
        return entry["thetas"], entry["energies"], {**entry["summary"], "cache": "hit"}, entry.get("orders")

    def _save(self, fingerprint: str, uids: List[str], thetas: List[List[float]], energies: Dict[str, float],
              summary: Dict[str, Any], orders: Optional[List[List[int]]] = None) -> None:
        path = self._cache_path(fingerprint)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        entry = {"uids": uids, "thetas": thetas, "energies": energies, "summary": summary}
        if orders is not None:      # reorder_pairs_against_psi0 only, so default entries are unchanged
            entry["orders"] = orders
        atomic_pickle(entry, path)

    def cached_states(self, uids: Sequence[str], bag_occupations: np.ndarray, E0: float, psi0: np.ndarray) -> Optional[Dict[str, Any]]:
        """The states a call with these inputs built, from the cache alone (None on a miss; nothing is computed or written):
        sqdlab.ucsf_states rebuilds a run's sampled states from its exported bag (interleaved occupations) and psi_0."""
        uids = list(uids)
        if not uids or not self.cache_dir:
            return None
        loaded = self._load(self._fingerprint(uids, bag_occupations, np.asarray(psi0, dtype=float), E0), uids)
        if loaded is None:
            return None
        return dict(zip(uids, self._states([self.index_of_uid[u] for u in uids], loaded[0], loaded[3])))

    def _states(self, candidate_indices: List[int], thetas: List[List[float]],
                orders: Optional[List[List[int]]] = None) -> List[Any]:
        """The candidates' UCSFs with these angles (make_Uvec_full over the pair selection), in candidate order. ``orders``
        (reorder_pairs_against_psi0): per candidate the positions, in the pair selection's order, of its pairs in the order
        their rotations are applied; ``thetas`` are then in that order too."""
        pair_ex_space = [self.pair_selection["pair_ex_space"][k] for k in candidate_indices]
        start_end, s = [], 0
        for group in pair_ex_space:
            start_end.append([s, s + len(group)])
            s += len(group)
        pairs = [self.pair_selection["list_list_ia"][k] for k in candidate_indices]
        genmats = [self.pair_selection["list_list_genmat"][k] for k in candidate_indices]
        if orders is not None:
            pairs = [[groups[j] for j in order] for groups, order in zip(pairs, orders)]
            genmats = [[mats[j] for j in order] for mats, order in zip(genmats, orders)]
        list_list_U = make_Uvec_full(
            pairs, thetas, False, genmats, start_end,
            [[self.pair_selection["sym_CSF_vec"][k]] for k in candidate_indices], pair_ex_space, debug=False)[3]
        states = [u for item in list_list_U for u in item]
        if len(states) != len(candidate_indices):
            raise RuntimeError(f"rebuilt {len(states)} UCSFs for {len(candidate_indices)} candidates")
        return states

    def _orders_against_psi0(self, candidate_indices: List[int], thetas: List[List[float]], theta_rows: List[tuple],
                             E0: float) -> Tuple[List[List[int]], List[List[float]]]:
        """(per candidate the positions of its pairs in decreasing two-state lowering against psi_0, ties by pair index;
        the angles in that order). The rows come candidate by candidate, each in the pair selection's pair order, with
        E_csf_ia at index 10 and H_ref_csf_ia (<x|H|psi_0>) at index 12; a row without them has no coupling: lowering 0."""
        from select_ia_pairs_parallel import order_by_improvement
        from ucsf_pair_excitation_orders import order_by_improvement_then_tie_break, three_state_lowerings, two_state_lowerings

        orders, reordered, start = [], [], 0
        for k, angles in zip(candidate_indices, thetas):
            rows = theta_rows[start:start + len(angles)]
            start += len(angles)
            pairs = self.pair_selection["list_list_ia"][k]
            if [(int(r[1]), int(r[2])) for r in rows] != [(int(g[0][0]), int(g[0][1])) for g in pairs]:
                raise RuntimeError(f"candidate {k}: the angle rows are not in the pair selection's order")
            has_x = np.array([r[12] is not None and r[10] is not None for r in rows], dtype=bool)
            couplings = np.array([float(r[12]) if x else 0.0 for r, x in zip(rows, has_x)])
            energies = np.array([float(r[10]) if x else E0 + 1.0 for r, x in zip(rows, has_x)])
            tagged = [(list(map(list, g)), j) for j, g in enumerate(pairs)]
            if self.reorder_pairs_by_three_state_lowering_against_psi0:
                own_by_pair = self.pair_selection["pair_order_record"]["own_csf_couplings_by_pair"][k]
                own = np.array([own_by_pair[(int(r[1]), int(r[2]))] for r in rows])
                csf_energies = np.array([float(r[9]) for r in rows])
                lowerings = np.where(has_x, three_state_lowerings(
                    E0, csf_energies, energies, np.array([float(r[11]) for r in rows]), couplings, own,
                    np.zeros(len(rows)), np.zeros(len(rows))), 0.0)
                tie_break = np.where(has_x, two_state_lowerings(csf_energies, own, energies), 0.0)
                order = [j for _, j in order_by_improvement_then_tie_break(tagged, list(-lowerings), list(-tie_break))]
            else:
                lowerings = np.where(has_x, two_state_lowerings(E0, couplings, energies), 0.0)
                order = [j for _, j in order_by_improvement(tagged, list(-lowerings))]
            orders.append(order)
            reordered.append([angles[j] for j in order])
        if start != len(theta_rows):
            raise RuntimeError(f"{len(theta_rows)} angle rows for {start} pairs")
        return orders, reordered

    # -- the rebuild ----------------------------------------------------------------------------------------------------
    def __call__(self, uids: Sequence[str], bag: List[Any], E0: float, psi0: np.ndarray):
        uids = list(uids)
        if not uids:
            return {}, {}, {**dict.fromkeys(self.SUMMARY_FIELDS), "rebuilt": 0}
        if not self.donors_from_rebuilt_candidates:
            raise NotImplementedError("donors from the canonical CSFs of the donor seniority sectors left with the pool of "
                                      "states (2026-11-18); a stored rebuild of such a run is read with cached_states")
        t0 = time.perf_counter()
        bag_occupations = np.array([sd[0][0] for sd in bag], dtype=float)
        psi0 = np.asarray(psi0, dtype=float)
        candidate_indices = [self.index_of_uid[u] for u in uids]
        fingerprint = self._fingerprint(uids, bag_occupations, psi0, E0) if self.cache_dir else None
        if fingerprint is None:
            return self._build_and_save(uids, candidate_indices, bag_occupations, psi0, E0, None, t0)
        loaded = self._load(fingerprint, uids)
        if loaded is None:
            # a miss: this rebuild's lock, held through the build and the save, then the load again
            with CacheEntryLock(cast(str, self.cache_dir), f"psi0_referenced_ucsfs__{fingerprint}") as lock:
                loaded = self._load(fingerprint, uids)
                lock.report_wait(found=loaded is not None)
                if loaded is None:
                    return self._build_and_save(uids, candidate_indices, bag_occupations, psi0, E0, fingerprint, t0)
        thetas, energies, summary, orders = loaded
        return dict(zip(uids, self._states(candidate_indices, thetas, orders))), energies, summary

    def _build_and_save(self, uids: List[str], candidate_indices: List[int], bag_occupations: np.ndarray, psi0: np.ndarray,
                        E0: float, fingerprint: Optional[str], t0: float):
        """A rebuild not in the cache (``__call__``): the angles against psi_0, the states and their <U|H|U>, saved under
        ``fingerprint`` when there is one. ``t0``: when the call began (the summary's seconds_total)."""
        from csf_span_screen import ucsf_diagonal_energies

        kept = np.abs(psi0) >= COEFF_CUTOFF
        if not kept.any():
            # a failed or degenerate solve: no reference to take angles from, so the candidates keep their states
            print("\n     | psi_0 has no coefficient above the cutoff; candidates not rebuilt", end="")
            return {}, {}, {**dict.fromkeys(self.SUMMARY_FIELDS), "rebuilt": 0}
        reference_seniorities = tuple(sorted({self._seniority(o) for o in bag_occupations[kept]}))
        self._check_candidates_outside_bag(candidate_indices, bag_occupations)
        requests = self._coupling_requests(candidate_indices)
        needed = self._needed_occupations(requests, reference_seniorities)
        t1 = time.perf_counter()
        residual = InterleavedDeterminantVector.from_pyci(
            needed, pyci_residual_on_determinants(needed, bag_occupations, psi0, self.fcidump_path, self.nelec))
        t2 = time.perf_counter()

        ref_info = {"ref_sen": min(reference_seniorities), "ref_ncsf": 0, "ref_ndets": int(kept.sum()), "E_ref": float(E0),
                    "reference_seniorities": reference_seniorities}
        thetas, theta_summary, theta_rows = per_csf_thetas.compute_per_csf_thetas(
            list_CSF=[self.pair_selection["list_CSF"][k] for k in candidate_indices],
            list_list_ia=[self.pair_selection["list_list_ia"][k] for k in candidate_indices],
            psi_ref=None, ref_info=ref_info, Enuc=self.Enuc, obt=self.obt, tbt=self.tbt,
            n_spatialmo=self.n_spatialmo, nelec=self.nelec, actmo_start=self.actmo_start, actmo_end=self.actmo_end,
            pool_lookup=self.pool_lookup, nparal=self.nparal, verbose=False, reference_residual=residual,
            supplement_en_by_mp2=self.supplement_en_by_mp2, donors_from_these_csfs=True,
            angle_cap=self.angle_cap, want_rows=self.reorders_pairs)
        orders = None
        if self.reorders_pairs:
            orders, thetas = self._orders_against_psi0(candidate_indices, thetas, theta_rows, float(E0))
        t3 = time.perf_counter()

        new_states = self._states(candidate_indices, thetas, orders)
        energies_list = ucsf_diagonal_energies(new_states, self.fcidump_path, self.nelec, None)
        t4 = time.perf_counter()

        states = dict(zip(uids, new_states))
        energies = {u: float(e) for u, e in zip(uids, energies_list)}
        summary = {"rebuilt": len(uids), "residual_determinants": int(len(needed)),
                   "reference_seniorities": "-".join(str(s) for s in reference_seniorities),
                   "direct": theta_summary["direct"], "donor": theta_summary["donor"],
                   "discarded": theta_summary["discarded"], "intruders_direct": theta_summary["intruders_direct"],
                   # angles the pi/4 cap changed (uncapped, N2 14o 2.50 A had 523 above pi/4, against 122 with the fixed
                   # closed-shell reference)
                   "capped": theta_summary["capped"],
                   "seconds_residual": round(t2 - t1, 2), "seconds_angles": round(t3 - t2, 2),
                   "seconds_ucsfs_and_energies": round(t4 - t3, 2), "seconds_total": round(t4 - t0, 2), "cache": "miss"}
        if self.verbose:
            print(f"\n     | psi_0-referenced angles for {len(uids)} candidates: direct {summary['direct']} donor "
                  f"{summary['donor']} discarded {summary['discarded']} ({summary['seconds_total']:.1f} s)", end="")
        if fingerprint is not None:
            try:
                self._save(fingerprint, uids, thetas, energies, summary, orders)
            except OSError as error:      # a full or read-only cache must not end a run that has been sampling for hours
                print(f"\n     | [cache] rebuild not cached ({error!r})", end="", flush=True)
        return states, energies, summary

