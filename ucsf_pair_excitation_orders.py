"""Orders of a UCSF's pair excitations (main.py --ucsf_pair_excitation_order).

A UCSF is prod_k exp(theta_k G_k) Phi_b over its CSF's pairs i -> a, and the rotations do not commute, so the order defines the
state. Every rule here keeps the pairs today's rule keeps (all of them: Ethrsh = 0 and every pair lies in the CSF window) and only
orders them; the determinant list is the same under every order. Today's rule (global_energy_lowering, R0) lives in
select_ia_pairs_parallel: H_P over every pool CSF, then per (CSF b, pair ia) the lowest root of H_P bordered by the pair-excited
CSF Phi_b^ia, i.e. Delta_b(ia) = lambda_min [[H_P, h], [h^T, eps]] - E_0 with h_c = <Phi_c|H|Phi_b^ia> and eps = <Phi_b^ia|H|Phi_b^ia>,
largest lowering first, lowerings within IMPROVE_TIE_HA tied and ordered by pair index. It costs K * P bordered problems with Python
Slater-Condon elements (bug ledger O-32). The rules below (docs/solved/2026-11-16_order_of_pair_excitations_in_ucsfs.md, section 4):

- global_energy_lowering_from_secular_equation (R0-exact-fast): the same Delta, from one eigendecomposition H_P = sum_m E_m chi_m
  chi_m^T and, per pair, the root of lambda - eps = sum_m g_m^2 / (lambda - E_m), g_m = <chi_m|h>; H_P, h and eps from the PyCI
  determinant Hamiltonian (C^T H C). Same order as R0 up to near-ties that R0's own eigensolver noise decides.
- two_state_lowering_vs_pool_ground_state (R3b): the m = 0 term alone, the lowering of [[E_0, g_0], [g_0, eps]].
- diagonal_energy_gap: ascending eps - <Phi_b|H|Phi_b> (R3b's denominator without its coupling).
- two_state_lowering_vs_own_csf: the two-state lowering of Phi_b^ia against the label's own CSF Phi_b (owner, 2026-11-16):
  diagonal_energy_gap plus the coupling <Phi_b|H|Phi_b^ia>, which for a closed pair moved i -> a is the exchange integral (ia|ia)
  up to a sign (pair_transfer_couplings). Sector-local: it needs nothing beyond the label, so it can order a label built on demand.
- fermi_level_distance (main.py's default): ascending (i_F - i) + (a - a_F) in orbital index, i_F the highest pair orbital and
  a_F the lowest empty orbital of Phi_b. A distance in orbital index; an energy order only where the orbital energies ascend over
  the window (the HF frame). It runs in any frame (owner, 2026-11-19).
- uniform_random: a seeded random order per open-shell label (--ucsf_pair_excitation_order_seed), the null distribution.
- two_state_lowering_vs_angle_reference (R3b-psi_0): the two-state lowering of each pair-excited CSF against the state the angles
  are referenced to: psi_ref for the round-1 states, the round's psi_0 for the states the psi_0-referenced angles rebuild
  (psi0_referenced_angles). It needs no pool solve.
- three_state_lowering_vs_own_csf_and_angle_reference (3D-subspace order; owner, 2026-11-17): the lowering x = Phi_b^ia adds to
  the lowest eigenvalue of H on R = span{psi, Phi_b}, psi = psi_ref for the round-1 states and the round's psi_0 for the states
  the psi_0-referenced angles rebuild: lambda_min(R) - lambda_min(span{psi, Phi_b, x}) (three_state_lowerings). Its two faces
  are two_state_lowering_vs_own_csf (span{Phi_b, x}) and two_state_lowering_vs_angle_reference (span{psi, x}). Where psi
  reaches neither Phi_b nor any x of a label, lambda_min is E_psi for every pair and they all tie; ties are broken by
  two_state_lowering_vs_own_csf's lowering (owner, 2026-11-17), so such a label gets exactly that order. The couplings are
  the determinant Hamiltonian's elements between one set of vectors, since the sign of <psi|H|Phi_b><Phi_b|H|x><x|H|psi>
  changes the eigenvalue.

Ties: every rule orders by select_ia_pairs_parallel.order_by_improvement (ascending key, keys within IMPROVE_TIE_HA tied and
ordered by pair index, i.e. by the pair's orbital labels (i, a)), with the key -lowering, the gap or the distance; the 3D-subspace
order breaks its ties by a second key first (order_by_improvement_then_tie_break).
"""
from __future__ import annotations

import time
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import scipy.sparse as sparse

from select_ia_pairs_parallel import IMPROVE_TIE_HA, lowest_eigenpair, order_by_improvement
from utils_sample_reallocation_optimized import _spinorb_to_ab, pyci_to_interleaved_phase

# The order select_ia_pairs_parallel's energy loop computes (R0): main.py runs that loop for it and ordered_pairs every other
# order. It was main.py's default until 2026-11-19, so a record or a UCSF cache key without an order means this one.
SELECT_IA_PAIRS_ENERGY_LOOP_ORDER = "global_energy_lowering"
# main.py --ucsf_pair_excitation_order's default (owner, 2026-11-19)
DEFAULT_UCSF_PAIR_EXCITATION_ORDER = "fermi_level_distance"
UCSF_PAIR_EXCITATION_ORDERS = {
    "global_energy_lowering": "R0: bordered lowest root over every pool CSF, Python elements (select_ia_pairs_parallel)",
    "global_energy_lowering_from_secular_equation": "R0's lowering from one eigendecomposition of H_P and a secular root per pair",
    "two_state_lowering_vs_pool_ground_state": "R3b: two-state lowering against the pool CSF-space ground state",
    "diagonal_energy_gap": "ascending <Phi_b^ia|H|Phi_b^ia> - <Phi_b|H|Phi_b>",
    "two_state_lowering_vs_own_csf": "two-state lowering of Phi_b^ia against the label's own CSF Phi_b (coupling (ia|ia))",
    "fermi_level_distance": "ascending (i_F - i) + (a - a_F): distance in orbital index; an energy order only where the orbital "
                            "energies ascend over the window (the HF frame)",
    "uniform_random": "seeded uniform random order per open-shell label",
    "two_state_lowering_vs_angle_reference": "R3b-psi_0: two-state lowering against psi_ref (round 1) or the round's psi_0 (rebuilds)",
    "three_state_lowering_vs_own_csf_and_angle_reference":
        "lowest eigenvalue of H on span{psi_ref (round 1) or the round's psi_0 (rebuilds), Phi_b, Phi_b^ia}",
}
# rules that order against the en-csf angle reference (psi_ref in round 1, psi_0 for rebuilt states)
ORDERS_NEEDING_ANGLE_REFERENCE = ("two_state_lowering_vs_angle_reference", "three_state_lowering_vs_own_csf_and_angle_reference")
# rules that need the pool Hamiltonian H_P (and the pair couplings h to every pool CSF)
ORDERS_NEEDING_POOL_HAMILTONIAN = ("global_energy_lowering_from_secular_equation", "two_state_lowering_vs_pool_ground_state")
# rules whose order depends on a seed
ORDERS_NEEDING_SEED = ("uniform_random",)
# rules that order a sector's pairs from that sector alone: no other sector's CSF, no reference state. The only ones a run
# that builds a sector's state when it admits it (main.py with sector admission) can use
ORDERS_FROM_THE_SECTOR_ALONE = ("diagonal_energy_gap", "two_state_lowering_vs_own_csf", "fermi_level_distance", "uniform_random")

# Determinants per PyCI operator build: bounds the memory of the coupling blocks (rows x every column determinant)
MAX_ROW_DETERMINANTS_PER_OPERATOR = 100_000
# Pairs per dense block G = h X of the secular equation (pairs x K doubles)
PAIRS_PER_SECULAR_BLOCK = 4_000
# Bisection steps of the secular root in log t (t = -Delta > 0): from 1e-300 to ~1e2 Ha, 64 halvings reach double precision
SECULAR_BISECTION_STEPS = 80
SECULAR_SMALLEST_LOWERING_HA = 1e-300


# --------------------------------------------------------------------------
# Matrix elements through PyCI (csf_span_screen.span_hamiltonian's construction, in row blocks)
# --------------------------------------------------------------------------

def _determinant_table(states: Sequence[Any]) -> Tuple[np.ndarray, np.ndarray, sparse.csc_matrix]:
    """(alpha bitstrings, beta bitstrings, C) of ``states`` (utilcsf format, interleaved spin orbitals): the distinct
    determinants in first-seen order and C (determinants x states) in PyCI's phase convention."""
    index: Dict[Tuple[int, int], int] = {}
    occupations, rows, columns, values = [], [], [], []
    for mu, (onvecs, _, coefficients) in enumerate(states):
        for onvec, coefficient in zip(onvecs, coefficients):
            key = _spinorb_to_ab(np.asarray(onvec))
            if key not in index:
                index[key] = len(index)
                occupations.append(np.asarray(onvec))
            rows.append(index[key]); columns.append(mu); values.append(coefficient)
    phase = pyci_to_interleaved_phase(np.array(occupations))
    rows = np.array(rows)
    basis = sparse.csc_matrix((np.array(values) * phase[rows], (rows, np.array(columns))), shape=(len(index), len(states)))
    keys = np.array(list(index), dtype=np.uint64).reshape(-1, 2)
    return keys[:, 0], keys[:, 1], basis


def _wavefunction(ham: Any, nelec: int, alpha: np.ndarray, beta: np.ndarray) -> Any:
    import pyci
    wfn = pyci.fullci_wfn(ham.nbasis, nelec // 2, nelec - nelec // 2)
    for det in np.stack([alpha, beta], axis=1)[:, :, None]:      # PyCI's (spin, word) layout, at most 64 orbitals
        wfn.add_det(det)
    return wfn


def _positions(alpha: np.ndarray, beta: np.ndarray, query_alpha: np.ndarray, query_beta: np.ndarray) -> np.ndarray:
    """Index in (alpha, beta) of every (query_alpha, query_beta) determinant; each must be present (at most 32 orbitals)."""
    if len(alpha) and max(int(alpha.max()), int(beta.max())) >= 1 << 32:
        raise ValueError("more than 32 spatial orbitals")
    keys = (alpha.astype(np.uint64) << np.uint64(32)) | beta.astype(np.uint64)
    query = (query_alpha.astype(np.uint64) << np.uint64(32)) | query_beta.astype(np.uint64)
    order = np.argsort(keys)
    found = np.searchsorted(keys[order], query)
    found = np.minimum(found, len(keys) - 1)
    positions = order[found] if len(keys) else np.zeros(0, dtype=int)
    if len(query) and not np.array_equal(keys[positions], query):
        raise RuntimeError("a determinant is missing from the PyCI wave function")
    return positions


def state_couplings(row_states: Sequence[Any], column_states: Sequence[Any], fcidump_path: str, nelec: int,
                    max_row_determinants: int = MAX_ROW_DETERMINANTS_PER_OPERATOR) -> Tuple[sparse.csr_matrix, np.ndarray]:
    """(<r|H|c> for every row and column state, sparse rows x columns; <r|H|r> for every row state), without the core energy.

    The states are utilcsf states on determinant sets disjoint within each list (one open-shell pattern each). Row blocks of at
    most ``max_row_determinants`` determinants: each block's PyCI operator has the block's determinants as rows and those plus
    every column determinant as columns, so its memory is the block's rows, not the whole space."""
    import pyci

    if not len(row_states):
        return sparse.csr_matrix((0, len(column_states))), np.zeros(0)
    ham = pyci.hamiltonian(fcidump_path)
    if len(column_states):
        col_alpha, col_beta, col_basis = _determinant_table(column_states)
    else:      # diagonal elements only
        col_alpha = col_beta = np.zeros(0, dtype=np.uint64)
        col_basis = sparse.csc_matrix((0, 0))
    column_wfn = _wavefunction(ham, nelec, col_alpha, col_beta)
    blocks, diagonals = [], []
    start = 0
    while start < len(row_states):
        stop, n_det = start, 0
        while stop < len(row_states) and (stop == start or n_det + len(row_states[stop][0]) <= max_row_determinants):
            n_det += len(row_states[stop][0]); stop += 1
        row_alpha, row_beta, row_basis = _determinant_table(row_states[start:stop])
        n_rows = len(row_alpha)
        wfn = _wavefunction(ham, nelec, row_alpha, row_beta)
        wfn.add_dets_from_wfn(column_wfn)          # the block's own determinants are skipped; NOT in column order
        dets = wfn.to_det_array()
        if not (np.array_equal(dets[:n_rows, 0, 0], row_alpha) and np.array_equal(dets[:n_rows, 1, 0], row_beta)):
            raise RuntimeError("PyCI did not keep the block's determinants first, in order")
        combined = _positions(dets[:, 0, 0], dets[:, 1, 0], col_alpha, col_beta)
        # symmetric=False: PyCI 0.6.1 stores one triangle by default, even of a rectangular operator (its docstring says otherwise)
        op = pyci.sparse_op(ham, wfn, nrow=n_rows, symmetric=False)
        if op.symmetric:
            raise RuntimeError("PyCI returned a symmetric (one-triangle) operator")
        matrix = sparse.csr_matrix((op.data(), op.indices(), op.indptr()), shape=op.shape)
        mapped = sparse.csc_matrix((col_basis.data, combined[col_basis.indices], col_basis.indptr),
                                   shape=(len(wfn), len(column_states)))
        blocks.append((row_basis.T @ (matrix @ mapped)).tocsr())
        own = matrix[:, :n_rows] @ row_basis
        diagonals.append(np.asarray(row_basis.multiply(own).sum(axis=0)).ravel())
        start = stop
    return sparse.vstack(blocks).tocsr(), np.concatenate(diagonals)


# --------------------------------------------------------------------------
# Lowerings
# --------------------------------------------------------------------------

def secular_equation_lowerings(pool_energies: np.ndarray, pool_vectors: np.ndarray, couplings: sparse.csr_matrix,
                               pair_energies: np.ndarray) -> np.ndarray:
    """E_0 - lambda_min [[H_P, h], [h^T, eps]] (>= 0) for every row h of ``couplings`` and eps of ``pair_energies``, from
    H_P = X diag(E) X^T (``pool_energies`` ascending, ``pool_vectors`` X).

    With t = E_0 - lambda > 0 and w_m = E_m - E_0 >= 0, lambda is a root of lambda - eps = sum_m g_m^2 / (lambda - E_m), i.e. of
    f(t) = -t + E_0 - eps + sum_m g_m^2 / (w_m + t), which decreases from f(0+) to -infinity; the root is found by bisection in
    log t, which keeps full relative precision for lowerings of 1e-14 Ha and below. f(0+) <= 0 (no coupling to the degenerate
    ground space and no net pull from above) means lambda_min = E_0: no lowering, 0."""
    w = pool_energies - pool_energies[0]
    upper_bound = np.maximum(0.0, pool_energies[0] - pair_energies) + np.sqrt(np.asarray(couplings.multiply(couplings).sum(axis=1)).ravel()) + 1.0
    lowerings = np.zeros(couplings.shape[0])
    for start in range(0, couplings.shape[0], PAIRS_PER_SECULAR_BLOCK):
        stop = min(start + PAIRS_PER_SECULAR_BLOCK, couplings.shape[0])
        g2 = np.asarray(couplings[start:stop] @ pool_vectors) ** 2
        base = pool_energies[0] - pair_energies[start:stop]

        def f(t):
            return -t + base + (g2 / (w[None, :] + t[:, None])).sum(axis=1)

        lo = np.full(stop - start, np.log(SECULAR_SMALLEST_LOWERING_HA))
        hi = np.log(upper_bound[start:stop])
        has_root = f(np.exp(lo)) > 0.0
        for _ in range(SECULAR_BISECTION_STEPS):
            mid = 0.5 * (lo + hi)
            positive = f(np.exp(mid)) > 0.0
            lo = np.where(positive, mid, lo)
            hi = np.where(positive, hi, mid)
        lowerings[start:stop] = np.where(has_root, np.exp(0.5 * (lo + hi)), 0.0)
    return lowerings


def two_state_lowerings(reference_energy: Any, couplings_to_reference: np.ndarray, pair_energies: np.ndarray) -> np.ndarray:
    """E_ref - lowest root of [[E_ref, v], [v, eps]] (>= 0) per pair, cancellation-free (r3_pair_orders.two_state_lowering's
    closed form for one extra CSF). ``reference_energy``: one energy, or one per pair."""
    gap = pair_energies - reference_energy
    root = np.hypot(gap, 2.0 * couplings_to_reference)
    with np.errstate(divide="ignore", invalid="ignore"):
        above = 2.0 * couplings_to_reference ** 2 / (root + gap)
    return np.where(gap > 0, np.nan_to_num(above), (root - gap) / 2.0)


# --------------------------------------------------------------------------
# Orders
# --------------------------------------------------------------------------

def pair_transfer_couplings(pair_groups: Sequence[Any], fcidump_path: str) -> np.ndarray:
    """(ia|ia) for each pair group [[i, a]] (chemists' notation, the FCIDUMP's orbital indices): <Phi_b|H|Phi_b^ia> up to a sign.
    Moving the closed pair i -> a is the double excitation i(alpha) i(beta) -> a(alpha) a(beta) in every determinant of Phi_b,
    with the open shells and their spin coupling unchanged, so each determinant contributes <i i||a a> = (ia|ia) and determinants
    with different open-shell spins do not couple; the sign is the same for every determinant of the label. Only its square
    enters the two-state lowering."""
    from pyscf import ao2mo, tools

    data = tools.fcidump.read(fcidump_path, verbose=False)
    eri = ao2mo.restore(1, data["H2"], data["NORB"])
    if any(len(group) != 1 for group in pair_groups):
        raise NotImplementedError("pair_transfer_couplings: one pair per group")
    return np.array([eri[int(group[0][0]), int(group[0][1]), int(group[0][0]), int(group[0][1])] for group in pair_groups])


def label_bitmask(somo: Sequence[int]) -> int:
    """The open-shell label of a CSF as an integer (bit p set for each singly occupied orbital p)."""
    return int(sum(1 << int(p) for p in somo))


def uniform_random_order(pairs: Sequence[Any], seed: int, somo: Sequence[int]) -> List[Any]:
    """``pairs`` (in pair-index order) in a uniform random order drawn from default_rng([seed, label]): the same label gets the
    same permutation in every pool (screened or not) and every run."""
    ordered = sorted(pairs)
    permutation = np.random.default_rng([int(seed), label_bitmask(somo)]).permutation(len(ordered))
    return [ordered[k] for k in permutation]


def fermi_level_distances(pairs: Sequence[Any], dmo: Sequence[int], actmo_start: int, actmo_end: int,
                          somo: Sequence[int]) -> List[int]:
    """(i_F - i) + (a - a_F) per pair group [[i, a]] of a CSF with doubly occupied orbitals ``dmo`` and singly occupied ``somo``:
    i_F the highest doubly occupied and a_F the lowest empty orbital in the window.
    pairs: the pair groups of a CSF, each a list of one or more pairs [[i, a]]; """
    occupied = set(int(p) for p in dmo) | set(int(p) for p in somo) # the CSF's occupied orbitals (doubly and singly)
    i_fermi = max(int(p) for p in dmo) # highest doubly occupied orbital in the CSF 
    a_fermi = min(p for p in range(actmo_start, actmo_end + 1) if p not in occupied) # lowest empty orbital in the CSF's window
    return [(i_fermi - int(group[0][0])) + (int(group[0][1]) - a_fermi) for group in pairs]


def order_by_improvement_then_tie_break(pairs: List[Any], keys: Sequence[float], tie_break_keys: Sequence[float],
                                        tol: float = IMPROVE_TIE_HA) -> List[Any]:
    """order_by_improvement with a second key: the runs of ``keys`` tied within ``tol`` (order_by_improvement's runs) are
    ordered by ``tie_break_keys`` (ascending, its own ties within ``tol`` by pair index) instead of by pair index."""
    order = sorted(range(len(pairs)), key=lambda k: keys[k])
    groups, anchor = [], None
    for k in order:
        if anchor is None or keys[k] - anchor > tol:
            groups.append([])
            anchor = keys[k]
        groups[-1].append(k)
    return [pair for group in groups
            for pair in order_by_improvement([pairs[k] for k in group], [tie_break_keys[k] for k in group], tol)]


def order_pairs(order: str, list_list_ia: List[List[Any]], list_SOMO_DMO: Sequence[Any], keys: Optional[List[np.ndarray]] = None,
                seed: Optional[int] = None, actmo_start: Optional[int] = None, actmo_end: Optional[int] = None,
                tie_break_keys: Optional[List[np.ndarray]] = None) -> List[List[Any]]:
    """Each CSF's pair groups in the order of ``order``. ``keys``: per CSF the ascending sort key aligned with its pairs (-lowering
    for the lowering rules, the gap for diagonal_energy_gap); fermi_level_distance and uniform_random compute their own.
    ``tie_break_keys`` (same alignment): the second key of order_by_improvement_then_tie_break, for the rules that have one."""
    ordered = []
    for k, pairs in enumerate(list_list_ia):
        somo, dmo = list_SOMO_DMO[k][0], list_SOMO_DMO[k][1]
        if order == "uniform_random":
            ordered.append(uniform_random_order(pairs, seed, somo))
            continue
        if order == "fermi_level_distance":
            key = fermi_level_distances(pairs, dmo, actmo_start, actmo_end, somo) if pairs else []
        else:
            key = list(keys[k])
        if tie_break_keys is not None:
            ordered.append(order_by_improvement_then_tie_break(list(pairs), key, list(tie_break_keys[k])))
        else:
            ordered.append(order_by_improvement(list(pairs), key))
    return ordered


def state_overlaps(row_states: Sequence[Any], column_state: Any) -> np.ndarray:
    """<r|c> for every row state against one state (utilcsf format, interleaved phase on both sides)."""
    column = {int(k): c for k, c in zip(column_state[1], column_state[2])}
    return np.array([sum(c * column.get(int(k), 0.0) for k, c in zip(state[1], state[2])) for state in row_states])


def generalized_two_state_lowerings(reference_energy: float, couplings_to_reference: np.ndarray, pair_energies: np.ndarray,
                                    overlaps: np.ndarray) -> np.ndarray:
    """two_state_lowerings for pair-excited CSFs x that may overlap the (normalized) reference psi: the lowering of the
    two-state problem in span{psi, x} with x orthogonalized against psi, x' = (x - s psi) / sqrt(1 - s^2), s = <x|psi>:
    <x'|H|psi> = (v - s E) / sqrt(1 - s^2) and <x'|H|x'> = (eps - 2 s v + s^2 E) / (1 - s^2). An x inside the span of psi has
    no lowering (0). With s = 0 it is two_state_lowerings."""
    norm2 = 1.0 - overlaps ** 2
    inside = norm2 < 1e-12
    safe = np.where(inside, 1.0, norm2)
    v = (couplings_to_reference - overlaps * reference_energy) / np.sqrt(safe)
    eps = (pair_energies - 2.0 * overlaps * couplings_to_reference + overlaps ** 2 * reference_energy) / safe
    return np.where(inside, 0.0, two_state_lowerings(reference_energy, v, eps))


def three_state_lowerings(reference_energy: Any, csf_energies: np.ndarray, pair_energies: np.ndarray,
                          reference_csf_couplings: np.ndarray, reference_pair_couplings: np.ndarray,
                          own_csf_couplings: np.ndarray, csf_overlaps: np.ndarray, pair_overlaps: np.ndarray) -> np.ndarray:
    """lambda_min(R) - lambda_min(R + x) (>= 0) per pair, R = span{psi, Phi_b}, x = Phi_b^ia (eigenvalues of H on each span):
    the lowering x adds to the plane of the label's CSF and the (normalized) reference psi.

    Per pair: E_psi = <psi|H|psi> (``reference_energy``, one or one per pair), E_b = <Phi_b|H|Phi_b>, eps = <x|H|x>,
    h_b = <psi|H|Phi_b>, h_x = <psi|H|x>, V = <Phi_b|H|x>, s_b = <psi|Phi_b>, s_x = <psi|x>; <Phi_b|x> = 0 (different
    occupations). Every element must come from the same three vectors: the triple product h_b V h_x, unlike the squares of the
    two-state forms, changes the eigenvalue with its sign. psi is Gram-Schmidt orthogonalized against Phi_b (for R) and against
    Phi_b and x (for R + x); H is shifted by E_b, so the matrices hold O(1) Ha entries. A psi inside span{Phi_b} (norm^2 below
    1e-12 after orthogonalization) leaves R = span{Phi_b}, and the lowering is two_state_lowerings against Phi_b; a psi inside
    span{Phi_b, x} gives R + x = R: no lowering."""
    tolerance = 1e-12
    e_psi = reference_energy - csf_energies                     # every diagonal relative to E_b (E_b -> 0)
    gap = pair_energies - csf_energies
    h_b = reference_csf_couplings - csf_overlaps * csf_energies
    h_x = reference_pair_couplings - pair_overlaps * csf_energies
    v, s_b, s_x = own_csf_couplings, csf_overlaps, pair_overlaps
    # R = span{Phi_b, psi_b}, psi_b = (psi - s_b Phi_b) / m
    m2 = 1.0 - s_b ** 2
    r_is_one_dimensional = m2 < tolerance
    m2 = np.where(r_is_one_dimensional, 1.0, m2)
    lowest_of_r = np.where(r_is_one_dimensional, 0.0,
                           -two_state_lowerings(0.0, h_b / np.sqrt(m2), (e_psi - 2.0 * s_b * h_b) / m2))
    # R + x = span{Phi_b, x, psi_bx}, psi_bx = (psi - s_b Phi_b - s_x x) / n
    n2 = 1.0 - s_b ** 2 - s_x ** 2
    psi_in_plane = n2 < tolerance
    n = np.sqrt(np.where(psi_in_plane, 1.0, n2))
    matrices = np.zeros((len(gap), 3, 3))
    matrices[:, 0, 1] = matrices[:, 1, 0] = v
    matrices[:, 1, 1] = gap
    matrices[:, 0, 2] = matrices[:, 2, 0] = np.where(psi_in_plane, 0.0, (h_b - s_x * v) / n)
    matrices[:, 1, 2] = matrices[:, 2, 1] = np.where(psi_in_plane, 0.0, (h_x - s_b * v - s_x * gap) / n)
    matrices[:, 2, 2] = np.where(psi_in_plane, 0.0,
                                 (e_psi - 2.0 * s_b * h_b - 2.0 * s_x * h_x + s_x ** 2 * gap + 2.0 * s_b * s_x * v) / n ** 2)
    lowest_of_r_plus_x = np.where(psi_in_plane, -two_state_lowerings(0.0, v, gap),
                                  np.linalg.eigvalsh(matrices)[:, 0] if len(gap) else np.zeros(0))
    return np.maximum(0.0, lowest_of_r - lowest_of_r_plus_x)


def own_csf_couplings(list_CSF: Sequence[Any], flat_extras: Sequence[Any], owners: np.ndarray, fcidump_path: str,
                      nelec: int) -> Tuple[np.ndarray, np.ndarray]:
    """(<Phi_b|H|x>, signed, and <x|H|x>) for every pair-excited CSF x of ``flat_extras``, Phi_b = list_CSF[owners[j]]: the
    determinant Hamiltonian's elements between the same vectors the other couplings use (|<Phi_b|H|x>| = (ia|ia),
    pair_transfer_couplings, which has no sign). Computed against every pool CSF and the own column kept."""
    couplings, pair_energies = state_couplings(flat_extras, list_CSF, fcidump_path, nelec)
    return np.asarray(couplings[np.arange(len(flat_extras)), owners]).ravel(), pair_energies


def ordered_pairs(order: str, list_CSF: Sequence[Any], list_SOMO_DMO: Sequence[Any], list_list_ia: List[List[Any]],
                  list_list_extra_CSF: List[List[Any]], fcidump_path: Optional[str], nelec: Optional[int], actmo_start: int, actmo_end: int,
                  seed: Optional[int] = None, psi_ref: Any = None, verbose: bool = True) -> Tuple[List[List[Any]], Dict[str, Any]]:
    """Each CSF's pairs (``list_list_ia``, pool order, and their pair-excited CSFs ``list_list_extra_CSF``, from
    select_ia_pairs_parallel.pairs_with_pair_excited_csfs) in the order of ``order``, and a record: the per-pair key the order
    sorts by (aligned with the pool-order pairs; lowerings in Ha), wall times (s) and, for the pool rules, the H_P spectrum's
    two lowest energies (Ha, without the core energy)."""
    if order not in UCSF_PAIR_EXCITATION_ORDERS or order == SELECT_IA_PAIRS_ENERGY_LOOP_ORDER:
        raise ValueError(f"ordered_pairs orders by one of {sorted(set(UCSF_PAIR_EXCITATION_ORDERS) - {SELECT_IA_PAIRS_ENERGY_LOOP_ORDER})}, "
                         f"not {order!r} ({SELECT_IA_PAIRS_ENERGY_LOOP_ORDER} is select_ia_pairs_parallel's)")
    if order in ORDERS_NEEDING_SEED and seed is None:
        raise ValueError(f"--ucsf_pair_excitation_order {order} needs --ucsf_pair_excitation_order_seed")
    record: Dict[str, Any] = {"order": order, "seed": seed, "timings_s": {}}
    timings = record["timings_s"]
    counts = [len(extras) for groups in list_list_extra_CSF for extras in groups]
    if any(n != 1 for n in counts):
        raise NotImplementedError(f"pairs with {sorted(set(counts) - {1})} pair-excited CSFs: every rule here assumes one per pair")
    flat_extras = [extras[0] for groups in list_list_extra_CSF for extras in groups]
    offsets = np.cumsum([0] + [len(groups) for groups in list_list_ia])
    keys_flat = tie_break_keys_flat = None
    tic = time.time()
    if order in ORDERS_NEEDING_POOL_HAMILTONIAN:
        pool_hamiltonian, pool_diagonal = state_couplings(list_CSF, list_CSF, fcidump_path, nelec)
        pool_hamiltonian = (0.5 * (pool_hamiltonian + pool_hamiltonian.T)).tocsr()
        timings["pool_hamiltonian"] = time.time() - tic
        tic = time.time()
        couplings, pair_energies = state_couplings(flat_extras, list_CSF, fcidump_path, nelec)
        timings["pair_couplings"] = time.time() - tic
        tic = time.time()
        if order == "global_energy_lowering_from_secular_equation":
            energies, vectors = np.linalg.eigh(pool_hamiltonian.toarray())
            timings["pool_eigendecomposition"] = time.time() - tic
            tic = time.time()
            keys_flat = -secular_equation_lowerings(energies, vectors, couplings, pair_energies)
            timings["secular_roots"] = time.time() - tic
            record["pool_lowest_energies_Ha"] = [float(e) for e in energies[:2]]
        else:
            e0, ground_state = lowest_eigenpair(pool_hamiltonian)
            timings["pool_ground_state"] = time.time() - tic
            tic = time.time()
            keys_flat = -two_state_lowerings(e0, couplings @ ground_state, pair_energies)
            timings["two_state_lowerings"] = time.time() - tic
            record["pool_lowest_energies_Ha"] = [float(e0)]
        record["pool_size"] = len(list_CSF)
    elif order == "diagonal_energy_gap":
        _, pair_energies = state_couplings(flat_extras, [], fcidump_path, nelec)
        _, csf_energies = state_couplings(list(list_CSF), [], fcidump_path, nelec)
        keys_flat = pair_energies - np.repeat(csf_energies, np.diff(offsets))
        timings["diagonal_energies"] = time.time() - tic
    elif order == "two_state_lowering_vs_own_csf":
        _, pair_energies = state_couplings(flat_extras, [], fcidump_path, nelec)
        _, csf_energies = state_couplings(list(list_CSF), [], fcidump_path, nelec)
        couplings = pair_transfer_couplings([group for groups in list_list_ia for group in groups], fcidump_path)
        keys_flat = -two_state_lowerings(np.repeat(csf_energies, np.diff(offsets)), couplings, pair_energies)
        timings["two_state_lowerings_vs_own_csf"] = time.time() - tic
    elif order == "two_state_lowering_vs_angle_reference":
        if psi_ref is None:
            raise ValueError("two_state_lowering_vs_angle_reference orders the round-1 states against psi_ref: pass it")
        norm = float(np.sqrt(np.sum(np.asarray(psi_ref[2]) ** 2)))
        psi = [psi_ref[0], psi_ref[1], np.asarray(psi_ref[2]) / norm]
        reference_block, _ = state_couplings([psi], [psi], fcidump_path, nelec)
        couplings, pair_energies = state_couplings(flat_extras, [psi], fcidump_path, nelec)
        keys_flat = -generalized_two_state_lowerings(float(reference_block[0, 0]), couplings.toarray().ravel(), pair_energies,
                                                     state_overlaps(flat_extras, psi))
        timings["two_state_lowerings_vs_psi_ref"] = time.time() - tic
    elif order == "three_state_lowering_vs_own_csf_and_angle_reference":
        if psi_ref is None:
            raise ValueError("three_state_lowering_vs_own_csf_and_angle_reference orders the round-1 states against psi_ref: pass it")
        norm = float(np.sqrt(np.sum(np.asarray(psi_ref[2]) ** 2)))
        psi = [psi_ref[0], psi_ref[1], np.asarray(psi_ref[2]) / norm]
        owners = np.repeat(np.arange(len(list_list_ia)), np.diff(offsets))
        reference_block, _ = state_couplings([psi], [psi], fcidump_path, nelec)
        csf_to_reference, csf_energies = state_couplings(list(list_CSF), [psi], fcidump_path, nelec)
        pair_to_reference, _ = state_couplings(flat_extras, [psi], fcidump_path, nelec)
        own, pair_energies = own_csf_couplings(list_CSF, flat_extras, owners, fcidump_path, nelec)
        keys_flat = -three_state_lowerings(
            float(reference_block[0, 0]), csf_energies[owners], pair_energies, csf_to_reference.toarray().ravel()[owners],
            pair_to_reference.toarray().ravel(), own, state_overlaps(list_CSF, psi)[owners], state_overlaps(flat_extras, psi))
        # ties (every pair of a label psi does not reach: lambda_min = E_psi) by the two-state lowering against Phi_b
        tie_break_keys_flat = -two_state_lowerings(csf_energies[owners], own, pair_energies)
        # the psi_0 rebuild reuses the signed own couplings (they do not depend on the reference); keyed by pair, since
        # the selection keeps the pairs in this order, not the pool's
        record["own_csf_couplings_by_pair"] = [
            {(int(group[0][0]), int(group[0][1])): float(own[offsets[k] + j]) for j, group in enumerate(groups)}
            for k, groups in enumerate(list_list_ia)]
        timings["three_state_lowerings_vs_own_csf_and_psi_ref"] = time.time() - tic
    if keys_flat is not None:
        keys = [keys_flat[offsets[k]:offsets[k + 1]] for k in range(len(list_list_ia))]
        record["pair_keys"] = keys
    else:
        keys = None
    tie_break_keys = None
    if tie_break_keys_flat is not None:
        tie_break_keys = [tie_break_keys_flat[offsets[k]:offsets[k + 1]] for k in range(len(list_list_ia))]
        record["pair_tie_break_keys"] = tie_break_keys
    tic = time.time()
    ordered = order_pairs(order, list_list_ia, list_SOMO_DMO, keys=keys, seed=seed, actmo_start=actmo_start, actmo_end=actmo_end,
                          tie_break_keys=tie_break_keys)
    timings["ordering"] = time.time() - tic
    if verbose:
        print(f"  Pair order {order}: {sum(len(g) for g in ordered)} pairs over {len(ordered)} CSFs; "
              + ", ".join(f"{name} {seconds:.1f} s" for name, seconds in timings.items()), flush=True)
    return ordered, record
