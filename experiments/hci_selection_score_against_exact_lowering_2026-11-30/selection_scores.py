"""HCI, EN-PT2 (CIPSI) and EN-PT3 selection scores against exact energy lowerings, on a (10e,10o) FCI space.

A determinant is an index into the FCI list; vectors use PyCI's phase convention; H is bare (no core energy).
"""
from __future__ import annotations

import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Optional

import numpy as np
import pyci
from scipy import sparse
from scipy.sparse.linalg import eigsh

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from utils_sample_reallocation_optimized import DIV_GUARD, SPIN_PENALTY_HA, spin_squared_matrix  # noqa: E402

N_ALPHA = N_BETA = 5
SINGLET_S2_TOLERANCE = 1e-6       # <S^2> above this is not a singlet
EIGSH_TOLERANCE = 1e-10           # relative eigenvalue accuracy of every sparse solve
DENSE_SOLVE_MAX_DETS = 200        # smaller sets are solved by dense eigh
START_RNG_SEED = 0                # random part of every sparse solve's start, as SQuAD's singlet solve
SMALLEST_LOWERING_HA = 1e-18      # exact lowerings below this are reported as 0
BISECTION_STEPS = 80
CHUNK_ENTRIES = 20_000_000        # candidates x kept roots per bisection block (160 MB of float64)


@dataclass
class FciSpace:
    """Every (5 alpha, 5 beta) determinant of one FCIDUMP, with bare H, S^2 and spatial configurations."""
    fcidump: str
    ecore: float
    alpha: np.ndarray
    beta: np.ndarray
    hamiltonian: sparse.csr_matrix
    spin_squared: sparse.csr_matrix
    diagonal: np.ndarray
    configuration: np.ndarray                 # configuration id (closed shells, open shells) per determinant
    configuration_members: list[np.ndarray]   # FCI indices of each configuration
    index_of: dict[tuple[int, int], int]
    fci_energy: float = float("nan")          # lowest singlet, with ecore


@dataclass
class State:
    """A determinant set (FCI indices, in order) with its ground state; ``selected`` counts the step's picks before completion."""
    label: str
    indices: np.ndarray
    vector: np.ndarray
    energy: float
    spin: float = 0.0
    selected: int = 0


@dataclass
class CandidateScores:
    """Scores, from one state psi_0, of every determinant outside the set with a nonzero H_ai c_i."""
    indices: np.ndarray
    coupling: np.ndarray        # r_a = sum_i H_ai c_i (Ha)
    hci_score: np.ndarray       # max_i |H_ai c_i| (Ha): PyCI add_hci's criterion
    denominator: np.ndarray     # H_aa - E_0 (Ha)
    en_pt2: np.ndarray          # r_a^2 / (H_aa - E_0): EN-PT2 lowering, CIPSI's criterion (Ha); 0 for intruders
    hci_pt2: np.ndarray         # hci_score^2 / (H_aa - E_0): EN-PT2 of the largest single parent (Ha)


@dataclass
class EigenBasis:
    """Eigenpairs of H on a set, with the roots below psi_0 removed; roots shifted so that psi_0's is 0."""
    shifted_roots: np.ndarray
    vectors: np.ndarray
    reference_root: float       # psi_0's root, bare (Ha)
    removed_roots: int
    overlap_with_reference: float


@dataclass
class Trajectory:
    """Growth from a seed; per step the predicted lowering of the added determinants and the actual one."""
    name: str
    states: list[State] = field(default_factory=list)
    predicted_en_pt2: list[float] = field(default_factory=list)    # sum over the added determinants (Ha)
    predicted_hci_pt2: list[float] = field(default_factory=list)
    raw_hci_score: list[float] = field(default_factory=list)       # sum of max_i |H_ai c_i| over the added (Ha)
    total_en_pt2: list[float] = field(default_factory=list)        # over every candidate: PT2 error estimate (Ha)


def build_fci_space(fcidump: str) -> FciSpace:
    """FCI determinants, bare H (PyCI, full storage), S^2, configurations and the FCI singlet energy."""
    ham = pyci.hamiltonian(fcidump)
    wfn = pyci.fullci_wfn(ham.nbasis, N_ALPHA, N_BETA)
    wfn.add_all_dets()
    dets = wfn.to_det_array()[:, :, 0]
    op = pyci.sparse_op(ham, wfn, symmetric=False)
    n = len(wfn)
    hamiltonian = sparse.csr_matrix((op.data(), op.indices(), op.indptr()), shape=(n, n))
    del op
    alpha, beta = dets[:, 0].copy(), dets[:, 1].copy()
    keys = ((alpha & beta).astype(np.int64) << ham.nbasis) | (alpha ^ beta).astype(np.int64)
    _, configuration = np.unique(keys, return_inverse=True)
    order = np.argsort(configuration, kind="stable")
    members = np.split(order, np.flatnonzero(np.diff(configuration[order])) + 1)
    space = FciSpace(fcidump=fcidump, ecore=float(ham.ecore), alpha=alpha, beta=beta, hamiltonian=hamiltonian,
                     spin_squared=spin_squared_matrix(alpha, beta, ham.nbasis), diagonal=hamiltonian.diagonal(),
                     configuration=configuration, configuration_members=members,
                     index_of={(int(a), int(b)): i for i, (a, b) in enumerate(zip(alpha, beta))})
    space.fci_energy = solve_lowest(space, np.arange(n), singlet=True)[0]
    return space


def fci_indices(space: FciSpace, alpha: np.ndarray, beta: np.ndarray) -> np.ndarray:
    """FCI indices of (alpha, beta) string pairs."""
    return np.array([space.index_of[(int(a), int(b))] for a, b in zip(alpha, beta)], dtype=np.int64)


def solve_lowest(space: FciSpace, indices: np.ndarray, start: Optional[np.ndarray] = None,
                 singlet: bool = True) -> tuple[float, np.ndarray, float]:
    """(energy with ecore, vector, <S^2>): lowest root of H + lambda S^2 (singlet) or of H (any spin) on the set."""
    h = space.hamiltonian[indices][:, indices]
    s2 = space.spin_squared[indices][:, indices]
    matrix = h + SPIN_PENALTY_HA * s2 if singlet else h
    n = len(indices)
    if n < DENSE_SOLVE_MAX_DETS:
        vector = np.linalg.eigh(matrix.toarray())[1][:, 0]
    else:
        noise = np.random.default_rng(START_RNG_SEED).standard_normal(n)
        noise /= np.linalg.norm(noise)
        v0 = noise if start is None else start / np.linalg.norm(start) + noise
        vector = eigsh(matrix, k=1, which="SA", v0=v0, tol=EIGSH_TOLERANCE)[1][:, 0]
    spin = float(vector @ (s2 @ vector))
    if singlet and spin > SINGLET_S2_TOLERANCE:
        raise ValueError(f"singlet-targeted solve returned <S^2> = {spin:.2e}: the set is not closed under S^2")
    return float(vector @ (h @ vector)) + space.ecore, np.ascontiguousarray(vector), spin


def complete_configurations(space: FciSpace, chosen: np.ndarray, present: np.ndarray) -> np.ndarray:
    """Every determinant of the chosen determinants' configurations that is not in ``present``."""
    members = np.concatenate([space.configuration_members[c] for c in np.unique(space.configuration[chosen])])
    return np.setdiff1d(members, present)


def score_candidates(space: FciSpace, state: State) -> CandidateScores:
    """r_a, max_i |H_ai c_i| and EN-PT2 for every determinant a outside the set with some H_ai c_i != 0."""
    rows = space.hamiltonian[state.indices]
    coupling_all = rows.T @ state.vector
    hci_all = abs(rows.multiply(state.vector[:, None])).tocsc().max(axis=0).toarray().ravel()
    outside = hci_all > 0
    outside[state.indices] = False
    indices = np.flatnonzero(outside)
    coupling, hci_score = coupling_all[indices], hci_all[indices]
    denominator = space.diagonal[indices] - (state.energy - space.ecore)
    trusted = denominator > DIV_GUARD                     # intruders (H_aa <= E_0) score 0, as SQuAD's exact-PT scorer
    safe = np.where(trusted, denominator, 1.0)
    return CandidateScores(indices=indices, coupling=coupling, hci_score=hci_score, denominator=denominator,
                           en_pt2=np.where(trusted, coupling ** 2 / safe, 0.0),
                           hci_pt2=np.where(trusted, hci_score ** 2 / safe, 0.0))


def third_order(space: FciSpace, scores: CandidateScores) -> np.ndarray:
    """Per-candidate EN-PT3 energy t_a sum_{b != a} H_ab t_b, t = r / (E_0 - H_aa); their sum is E3 (Ha)."""
    trusted = scores.en_pt2 > 0
    amplitudes = np.where(trusted, -scores.coupling / np.where(trusted, scores.denominator, 1.0), 0.0)
    h = space.hamiltonian[scores.indices][:, scores.indices]
    return amplitudes * (h @ amplitudes - space.diagonal[scores.indices] * amplitudes)


def eigenbasis_above_reference(space: FciSpace, state: State) -> EigenBasis:
    """Dense eigenpairs of H on the set; roots below psi_0's (e.g. high-spin roots) are removed."""
    roots, vectors = np.linalg.eigh(space.hamiltonian[state.indices][:, state.indices].toarray())
    overlaps = np.abs(vectors.T @ state.vector)
    reference = int(np.argmax(overlaps))
    return EigenBasis(shifted_roots=roots[reference:] - roots[reference], vectors=vectors[:, reference:],
                      reference_root=float(roots[reference]), removed_roots=reference,
                      overlap_with_reference=float(overlaps[reference]))


def _bisect_lowering(evaluate: Callable[[np.ndarray], np.ndarray], bound: np.ndarray) -> np.ndarray:
    """|delta| of the root delta < 0 of an increasing function, bisected in log|delta| up to ``bound``; 0 below the floor."""
    smallest = np.full(len(bound), SMALLEST_LOWERING_HA)
    no_lowering = evaluate(-smallest) <= 0
    low, high = np.log(smallest), np.log(np.maximum(bound, 2 * SMALLEST_LOWERING_HA))
    for _ in range(BISECTION_STEPS):
        middle = 0.5 * (low + high)
        above_root = evaluate(-np.exp(middle)) > 0        # delta above the root: the root is further from 0
        low, high = np.where(above_root, middle, low), np.where(above_root, high, middle)
    return np.where(no_lowering, 0.0, np.exp(0.5 * (low + high)))


def bordered_couplings(space: FciSpace, state: State, basis: EigenBasis, candidates: np.ndarray) -> np.ndarray:
    """B = U^T H_{set, candidates}: each candidate's couplings to the kept eigenvectors (candidates x roots)."""
    columns = space.hamiltonian[state.indices][:, candidates].tocsc()
    return np.asarray(columns.T @ basis.vectors)


def exact_single_lowerings(space: FciSpace, state: State, basis: EigenBasis, candidates: np.ndarray) -> np.ndarray:
    """E_0 minus the lowest root continuing psi_0 after adding one candidate and rediagonalizing (Ha, >= 0)."""
    mu = basis.shifted_roots
    shifted_diagonal = space.diagonal[candidates] - basis.reference_root
    lowering = np.empty(len(candidates))
    chunk = max(1, CHUNK_ENTRIES // len(mu))
    for first in range(0, len(candidates), chunk):
        part = slice(first, first + chunk)
        squared = bordered_couplings(space, state, basis, candidates[part]) ** 2
        g = shifted_diagonal[part]

        def secular(delta: np.ndarray) -> np.ndarray:
            return delta - g + (squared / (mu[None, :] - delta[:, None])).sum(axis=1)

        bound = np.maximum(0.0, -g) + np.sqrt(squared.sum(axis=1)) + 1e-12
        lowering[part] = _bisect_lowering(secular, bound)
    return lowering


def exact_pair_lowerings(basis: EigenBasis, couplings: np.ndarray, first: np.ndarray, second: np.ndarray,
                         g_i: np.ndarray, g_j: np.ndarray, h_ij: np.ndarray) -> np.ndarray:
    """Lowering after adding rows first[p], second[p] of ``couplings`` together: delta = lambda_min(G - B^T (mu - delta)^-1 B)."""
    mu = basis.shifted_roots
    lowering = np.empty(len(g_i))
    chunk = max(1, CHUNK_ENTRIES // len(mu))
    for start in range(0, len(g_i), chunk):
        part = slice(start, start + chunk)
        bi, bj = couplings[first[part]], couplings[second[part]]
        gi, gj, hij = g_i[part], g_j[part], h_ij[part]

        def secular(delta: np.ndarray) -> np.ndarray:
            weights = 1.0 / (mu[None, :] - delta[:, None])
            a = gi - (bi * bi * weights).sum(axis=1)
            d = gj - (bj * bj * weights).sum(axis=1)
            b = hij - (bi * bj * weights).sum(axis=1)
            return delta - (0.5 * (a + d) - np.sqrt(0.25 * (a - d) ** 2 + b ** 2))

        smallest_g = 0.5 * (gi + gj) - np.sqrt(0.25 * (gi - gj) ** 2 + hij ** 2)
        bound = np.maximum(0.0, -smallest_g) + np.sqrt((bi ** 2).sum(axis=1) + (bj ** 2).sum(axis=1)) + 1e-12
        lowering[part] = _bisect_lowering(secular, bound)
    return lowering


def coefficient_after_adding(basis: EigenBasis, couplings: np.ndarray, lowering: np.ndarray) -> np.ndarray:
    """|c_a| of the added determinant in the rediagonalized state (from the bordered eigenvector)."""
    weights = couplings / (basis.shifted_roots[None, :] + lowering[:, None])
    return 1.0 / np.sqrt(1.0 + (weights ** 2).sum(axis=1))


def top_n(space: FciSpace, state: State, order: np.ndarray, count: int, complete: bool) -> np.ndarray:
    """The first ``count`` determinants of ``order`` (FCI indices, best first); completed: whole configurations until >= count."""
    if not complete:
        return order[:count]
    configurations = space.configuration[order]
    _, first_seen = np.unique(configurations, return_index=True)
    ranked = configurations[np.sort(first_seen)]
    new_members = [np.setdiff1d(space.configuration_members[c], state.indices) for c in ranked]
    reached = np.searchsorted(np.cumsum([len(m) for m in new_members]), count)
    return np.concatenate(new_members[:reached + 1])


def grow(space: FciSpace, name: str, seed: np.ndarray, choose: Callable[[int, CandidateScores], np.ndarray],
         complete: bool, max_steps: int = 200) -> Trajectory:
    """Selected-CI growth: pick from the state's candidates, complete configurations if asked, rediagonalize, repeat."""
    indices = np.union1d(seed, complete_configurations(space, seed, seed)) if complete else np.asarray(seed)
    energy, vector, spin = solve_lowest(space, indices, singlet=complete)
    trajectory = Trajectory(name=name, states=[State(name, indices, vector, energy, spin)])
    for step in range(max_steps):
        state = trajectory.states[-1]
        scores = score_candidates(space, state)
        chosen = choose(step, scores)
        if len(chosen) == 0:
            break
        added = np.union1d(chosen, complete_configurations(space, chosen, state.indices)) if complete else chosen
        record_prediction(trajectory, scores, added)
        indices = np.concatenate([state.indices, added])
        start = np.concatenate([state.vector, np.zeros(len(added))])
        energy, vector, spin = solve_lowest(space, indices, start=start, singlet=complete)
        trajectory.states.append(State(name, indices, vector, energy, spin, selected=len(chosen)))
    return trajectory


def record_prediction(trajectory: Trajectory, scores: CandidateScores, added: np.ndarray) -> None:
    """Append the step's predicted lowering of ``added`` (determinants outside the candidates count 0)."""
    picked = np.isin(scores.indices, added)
    trajectory.predicted_en_pt2.append(float(scores.en_pt2[picked].sum()))
    trajectory.predicted_hci_pt2.append(float(scores.hci_pt2[picked].sum()))
    trajectory.raw_hci_score.append(float(scores.hci_score[picked].sum()))
    trajectory.total_en_pt2.append(float(scores.en_pt2.sum()))


def hci_chooser(eps: float) -> Callable[[int, CandidateScores], np.ndarray]:
    """PyCI add_hci: every candidate with max_i |H_ai c_i| > eps."""
    return lambda step, scores: scores.indices[scores.hci_score > eps]


def cipsi_chooser(counts: list[int]) -> Callable[[int, CandidateScores], np.ndarray]:
    """CIPSI: the counts[step] candidates of largest EN-PT2; stops after the last count."""
    def choose(step: int, scores: CandidateScores) -> np.ndarray:
        if step >= len(counts):
            return np.array([], dtype=np.int64)
        return scores.indices[np.argsort(-scores.en_pt2, kind="stable")[:counts[step]]]
    return choose
