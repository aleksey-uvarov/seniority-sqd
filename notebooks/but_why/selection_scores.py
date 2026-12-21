"""HCI, EN-PT2 (CIPSI) and EN-PT3 selection scores against exact energy lowerings, on a (10e,10o) FCI space.

A determinant is an index into the FCI list; vectors use PyCI's phase convention; H is bare (no core energy).
Part 1 is the numerics. Part 2 runs the study (growth, reference states, exact lowerings). Part 3 reads its results as
DataFrames. Part 4 draws the figures. Results of the three systems live in CACHE/selection_scores/<system>/.
"""
from __future__ import annotations

import json
import shutil
import sys
import time
from contextlib import contextmanager
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path
from typing import Callable, Iterator, Optional

import matplotlib
import matplotlib.axis
import matplotlib.ticker
import numpy as np
import pandas as pd
import pyci
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib.font_manager import FontProperties
from scipy import sparse
from scipy.sparse.linalg import eigsh
from scipy.stats import spearmanr

from but_why import systems
from but_why.systems import REPO, System
from sqdlab.figures_shared import CAPTION_REFERENCE_NAME_SHARE, DIMENSION
from sqdlab.plots import CHEMICAL_ACCURACY

sys.path.insert(0, str(REPO / 'experiments'))
from fe2s2_hci_seed_comparison import af_seed_bits, fci_reference, grow_pyci_hci, grow_pyci_hci_singlet   # noqa: E402
from utils_sample_reallocation_optimized import DIV_GUARD, SPIN_PENALTY_HA, spin_squared_matrix           # noqa: E402

N_ALPHA = N_BETA = 5
SINGLET_S2_TOLERANCE = 1e-6       # <S^2> above this is not a singlet
EIGSH_TOLERANCE = 1e-10           # relative eigenvalue accuracy of every sparse solve
DENSE_SOLVE_MAX_DETS = 200        # smaller sets are solved by dense eigh
START_RNG_SEED = 0                # random part of every sparse solve's start, as SQuAD's singlet solve
SMALLEST_LOWERING_HA = 1e-18      # exact lowerings below this are reported as 0
BISECTION_STEPS = 80
CHUNK_ENTRIES = 20_000_000        # candidates x kept roots per bisection block (160 MB of float64)


# ── part 1: numerics ─────────────────────────────────────────────────────────────────────────────────────────────────────────────


@dataclass
class FciSpace:
    """Every (nelec) determinant of one FCIDUMP, with bare H, S^2 and spatial configurations."""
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
    fci_energy: float = float('nan')          # lowest singlet, with ecore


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


def build_fci_space(fcidump: str, nelec: tuple[int, int] = (N_ALPHA, N_BETA)) -> FciSpace:
    """FCI determinants, bare H (PyCI, full storage), S^2, configurations and the FCI singlet energy."""
    ham = pyci.hamiltonian(fcidump)
    wfn = pyci.fullci_wfn(ham.nbasis, *nelec)
    wfn.add_all_dets()
    dets = wfn.to_det_array()[:, :, 0]
    op = pyci.sparse_op(ham, wfn, symmetric=False)
    n = len(wfn)
    hamiltonian = sparse.csr_matrix((op.data(), op.indices(), op.indptr()), shape=(n, n))
    del op
    alpha, beta = dets[:, 0].copy(), dets[:, 1].copy()
    keys = ((alpha & beta).astype(np.int64) << ham.nbasis) | (alpha ^ beta).astype(np.int64)
    _, configuration = np.unique(keys, return_inverse=True)
    order = np.argsort(configuration, kind='stable')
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
        vector = eigsh(matrix, k=1, which='SA', v0=v0, tol=EIGSH_TOLERANCE)[1][:, 0]
    spin = float(vector @ (s2 @ vector))
    if singlet and spin > SINGLET_S2_TOLERANCE:
        raise ValueError(f'singlet-targeted solve returned <S^2> = {spin:.2e}: the set is not closed under S^2')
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


def summed_coupling_chooser(eps: float) -> Callable[[int, CandidateScores], np.ndarray]:
    """HCI's threshold on the summed coupling: every candidate with |sum_i H_ai c_i| > eps."""
    return lambda step, scores: scores.indices[np.abs(scores.coupling) > eps]


def cipsi_chooser(counts: list[int]) -> Callable[[int, CandidateScores], np.ndarray]:
    """CIPSI: the counts[step] candidates of largest EN-PT2; stops after the last count."""
    def choose(step: int, scores: CandidateScores) -> np.ndarray:
        if step >= len(counts):
            return np.array([], dtype=np.int64)
        return scores.indices[np.argsort(-scores.en_pt2, kind='stable')[:counts[step]]]
    return choose


# ── part 2: the study ────────────────────────────────────────────────────────────────────────────────────────────────────────────

RECORDED_STUDY = REPO / 'experiments/hci_selection_score_against_exact_lowering_2026-11-30'
HCI_THRESHOLDS_HARTREE = {'n2_1.10': {'hf': 5e-5}, 'n2_2.50': {'hf': 1.5e-4}, 'fe2s2': {'hf': 1e-4, 'af': 7e-5}}   # converged plain HCI nearest SQuAD's final size
HCI_REFERENCE_SEED = {'n2_1.10': 'hf', 'n2_2.50': 'hf', 'fe2s2': 'af'}      # singlet-HCI iterates used as reference states
SQUAD_REFERENCE_ROUNDS = (1, 2, 3)
STEP_FRACTIONS = (1 / 16, 1 / 8, 1 / 4, 1 / 2, 1, 2)    # selection-curve counts, as fractions of the reference's own step
ORDERS = ('hci_score', 'en_pt2', 'exact_single')
TOP_FOR_PAIRS = 300
TOP_FOR_ENABLING = 50
BRUTE_FORCE_MAX_DETS = 4000                              # spot checks of exact lowerings by dense rediagonalization
ENERGY_CHECK_HA = 1e-8
EXPENSIVE_SECONDS = 1200                                 # a reference recorded above this is not recomputed unless allowed
RECORDED_SECONDS = {                                     # wall time of each reference's analysis in the recorded logs
    ('n2_1.10', 'squad_round_1'): 1, ('n2_1.10', 'squad_round_2'): 22, ('n2_1.10', 'squad_round_3'): 104,
    ('n2_1.10', 'hci_hf_iteration_1'): 5, ('n2_1.10', 'hci_hf_iteration_2'): 109, ('n2_1.10', 'hci_hf_iteration_3'): 197,
    ('n2_2.50', 'squad_round_1'): 2, ('n2_2.50', 'squad_round_2'): 33, ('n2_2.50', 'squad_round_3'): 150,
    ('n2_2.50', 'hci_hf_iteration_1'): 6, ('n2_2.50', 'hci_hf_iteration_2'): 90, ('n2_2.50', 'hci_hf_iteration_3'): 249,
    ('fe2s2', 'squad_round_1'): 5, ('fe2s2', 'squad_round_2'): 88, ('fe2s2', 'squad_round_3'): 484,
    ('fe2s2', 'hci_af_iteration_1'): 557, ('fe2s2', 'hci_af_iteration_2'): 2654, ('fe2s2', 'hci_af_iteration_3'): 9760}


def log(message: str) -> None:
    """Progress line with the time of day."""
    print(f"[{time.strftime('%H:%M:%S')}] {message}", flush=True)


def recorded_folder(system: System) -> str:
    """Folder of the system's results under CACHE/selection_scores ('n2_1_10', 'n2_2_50', 'fe2s2')."""
    return system.name.replace('.', '_')


def result_name(system: System, stem: str) -> str:
    """Cache name (no suffix) of one result file of ``system``."""
    return f'selection_scores/{recorded_folder(system)}/{stem}'


def install_recorded_results(source: Path = RECORDED_STUDY / 'results') -> list[Path]:
    """Copy the recorded results into CACHE/selection_scores (never overwriting a file there); the copies made."""
    copied = []
    for path in sorted(source.glob('*/*')):
        target = systems.CACHE / 'selection_scores' / path.parent.name / path.name
        if not target.exists():
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(path, target)
            copied.append(target)
    return copied


def squad_state_file(system: System) -> Path:
    """The headline replicate 1's round_psi0 file of SQuAD (before rotation, FCIDUMP orbitals)."""
    path = systems.squad_headline_runs(system).round_psi0_file.iloc[0]
    if path is None:
        raise FileNotFoundError(f'{system.name}: the round_psi0 file of the headline replicate 1 is missing')
    return Path(path)


def seed_indices(space: FciSpace, seed: str) -> np.ndarray:
    """HF: orbitals 0-4 doubly occupied; AF: the two Neel determinants of fe2s2_hci_seed_comparison."""
    if seed == 'hf':
        return fci_indices(space, np.array([31]), np.array([31]))
    alpha_up, beta_dn, alpha_dn, beta_up = af_seed_bits()
    return fci_indices(space, np.array([alpha_up, alpha_dn]), np.array([beta_dn, beta_up]))


def squad_trajectory(space: FciSpace, squad: np.lib.npyio.NpzFile) -> Trajectory:
    """SQuAD's rounds as a trajectory (stored psi_0 per round, singlet), with predicted lowerings of each round's additions."""
    bag = fci_indices(space, squad['alpha_strings'], squad['beta_strings'])
    trajectory = Trajectory(name='SQuAD')
    for round_number, size, energy in zip(squad['round'], squad['bag_size'], squad['energy']):
        vector = squad[f'coefficients_round{round_number}']
        indices = bag[:size]
        recomputed = vector @ (space.hamiltonian[indices][:, indices] @ vector) / (vector @ vector) + space.ecore
        assert abs(recomputed - energy) < ENERGY_CHECK_HA, f'SQuAD round {round_number}: {recomputed} vs stored {energy}'
        previous = len(trajectory.states[-1].indices) if trajectory.states else 0
        trajectory.states.append(State(f'SQuAD round {round_number}', indices, vector / np.linalg.norm(vector), float(energy),
                                       selected=size - previous))
    for state, following in zip(trajectory.states[:-1], trajectory.states[1:]):
        record_prediction(trajectory, score_candidates(space, state), following.indices[len(state.indices):])
    return trajectory


def pyci_any_spin_hci(space: FciSpace, fcidump: str, eps: float, seed: str) -> Trajectory:
    """The report's plain HCI (grow_pyci_hci's calls, PyCI's solver), states captured; not re-solved, because degenerate roots make selection solver-dependent."""
    ham = pyci.hamiltonian(fcidump)
    wfn = pyci.fullci_wfn(ham.nbasis, N_ALPHA, N_BETA)
    if seed == 'hf':
        wfn.add_hartreefock_det()
    else:
        alpha_up, beta_dn, alpha_dn, beta_up = af_seed_bits()
        wfn.add_det([alpha_up, beta_dn])
        wfn.add_det([alpha_dn, beta_up])
    op = pyci.sparse_op(ham, wfn)
    trajectory = Trajectory(name=f'HCI {seed} any_spin')
    selected = len(wfn)
    while True:
        e_vals, e_vecs = op.solve(n=1, tol=1.0e-9)                       # grow_pyci_hci's tolerance
        dets = wfn.to_det_array()[:, :, 0]
        indices = fci_indices(space, dets[:, 0], dets[:, 1])
        vector = np.ascontiguousarray(e_vecs[0])
        spin = float(vector @ (space.spin_squared[indices][:, indices] @ vector))
        trajectory.states.append(State(trajectory.name, indices, vector, float(e_vals[0]), spin, selected=selected))
        selected = pyci.add_hci(ham, wfn, e_vecs[0], eps=eps)
        if selected == 0:
            return trajectory
        grown = wfn.to_det_array()[:, :, 0]
        added = np.setdiff1d(fci_indices(space, grown[:, 0], grown[:, 1]), indices)
        record_prediction(trajectory, score_candidates(space, trajectory.states[-1]), added)
        op.update(ham, wfn)


def check_against_pyci(trajectory: Trajectory, reference_sizes: np.ndarray, reference_energies: np.ndarray) -> None:
    """My growth must reproduce PyCI's (sizes exactly, energies to 1e-8 Ha); PyCI's plain HCI repeats its last row."""
    if len(reference_sizes) > 1 and reference_sizes[-1] == reference_sizes[-2]:
        reference_sizes, reference_energies = reference_sizes[:-1], reference_energies[:-1]
    sizes = np.array([len(s.indices) for s in trajectory.states])
    energies = np.array([s.energy for s in trajectory.states])
    assert np.array_equal(sizes, reference_sizes), f'{trajectory.name}: sizes {sizes} vs PyCI {reference_sizes}'
    gap = np.max(np.abs(energies - reference_energies))
    assert gap < ENERGY_CHECK_HA, f'{trajectory.name}: energies differ from PyCI by {gap:.2e} Ha'
    log(f'check: {trajectory.name} reproduces PyCI ({len(sizes)} states, max energy gap {gap:.1e} Ha)')


def trajectory_arrays(trajectory: Trajectory, key: str) -> dict[str, np.ndarray]:
    """Arrays of one trajectory for np.savez, keys prefixed by ``key``."""
    return {f'{key}__sizes': np.array([len(s.indices) for s in trajectory.states]),
            f'{key}__energies': np.array([s.energy for s in trajectory.states]),
            f'{key}__spins': np.array([s.spin for s in trajectory.states]),
            f'{key}__selected': np.array([s.selected for s in trajectory.states]),
            f'{key}__predicted_en_pt2': np.array(trajectory.predicted_en_pt2),
            f'{key}__predicted_hci_pt2': np.array(trajectory.predicted_hci_pt2),
            f'{key}__raw_hci_score': np.array(trajectory.raw_hci_score),
            f'{key}__total_en_pt2': np.array(trajectory.total_en_pt2)}


def brute_force_check(space: FciSpace, state: State, basis_root: float, candidates: np.ndarray, single: np.ndarray,
                      pairs: list[tuple[int, int, float]]) -> None:
    """Exact lowerings against dense rediagonalization of the set plus the candidate(s)."""
    def lowest(extra: list[int]) -> float:
        indices = np.concatenate([state.indices, extra])
        return np.linalg.eigvalsh(space.hamiltonian[indices][:, indices].toarray())[0]
    gaps = [abs((basis_root - lowest([a])) - lowering) for a, lowering in zip(candidates, single)]
    gaps += [abs((basis_root - lowest([a, b])) - lowering) for a, b, lowering in pairs]
    assert max(gaps) < 1e-9, f'{state.label}: exact lowerings differ from dense rediagonalization by {max(gaps):.2e} Ha'
    log(f'check: {state.label} exact lowerings match dense rediagonalization ({len(gaps)} cases, max gap {max(gaps):.1e} Ha)')


def ranking_metrics(scores: dict[str, np.ndarray], exact: np.ndarray, count: int) -> dict[str, np.ndarray]:
    """Spearman rho against the exact lowering, recall of the exact top-count, and exact lowering captured by a score's top-count."""
    best = np.argsort(-exact, kind='stable')[:count]
    metrics = {}
    for name, values in scores.items():
        top = np.argsort(-values, kind='stable')[:count]
        metrics[f'ranking__{name}'] = np.array([spearmanr(values, exact).statistic,
                                                 len(np.intersect1d(top, best)) / count,
                                                 exact[top].sum() / exact[best].sum()])
    return metrics


def analyze_reference(space: FciSpace, state: State, step: int, eps_for_next_step: float) -> dict[str, np.ndarray]:
    """Scores, PT3, exact single/pair lowerings, enabling pairs and selection curves from one reference state."""
    started = time.time()
    scores = score_candidates(space, state)
    pt3 = third_order(space, scores)
    basis = eigenbasis_above_reference(space, state)
    assert basis.overlap_with_reference > 0.999, f'{state.label}: psi_0 is not an eigenvector of H on its set'
    assert abs(basis.reference_root + space.ecore - state.energy) < 1e-7, f"{state.label}: psi_0's root moved"
    exact = exact_single_lowerings(space, state, basis, scores.indices)
    log(f'{state.label}: {len(state.indices)} dets, {len(scores.indices)} candidates, {basis.removed_roots} roots below '
        f'psi_0 removed, exact singles done ({time.time() - started:.0f} s)')

    count = min(step, len(scores.indices))
    arrays = {'indices': state.indices, 'candidates': scores.indices, 'coupling': scores.coupling,
              'hci_score': scores.hci_score, 'denominator': scores.denominator, 'en_pt2': scores.en_pt2,
              'hci_pt2': scores.hci_pt2, 'pt3': pt3, 'exact_single': exact,
              'scalars': np.array([state.energy, space.fci_energy, step, basis.removed_roots, eps_for_next_step])}
    arrays.update(ranking_metrics({'hci_score': scores.hci_score, 'hci_pt2': scores.hci_pt2, 'en_pt2': scores.en_pt2,
                                   'en_pt2_plus_pt3': scores.en_pt2 - pt3}, exact, count))

    # pairs among the best single additions: exact lowering of both together
    top = np.argsort(-exact, kind='stable')[:TOP_FOR_PAIRS]
    top_indices = scores.indices[top]
    couplings = bordered_couplings(space, state, basis, top_indices)
    g = space.diagonal[top_indices] - basis.reference_root
    block = space.hamiltonian[top_indices][:, top_indices].toarray()
    first, second = np.triu_indices(len(top), 1)
    pair = exact_pair_lowerings(basis, couplings, first, second, g[first], g[second], block[first, second])
    same_configuration = space.configuration[top_indices[first]] == space.configuration[top_indices[second]]
    arrays.update(pair_first=top[first], pair_second=top[second], pair_lowering=pair,
                  pair_kind=np.where(same_configuration, 0, np.where(block[first, second] != 0, 1, 2)))
    log(f'{state.label}: {len(pair)} pairs done ({time.time() - started:.0f} s)')

    # i a candidate, j coupled to i but to nothing in the set: j alone lowers nothing; what does it add with i?
    rows = space.hamiltonian[state.indices]
    touched = np.zeros(space.hamiltonian.shape[0], dtype=bool)
    touched[rows.indices[rows.data != 0]] = True
    touched[state.indices] = True
    enabling: dict[str, list[np.ndarray]] = {'i': [], 'j': [], 'pair': [], 'next_hci_score': []}
    best_singles = top[:TOP_FOR_ENABLING]
    for position, i in enumerate(best_singles):
        row = space.hamiltonian[scores.indices[i]]
        js = row.indices[(row.data != 0) & ~touched[row.indices]]
        if len(js) == 0:
            continue
        i_and_unconnected = np.vstack([couplings[position], np.zeros(couplings.shape[1])])   # j: no coupling to the set
        h_ij = np.asarray(row[:, js].todense()).ravel()
        lowering = exact_pair_lowerings(basis, i_and_unconnected, np.zeros(len(js), dtype=int), np.ones(len(js), dtype=int),
                                        np.full(len(js), g[position]), space.diagonal[js] - basis.reference_root, h_ij)
        c_i = coefficient_after_adding(basis, couplings[position][None, :], exact[i:i + 1])[0]
        enabling['i'].append(np.full(len(js), i))
        enabling['j'].append(js)
        enabling['pair'].append(lowering)
        enabling['next_hci_score'].append(np.abs(h_ij) * c_i)
    for key, parts in enabling.items():
        arrays[f'enabling_{key}'] = np.concatenate(parts) if parts else np.array([])

    if len(state.indices) <= BRUTE_FORCE_MAX_DETS and basis.removed_roots == 0:
        rng = np.random.default_rng(0)
        picks = np.concatenate([top[:3], rng.choice(len(exact), 3, replace=False)])
        pair_picks = [(top_indices[first[k]], top_indices[second[k]], pair[k]) for k in (0, 1, len(pair) - 1)]
        brute_force_check(space, state, basis.reference_root, scores.indices[picks], exact[picks], pair_picks)

    # selection curves: add the top-n of each order (completed or not), rediagonalize
    counts = sorted({min(max(1, round(f * step)), len(scores.indices)) for f in STEP_FRACTIONS})
    curve = []
    for order_number, name in enumerate(ORDERS):
        order = scores.indices[np.argsort(-arrays[name], kind='stable')]
        for complete in (False, True):
            for n in counts:
                added = top_n(space, state, order, n, complete)
                energy, _, spin = solve_lowest(space, np.concatenate([state.indices, added]),
                                               start=np.concatenate([state.vector, np.zeros(len(added))]),
                                               singlet=complete)
                curve.append((order_number, complete, len(added), energy, spin))
    arrays['curve'] = np.array(curve)
    log(f'{state.label}: selection curves done ({time.time() - started:.0f} s)')
    return arrays


def nearest_iterates(sizes: np.ndarray, target_sizes: list[int]) -> list[int]:
    """Distinct iterate positions (>= 1, with a following step) whose sizes in ``sizes`` are nearest the targets."""
    available = np.asarray(sizes)[1:-1]
    chosen: list[int] = []
    for size in target_sizes[:len(available)]:
        order = np.argsort(np.abs(available - size), kind='stable')
        chosen.append(1 + int(next(k for k in order if 1 + k not in chosen)))
    return sorted(chosen)


@lru_cache(maxsize=None)
def study_states(system: System) -> tuple[FciSpace, dict[str, Trajectory]]:
    """The FCI space and every growth trajectory (SQuAD, HCI and CIPSI per seed, any spin and completed): minutes, not cached."""
    started = time.time()
    squad = np.load(squad_state_file(system), allow_pickle=True)
    fcidump = str(system.fcidump)
    assert Path(str(squad['fcidump'])).resolve() == system.fcidump.resolve(), 'the SQuAD run used another FCIDUMP'
    space = build_fci_space(fcidump)
    pyci_fci = fci_reference(fcidump, (N_ALPHA, N_BETA))
    assert abs(space.fci_energy - pyci_fci) < ENERGY_CHECK_HA, f'FCI singlet {space.fci_energy} vs PyCI lowest {pyci_fci}'
    log(f'{system.name}: FCI {space.fci_energy:.10f} Ha, {len(space.alpha)} dets ({time.time() - started:.0f} s)')
    trajectories = {'squad': squad_trajectory(space, squad)}
    log(f"SQuAD trajectory: {len(trajectories['squad'].states)} rounds")
    for seed, eps in HCI_THRESHOLDS_HARTREE[system.name].items():
        for complete in (False, True):
            spin = 'singlet_completed' if complete else 'any_spin'
            hci = grow(space, f'HCI {seed} {spin}', seed_indices(space, seed), hci_chooser(eps), complete) if complete \
                else pyci_any_spin_hci(space, fcidump, eps, seed)
            pyci_run = (grow_pyci_hci_singlet if complete else grow_pyci_hci)(fcidump, (N_ALPHA, N_BETA), eps, seed=seed)[0]
            check_against_pyci(hci, pyci_run.num_dets.to_numpy(), pyci_run.energy.to_numpy())
            counts = [s.selected for s in hci.states[1:]]
            cipsi = grow(space, f'CIPSI {seed} {spin}', seed_indices(space, seed), cipsi_chooser(counts), complete)
            trajectories[f'hci_{seed}_{spin}'], trajectories[f'cipsi_{seed}_{spin}'] = hci, cipsi
            log(f'{hci.name}: {len(hci.states[-1].indices)} dets, {1e3 * (hci.states[-1].energy - space.fci_energy):.4f} mHa; '
                f'{cipsi.name}: {len(cipsi.states[-1].indices)} dets, {1e3 * (cipsi.states[-1].energy - space.fci_energy):.4f} mHa')
    return space, trajectories


def compute_trajectory_arrays(system: System) -> dict[str, np.ndarray]:
    """Arrays of every trajectory of ``system`` plus the FCI singlet energy and the trajectory names."""
    space, trajectories = study_states(system)
    arrays: dict[str, np.ndarray] = {'names': np.array(list(trajectories)), 'fci_energy': np.array(space.fci_energy)}
    for key, trajectory in trajectories.items():
        arrays.update(trajectory_arrays(trajectory, key))
    return arrays


def trajectories_of(system: System) -> dict[str, np.ndarray]:
    """Arrays of every growth trajectory (keys '<trajectory>__sizes', '__energies', ...), read from the cache or computed there."""
    return systems.cached_arrays(result_name(system, 'trajectories'), lambda: compute_trajectory_arrays(system))


def reference_names(system: System) -> list[str]:
    """Reference states in the study's order: SQuAD rounds, then the singlet-HCI iterates nearest in size to those rounds."""
    arrays = trajectories_of(system)
    seed = HCI_REFERENCE_SEED[system.name]
    squad_sizes = arrays['squad__sizes']
    positions = nearest_iterates(arrays[f'hci_{seed}_singlet_completed__sizes'], [int(squad_sizes[r - 1]) for r in SQUAD_REFERENCE_ROUNDS])
    return [f'squad_round_{r}' for r in SQUAD_REFERENCE_ROUNDS] + [f'hci_{seed}_iteration_{k}' for k in positions]


def reference_label(name: str) -> str:
    """Plain-text label of a reference ('SQuAD round 2', 'singlet HCI (AF seed) it. 3')."""
    if name.startswith('squad_round_'):
        return f"SQuAD round {name.rsplit('_', 1)[1]}"
    _, seed, _, iteration = name.split('_')
    return f'singlet HCI ({seed.upper()} seed) it. {iteration}'


def compute_reference_arrays(system: System, name: str) -> dict[str, np.ndarray]:
    """Analyze one reference state; an hour-scale analysis raises MissingCachedResult unless computation is allowed."""
    recorded = RECORDED_SECONDS[(system.name, name)]
    if recorded > EXPENSIVE_SECONDS:
        systems.require_expensive_computation(f'{system.name} reference {name} (recorded {recorded} s)')
    space, trajectories = study_states(system)
    seed = HCI_REFERENCE_SEED[system.name]
    eps = HCI_THRESHOLDS_HARTREE[system.name][seed]
    if name.startswith('squad_round_'):
        round_number = int(name.rsplit('_', 1)[1])
        states = trajectories['squad'].states
        state, step = states[round_number - 1], len(states[round_number].indices) - len(states[round_number - 1].indices)
    else:
        position = int(name.rsplit('_', 1)[1])
        states = trajectories[f'hci_{seed}_singlet_completed'].states
        state, step = states[position], len(states[position + 1].indices) - len(states[position].indices)
        state.label = f'singlet HCI ({seed} seed) iteration {position}'
    return analyze_reference(space, state, step, eps)


def reference_arrays(system: System, name: str) -> dict[str, np.ndarray]:
    """Scores, exact lowerings, pairs, enabling pairs and selection curves of one reference, from the cache or computed there."""
    return systems.cached_arrays(result_name(system, f'reference_{name}'), lambda: compute_reference_arrays(system, name))


def references(system: System) -> list[tuple[str, dict[str, np.ndarray]]]:
    """(label, arrays) of every reference state of ``system``: SQuAD rounds, then HCI iterates."""
    return [(reference_label(name), reference_arrays(system, name)) for name in reference_names(system)]


def recorded_provenance(system: System) -> dict:
    """The recorded run's provenance.json (git head, versions, settings, wall time) from the cache."""
    return json.loads((systems.CACHE / result_name(system, 'provenance.json')).read_text())


# ── part 3: results as DataFrames ────────────────────────────────────────────────────────────────────────────────────────────────

CHEMICAL_ACCURACY_HA = 1.6e-3
NOT_SINGLET_S2 = 0.1                       # hollow markers and notes above this <S^2>
STUDY_SYSTEM_NAMES = ('n2_1.10', 'n2_2.50', 'fe2s2')
SYSTEM_LABELS = {'n2_1.10': 'N$_2$ 1.10 Å', 'n2_2.50': 'N$_2$ 2.50 Å', 'fe2s2': '[2Fe-2S]'}
SCORES = (  # key, label, colour, marker: max or sum over parents, with or without the denominator H_aa - E_0
    ('hci_score', 'HCI score: max$_i|H_{ai}c_i|$', '#CC79A7', 'P'),
    ('hci_pt2', 'max, with denominator', '#7F7F7F', 'X'),
    ('coupling_magnitude', '|Σ$_i H_{ai}c_i$|, no denominator', '#56B4E9', 'D'),
    ('en_pt2', 'EN-PT2 (CIPSI): sum, with denominator', '#D55E00', 's'),
    ('en_pt2_plus_pt3', 'EN-PT2 + PT3', '#009E73', '^'),
)
PAIR_KIND_NAMES = {0: 'same_configuration', 1: 'other_coupled', 2: 'other_uncoupled'}


def error_mha(energy: np.ndarray | float, fci_energy: float) -> np.ndarray | float:
    """Error to the FCI singlet energy in mHa."""
    return 1e3 * (np.asarray(energy) - fci_energy)


def score_values(arrays: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
    """Every score of SCORES for the candidates of one reference state."""
    return {'hci_score': arrays['hci_score'], 'hci_pt2': arrays['hci_pt2'], 'coupling_magnitude': np.abs(arrays['coupling']),
            'en_pt2': arrays['en_pt2'], 'en_pt2_plus_pt3': arrays['en_pt2'] - arrays['pt3']}


def resolved_spearman(values: np.ndarray, exact: np.ndarray) -> float:
    """Spearman rho over candidates with a resolved exact lowering (> 1e-18 Ha; N2's symmetry-forbidden ones are 0)."""
    resolved = exact > 0
    return float(spearmanr(values[resolved], exact[resolved]).statistic)


def ranking(values: np.ndarray, exact: np.ndarray, count: int) -> tuple[float, float, float]:
    """(Spearman rho on resolved lowerings, recall of the exact top count, exact lowering captured by the score's top count)."""
    top, best = np.argsort(-values, kind='stable')[:count], np.argsort(-exact, kind='stable')[:count]
    return (resolved_spearman(values, exact), len(np.intersect1d(top, best)) / count, float(exact[top].sum() / exact[best].sum()))


def study_systems() -> list[System]:
    """The three systems of the study."""
    return [systems.SYSTEMS[name] for name in STUDY_SYSTEM_NAMES]


def trajectory_table(system: System) -> pd.DataFrame:
    """One row per state of every trajectory: size, error (mHa), <S^2>, picks; predicted lowerings (Ha) of the step leaving the state, NaN on the last."""
    arrays = trajectories_of(system)
    fci = float(arrays['fci_energy'])
    frames = []
    for name in arrays['names']:
        sizes = arrays[f'{name}__sizes']
        frame = pd.DataFrame({'system': system.name, 'trajectory': str(name), 'state': np.arange(len(sizes)), 'determinants': sizes,
                              'error_mha': error_mha(arrays[f'{name}__energies'], fci), 'spin_squared': arrays[f'{name}__spins'],
                              'selected': arrays[f'{name}__selected']})
        for key in ('predicted_en_pt2', 'predicted_hci_pt2', 'raw_hci_score', 'total_en_pt2'):
            frame[f'{key}_hartree'] = np.append(arrays[f'{name}__{key}'], [np.nan] * (len(sizes) - len(arrays[f'{name}__{key}'])))[:len(sizes)]
        frames.append(frame)
    return pd.concat(frames, ignore_index=True)


def reference_scores_table(system: System, name: str) -> pd.DataFrame:
    """One row per candidate of a reference state: FCI index, couplings, scores, EN-PT3 and the exact single lowering (Ha)."""
    arrays = reference_arrays(system, name)
    return pd.DataFrame({'candidate': arrays['candidates'], 'coupling': arrays['coupling'], 'hci_score': arrays['hci_score'],
                         'denominator': arrays['denominator'], 'en_pt2': arrays['en_pt2'], 'hci_pt2': arrays['hci_pt2'],
                         'pt3': arrays['pt3'], 'exact_single_lowering': arrays['exact_single']})


def matched_step_table(system_names: tuple[str, ...] = STUDY_SYSTEM_NAMES) -> pd.DataFrame:
    """Error (mHa) after adding the reference's own step n of each order, completed or not; <S^2> beside each; SQuAD's next round."""
    rows = []
    for system_name in system_names:
        system = systems.SYSTEMS[system_name]
        squad_energies = trajectories_of(system)['squad__energies']
        for label, r in references(system):
            fci, step, curve = r['scalars'][1], int(r['scalars'][2]), r['curve']
            row = {'system': system_name, 'reference': label, 'determinants': len(r['indices']), 'step': step,
                   'squad_next_round_mha': float(error_mha(squad_energies[int(label.split()[-1])], fci)) if label.startswith('SQuAD') else np.nan}
            for completed in (True, False):
                for order, order_name in enumerate(ORDERS):
                    rows_of = curve[(curve[:, 0] == order) & (curve[:, 1] == completed)]
                    at = rows_of[np.argmin(np.abs(rows_of[:, 2] - step))]
                    suffix = 'completed' if completed else 'not_completed'
                    row[f'{order_name}_{suffix}_mha'] = float(error_mha(at[3], fci))
                    row[f'{order_name}_{suffix}_spin_squared'] = float(at[4])
            rows.append(row)
    return pd.DataFrame(rows)


def ranking_table(system_names: tuple[str, ...] = STUDY_SYSTEM_NAMES) -> pd.DataFrame:
    """Per reference and score: Spearman rho (resolved), recall of the exact top n, and exact lowering captured by the score's top n."""
    rows = []
    for system_name in system_names:
        for label, r in references(systems.SYSTEMS[system_name]):
            row: dict = {'system': system_name, 'reference': label, 'step': int(r['scalars'][2])}
            values = score_values(r)
            for key, *_ in SCORES:
                rho, recall, captured = ranking(values[key], r['exact_single'], int(r['scalars'][2]))
                row.update({f'{key}_spearman': rho, f'{key}_recall': recall, f'{key}_captured': captured})
            rows.append(row)
    return pd.DataFrame(rows)


def total_energy_table(system_names: tuple[str, ...] = STUDY_SYSTEM_NAMES) -> pd.DataFrame:
    """Errors (mHa) of the variational energy, + EN-PT2 and + EN-PT2 + PT3, and the intruders (H_aa <= E_0) skipped."""
    rows = []
    for system_name in system_names:
        for label, r in references(systems.SYSTEMS[system_name]):
            fci, e = r['scalars'][1], r['scalars'][0]
            e2, e3 = -r['en_pt2'].sum(), r['pt3'].sum()
            rows.append({'system': system_name, 'reference': label, 'variational_mha': float(error_mha(e, fci)),
                         'plus_en_pt2_mha': float(error_mha(e + e2, fci)), 'plus_en_pt2_pt3_mha': float(error_mha(e + e2 + e3, fci)),
                         'intruders_skipped': int((r['denominator'] <= 1e-13).sum())})
    return pd.DataFrame(rows)


def pair_table(system_names: tuple[str, ...] = STUDY_SYSTEM_NAMES) -> pd.DataFrame:
    """Pairs among the 300 best singles: count, median and 5 / 95 % quantiles of dE(i and j) / (dE(i) + dE(j)) per kind of pair."""
    rows = []
    for system_name in system_names:
        for label, r in references(systems.SYSTEMS[system_name]):
            exact = r['exact_single']
            ratio = r['pair_lowering'] / (exact[r['pair_first']] + exact[r['pair_second']])
            for kind, kind_name in PAIR_KIND_NAMES.items():
                values = ratio[r['pair_kind'] == kind]
                rows.append({'system': system_name, 'reference': label, 'kind': kind_name, 'pairs': len(values),
                             'median': float(np.median(values)) if len(values) else np.nan,
                             'quantile_05': float(np.quantile(values, 0.05)) if len(values) else np.nan,
                             'quantile_95': float(np.quantile(values, 0.95)) if len(values) else np.nan})
    return pd.DataFrame(rows)


def enabling_table(system_names: tuple[str, ...] = STUDY_SYSTEM_NAMES) -> pd.DataFrame:
    """Enabling pairs (j coupled only to i): count, summed and largest extra lowering (mHa), share of the sum HCI would pick next."""
    rows = []
    for system_name in system_names:
        for label, r in references(systems.SYSTEMS[system_name]):
            row: dict = {'system': system_name, 'reference': label, 'pairs': len(r['enabling_pair']), 'extra_lowering_sum_mha': np.nan,
                         'extra_lowering_largest_mha': np.nan, 'share_with_hci_score_above_eps': np.nan}
            if len(r['enabling_pair']):
                extra = r['enabling_pair'] - r['exact_single'][r['enabling_i'].astype(int)]
                picked = r['enabling_next_hci_score'] > r['scalars'][4]
                row.update(extra_lowering_sum_mha=1e3 * float(extra.sum()), extra_lowering_largest_mha=1e3 * float(extra.max()),
                           share_with_hci_score_above_eps=float(extra[picked].sum() / extra.sum()))
            rows.append(row)
    return pd.DataFrame(rows)


def squad_additions(system: System, round_number: int) -> np.ndarray:
    """FCI indices (PyCI's full-CI order, as the results) of the determinants SQuAD added after the given round."""
    squad = np.load(squad_state_file(system), allow_pickle=True)
    wfn = pyci.fullci_wfn(int(squad['norb']), N_ALPHA, N_BETA)
    wfn.add_all_dets()
    index = {(int(a), int(b)): i for i, (a, b) in enumerate(wfn.to_det_array()[:, :, 0])}
    sizes = squad['bag_size']
    alpha = squad['alpha_strings'][sizes[round_number - 1]:sizes[round_number]]
    beta = squad['beta_strings'][sizes[round_number - 1]:sizes[round_number]]
    return np.array([index[(int(a), int(b))] for a, b in zip(alpha, beta)])


def squad_additions_table(system_names: tuple[str, ...] = STUDY_SYSTEM_NAMES) -> pd.DataFrame:
    """SQuAD's next-round additions against the exact top n (n = what SQuAD added), and the HCI score's top n."""
    rows = []
    for system_name in system_names:
        system = systems.SYSTEMS[system_name]
        for label, r in references(system):
            if not label.startswith('SQuAD'):
                continue
            round_number = int(label.split()[-1])
            added = squad_additions(system, round_number)
            position = {c: k for k, c in enumerate(r['candidates'].tolist())}
            picked = np.array([position[a] for a in added.tolist() if a in position], dtype=int)
            exact, n = r['exact_single'], len(added)
            best = np.argsort(-exact, kind='stable')[:n]
            rows.append({'system': system_name, 'round': round_number, 'added': n,
                         'recall_of_exact_top_n': len(np.intersect1d(picked, best)) / n,
                         'exact_lowering_captured': float(exact[picked].sum() / exact[best].sum()),
                         'hci_score_top_n_captured': ranking(r['hci_score'], exact, n)[2]})
    return pd.DataFrame(rows)


def parent_interference_table(system_names: tuple[str, ...] = STUDY_SYSTEM_NAMES) -> pd.DataFrame:
    """|sum_i H_ai c_i| / max_i |H_ai c_i| over the exact top n: median, 5 / 95 % quantiles, share < 0.5 and share > 2."""
    rows = []
    for system_name in system_names:
        for label, r in references(systems.SYSTEMS[system_name]):
            top = np.argsort(-r['exact_single'], kind='stable')[:int(r['scalars'][2])]
            ratio = np.abs(r['coupling'][top]) / r['hci_score'][top]
            q = np.quantile(ratio, (0.5, 0.05, 0.95))
            rows.append({'system': system_name, 'reference': label, 'median': q[0], 'quantile_05': q[1], 'quantile_95': q[2],
                         'share_below_half': float(np.mean(ratio < 0.5)), 'share_above_two': float(np.mean(ratio > 2))})
    return pd.DataFrame(rows)


def predicted_against_actual_table(system_names: tuple[str, ...] = STUDY_SYSTEM_NAMES) -> pd.DataFrame:
    """Predicted / actual lowering per step over steps lowering > 1e-7 Ha: median, min and max for EN-PT2 and the largest parent's."""
    rows = []
    for system_name in system_names:
        arrays = trajectories_of(systems.SYSTEMS[system_name])
        for name in arrays['names']:
            actual = -np.diff(arrays[f'{name}__energies'])
            kept = actual > 1e-7
            if not kept.any():
                continue
            row: dict = {'system': system_name, 'trajectory': str(name), 'steps': int(kept.sum())}
            for key in ('predicted_en_pt2', 'predicted_hci_pt2'):
                ratio = arrays[f'{name}__{key}'][kept] / actual[kept]
                row.update({f'{key}_median': float(np.median(ratio)), f'{key}_min': float(ratio.min()), f'{key}_max': float(ratio.max())})
            rows.append(row)
    return pd.DataFrame(rows)


# ── part 4: figures ──────────────────────────────────────────────────────────────────────────────────────────────────────────────

SQUAD_STYLE = dict(color='#1F51FF', marker='o')            # the repo's headline curve
HCI_COLOR = {'hf': '#CC79A7', 'af': '#7F7F7F'}
CIPSI_COLOR, EXACT_COLOR = '#D55E00', '#009E73'
ORDER_STYLE = {  # (order, completed) -> label, colour, marker, line style
    (0, True): ('HCI score max$_i|H_{ai}c_i|$, completed, singlet', '#CC79A7', 'P', '-'),
    (0, False): ('HCI score, not completed, any spin', '#CC79A7', 'X', '--'),
    (1, True): ('EN-PT2 (CIPSI), completed, singlet', CIPSI_COLOR, 's', '-'),
    (1, False): ('EN-PT2 (CIPSI), not completed, any spin', CIPSI_COLOR, 'D', '--'),
    (2, True): ('exact single lowering, completed, singlet', EXACT_COLOR, '^', '-'),
    (2, False): ('exact single lowering, not completed, any spin', EXACT_COLOR, 'v', '--'),
}
PAIR_KINDS = {0: ('same spatial configuration', '#1F51FF', '-'), 1: ('other, $H_{ij} \\neq 0$', CIPSI_COLOR, '--'),
              2: ('other, $H_{ij} = 0$', EXACT_COLOR, ':')}
FIGURE_STYLE = {'font.size': 10, 'axes.titlesize': 11, 'legend.fontsize': 8, 'lines.markersize': 6, 'axes.grid': True, 'grid.alpha': 0.25}
FIGURE_DPI = 200
FIGURE_FILE_STEMS = {
    'trajectories': 'trajectories_error_against_dimension',
    'ranking_summary': 'ranking_summary_exact_lowering_captured',
    'scores_against_exact': 'scores_against_exact_single_lowering_squad_round_2',
    'pairs': 'pair_lowering_against_sum_of_singles',
    'enabling': 'enabling_pairs_against_hci_next_step',
}


@contextmanager
def figure_style() -> Iterator[None]:
    """Matplotlib's defaults plus FIGURE_STYLE, restored on exit (sqdlab.plots changes the global parameters)."""
    with matplotlib.rc_context():
        matplotlib.rcdefaults()
        matplotlib.rcParams.update(FIGURE_STYLE)
        yield


def selection_curves_file_stem(system: System) -> str:
    """Recorded file name (no suffix) of the selection-curve figure of ``system``."""
    return f'{recorded_folder(system)}_selection_curves_from_each_reference_state'


def save_figure(figure: Figure, file_stem: str) -> Path:
    """Write ``figure`` as png (200 dpi, the recorded size) under CACHE/figures; return the path."""
    folder = systems.CACHE / 'figures'
    folder.mkdir(parents=True, exist_ok=True)
    figure.savefig(folder / f'{file_stem}.png', dpi=FIGURE_DPI)
    return folder / f'{file_stem}.png'


def plain_log_ticks(axis: matplotlib.axis.Axis) -> None:
    """Ticks at 1, 2, 5 x 10^k with plain labels; no minor labels (they overlap below a decade)."""
    axis.set_major_locator(matplotlib.ticker.LogLocator(subs=(1, 2, 5)))
    axis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f'{v:,.0f}' if v >= 1 else f'{v:g}'))
    axis.set_minor_formatter(matplotlib.ticker.NullFormatter())


def chemical_accuracy_line(axis: Axes) -> None:
    """Chemical accuracy, named on the line at CAPTION_REFERENCE_NAME_SHARE of the legend's size."""
    legend_size = FontProperties(size=matplotlib.rcParams['legend.fontsize']).get_size_in_points()
    axis.axhline(1e3 * CHEMICAL_ACCURACY_HA, color='0.4', lw=0.8, ls=':')
    axis.annotate(CHEMICAL_ACCURACY, (0.99, 1e3 * CHEMICAL_ACCURACY_HA), xycoords=('axes fraction', 'data'),
                  ha='right', va='bottom', fontsize=CAPTION_REFERENCE_NAME_SHARE * legend_size, color='0.35')


def plot_points(axis: Axes, x: np.ndarray, y: np.ndarray, spins: np.ndarray, color: str, marker: str, ls: str, label: str) -> None:
    """Line with filled markers; hollow where the root is not a singlet."""
    axis.plot(x, y, color=color, ls=ls, lw=1.2, label=label, marker=marker, mfc=color, mec=color)
    hollow = np.asarray(spins) > NOT_SINGLET_S2
    if hollow.any():
        axis.plot(np.asarray(x)[hollow], np.asarray(y)[hollow], ls='none', marker=marker, mfc='white', mec=color)


def figure_trajectories() -> Figure:
    """Error against dimension of every growth: SQuAD's rounds, HCI and CIPSI with and without completion."""
    panels = [(s, seed) for s in study_systems() for seed in (('hf', 'af') if s.name == 'fe2s2' else ('hf',))]
    with figure_style():
        fig = Figure(figsize=(4.2 * len(panels), 4.2))
        axes = fig.subplots(1, len(panels), squeeze=False)
        for axis, (system, seed) in zip(axes[0], panels):
            t = trajectories_of(system)
            fci = float(t['fci_energy'])
            plot_points(axis, t['squad__sizes'], error_mha(t['squad__energies'], fci), t['squad__spins'], SQUAD_STYLE['color'],
                        'o', '-', 'SQuAD (before rotation)')
            for method, color, markers in (('hci', HCI_COLOR[seed], ('X', 'P')), ('cipsi', CIPSI_COLOR, ('D', 's'))):
                for completed, marker, ls in ((False, markers[0], '--'), (True, markers[1], '-')):
                    key = f"{method}_{seed}_{'singlet_completed' if completed else 'any_spin'}"
                    label = f"{'HCI' if method == 'hci' else 'CIPSI'} ({seed.upper()} seed), " + \
                            ('completed, singlet' if completed else 'not completed, any spin')
                    plot_points(axis, t[f'{key}__sizes'], error_mha(t[f'{key}__energies'], fci), t[f'{key}__spins'], color, marker, ls, label)
            chemical_accuracy_line(axis)
            axis.set(xscale='log', yscale='log', title=SYSTEM_LABELS[system.name], xlabel=DIMENSION, ylabel='E − E$_{FCI}$ (mHa)')
            axis.legend(loc='lower left')
        fig.tight_layout()
    return fig


def figure_selection_curves(system: System) -> Figure:
    """From each reference state: error after adding the top n of each order, against n; SQuAD's own next round."""
    refs = references(system)
    rows = 2
    columns = int(np.ceil(len(refs) / rows))
    with figure_style():
        fig = Figure(figsize=(4.3 * columns, 4.0 * rows))
        axes = fig.subplots(rows, columns, squeeze=False)
        for axis, (label, r) in zip(axes.ravel(), refs):
            fci, step = r['scalars'][1], int(r['scalars'][2])
            curve = r['curve']
            for (order, completed), (name, color, marker, ls) in ORDER_STYLE.items():
                rows_of = curve[(curve[:, 0] == order) & (curve[:, 1] == completed)]
                plot_points(axis, rows_of[:, 2], error_mha(rows_of[:, 3], fci), rows_of[:, 4], color, marker, ls, name)
            if label.startswith('SQuAD'):
                t = trajectories_of(system)
                r_number = int(label.split()[-1])
                axis.plot(step, error_mha(t['squad__energies'][r_number], fci), ls='none', markersize=9,
                          label="SQuAD's own next round", **SQUAD_STYLE)
            axis.axhline(error_mha(r['scalars'][0], fci), color='0.5', lw=0.8)
            axis.annotate('start', (0.01, error_mha(r['scalars'][0], fci)), xycoords=('axes fraction', 'data'),
                          va='bottom', fontsize=7, color='0.4')
            chemical_accuracy_line(axis)
            axis.set(xscale='log', yscale='log', title=f"{label} ({len(r['indices'])} dets)",
                     xlabel='determinants added', ylabel='E − E$_{FCI}$ (mHa)')
            plain_log_ticks(axis.xaxis)
        for axis in axes.ravel()[len(refs):]:
            axis.axis('off')
        handles, labels = axes[0, 0].get_legend_handles_labels()
        fig.legend(handles, labels, loc='lower center', ncol=min(columns + 1, 4), frameon=False)
        fig.suptitle(SYSTEM_LABELS[system.name])
        fig.tight_layout(rect=(0, 0.06 + 0.02 * (4 - min(columns + 1, 4)), 1, 1))
    return fig


def figure_scores_against_exact() -> Figure:
    """Heat maps: each score against the exact single lowering, SQuAD round 2's candidates, every system."""
    scores = (('hci_score', 'HCI score max$_i|H_{ai}c_i|$ (Ha)'), ('en_pt2', 'EN-PT2 lowering (Ha)'),
              ('en_pt2_plus_pt3', 'EN-PT2 + PT3 lowering (Ha)'))
    with figure_style():
        fig = Figure(figsize=(12, 3.6 * len(STUDY_SYSTEM_NAMES)))
        axes = fig.subplots(len(STUDY_SYSTEM_NAMES), len(scores), squeeze=False)
        for row, system in enumerate(study_systems()):
            r = dict(reference_arrays(system, 'squad_round_2'))
            r['en_pt2_plus_pt3'] = r['en_pt2'] - r['pt3']
            exact = r['exact_single']
            for column, (key, label) in enumerate(scores):
                axis = axes[row, column]
                values = r[key]
                keep = (values > 0) & (exact > 0)
                axis.hexbin(values[keep], exact[keep], xscale='log', yscale='log', bins='log', gridsize=60, cmap='Blues', mincnt=1)
                if key != 'hci_score':
                    low, high = exact[keep].min(), exact[keep].max()
                    axis.plot([low, high], [low, high], color='0.3', lw=0.8, ls='--')
                    axis.annotate('y = x', (high, high), fontsize=7, color='0.3', ha='right', va='bottom')
                _, recall, captured = r[f'ranking__{key}']
                rho = resolved_spearman(values, exact)
                axis.text(0.03, 0.97, f"Spearman ρ = {rho:.2f}\ntop-{int(r['scalars'][2])} recall = {recall:.2f}\n"
                          f'exact lowering captured = {captured:.3f}', transform=axis.transAxes, va='top', fontsize=8,
                          bbox=dict(fc='white', ec='0.8'))
                axis.set(xlabel=label, ylabel='exact single lowering (Ha)' if column == 0 else None)
                axis.set_title(f'{SYSTEM_LABELS[system.name]}, SQuAD round 2 state', fontsize=10)
                axis.grid(False)
        fig.tight_layout()
    return fig


def figure_ranking_summary() -> Figure:
    """Share of the exact top-k lowering captured by each score's top k, at every reference state."""
    with figure_style():
        fig = Figure(figsize=(5 * len(STUDY_SYSTEM_NAMES), 4.4))
        axes = fig.subplots(1, len(STUDY_SYSTEM_NAMES), squeeze=False)
        for axis, system in zip(axes[0], study_systems()):
            refs = references(system)
            for offset, (key, label, color, marker) in enumerate(SCORES):
                values = [ranking(score_values(r)[key], r['exact_single'], int(r['scalars'][2]))[2] for _, r in refs]
                axis.plot(np.arange(len(refs)) + 0.1 * (offset - 2), values, ls='none', marker=marker, color=color, label=label)
            axis.set_xticks(range(len(refs)), [label.replace('singlet HCI', 'HCI').replace(' seed', '') for label, _ in refs],
                            rotation=35, ha='right', fontsize=8)
            axis.set(title=SYSTEM_LABELS[system.name], ylabel='exact lowering captured by the top k\n(k = the reference\'s own step)')
        handles, labels = axes[0, 0].get_legend_handles_labels()
        fig.legend(handles, labels, loc='lower center', ncol=len(SCORES), frameon=False)
        fig.tight_layout(rect=(0, 0.07, 1, 1))
    return fig


def figure_pairs() -> Figure:
    """Distribution of pair lowering / sum of single lowerings among the 300 best candidates, SQuAD rounds 1-3."""
    with figure_style():
        fig = Figure(figsize=(4.6 * len(STUDY_SYSTEM_NAMES), 9.5))
        axes = fig.subplots(3, len(STUDY_SYSTEM_NAMES), squeeze=False, sharex=True)
        for column, system in enumerate(study_systems()):
            for row, (label, r) in enumerate([x for x in references(system) if x[0].startswith('SQuAD')]):
                axis = axes[row, column]
                exact = r['exact_single']
                ratio = r['pair_lowering'] / (exact[r['pair_first']] + exact[r['pair_second']])
                for kind, (name, color, ls) in PAIR_KINDS.items():
                    values = np.sort(ratio[r['pair_kind'] == kind])
                    if len(values):
                        axis.plot(values, np.arange(1, len(values) + 1) / len(values), color=color, ls=ls, label=f'{name} ({len(values)})')
                axis.axvline(1.0, color='0.4', lw=0.8)
                axis.set(xscale='log', title=f'{SYSTEM_LABELS[system.name]}, {label}', ylabel='fraction of pairs')
                axis.xaxis.set_major_locator(matplotlib.ticker.FixedLocator([0.8, 0.9, 1.0, 1.1, 1.25, 1.5, 2.0]))
                axis.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f'{v:g}'))
                axis.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
                axis.legend(loc='lower right', fontsize=7)                       # lower right is empty: every curve reaches 1 near ratio 1
                if row == 2:
                    axis.set_xlabel('ΔE(i and j) / (ΔE(i) + ΔE(j))')
        fig.tight_layout()
    return fig


def figure_enabling() -> Figure:
    """i coupled to the state, j coupled only to i: extra lowering of j once i is in, against HCI's next-step score."""
    with figure_style():
        fig = Figure(figsize=(4.6 * len(STUDY_SYSTEM_NAMES), 4.0))
        axes = fig.subplots(1, len(STUDY_SYSTEM_NAMES), squeeze=False)
        for axis, system in zip(axes[0], study_systems()):
            r = dict(reference_arrays(system, 'squad_round_1'))
            if len(r['enabling_pair']) == 0:
                axis.axis('off')
                continue
            extra = r['enabling_pair'] - r['exact_single'][r['enabling_i'].astype(int)]
            keep = extra > 0
            axis.hexbin(r['enabling_next_hci_score'][keep], extra[keep], xscale='log', yscale='log', bins='log',
                        gridsize=50, cmap='Blues', mincnt=1)
            eps = r['scalars'][4]
            axis.axvline(eps, color=HCI_COLOR['hf'], lw=1)
            axis.annotate(f'HCI ε = {eps:.0e} Ha', (eps, 0.97), xycoords=('data', 'axes fraction'), rotation=90,
                          ha='right', va='top', fontsize=7, color='0.3')
            axis.set(xscale='log', yscale='log', title=f'{SYSTEM_LABELS[system.name]}, SQuAD round 1 state',
                     xlabel="HCI next-step score |H$_{ji}$ c$_i'$| (Ha)", ylabel='extra lowering of j once i is in (Ha)')
            axis.grid(False)
        fig.tight_layout()
    return fig
