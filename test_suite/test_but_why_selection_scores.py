"""notebooks/but_why/selection_scores.py on H2 (4 determinants) and H2O (6o, 8e, 225 determinants) against dense calculations."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / 'notebooks'))

from but_why import selection_scores as ss  # noqa: E402

H2 = REPO / 'hamiltonians/h2_sto3g_0.7414_FCIDUMP'
H2O = REPO / 'hamiltonians/H2O_Symmetric_stretches/h2o_0_96_ccpvdz_6o8e_FCIDUMP'


def read_fcidump_integrals(path: Path) -> dict[tuple[int, int, int, int], float]:
    """Integrals of an FCIDUMP body by their four orbital labels (1-based; 0 0 0 0 is the core energy)."""
    lines = path.read_text().split('&END')[1].split('\n')
    return {tuple(int(x) for x in line.split()[1:]): float(line.split()[0]) for line in lines if line.strip()}


@pytest.fixture(scope='module')
def h2_space() -> ss.FciSpace:
    return ss.build_fci_space(str(H2), nelec=(1, 1))


@pytest.fixture(scope='module')
def h2o_space() -> ss.FciSpace:
    return ss.build_fci_space(str(H2O), nelec=(4, 4))


def hartree_fock_indices(space: ss.FciSpace, electrons_per_spin: int) -> np.ndarray:
    string = (1 << electrons_per_spin) - 1
    return ss.fci_indices(space, np.array([string]), np.array([string]))


def lowest_root_of(space: ss.FciSpace, indices: np.ndarray) -> float:
    """Lowest bare eigenvalue of H on the determinants ``indices`` (dense)."""
    return float(np.linalg.eigvalsh(space.hamiltonian[indices][:, indices].toarray())[0])


@pytest.fixture(scope='module')
def grown_h2o_state(h2o_space: ss.FciSpace) -> ss.State:
    """A 29-determinant set grown by EN-PT2 from the HF determinant, with its lowest root (any spin)."""
    trajectory = ss.grow(h2o_space, 'test', hartree_fock_indices(h2o_space, 4), ss.cipsi_chooser([8, 20]), complete=False)
    return trajectory.states[-1]


def test_h2_scores_match_the_integrals_of_the_fcidump(h2_space: ss.FciSpace) -> None:
    integrals = read_fcidump_integrals(H2)
    k = integrals[(2, 1, 2, 1)]
    e_hartree_fock = 2 * integrals[(1, 1, 0, 0)] + integrals[(1, 1, 1, 1)]
    e_doubly_excited = 2 * integrals[(2, 2, 0, 0)] + integrals[(2, 2, 2, 2)]
    state = ss.State('HF', hartree_fock_indices(h2_space, 1), np.array([1.0]), e_hartree_fock + integrals[(0, 0, 0, 0)])
    scores = ss.score_candidates(h2_space, state)
    assert len(scores.indices) == 1                                       # singles do not couple to HF by symmetry
    assert abs(scores.hci_score[0] - abs(k)) < 1e-12
    assert abs(abs(scores.coupling[0]) - abs(k)) < 1e-12
    assert abs(scores.denominator[0] - (e_doubly_excited - e_hartree_fock)) < 1e-12
    assert abs(scores.en_pt2[0] - k ** 2 / (e_doubly_excited - e_hartree_fock)) < 1e-12
    assert abs(scores.hci_pt2[0] - scores.en_pt2[0]) < 1e-15              # one parent: max and sum agree
    basis = ss.eigenbasis_above_reference(h2_space, state)
    exact = ss.exact_single_lowerings(h2_space, state, basis, scores.indices)[0]
    two_level = e_hartree_fock - (0.5 * (e_hartree_fock + e_doubly_excited) - np.hypot(0.5 * (e_doubly_excited - e_hartree_fock), k))
    assert abs(exact - two_level) < 1e-12                                 # the 2x2 problem has a closed form
    assert scores.en_pt2[0] > exact > 0                                   # second order overestimates the lowering


def test_h2o_scores_match_a_dense_calculation(h2o_space: ss.FciSpace, grown_h2o_state: ss.State) -> None:
    state, indices, vector = grown_h2o_state, grown_h2o_state.indices, grown_h2o_state.vector
    scores = ss.score_candidates(h2o_space, state)
    dense = h2o_space.hamiltonian.toarray()
    coupling = dense[scores.indices][:, indices] @ vector
    parents = np.abs(dense[scores.indices][:, indices] * vector[None, :]).max(axis=1)
    denominator = np.diag(dense)[scores.indices] - (state.energy - h2o_space.ecore)
    assert np.allclose(scores.coupling, coupling, atol=1e-13)
    assert np.allclose(scores.hci_score, parents, atol=1e-13)
    assert np.allclose(scores.en_pt2, coupling ** 2 / denominator, atol=1e-13)
    assert np.allclose(scores.hci_pt2, parents ** 2 / denominator, atol=1e-13)
    assert np.all(scores.hci_score > 0) and not np.isin(indices, scores.indices).any()
    assert np.abs(np.abs(coupling) - parents).max() > 1e-4                 # several parents: the sum differs from the largest term


def test_exact_single_lowering_equals_dense_rediagonalization(h2o_space: ss.FciSpace, grown_h2o_state: ss.State) -> None:
    scores = ss.score_candidates(h2o_space, grown_h2o_state)
    basis = ss.eigenbasis_above_reference(h2o_space, grown_h2o_state)
    assert basis.removed_roots == 0 and basis.overlap_with_reference > 0.999
    lowerings = ss.exact_single_lowerings(h2o_space, grown_h2o_state, basis, scores.indices)
    reference_root = lowest_root_of(h2o_space, grown_h2o_state.indices)
    dense = np.array([reference_root - lowest_root_of(h2o_space, np.append(grown_h2o_state.indices, a)) for a in scores.indices])
    assert len(scores.indices) > 50 and (lowerings > 0).sum() > 20
    assert np.max(np.abs(lowerings - dense)) < 1e-10


def test_exact_pair_lowering_equals_dense_rediagonalization(h2o_space: ss.FciSpace, grown_h2o_state: ss.State) -> None:
    scores = ss.score_candidates(h2o_space, grown_h2o_state)
    basis = ss.eigenbasis_above_reference(h2o_space, grown_h2o_state)
    exact = ss.exact_single_lowerings(h2o_space, grown_h2o_state, basis, scores.indices)
    top = np.argsort(-exact, kind='stable')[:12]
    top_indices = scores.indices[top]
    couplings = ss.bordered_couplings(h2o_space, grown_h2o_state, basis, top_indices)
    g = h2o_space.diagonal[top_indices] - basis.reference_root
    block = h2o_space.hamiltonian[top_indices][:, top_indices].toarray()
    first, second = np.triu_indices(len(top), 1)
    pairs = ss.exact_pair_lowerings(basis, couplings, first, second, g[first], g[second], block[first, second])
    reference_root = lowest_root_of(h2o_space, grown_h2o_state.indices)
    dense = np.array([reference_root - lowest_root_of(h2o_space, np.append(grown_h2o_state.indices, [top_indices[i], top_indices[j]]))
                      for i, j in zip(first, second)])
    assert np.max(np.abs(pairs - dense)) < 1e-10
    assert np.all(pairs >= exact[top][first] - 1e-12) and np.all(pairs >= exact[top][second] - 1e-12)      # two additions lower at least as much as one


def test_coefficient_after_adding_matches_the_rediagonalized_vector(h2o_space: ss.FciSpace, grown_h2o_state: ss.State) -> None:
    scores = ss.score_candidates(h2o_space, grown_h2o_state)
    basis = ss.eigenbasis_above_reference(h2o_space, grown_h2o_state)
    exact = ss.exact_single_lowerings(h2o_space, grown_h2o_state, basis, scores.indices)
    best = np.argsort(-exact)[:5]
    couplings = ss.bordered_couplings(h2o_space, grown_h2o_state, basis, scores.indices[best])
    amplitudes = ss.coefficient_after_adding(basis, couplings, exact[best])
    for position, candidate in enumerate(scores.indices[best]):
        indices = np.append(grown_h2o_state.indices, candidate)
        vector = np.linalg.eigh(h2o_space.hamiltonian[indices][:, indices].toarray())[1][:, 0]
        assert abs(abs(vector[-1]) - amplitudes[position]) < 1e-8


def test_growth_to_the_whole_space_reaches_the_fci_energy(h2o_space: ss.FciSpace) -> None:
    trajectory = ss.grow(h2o_space, 'to_fci', hartree_fock_indices(h2o_space, 4), ss.cipsi_chooser([40, 80, 150]), complete=False)
    assert abs(trajectory.states[-1].energy - h2o_space.fci_energy) < 1e-9
