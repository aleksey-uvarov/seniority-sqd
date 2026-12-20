"""notebooks/but_why/selection_scores.py on H2 (4 determinants) and H2O (6o, 8e, 225 determinants); recorded results checked when cached."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / 'notebooks'))

from but_why import selection_scores as ss  # noqa: E402
from but_why import systems  # noqa: E402

H2 = REPO / 'hamiltonians/h2_sto3g_0.7414_FCIDUMP'
H2O = REPO / 'hamiltonians/H2O_Symmetric_stretches/h2o_0_96_ccpvdz_6o8e_FCIDUMP'
RECORDED_FOLDER = systems.CACHE / 'selection_scores'
needs_recorded_results = pytest.mark.skipif(not (RECORDED_FOLDER / 'fe2s2/trajectories.npz').exists(),
                                            reason='recorded results not copied to CACHE/selection_scores (ss.install_recorded_results())')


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


def test_cipsi_chooser_grows_the_set_by_the_requested_count(h2o_space: ss.FciSpace) -> None:
    seed = hartree_fock_indices(h2o_space, 4)
    counts = [3, 5, 2]
    trajectory = ss.grow(h2o_space, 'cipsi', seed, ss.cipsi_chooser(counts), complete=False)
    sizes = [len(state.indices) for state in trajectory.states]
    assert sizes == [1, 4, 9, 11]                                          # stops after the last count
    assert [state.selected for state in trajectory.states[1:]] == counts
    scores = ss.score_candidates(h2o_space, trajectory.states[0])
    assert set(trajectory.states[1].indices[1:]) == set(scores.indices[np.argsort(-scores.en_pt2, kind='stable')[:3]])
    assert len(trajectory.predicted_en_pt2) == 3 and trajectory.predicted_en_pt2[0] > 0
    energies = [state.energy for state in trajectory.states]
    assert all(later <= earlier + 1e-12 for earlier, later in zip(energies, energies[1:]))


def test_hci_chooser_adds_every_candidate_above_the_threshold(h2o_space: ss.FciSpace) -> None:
    seed = hartree_fock_indices(h2o_space, 4)
    scores = ss.score_candidates(h2o_space, ss.grow(h2o_space, 'seed', seed, ss.cipsi_chooser([]), complete=False).states[0])
    eps = float(np.quantile(scores.hci_score, 0.5))
    expected = int((scores.hci_score > eps).sum())
    trajectory = ss.grow(h2o_space, 'hci', seed, ss.hci_chooser(eps), complete=False, max_steps=1)
    assert 0 < expected < len(scores.indices)
    assert len(trajectory.states[1].indices) - 1 == expected
    assert set(trajectory.states[1].indices[1:]) == set(scores.indices[scores.hci_score > eps])


def test_summed_coupling_chooser_adds_every_candidate_whose_summed_coupling_is_above_the_threshold(h2o_space: ss.FciSpace) -> None:
    seed = hartree_fock_indices(h2o_space, 4)
    scores = ss.score_candidates(h2o_space, ss.grow(h2o_space, 'seed', seed, ss.cipsi_chooser([]), complete=False).states[0])
    eps = float(np.quantile(np.abs(scores.coupling), 0.5))
    expected = scores.indices[np.abs(scores.coupling) > eps]
    trajectory = ss.grow(h2o_space, 'summed', seed, ss.summed_coupling_chooser(eps), complete=False, max_steps=1)
    assert 0 < len(expected) < len(scores.indices)
    assert set(trajectory.states[1].indices[1:]) == set(expected)
    assert np.allclose(np.abs(scores.coupling), scores.hci_score, rtol=1e-12, atol=0)      # one parent: |sum| = max


def test_completed_growth_adds_whole_configurations_and_stays_singlet(h2o_space: ss.FciSpace) -> None:
    trajectory = ss.grow(h2o_space, 'completed', hartree_fock_indices(h2o_space, 4), ss.cipsi_chooser([2, 3]), complete=True)
    assert len(trajectory.states) == 3
    for state in trajectory.states:
        assert state.spin < ss.SINGLET_S2_TOLERANCE
        for configuration in np.unique(h2o_space.configuration[state.indices]):
            assert np.isin(h2o_space.configuration_members[configuration], state.indices).all()
    assert [state.selected for state in trajectory.states[1:]] == [2, 3]
    assert len(trajectory.states[1].indices) >= 1 + 2                      # completion only adds


def test_top_n_completed_reaches_the_count_with_whole_configurations(h2o_space: ss.FciSpace) -> None:
    state = ss.grow(h2o_space, 'seed', hartree_fock_indices(h2o_space, 4), ss.cipsi_chooser([]), complete=True).states[0]
    scores = ss.score_candidates(h2o_space, state)
    order = scores.indices[np.argsort(-scores.en_pt2, kind='stable')]
    assert np.array_equal(ss.top_n(h2o_space, state, order, 4, complete=False), order[:4])
    added = ss.top_n(h2o_space, state, order, 4, complete=True)
    assert len(added) >= 4 and not np.isin(added, state.indices).any()
    for configuration in np.unique(h2o_space.configuration[added]):
        assert np.isin(h2o_space.configuration_members[configuration], np.concatenate([state.indices, added])).all()


def test_growth_to_the_whole_space_reaches_the_fci_energy(h2o_space: ss.FciSpace) -> None:
    trajectory = ss.grow(h2o_space, 'to_fci', hartree_fock_indices(h2o_space, 4), ss.cipsi_chooser([40, 80, 150]), complete=False)
    assert abs(trajectory.states[-1].energy - h2o_space.fci_energy) < 1e-9


def test_third_order_sum_is_small_against_second_order(h2o_space: ss.FciSpace, grown_h2o_state: ss.State) -> None:
    scores = ss.score_candidates(h2o_space, grown_h2o_state)
    e3 = ss.third_order(h2o_space, scores).sum()
    assert np.isfinite(e3) and abs(e3) < scores.en_pt2.sum()


def test_nearest_iterates_are_distinct_and_sorted() -> None:
    sizes = np.array([1, 10, 20, 40, 80, 81])
    assert ss.nearest_iterates(sizes, [18, 21, 85]) == [1, 2, 4]


def test_ranking_of_a_score_against_the_exact_lowering() -> None:
    exact = np.array([5.0, 4.0, 3.0, 0.0, 1.0])
    perfect = ss.ranking(exact * 2, exact, 2)
    assert perfect == (1.0, 1.0, 1.0)
    swapped = ss.ranking(np.array([5.0, 1.0, 3.0, 0.0, 4.0]), exact, 2)       # top 2 = {0, 4}, exact top 2 = {0, 1}
    assert swapped[1] == 0.5 and abs(swapped[2] - 6.0 / 9.0) < 1e-15


def test_install_recorded_results_copies_without_overwriting(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    source = tmp_path / 'results'
    (source / 'n2_1_10').mkdir(parents=True)
    (source / 'n2_1_10' / 'trajectories.npz').write_bytes(b'new')
    monkeypatch.setattr(systems, 'CACHE', tmp_path / 'cache')
    assert [p.name for p in ss.install_recorded_results(source)] == ['trajectories.npz']
    (tmp_path / 'cache/selection_scores/n2_1_10/trajectories.npz').write_bytes(b'kept')
    assert ss.install_recorded_results(source) == []
    assert (tmp_path / 'cache/selection_scores/n2_1_10/trajectories.npz').read_bytes() == b'kept'


def test_an_hour_scale_reference_missing_from_the_cache_raises(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(systems, 'CACHE', tmp_path)
    monkeypatch.setattr(systems, 'ALLOW_EXPENSIVE_COMPUTATION', False)
    with pytest.raises(systems.MissingCachedResult):
        ss.reference_arrays(systems.SYSTEMS['fe2s2'], 'hci_af_iteration_3')
    assert all(seconds <= ss.EXPENSIVE_SECONDS for (name, reference), seconds in ss.RECORDED_SECONDS.items() if name != 'fe2s2')


@needs_recorded_results
def test_recorded_reference_states_are_the_study_s() -> None:
    for name, expected_seed in (('n2_1.10', 'hf'), ('n2_2.50', 'hf'), ('fe2s2', 'af')):
        names = ss.reference_names(systems.SYSTEMS[name])
        assert names[:3] == ['squad_round_1', 'squad_round_2', 'squad_round_3']
        assert all(n.startswith(f'hci_{expected_seed}_iteration_') for n in names[3:]) and len(names) == 6
        assert all((name, n) in ss.RECORDED_SECONDS for n in names)


@needs_recorded_results
def test_fe2s2_ranking_numbers_of_the_readme() -> None:
    table = ss.ranking_table(('fe2s2',)).set_index('reference')
    squad = table.loc[['SQuAD round 1', 'SQuAD round 2', 'SQuAD round 3']]
    assert np.allclose(squad.hci_score_captured, [0.990, 0.954, 0.752], atol=6e-4)           # 99 / 95 / 75 %
    assert np.allclose(squad.hci_score_recall, [0.62, 0.55, 0.40], atol=6e-3)
    assert np.allclose(squad.coupling_magnitude_captured, [0.999, 0.998, 0.992], atol=6e-4)  # |sum| 99.2-99.9 %
    assert (table.en_pt2_captured > 0.9995).all()                                            # EN-PT2 100 %
    iterates = table.loc[['singlet HCI (AF seed) it. 1', 'singlet HCI (AF seed) it. 2', 'singlet HCI (AF seed) it. 3']]
    assert np.allclose(iterates.hci_score_captured, [0.935, 0.621, 0.200], atol=6e-4)        # 94 / 62 / 20 %
    assert np.allclose(iterates.coupling_magnitude_captured, [0.999, 0.966, 0.882], atol=6e-4)


@needs_recorded_results
def test_n2_hci_score_is_nearly_exact_from_squad_states_and_degrades_at_the_third_iterate() -> None:
    table = ss.ranking_table(('n2_1.10', 'n2_2.50'))
    squad = table[table.reference.str.startswith('SQuAD')]
    assert (squad.hci_score_captured > 0.97).all()
    third = table[table.reference.str.endswith('it. 3')].set_index('system')
    assert abs(third.loc['n2_1.10', 'hci_score_captured'] - 0.502) < 1e-3
    assert abs(third.loc['n2_2.50', 'hci_score_captured'] - 0.982) < 1e-3


@needs_recorded_results
def test_matched_step_table_has_the_recorded_squad_round_and_cipsi_gap_on_fe2s2() -> None:
    table = ss.matched_step_table(('fe2s2',)).set_index('reference')
    assert abs(table.loc['SQuAD round 2', 'squad_next_round_mha'] - 0.395) < 5e-4
    assert abs(table.loc['SQuAD round 2', 'hci_score_completed_mha'] - 0.489) < 5e-4
    assert abs(table.loc['SQuAD round 2', 'en_pt2_completed_mha'] - 0.329) < 5e-4
    assert (table.loc[table.index.str.startswith('SQuAD'), 'en_pt2_completed_mha'] < table.loc[table.index.str.startswith('SQuAD'), 'hci_score_completed_mha']).all()


@needs_recorded_results
def test_trajectory_table_and_reference_scores_have_one_row_per_state_and_candidate() -> None:
    system = systems.SYSTEMS['n2_1.10']
    trajectories = ss.trajectory_table(system)
    assert set(trajectories.trajectory) >= {'squad', 'hci_hf_singlet_completed', 'cipsi_hf_singlet_completed'}
    squad = trajectories[trajectories.trajectory == 'squad']
    assert len(squad) == 56 and squad.determinants.iloc[-1] == 6165
    scores = ss.reference_scores_table(system, 'squad_round_1')
    assert len(scores) == 5799 and (scores.exact_single_lowering >= 0).all()


@needs_recorded_results
def test_figures_are_drawn_from_the_cache() -> None:
    figure = ss.figure_ranking_summary()
    assert len(figure.axes) == 3
    assert len(ss.figure_selection_curves(systems.SYSTEMS['n2_1.10']).axes) >= 6
    assert len(ss.figure_pairs().axes) >= 9
