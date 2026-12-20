"""notebooks/but_why/direct_selection.py on H2O (6o, 8e, 225 determinants); recorded results checked when cached."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / 'notebooks'))

from but_why import direct_selection as ds  # noqa: E402
from but_why import selection_scores as ss  # noqa: E402
from but_why import systems  # noqa: E402

H2O = REPO / 'hamiltonians/H2O_Symmetric_stretches/h2o_0_96_ccpvdz_6o8e_FCIDUMP'
RECORDED_FOLDER = systems.CACHE / 'direct_selection'
needs_recorded_results = pytest.mark.skipif(not (RECORDED_FOLDER / 'fe2s2_rep1.json').exists(),
                                            reason='recorded results not copied to CACHE/direct_selection (ds.install_recorded_results())')
HARTREE_FOCK_STRING = 0b1111          # orbitals 0-3 doubly occupied


@pytest.fixture(scope='module')
def h2o_space() -> ss.FciSpace:
    return ss.build_fci_space(str(H2O), nelec=(4, 4))


@pytest.fixture(scope='module')
def growth(h2o_space: ss.FciSpace) -> ss.Trajectory:
    """Completed singlet growth from HF: sets of whole configurations, each state the previous set plus its additions."""
    seed = ss.fci_indices(h2o_space, np.array([HARTREE_FOCK_STRING]), np.array([HARTREE_FOCK_STRING]))
    return ss.grow(h2o_space, 'test', seed, ss.cipsi_chooser([4, 10, 30]), complete=True)


@pytest.fixture(scope='module')
def squad_like_run(h2o_space: ss.FciSpace, growth: ss.Trajectory) -> dict[str, np.ndarray]:
    """The arrays of a SQuAD round_psi0 file for the growth: one bag, a state per round, every addition 'drawn'."""
    states = growth.states
    bag = states[-1].indices
    sizes = [len(s.indices) for s in states]
    first_drawn = np.concatenate([np.full(sizes[0], 1)] + [np.full(b - a, k + 2) for k, (a, b) in enumerate(zip(sizes[:-1], sizes[1:]))])
    run = {'round': np.arange(1, len(states) + 1), 'bag_size': np.array(sizes), 'energy': np.array([s.energy for s in states]),
           'alpha_strings': h2o_space.alpha[bag], 'beta_strings': h2o_space.beta[bag], 'first_drawn_round': first_drawn}
    run.update({f'coefficients_round{k + 1}': s.vector for k, s in enumerate(states)})
    return run


def dense_en_pt2(space: ss.FciSpace, state: ss.State) -> np.ndarray:
    """EN-PT2 of every determinant outside the state, 0 for those inside or without a positive denominator (dense H)."""
    dense = space.hamiltonian.toarray()
    coupling = dense[state.indices].T @ state.vector
    denominator = np.diag(dense) - (state.energy - space.ecore)
    value = np.where(denominator > ds.DENOMINATOR_GUARD_HA, coupling ** 2 / np.where(denominator > 0, denominator, 1.0), 0.0)
    value[state.indices] = 0.0
    value[np.abs(coupling) <= ds.RESIDUAL_ZERO_HA] = 0.0
    return value


def test_ranking_is_the_dense_en_pt2_order(h2o_space: ss.FciSpace, growth: ss.Trajectory) -> None:
    state = growth.states[1]
    coupling = np.asarray(h2o_space.hamiltonian[state.indices].T @ state.vector).ravel()
    order, en_pt2, count = ds.en_pt2_order(h2o_space, state.indices, state.energy, coupling)
    expected = dense_en_pt2(h2o_space, state)
    assert np.allclose(en_pt2, expected, atol=1e-13)
    assert count == len(order) == int((expected > 0).sum())
    assert np.all(np.diff(en_pt2[order]) <= 0)                            # best first
    assert not np.isin(order, state.indices).any()


def test_candidates_below_the_state_energy_are_left_out(h2o_space: ss.FciSpace) -> None:
    top = int(np.argmax(h2o_space.diagonal))                              # a state above most of the determinants it connects to
    indices, vector, energy = np.array([top]), np.array([1.0]), float(h2o_space.diagonal[top] + h2o_space.ecore)
    coupling = np.asarray(h2o_space.hamiltonian[indices].T @ vector).ravel()
    order, en_pt2, count = ds.en_pt2_order(h2o_space, indices, energy, coupling)
    connected = np.setdiff1d(np.flatnonzero(np.abs(coupling) > ds.RESIDUAL_ZERO_HA), indices)
    below = connected[h2o_space.diagonal[connected] <= h2o_space.diagonal[top] + ds.DENOMINATOR_GUARD_HA]
    assert len(below) > 0 and len(order) < len(connected)                  # intruders exist and are dropped
    assert not np.isin(order, below).any() and (en_pt2[below] == 0).all()
    assert count == len(order) and (en_pt2[order] > 0).all()


def test_a_step_adds_whole_configurations_within_the_requested_count(h2o_space: ss.FciSpace, growth: ss.Trajectory) -> None:
    state = growth.states[1]
    order = ds.ranked_candidates(h2o_space, state.indices, state.energy, state.vector)
    groups = ds.configurations_by_best_member(h2o_space, order, state.indices)
    sizes = np.array([len(g) for g in groups])
    totals = np.cumsum(sizes)
    k = int(np.flatnonzero(sizes[2:] >= 2)[0]) + 2                        # a configuration with at least two new determinants
    under, over = ds.direct_selection_step(h2o_space, state.indices, state.energy, state.vector, int(totals[k - 1]))
    assert len(under) == len(over) == totals[k - 1]                       # a count reached exactly: both brackets agree
    under, over = ds.direct_selection_step(h2o_space, state.indices, state.energy, state.vector, int(totals[k - 1]) + 1)
    assert len(under) == totals[k - 1] and len(over) == totals[k]         # at most the count, at least the count
    assert not np.isin(under, state.indices).any()
    grown = np.concatenate([state.indices, over])
    assert len(np.unique(grown)) == len(grown)
    for configuration in np.unique(h2o_space.configuration[grown]):       # every configuration complete
        assert np.isin(h2o_space.configuration_members[configuration], grown).all()
    energy, _, spin = ss.solve_lowest(h2o_space, grown, singlet=True)
    assert spin < 1e-9 and energy < state.energy


def test_a_step_asked_for_more_than_exists_adds_every_candidate(h2o_space: ss.FciSpace, growth: ss.Trajectory) -> None:
    state = growth.states[1]
    order = ds.ranked_candidates(h2o_space, state.indices, state.energy, state.vector)
    everything = len(np.concatenate(ds.configurations_by_best_member(h2o_space, order, state.indices)))
    under, over = ds.direct_selection_step(h2o_space, state.indices, state.energy, state.vector, 10 * everything)
    assert len(under) == len(over) == everything


def test_restricting_to_sectors_never_adds_a_determinant_outside_them(h2o_space: ss.FciSpace, growth: ss.Trajectory) -> None:
    state = growth.states[1]
    open_shell = (h2o_space.alpha ^ h2o_space.beta).astype(np.int64)
    ranked = ds.ranked_candidates(h2o_space, state.indices, state.energy, state.vector)
    allowed = {int(m) for m in open_shell[ranked][:10]}
    assert 1 < len(allowed) < len(np.unique(open_shell[ranked]))          # a proper subset of the candidates' sectors
    free_under, free_over = ds.direct_selection_step(h2o_space, state.indices, state.energy, state.vector, 10_000)
    assert not np.isin(open_shell[free_over], list(allowed)).all()        # the unrestricted step does leave the sectors
    for count in (60, 10_000):
        under, over = ds.direct_selection_step(h2o_space, state.indices, state.energy, state.vector, count, allowed)
        assert len(over) > 0 and len(under) <= count
        assert np.isin(open_shell[under], list(allowed)).all() and np.isin(open_shell[over], list(allowed)).all()
    assert np.isin(ds.ranked_candidates(h2o_space, state.indices, state.energy, state.vector, allowed), ranked).all()
    nothing_under, nothing_over = ds.direct_selection_step(h2o_space, state.indices, state.energy, state.vector, count, set())
    assert len(nothing_under) == len(nothing_over) == 0


def test_residual_classes_follow_the_hamiltonian_connections(h2o_space: ss.FciSpace) -> None:
    ground = ss.fci_indices(h2o_space, np.array([HARTREE_FOCK_STRING]), np.array([HARTREE_FOCK_STRING]))
    single = ss.fci_indices(h2o_space, np.array([0b10111]), np.array([HARTREE_FOCK_STRING]))      # an excited parent with zero weight
    indices = np.concatenate([ground, single])
    vector = np.array([1.0, 0.0])
    terms = ds.residual_terms(h2o_space, indices, vector)
    outside = np.setdiff1d(np.arange(len(h2o_space.diagonal)), indices)
    kinds = ds.classify_residuals(terms, outside)
    dense = h2o_space.hamiltonian.toarray()
    from_ground, from_single = dense[ground[0], outside], dense[single[0], outside]
    assert (kinds[np.abs(from_ground) > 1e-9] == 0).all()                  # the weighted parent connects: nonzero r_a
    tiny = (from_ground != 0) & (np.abs(from_ground) <= ds.RESIDUAL_ZERO_HA)
    assert tiny.any() and (kinds[tiny] == 3).all()                         # connected, but r_a is zero: cancellation
    only_single = (from_ground == 0) & (from_single != 0)
    neither = (from_ground == 0) & (from_single == 0)
    assert only_single.any() and neither.any()
    assert (kinds[only_single] == 2).all()                                 # only the zero-weight parent connects
    assert (kinds[neither] == 1).all()                                     # no connection to the set


def test_the_matched_step_study_on_a_small_stored_run(h2o_space: ss.FciSpace, squad_like_run: dict[str, np.ndarray]) -> None:
    result = ds.run_direct_selection(h2o_space, squad_like_run)
    assert [r['round'] for r in result['rounds']] == [1, 2, 3]
    for record in result['rounds']:
        assert abs(record['squad_next_energy'] - record['squad_next_energy_stored']) < 1e-9
        assert record['direct_added_under'] <= record['squad_added'] <= record['direct_added_over']
        assert record['direct_energy_under'] >= h2o_space.fci_energy - 1e-9 and record['squad_next_energy'] >= h2o_space.fci_energy - 1e-9
        assert sum(record['drawn_classes'].values()) == record['squad_drawn_new'] == record['squad_added']
        assert record['groups']['both']['drawn'] == record['squad_drawn_new']
        assert record['total_en_pt2_ha'] > 0                              # r_a^2 / (H_aa - E_0) over the trusted candidates
    trajectory = result['trajectory']
    assert all(step['dets'] <= target for step, target in zip(trajectory['direct'], trajectory['squad_sizes'][1:]))
    json.dumps(result)                                                     # everything is plain JSON


def test_the_sector_restricted_arm_stays_in_the_sectors_of_each_round(h2o_space: ss.FciSpace, squad_like_run: dict[str, np.ndarray]) -> None:
    bag = ss.fci_indices(h2o_space, squad_like_run['alpha_strings'], squad_like_run['beta_strings'])
    open_shell = (h2o_space.alpha ^ h2o_space.beta).astype(np.int64)
    masks = {int(m) for m in open_shell[bag]}
    result = ds.run_sector_restricted(h2o_space, squad_like_run, lambda round_number: masks)
    assert [s['round'] for s in result['sector_restricted_one_step']] == [1, 2, 3]
    assert all(s['restricted_added_under'] <= s['squad_added'] for s in result['sector_restricted_one_step'])
    assert all(t['dets'] <= t['target_dets'] for t in result['sector_restricted_trajectory'])
    assert all(t['energy'] >= h2o_space.fci_energy - 1e-9 for t in result['sector_restricted_trajectory'])
    json.dumps(result)


def test_the_sector_enumeration_holds_the_squad_set_and_never_a_higher_energy(h2o_space: ss.FciSpace,
                                                                             squad_like_run: dict[str, np.ndarray]) -> None:
    bag = ss.fci_indices(h2o_space, squad_like_run['alpha_strings'], squad_like_run['beta_strings'])
    open_shell = (h2o_space.alpha ^ h2o_space.beta).astype(np.int64)
    masks = {int(m) for m in open_shell[bag]}
    result = ds.run_sector_enumeration(h2o_space, squad_like_run, lambda round_number: masks)
    for step in result['steps']:
        assert step['squad_dets_outside_these_sectors'] == 0
        assert step['enumeration_dets'] >= step['squad_dets']
        assert step['enumeration_error_mha'] <= step['squad_error_mha'] + 1e-9          # a superset cannot be worse
        assert sum(c['squad_dets'] for c in step['by_seniority'].values()) == step['squad_dets']


def test_the_seniority_arm_profiles_squad_and_hci_sets(h2o_space: ss.FciSpace, squad_like_run: dict[str, np.ndarray]) -> None:
    bag = ss.fci_indices(h2o_space, squad_like_run['alpha_strings'], squad_like_run['beta_strings'])
    masks = {int(m) for m in (h2o_space.alpha ^ h2o_space.beta)[bag]}
    string = np.array([HARTREE_FOCK_STRING], dtype=np.uint64)
    result = ds.run_seniority_against_hci(h2o_space, squad_like_run, masks, (1e-3,), string, string)
    assert set(result) == {'squad', 'hci_0.001_plain', 'hci_0.001_completed_singlet'}
    assert result['squad']['dets'] == len(bag) == sum(p['dets'] for p in result['squad']['profile'].values())
    for name in ('hci_0.001_plain', 'hci_0.001_completed_singlet'):
        entry = result[name]
        assert entry['dets'] == sum(p['dets'] for p in entry['profile'].values()) and entry['error_mha'] > -1e-6
        assert entry['overlap_with_squad'] <= min(entry['dets'], len(bag))
        assert entry['sen4_in_squad_set'] <= entry['sen4_in_squad_admitted_sectors'] <= entry['profile'][4]['dets']
    json.dumps(result)


def test_the_cipsi_arm_doubles_and_stops_at_the_first_set_of_the_stop_size(h2o_space: ss.FciSpace) -> None:
    string = np.array([HARTREE_FOCK_STRING], dtype=np.uint64)
    steps = ds.run_cipsi_arm(str(H2O), string, string, stop_size=40)
    dets = [s['dets'] for s in steps]
    assert dets[0] == 1 and dets[-1] >= 40 and all(d < 40 for d in dets[:-1])
    largest_configuration = max(len(members) for members in h2o_space.configuration_members)
    assert all(0 < after - before <= max(before, largest_configuration) for before, after in zip(dets[:-1], dets[1:]))
    energies = [s['energy'] for s in steps]
    assert all(later <= earlier + 1e-10 for earlier, later in zip(energies, energies[1:]))
    assert energies[-1] >= h2o_space.fci_energy - 1e-9


def test_seed_strings_are_the_hartree_fock_determinant_and_the_two_neel_determinants() -> None:
    alpha, beta = ds.seed_strings('hf')
    assert alpha.tolist() == beta.tolist() == [31]
    alpha, beta = ds.seed_strings('af')
    assert sorted(zip(alpha.tolist(), beta.tolist())) == [(31, 992), (992, 31)]    # aaaaabbbbb and bbbbbaaaaa


@pytest.fixture
def temporary_cache(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    monkeypatch.setattr(systems, 'CACHE', tmp_path)
    return tmp_path / ds.DIRECTORY


def test_cached_json_computes_once(temporary_cache: Path) -> None:
    calls = []
    compute = lambda: calls.append(1) or {'value': 1.5, 'nested': {'a': [1, 2]}}
    assert ds.cached_json('example', compute) == ds.cached_json('example', compute) == {'value': 1.5, 'nested': {'a': [1, 2]}}
    assert len(calls) == 1 and (temporary_cache / 'example.json').exists()


def test_install_recorded_results_copies_without_overwriting(temporary_cache: Path, tmp_path: Path) -> None:
    source = tmp_path / 'source'
    source.mkdir()
    name = ds.RECORDED_RESULT_NAMES[0]
    (source / name).write_text('{"a": 1}')
    (source / 'n2_14o_1.10_rep1.json').write_text('{}')                  # a 14-orbital file is not a 10-orbital result
    assert [p.name for p in ds.install_recorded_results(source)] == [name]
    (temporary_cache / name).write_text('{"a": 2}')
    assert ds.install_recorded_results(source) == []
    assert json.loads((temporary_cache / name).read_text()) == {'a': 2}


def test_the_readers_parse_a_cached_result(temporary_cache: Path, h2o_space: ss.FciSpace, squad_like_run: dict[str, np.ndarray]) -> None:
    result = {'system': 'n2_1_10', 'replicate': 1, **ds.run_direct_selection(h2o_space, squad_like_run)}
    temporary_cache.mkdir(parents=True)
    (temporary_cache / 'n2_1_10_rep1.json').write_text(json.dumps(result))
    names = ('n2_1.10',)
    matched = ds.matched_step_table(names)
    assert matched['round'].tolist() == [1, 2, 3]
    first = result['rounds'][0]
    assert matched.squad_added[0] == first['squad_added'] and matched.direct_added_at_most[0] == first['direct_added_under']
    assert abs(matched.squad_mha[0] - 1e3 * (first['squad_next_energy'] - result['fci_energy'])) < 1e-9
    every_round = ds.every_round_table(names)
    assert every_round.rounds[0] == 3 and every_round.squad_final_dets[0] == result['trajectory']['squad_sizes'][-1]
    assert every_round.direct_trajectory_dets[0] == result['trajectory']['direct'][-1]['dets']
    drawn = ds.drawn_residual_table(names)
    assert drawn.drawn_new[0] == sum(r['squad_drawn_new'] for r in result['rounds'])
    assert len(ds.group_energy_table(names)) == sum(r['groups']['zero_residual']['drawn'] > 0 for r in result['rounds'])
    work = ds.classical_work_table(names)
    assert work.candidates_scored_max[0] >= work.candidates_scored_median[0] > 0


@needs_recorded_results
def test_recorded_headline_numbers_of_the_readme() -> None:
    table = ds.every_round_table().set_index('system')
    assert (table.loc['n2_1.10', 'direct_trajectory_dets'], table.loc['n2_1.10', 'squad_final_dets']) == (6162, 6165)
    assert round(table.loc['n2_1.10', 'direct_trajectory_mha'], 4) == 0.0047 and round(table.loc['n2_1.10', 'squad_final_mha'], 3) == 0.140
    assert (table.loc['n2_2.50', 'direct_trajectory_dets'], table.loc['n2_2.50', 'squad_final_dets']) == (6789, 6804)
    assert round(table.loc['n2_2.50', 'direct_trajectory_mha'], 3) == 0.011 and round(table.loc['n2_2.50', 'squad_final_mha'], 3) == 0.556
    assert (table.loc['fe2s2', 'direct_trajectory_dets'], table.loc['fe2s2', 'squad_final_dets']) == (18688, 18700)
    assert round(table.loc['fe2s2', 'direct_trajectory_mha'], 3) == 0.046 and round(table.loc['fe2s2', 'squad_final_mha'], 3) == 0.098
    assert table.rounds_direct_lower.tolist() == [54, 25, 6] and table.rounds.tolist() == [54, 25, 12]
    enumeration = ds.sector_enumeration_table().iloc[-1]
    assert (enumeration.enumeration_dets, enumeration.squad_dets) == (18772, 18700)
    assert round(enumeration.enumeration_error_mha, 4) == 0.0965 and round(enumeration.squad_error_mha, 3) == 0.098


@needs_recorded_results
def test_recorded_final_points_and_hci_profile() -> None:
    final = ds.final_points_table().set_index(['system', 'arm'])
    assert round(final.loc[('n2_1.10', 'direct_squad_sectors_only'), 'error_mha'], 4) == 0.0050
    assert final.loc[('n2_1.10', 'direct_squad_sectors_only'), 'determinants'] == 6143
    assert round(final.loc[('fe2s2', 'direct_squad_sectors_only'), 'error_mha'], 4) == 0.0965
    profile = ds.seniority_against_hci_table().set_index('set')
    assert profile.loc['squad', 'determinants'] == 18700 and profile.loc['squad', 'dets_sen4'] == 3048
    assert profile.loc['hci_7e-05_completed_singlet', 'determinants'] == 24668


@needs_recorded_results
def test_the_figure_has_the_three_systems_with_their_curves() -> None:
    figure = ds.figure_trajectories()
    assert len(figure.axes) == 3
    for axis in figure.axes:
        labels = [line.get_label() for line in axis.get_lines()]
        assert {'SQuAD', 'direct EN-PT2, any sector', "direct EN-PT2, SQuAD's sectors only"} <= set(labels)
        assert any(label.startswith('CIPSI') for label in labels) and any(label.startswith('HCI') for label in labels)
        assert axis.get_xscale() == axis.get_yscale() == 'log'
