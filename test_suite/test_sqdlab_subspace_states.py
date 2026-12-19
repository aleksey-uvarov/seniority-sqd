"""sqdlab.subspace_states (fidelity, the expected subspace energy of a round), sqdlab.ucsf_states (rebuilding a run's sampled states)
and the round-score tables of sqdlab.rounds.

Checked:
- the phase map: PyCI's alpha-then-beta determinants go into PySCF's CI layout without a sign change (H4 FCI, determinant by
  determinant against PySCF's own solve, and by energy), and a wrong map (the interleaved phases) fails the energy check;
- the rotation direction: with integrals U^T h U, the rotated ground state carried by U is the frame's ground state, by U^T it is not;
- fidelity and captured weight on a projected FCI vector (F = W) and a perturbed one (F < W);
- the inclusion probabilities against hand values, a zero-shot and a certain draw, and the expected lowering and new-determinant
  count against a simulation of the draws, with and without spin completion;
- on a real run (skipped without its data): the states rebuilt from the caches give the realized new determinants to within
  the model's spread, with the rebuild cache hit for every round.
"""
import glob
import json
import os

import numpy as np
import pandas as pd
import pytest

from sqdlab import subspace_states as kernel

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BENCH_H4 = os.path.join(ROOT, 'benchmark_parallelizations', 'bench_h4.fcidump')


@pytest.fixture(scope='module')
def h4():
    if not os.path.exists(BENCH_H4):
        pytest.skip('H4 benchmark FCIDUMP not present')
    import pyci
    from pyscf import fci
    from pyscf.tools import fcidump
    ham = pyci.hamiltonian(BENCH_H4)
    wfn = pyci.fullci_wfn(ham.nbasis, 2, 2)
    wfn.add_all_dets()
    energies, vectors = pyci.sparse_op(ham, wfn).solve(n=1, tol=1e-12)
    dets = wfn.to_det_array()
    data = fcidump.read(BENCH_H4, verbose=False)
    energy, civec = fci.direct_spin1.FCI().kernel(data['H1'], data['H2'], 4, (2, 2), tol=1e-12)
    return dict(alpha=dets[:, 0, 0], beta=dets[:, 1, 0], pyci=vectors[0], E=float(energies[0]), pyscf=civec.ravel(),
                E_pyscf=float(energy) + data['ECORE'], hamiltonian=kernel.FullSpaceHamiltonian.from_fcidump(BENCH_H4, (2, 2)))


def test_pyci_determinants_go_into_pyscf_layout_without_a_sign_change(h4):
    addresses = kernel.string_addresses(h4['alpha'], h4['beta'], 4, (2, 2))
    mapped = kernel.embed(h4['pyci'], addresses, h4['hamiltonian'].size)
    assert h4['E'] == pytest.approx(h4['E_pyscf'], abs=1e-10)
    sign = np.sign(np.vdot(mapped, h4['pyscf']))                 # one global sign between the two solves
    assert np.abs(mapped * sign - h4['pyscf']).max() < 1e-8       # determinant by determinant
    assert h4['hamiltonian'].energy(mapped) == pytest.approx(h4['E'], abs=1e-10)
    assert kernel.fidelity(mapped, h4['pyscf']) == pytest.approx(1.0, abs=1e-12)


def test_a_wrong_phase_map_fails_the_energy_check(h4):
    import main as M
    import utils_sample_reallocation_optimized as sampler
    occupations = np.array([M.ab_bitstrings_to_spinorb(int(a), int(b), 4) for a, b in zip(h4['alpha'], h4['beta'])], dtype=float)
    phases = sampler.pyci_to_interleaved_phase(occupations)
    assert (phases < 0).any()
    wrong = kernel.embed(h4['pyci'] * phases, kernel.string_addresses(h4['alpha'], h4['beta'], 4, (2, 2)), h4['hamiltonian'].size)
    assert abs(h4['hamiltonian'].energy(wrong) - h4['E']) > 1e-4


def test_occupation_strings_invert_interleaved_occupations():
    from sqdlab.ucsf_states import interleaved_occupations
    alpha, beta = np.array([0b0011, 0b0101], dtype=np.uint64), np.array([0b0110, 0b0011], dtype=np.uint64)
    a, b = kernel.occupation_strings(interleaved_occupations(alpha, beta, 4))
    assert a.tolist() == [3, 5] and b.tolist() == [6, 3]


def test_the_rotated_ground_state_carried_by_u_is_the_frames(h4):
    from pyscf import ao2mo, fci
    from pyscf.tools import fcidump
    from scipy.linalg import expm
    data = fcidump.read(BENCH_H4, verbose=False)
    generator = np.random.default_rng(7).normal(size=(4, 4))
    U = expm(generator - generator.T)                     # rotated orbital j = sum_p U[p, j] phi_p; integrals U^T h U (main.py's rotation)
    h1 = U.T @ data['H1'] @ U
    eri = ao2mo.incore.full(ao2mo.restore(1, data['H2'], 4), U, compact=False).reshape(4, 4, 4, 4)
    energy, rotated = fci.direct_spin1.FCI().kernel(h1, eri, 4, (2, 2), tol=1e-12)
    assert float(energy) + data['ECORE'] == pytest.approx(h4['E'], abs=1e-9)        # an orbital rotation leaves FCI unchanged
    carried = kernel.orbital_rotation(rotated.ravel(), U, 4, (2, 2))
    assert h4['hamiltonian'].energy(carried) == pytest.approx(h4['E'], abs=1e-9)
    assert kernel.fidelity(carried, h4['pyscf']) == pytest.approx(1.0, abs=1e-10)
    backwards = kernel.orbital_rotation(h4['pyscf'], U.T, 4, (2, 2))       # the frame ground state over rotated determinants
    assert kernel.fidelity(backwards, rotated.ravel()) == pytest.approx(1.0, abs=1e-10)
    assert abs(h4['hamiltonian'].energy(kernel.orbital_rotation(rotated.ravel(), U.T, 4, (2, 2))) - h4['E']) > 1e-4


def test_fidelity_equals_the_captured_weight_only_for_the_projected_reference(h4):
    reference = h4['pyscf']
    kept = np.argsort(-np.abs(reference))[:10]
    projected = kernel.embed(reference[kept], kept, len(reference))
    weight = kernel.captured_weight(kept, reference)
    assert 0 < weight < 1
    assert kernel.fidelity(projected, reference) == pytest.approx(weight, abs=1e-12)
    perturbed = projected.copy()
    perturbed[kept[-1]] *= -3
    assert kernel.fidelity(perturbed, reference) < weight


def test_inclusion_probabilities_by_hand():
    states = [(np.array([0, 2]), np.array([.3, .7]), 2)]
    alone = kernel.inclusion_probabilities(states, 6)
    assert alone == pytest.approx([1 - .7 ** 2, 0, 1 - .3 ** 2, 0, 0, 0])
    configurations = np.array([0, 0, 1, 1, 2, 2])
    whole = kernel.inclusion_probabilities(states, 6, configurations)
    assert whole == pytest.approx([1 - .7 ** 2] * 2 + [1 - .3 ** 2] * 2 + [0, 0])
    shared = kernel.inclusion_probabilities(states + [(np.array([1]), np.array([1.0]), 1)], 6, configurations)
    assert shared[:2] == pytest.approx([1.0, 1.0])            # a certain draw: no NaN from log(0)
    unfunded = kernel.inclusion_probabilities(states + [(np.array([4]), np.array([1.0]), 0)], 6, configurations)
    assert np.isfinite(unfunded).all() and unfunded[4:] == pytest.approx([0, 0])


@pytest.mark.parametrize('spin_completion', [False, True])
def test_expected_lowering_and_new_determinants_match_a_simulation_of_the_draws(spin_completion):
    rng = np.random.default_rng(3)
    size = 40
    configurations = np.repeat(np.arange(size // 2), 2) if spin_completion else None
    previous = np.zeros(size, dtype=bool)
    previous[[0, 1, 10, 11]] = True
    outside = ~previous
    lowering = kernel.first_order_lowering(rng.normal(size=size) * .1, rng.uniform(1, 3, size=size), 0.0, outside)
    assert (lowering[outside] < 0).all() and (lowering[previous] == 0).all()
    states = [(np.arange(0, 20), rng.dirichlet(np.ones(20)), 15), (np.arange(20, 40, 2), rng.dirichlet(np.ones(10)), 4)]
    inclusion = kernel.inclusion_probabilities(states, size, configurations)
    lowered, counts = [], []
    for _ in range(20000):
        new = np.zeros(size, dtype=bool)
        for addresses, probabilities, shots in states:
            new[addresses[rng.choice(len(addresses), size=shots, p=probabilities)]] = True
        if spin_completion:
            new = np.isin(configurations, configurations[new])
        new &= outside
        lowered.append(lowering[new].sum())
        counts.append(new.sum())
    result = kernel.expected_round_energy(energy_before=0.0, energy_after=-1.0, lowering=lowering, inclusion=inclusion,
                                          outside=outside, new=new, configurations=configurations)
    assert result['expected_first_order_lowering'] == pytest.approx(np.mean(lowered), abs=4 * np.std(lowered) / np.sqrt(len(lowered)))
    assert result['expected_new_determinants'] == pytest.approx(np.mean(counts), abs=4 * np.std(counts) / np.sqrt(len(counts)))
    assert result['first_order_sd'] >= .95 * np.std(lowered)       # independent configurations: never below the true spread
    assert result['expected_energy'] == pytest.approx(-1.0 + result['expected_first_order_lowering'] - lowering[new].sum())
    assert result['new_determinants_without_probability'] == 0
    with pytest.raises(ValueError, match='previous bag'):
        kernel.expected_round_energy(energy_before=0.0, energy_after=-1.0, lowering=lowering, inclusion=inclusion,
                                     outside=outside, new=previous, configurations=configurations)


def test_rotation_tokens_follow_main_py():
    from sqdlab.round_states import rotation_token
    assert rotation_token('analytical_max20') == 'rotated_analytical_mm20'
    assert rotation_token('none') == 'unrotated' and rotation_token(float('nan')) == 'unrotated'


def test_round_score_statistics_and_histogram():
    from sqdlab.rounds import score_histogram, score_statistics
    history = pd.DataFrame({'round': [1, 1, 2, 2, 2], 'uid': list('abcab'),
                            'score': [np.nan, np.nan, 1e-3, 3e-3, np.nan],
                            'admission_support_residual_norm': [np.nan, np.nan, 0.0, 2e-6, 4e-7],
                            'admission_two_state_energy_lowering': [np.nan, np.nan, 0.0, 1e-8, 1e-9]})
    stats = score_statistics(history).set_index('score')
    assert set(stats['round']) == {2}
    assert stats.loc['score', 'n_states'] == 2 and stats.loc['score', 'mean'] == pytest.approx(2e-3) and stats.loc['score', 'std'] == pytest.approx(np.std([1e-3, 3e-3], ddof=1))
    assert stats.loc['admission_support_residual_norm', ['n_states', 'n_zero']].tolist() == [3, 1]
    assert stats.loc['admission_support_residual_norm', 'median'] == pytest.approx(4e-7)
    histogram = score_histogram(history)
    dres = histogram[histogram.score == 'admission_support_residual_norm']
    assert dres['count'].sum() == 3 and dres.log10_low.min() <= -30 < dres.log10_high.min()      # the exact zero sits at the floor
    assert dres.loc[dres.log10_low >= -6, 'count'].sum() == 1                                     # one score above 1e-6


def test_config_refuses_a_non_boolean_state_flag():
    from sqdlab.config import ConfigError, _check_analysis
    with pytest.raises(ConfigError, match='subspace_state_analyses'):
        _check_analysis({'diagnostics': {'subspace_state_analyses': 'yes'}}, set(), set())
    _check_analysis({'diagnostics': {'subspace_state_analyses': True}}, set(), set())


# the final study's run of 2026-11-18 (pi/5 cap, Fermi-distance order, states built at admission), not the pi/4 rerun of 2026-10-24 whose
# UCSF cache entries were moved to quarantine (bug ledger O-53)
RERUN_CELL = os.path.join(ROOT, 'experiments', 'N2_14o_sweep_final_improved_supercharged_end_to_end_2026-11-18',
                          'n2_14o_window0-13_final_improved_supercharged_end_to_end_HF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20_spin_'
                          'admission_Dres_1e-6_states_built_at_admission', '2.50', 'replicate_1', 'en', 'Results_2.50A_stretch')
ROUNDS = 5


def test_rebuilt_states_of_a_real_run_give_its_new_determinants():
    """N2 (10e,14o) 2.50 A, 1e7 shots, R = 5, psi_0 angles capped at pi/5: the states rebuilt from the caches reproduce the round's draws."""
    # the folder also holds other budgets' reruns (seed 1 at 1e8 since 2026-10-25): every file is picked by its shots
    files = glob.glob(os.path.join(RERUN_CELL, f'round_psi0_*_shots10000000_*rounds{ROUNDS}_*.npz'))
    records = [r for path in glob.glob(os.path.join(RERUN_CELL, 'param_sweep_results*sampleonly*.jsonl')) for r in map(json.loads, open(path))
               if r['config']['adaptive_n_rounds'] == ROUNDS and r['config']['shots'] == 10_000_000]
    if len(files) != 1 or len(records) != 1:
        pytest.skip('the 2026-11-18 N2 14o run is not on disk')
    from sqdlab.ucsf_states import RunStates
    config = records[0]['config']
    if not os.path.isdir(config['cache_dir']):
        pytest.skip('the run\'s UCSF cache is not on disk')
    exported = np.load(files[0])
    history = pd.read_csv(os.path.join(RERUN_CELL, os.path.basename(files[0]).replace('round_psi0_', 'round_history_', 1).replace('.npz', '.csv')))
    run_states = RunStates(config)
    states = run_states.round_states(exported, history)           # raises on any cache miss: the rebuild inputs are the run's bit for bit
    assert run_states.builder is not None and run_states.enrich_between_rounds
    hamiltonian = kernel.FullSpaceHamiltonian.from_fcidump(str(exported['fcidump']), (5, 5))
    addresses = kernel.string_addresses(exported['alpha_strings'], exported['beta_strings'], 14, (5, 5))
    configurations = kernel.configuration_index(14, (5, 5))
    for k, r in enumerate(exported['round'][1:], start=1):
        before, after = exported['bag_size'][k - 1], exported['bag_size'][k]
        shots = dict(zip(map(str, exported[f'active_uids_round{r}']), exported[f'active_shots_round{r}']))
        funded = []
        for uid, state in states[r].items():
            a, b = kernel.occupation_strings(np.array([np.asarray(o) for o in state[0]]))
            p = np.abs(np.asarray(state[2], dtype=float)) ** 2
            funded.append((kernel.string_addresses(a, b, 14, (5, 5)), p / p.sum(), int(shots[uid])))
        inclusion = kernel.inclusion_probabilities(funded, hamiltonian.size, configurations)
        outside = np.ones(hamiltonian.size, dtype=bool)
        outside[addresses[:before]] = False
        new = np.zeros(hamiltonian.size, dtype=bool)
        new[addresses[before:after]] = True
        result = kernel.expected_round_energy(energy_before=0.0, energy_after=0.0, lowering=np.zeros(hamiltonian.size), inclusion=inclusion,
                                              outside=outside, new=new, configurations=configurations)
        assert result['new_determinants_without_probability'] == 0
        assert abs(result['realized_new_determinants'] - result['expected_new_determinants']) < 3 * result['new_determinants_sd']


FERMI_ORDER_CELL = os.path.join(ROOT, 'experiments', 'final_policy_convergence_2026-11-16', 'iteration1_runs', 'end_to_end',
                                'tractable__fermi_level_distance', 'n2_10o', '2.50', 'replicate_1', 'en', 'Results_2.50A_stretch')


def test_rebuilt_states_of_a_run_with_another_pair_order_are_that_orders_states():
    """N2 (10e,10o) 2.50 A, 1e5 shots, R = 3, --ucsf_pair_excitation_order fermi_level_distance (bug ledger O-39): the cache key and
    the rebuild fingerprint carry the run's order, so every state is found and every drawn determinant has a nonzero amplitude in it.
    Without the order in the key the round-1 state is the default order's and the rebuilt ones are cache misses."""
    files = glob.glob(os.path.join(FERMI_ORDER_CELL, 'round_psi0_*_shots100000_*rounds3_*.npz'))
    records = [r for path in glob.glob(os.path.join(FERMI_ORDER_CELL, 'param_sweep_results*sampleonly*.jsonl')) for r in map(json.loads, open(path))
               if r['config']['adaptive_n_rounds'] == 3 and r['config']['shots'] == 100_000]
    if len(files) != 1 or len(records) != 1:
        pytest.skip('the 2026-11-17 Fermi-order run is not on disk')
    from sqdlab.ucsf_states import RunStates, StateCacheMiss, interleaved_occupations
    from utilcsf import occupation_decimals
    config = records[0]['config']
    assert config['ucsf_pair_excitation_order'] == 'fermi_level_distance'
    if not os.path.isdir(config['cache_dir']):
        pytest.skip('the run\'s UCSF cache is not on disk')
    exported = np.load(files[0])
    history = pd.read_csv(os.path.join(FERMI_ORDER_CELL, os.path.basename(files[0]).replace('round_psi0_', 'round_history_', 1).replace('.npz', '.csv')))
    states = RunStates(config).round_states(exported, history)    # raises on any cache miss
    decimals = occupation_decimals(interleaved_occupations(exported['alpha_strings'], exported['beta_strings'], int(exported['norb'])))
    for k, r in enumerate(int(r) for r in exported['round']):
        drawable = {int(d) for state in states[r].values() for d, c in zip(state[1], state[2]) if c != 0}
        new = decimals[int(exported['bag_size'][k - 1]) if k else 0:int(exported['bag_size'][k])]
        assert len(states[r]) == len(exported[f'active_uids_round{r}']) and all(int(d) in drawable for d in new)
    with pytest.raises(StateCacheMiss):       # the same run read as the default order: its rebuilt states are another entry's
        RunStates({**config, 'ucsf_pair_excitation_order': None}).round_states(exported, history)


def test_state_and_score_figures_are_one_per_round_count_with_every_stretch(tmp_path, monkeypatch):
    from test_suite.study_data import load_study_or_skip
    from sqdlab import figures_shared, figures_subspace_states_and_round_scores
    study = load_study_or_skip('studies/old_adhoc_and_neg/n2_14o_window0-13_end_to_end.toml')
    condition = next(iter(study.experiments))
    monkeypatch.setattr(figures_shared, '_STUDY', [study])        # emit's study, restored after the test (it names every file)
    cells = [dict(system=system, condition=condition, method='en', rounds=rounds, shots=shots, seed=seed, replicate=seed, amp_access=False,
                  sector_admission_scorer='support_residual_norm', sector_admission_threshold=1e-6, history_file=f'h_{system}_{rounds}_{shots}_{seed}')
             for system in ('1.10', '2.50') for rounds in (3, 5) for shots in (100000, 1000000) for seed in (2, 3)]
    fidelity = pd.DataFrame([{**c, 'state': 'round_psi0', 'round': r, 'infidelity': 10.0 ** -r} for c in cells for r in range(1, c['rounds'] + 1)]
                            + [{**c, 'state': 'final_after_rotation', 'round': np.nan, 'infidelity': 1e-6, 'energy_error': 1e-4} for c in cells])
    expected = pd.DataFrame([{**c, 'round': r, 'expected_error': 10.0 ** -r, 'energy_error': 1.1 * 10.0 ** -r, 'infidelity': 10.0 ** -r,
                              'energy': -1.0, 'expected_energy': -1.0 - 1e-5, 'first_order_sd': 1e-5, 'realized_first_order_error': 1e-3}
                             for c in cells for r in range(2, c['rounds'] + 1)])
    runs = pd.DataFrame([{'run': i, **c} for i, c in enumerate(cells)])         # the round tables carry the run id only (2026-10-26)
    statistics = pd.DataFrame([{'run': i, 'round': r, 'score': score, 'n_states': 10, 'mean': 1e-5, 'median': 1e-6, 'std': 1e-5}
                               for i, c in enumerate(cells) for r in range(2, c['rounds'] + 1) for score in ('score', 'admission_support_residual_norm')])
    histogram = pd.DataFrame([{'run': i, 'round': r, 'score': score, 'log10_low': low, 'log10_high': low + .25, 'count': 5}
                              for i, c in enumerate(cells) for r in range(2, c['rounds'] + 1) for low in (-8.0, -5.5)
                              for score in ('score', 'admission_support_residual_norm')])
    (tmp_path / 'csv').mkdir()
    for name, table in (('round_state_fidelity', fidelity), ('expected_subspace_energy', expected), ('round_score_statistics', statistics),
                        ('round_score_histogram', histogram), ('round_runs', runs)):
        table.to_csv(tmp_path / 'csv' / f'{name}.csv', index=False)
    selection = {'condition': [condition], 'method': ['en'], 'rounds': [3]}
    made = [*figures_subspace_states_and_round_scores.infidelity_by_round(study, tmp_path, selection), *figures_subspace_states_and_round_scores.expected_energy_by_round(study, tmp_path, selection),
            *figures_subspace_states_and_round_scores.infidelity_vs_expected_energy(study, tmp_path, selection),
            *figures_subspace_states_and_round_scores.round_score_statistics(study, tmp_path, selection), *figures_subspace_states_and_round_scores.round_score_distribution(study, tmp_path, selection)]
    names = {m.name: m for m in made}
    for family in ('infidelity_by_round', 'expected_energy_by_round', 'infidelity_vs_expected_energy', 'round_scores', 'round_score_distribution'):
        figures_of = {n for n in names if n.startswith(f'diagnostics/n2_14o10e_expandingsectors_{family}_rounds')}
        assert figures_of == {f'diagnostics/n2_14o10e_expandingsectors_{family}_rounds3_en_csf', f'diagnostics/n2_14o10e_expandingsectors_{family}_rounds5_en_csf'}, family
        for name in figures_of:          # every stretch in each figure, one round count each (owner, 2026-10-24)
            assert set(names[name].data.system) == {'1.10', '2.50'} and names[name].data['rounds'].nunique() == 1, name
    assert all((tmp_path / 'figures' / f'{n}.png').exists() for n in names)
    assert figures_subspace_states_and_round_scores.round_score_statistics(study, tmp_path, {}) == []           # no headline: no curves pooled over experiments
    distribution = names['diagnostics/n2_14o10e_expandingsectors_round_score_distribution_rounds5_en_csf']
    assert set(distribution.data['rounds']) == {5}                  # the R = 5 runs of the headline experiment, though its headline R is 3


def test_the_estimate_check_is_stated_per_panel_not_pooled():
    from sqdlab import figures_subspace_states_and_round_scores
    def rows(z, miss):
        return pd.DataFrame({'energy': np.array(z) * .002, 'expected_energy': 0., 'first_order_sd': .002, 'realized_first_order_error': miss})
    cells = [('1.1', None, 'N$_2$ 1.10 Å', rows([-1., .5], [.001, .004])), ('2.5', None, 'N$_2$\n2.50 Å', rows([2., 3.], [.06, .062]))]
    text = figures_subspace_states_and_round_scores.estimate_check_text(cells)
    assert 'N$_2$ 1.10 Å: -1 and +0.5; N$_2$ 2.50 Å: +2 and +3 first-order standard deviations' in text
    assert 'N$_2$ 1.10 Å: 0.001 and 0.004 Ha; N$_2$ 2.50 Å: 0.06 and 0.062 Ha' in text
    assert figures_subspace_states_and_round_scores.estimate_check_text([('1.1', None, 'N$_2$', rows([], []))]) == ''


def test_a_point_with_a_seed_at_or_below_zero_has_no_geometric_mean():
    from sqdlab import figures_shared, figures_subspace_states_and_round_scores
    assert np.isnan(figures_shared.figure_mean([1e-3, 0.])) and np.isnan(figures_shared.figure_mean([1e-3, -1e-5])) and np.isnan(figures_shared.figure_mean([]))
    assert figures_shared.figure_mean([1e-2, 1e-4, np.nan]) == pytest.approx(1e-3)          # a missing value is not a seed
    rows = pd.DataFrame({'shots': [1e5, 1e5, 1e5, 1e5, 1e6], 'round': [2, 2, 3, 3, 2], 'y': [1., 0., 1., 2., -1.]})
    assert figures_subspace_states_and_round_scores.gaps_of(rows, ['shots', 'round'], 'y') == 2
    assert figures_subspace_states_and_round_scores.gap_text({'A': 2, 'B': 0}).endswith('Points without one, per panel: A: 2.') and figures_subspace_states_and_round_scores.gap_text({'A': 0}) == ''


def test_state_figures_split_by_the_angle_reference_of_their_experiments(tmp_path):
    from sqdlab import figures_subspace_states_and_round_scores
    (tmp_path / 'csv').mkdir()
    pd.DataFrame({'condition': ['a', 'b', 'c'], 'en_csf_angle_reference': ['fixed_reference', 'previous_round_psi0', 'fixed_reference']}).to_csv(
        tmp_path / 'csv' / 'round_runs.csv', index=False)
    frame = pd.DataFrame({'condition': ['a', 'b', 'c', 'a']})
    parts = figures_subspace_states_and_round_scores.angle_reference_parts(tmp_path, frame)
    assert [(token, len(rows)) for token, _, rows in parts] == [('_angleref_fixed_reference', 3), ('_angleref_previous_round_psi0', 1)]
    assert [token for token, _, _ in figures_subspace_states_and_round_scores.angle_reference_parts(tmp_path, frame[frame.condition != 'b'])] == ['']       # one reference: no split


def test_the_state_figures_split_by_sector_admission_and_keep_the_headline_scorer_and_angle_reference(tmp_path):
    from sqdlab import figures_subspace_states_and_round_scores
    (tmp_path / 'csv').mkdir()
    pd.DataFrame({'condition': ['a', 'b', 'c', 'd'],
                  'sector_admission_scorer': ['support_residual_norm', 'support_residual_norm', 'two_state_energy_lowering', np.nan],
                  'sector_admission_threshold': [1e-6, 1e-10, 1e-6, np.nan],
                  'en_csf_angle_reference': ['previous_round_psi0', 'previous_round_psi0', 'fixed_reference', 'fixed_reference']}).to_csv(
        tmp_path / 'csv' / 'round_runs.csv', index=False)
    frame = pd.DataFrame({'condition': ['a', 'b', 'c', 'd', 'a']})
    parts = figures_subspace_states_and_round_scores.admission_parts(tmp_path, frame)
    assert [(token, len(rows)) for token, _, rows in parts] == [('_admission_support_residual_norm_1e-6', 2), ('_admission_support_residual_norm_1e-10', 1),
                                                                ('_admission_two_state_energy_lowering_1e-6', 1), ('', 1)]   # fixed sectors: no token
    assert '$\\epsilon_2 = 10^{-3}$ Ha' in parts[0][1] and parts[3][1] == ', no sector admission'       # the threshold in Ha (owner, 2026-11-25)
    assert [token for token, _, _ in figures_subspace_states_and_round_scores.admission_parts(tmp_path, frame[frame.condition == 'a'])] == ['']           # one admission: no split
    rows = pd.DataFrame({'condition': ['a', 'a', 'b', 'c', 'd'], 'method': ['en', 'uniform_sectors', 'en', 'en', 'en'], 'amp_access': False})
    kept = figures_subspace_states_and_round_scores.headline_arms(tmp_path, rows, {'condition': ['a'], 'method': ['en'], 'amp_access': [False], 'rounds': [3]})
    assert kept[['condition', 'method']].values.tolist() == [['a', 'en'], ['b', 'en']]        # psi_0 angles, exact PT: no uniform, no fixed reference
    assert figures_subspace_states_and_round_scores.headline_arms(tmp_path, rows, {}).equals(rows)                              # no headline: every row


def test_the_round_score_legend_names_every_budget(monkeypatch):
    from pathlib import Path
    from sqdlab import config, figures_shared, figures_subspace_states_and_round_scores
    from sqdlab.store import headline_selection
    output = Path('results/fe2s2/old_adhoc_and_neg/end_to_end')
    if not (output / 'csv').exists():
        pytest.skip('needs the Fe2S2 (10e,10o) end-to-end report')
    study = config.load_study('studies/old_adhoc_and_neg/fe2s2_10o_end_to_end.toml')
    captured = []
    monkeypatch.setattr(figures_subspace_states_and_round_scores, 'emit', lambda fig, *a, **k: captured.append(fig))
    monkeypatch.setattr(figures_shared, '_STUDY', [study])
    figures_subspace_states_and_round_scores.round_score_statistics(study, output, headline_selection(output))
    budgets = [t.get_text() for t in captured[0].legends[0].get_texts() if t.get_text().endswith(' shots')]
    assert budgets == ['$10^{4}$ shots', '$10^{5}$ shots', '$10^{6}$ shots', '$10^{7}$ shots']
