"""sqdlab.preparation_states and its kernel (sqdlab.subspace_states: ucsf_vector, preparation_quality, capture_fraction) and the per-state
rebuild it reads (sqdlab.ucsf_states.RunStates.round_preparations).

Checked:
- the validation case: two disjoint states drawn equally whose equal coherent superposition is the target give F_prep = 1/2 and
  F_dist = 1; unequal shots and a target off the mixture give hand values; a preparation without shots is refused;
- the phase map of a UCSF state: an open-shell singlet written in the interleaved convention is a singlet in PySCF's layout only with
  the sign ucsf_vector applies (<S^2> by ffsim), and the determinant order is kept;
- the capture fraction against a hand value;
- a run's rows: per round and through each round, shots of a state that cannot be rebuilt counted as missing with the reason and no
  F reported for that scope, while a fully covered round is reported; the unanalysable run lists every shot as missing;
- on a real run (skipped without its data): the states rebuilt from the caches pass the phase check (the capture fractions the run
  recorded in the interleaved convention, to 1e-12), and the per-state rebuild without the export loses exactly the states admitted
  after round 1;
- ``[diagnostics] preparation_state_analyses`` must be true or false.
"""
import glob
import json
import os

import numpy as np
import pandas as pd
import pytest

from sqdlab import preparation_states
from sqdlab import subspace_states as kernel

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# the final study's run of 2026-11-18 (pi/5 cap, Fermi-distance order, states built at admission), not the pi/4 rerun of 2026-10-24 whose
# UCSF cache entries were moved to quarantine (bug ledger O-53)
RERUN_CELL = os.path.join(ROOT, 'experiments', 'N2_14o_sweep_final_improved_supercharged_end_to_end_2026-11-18',
                          'n2_14o_window0-13_final_improved_supercharged_end_to_end_HF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20_spin_'
                          'admission_Dres_1e-6_states_built_at_admission', '2.50', 'replicate_1', 'en', 'Results_2.50A_stretch')
ROUNDS = 5


def test_two_equally_drawn_disjoint_halves_of_the_target():
    rng = np.random.default_rng(5)
    phi1, phi2 = rng.standard_normal(3), rng.standard_normal(4)
    phi1, phi2 = phi1 / np.linalg.norm(phi1), phi2 / np.linalg.norm(phi2)
    target = np.zeros(10)
    target[[0, 2, 4]], target[[5, 6, 8, 9]] = phi1 / np.sqrt(2), phi2 / np.sqrt(2)
    result = kernel.preparation_quality([(np.array([0, 2, 4]), phi1, 500), (np.array([5, 6, 8, 9]), -phi2, 500)], target)
    assert result['preparation_fidelity'] == pytest.approx(.5, abs=1e-14)
    assert result['distribution_fidelity'] == pytest.approx(1, abs=1e-14)
    assert (result['distribution_support'], result['fci_weight_on_support']) == (7, pytest.approx(1))


def test_unequal_shots_and_a_target_off_the_mixture():
    target = np.array([.6, .8, 0, 0])
    # 3/4 of the shots on |0>, 1/4 on (|1> + |2>)/sqrt 2: F_prep = 3/4 * .36 + 1/4 * .64 / 2, q = (3/4, 1/8, 1/8, 0)
    result = kernel.preparation_quality([(np.array([0]), np.array([2.0]), 300), (np.array([1, 2]), np.array([1.0, 1.0]), 100)], target)
    assert result['preparation_fidelity'] == pytest.approx(.75 * .36 + .25 * .32, abs=1e-14)
    assert result['distribution_fidelity'] == pytest.approx((np.sqrt(.75 * .36) + np.sqrt(.125 * .64)) ** 2, abs=1e-14)
    # the same state in two batches is the same as one batch with their shots
    split = kernel.preparation_quality([(np.array([0]), np.array([1.0]), 100), (np.array([0]), np.array([1.0]), 200),
                                        (np.array([1, 2]), np.array([1.0, 1.0]), 100)], target)
    assert split == pytest.approx(result)
    with pytest.raises(ValueError, match='shots'):
        kernel.preparation_quality([(np.array([0]), np.array([1.0]), 0)], target)


def test_an_interleaved_open_shell_singlet_is_a_singlet_in_pyscf_layout_only_with_the_sign():
    import ffsim
    # (a+_0a a+_1b - a+_0b a+_1a)/sqrt 2 |0>, interleaved occupation vectors (alpha_0, beta_0, alpha_1, beta_1)
    occupations = np.array([[1, 0, 0, 1], [0, 1, 1, 0]])
    amplitudes = np.array([1.0, -1.0]) / np.sqrt(2)
    addresses, vector = kernel.ucsf_vector(occupations, amplitudes, 2, (1, 1))
    assert addresses.tolist() == kernel.string_addresses([0b01, 0b10], [0b10, 0b01], 2, (1, 1)).tolist()      # order kept
    full = kernel.embed(vector, addresses, 4)
    assert ffsim.spin_square(full.astype(complex), norb=2, nelec=(1, 1)) == pytest.approx(0, abs=1e-14)
    unsigned = kernel.embed(amplitudes, addresses, 4)
    assert ffsim.spin_square(unsigned.astype(complex), norb=2, nelec=(1, 1)) == pytest.approx(2, abs=1e-14)         # the triplet


def test_capture_fraction_by_hand():
    sigma = np.array([9.0, 3.0, 4.0, 7.0])
    # v = (3 + 4) / sqrt 2, ||r||^2 = 25
    assert kernel.capture_fraction(np.array([1, 2]), np.array([1.0, 1.0]), sigma) == pytest.approx(49 / 2 / 25)


class FakeRunStates:
    """Two states, uid 'b' admitted in round 2 and not rebuildable."""

    def __init__(self, config):
        pass

    def round_preparations(self, active, history, exported=None):
        state = ([np.array([1, 1, 0, 0]), np.array([0, 0, 1, 1])], [3, 12], [.6, .8])
        states = {r: {u: state for u in uids if u != 'b'} for r, uids in active.items()}
        return states, {r: {u: 'round 2: no cached rebuild' for u in uids if u == 'b'} for r, uids in active.items()}


def test_run_rows_count_unrebuildable_shots_and_report_only_covered_scopes(monkeypatch):
    from types import SimpleNamespace
    monkeypatch.setattr(preparation_states, 'RunStates', FakeRunStates)
    history = pd.DataFrame([dict(round=1, uid='a', active=1, shots_round_total=10), dict(round=1, uid='b', active=0, shots_round_total=0),
                            dict(round=2, uid='a', active=1, shots_round_total=6), dict(round=2, uid='b', active=1, shots_round_total=4)])
    hamiltonian = SimpleNamespace(norb=2, nelec=(1, 1))
    target = np.zeros(4)
    target[[kernel.string_addresses([1], [1], 2, (1, 1))[0], kernel.string_addresses([2], [2], 2, (1, 1))[0]]] = [.6, .8]
    reference = SimpleNamespace(vector=target, hamiltonian=hamiltonian)
    result = preparation_states.run_rows(history, {'any': 1}, None, lambda: reference)
    rows = pd.DataFrame(result['rows']).set_index(['round', 'scope'])
    assert rows.loc[(1, 'round'), 'preparation_fidelity'] == pytest.approx(1)
    assert rows.loc[(1, 'round'), 'distribution_fidelity'] == pytest.approx(1)
    assert rows.loc[(2, 'round'), ['shots_total', 'shots_covered', 'shots_missing']].tolist() == [10, 6, 4]
    assert rows.loc[(2, 'through_round'), ['shots_total', 'shots_missing']].tolist() == [20, 4]
    assert np.isnan(rows.loc[(2, 'round'), 'preparation_fidelity']) and np.isnan(rows.loc[(2, 'through_round'), 'distribution_fidelity'])
    assert rows.loc[(2, 'round'), 'missing_reason'] == 'round 2: no cached rebuild'
    lost = pd.DataFrame(preparation_states.unanalysed_rows(history, 'not analysed: x')).set_index(['round', 'scope'])
    assert lost.loc[(2, 'through_round'), ['shots_total', 'shots_missing']].tolist() == [20, 20]


def test_reference_fidelities_are_psi0_before_and_after_the_round():
    frame = pd.DataFrame(dict(history_file='h', round=[1, 2], scope='round'))
    states = pd.DataFrame(dict(history_file='h', state=['round_psi0', 'round_psi0', 'final_before_rotation'], round=[1.0, 2.0, np.nan],
                               fidelity=[.9, .99, .999]))
    merged = preparation_states.with_reference_fidelity(frame, states).set_index('round')
    assert np.isnan(merged.loc[1, 'psi0_before_round_fidelity']) and merged.loc[1, 'psi0_after_round_fidelity'] == .9
    assert merged.loc[2, ['psi0_before_round_fidelity', 'psi0_after_round_fidelity']].tolist() == [.9, .99]


def real_run():
    files = glob.glob(os.path.join(RERUN_CELL, f'round_psi0_*_shots10000000_*rounds{ROUNDS}_*.npz'))
    records = [r for path in glob.glob(os.path.join(RERUN_CELL, 'param_sweep_results*sampleonly*.jsonl')) for r in map(json.loads, open(path))
               if r['config']['adaptive_n_rounds'] == ROUNDS and r['config']['shots'] == 10_000_000]
    if len(files) != 1 or len(records) != 1 or not os.path.isdir(records[0]['config']['cache_dir']):
        pytest.skip('the 2026-11-18 N2 14o run or its UCSF cache is not on disk')
    history = pd.read_csv(os.path.join(RERUN_CELL, os.path.basename(files[0]).replace('round_psi0_', 'round_history_', 1).replace('.npz', '.csv')))
    return np.load(files[0]), history, records[0]['config']


def test_the_rebuilt_states_of_a_real_run_pass_the_phase_check():
    """N2 (10e,14o) 2.50 A, 1e7 shots, R = 5, psi_0 angles capped at pi/5: every shot is covered by the rebuilt states; where the run recorded
    capture fractions (the pool-path runs), every state admitted after round 1 reproduces its recorded one."""
    exported, history, config = real_run()
    from sqdlab.round_states import Reference
    hamiltonian = kernel.FullSpaceHamiltonian.from_fcidump(str(exported['fcidump']), (5, 5))
    reference = Reference(np.nan, '', np.ones(hamiltonian.size) / np.sqrt(hamiltonian.size), hamiltonian)      # the check needs no FCI vector
    result = preparation_states.run_rows(history, config, exported, lambda: reference)
    rows = pd.DataFrame(result['rows'])
    assert (rows.shots_missing == 0).all() and result['issue'] is None
    checked = rows[rows.scope == 'round'].phase_check_states
    # the phase check compares a rebuilt state's capture fraction with the one the run recorded; runs since the 2026-11-18 rewiring (states
    # built at admission) record none, so nothing is checked there; the runs that recorded them are the pi/4 pool-path runs of 2026-10
    if 'admission_capture_fraction' in history and history['admission_capture_fraction'].notna().any():
        assert checked.iloc[0] == 0 and (checked.iloc[1:] > 0).all()
        assert rows.phase_check_max_difference.max() < 1e-12
    else:
        assert (checked == 0).all()


def test_without_the_export_only_the_states_admitted_after_round_1_are_lost():
    exported, history, config = real_run()
    from sqdlab.ucsf_states import RunStates
    active = {int(r): rows.loc[rows.active == 1, 'uid'].astype(str).tolist() for r, rows in history.groupby('round')}
    run_states = RunStates(config)
    with_export, none_missing = run_states.round_preparations(active, history, exported)
    without, missing = run_states.round_preparations(active, history)
    assert not any(none_missing.values())
    assert not missing[1] and without[1].keys() == with_export[1].keys()
    for r in sorted(active)[1:]:
        lost = set(active[r]) - set(active[1])
        assert set(missing[r]) == lost and 'did not export psi_0' in next(iter(missing[r].values()))
        assert all(np.array_equal(without[r][u][2], with_export[r][u][2]) for u in without[r])


def test_preparation_state_analyses_must_be_a_flag():
    from sqdlab.config import ConfigError, _check_analysis
    with pytest.raises(ConfigError, match='preparation_state_analyses'):
        _check_analysis({'diagnostics': {'preparation_state_analyses': 'yes'}}, set(), set())
