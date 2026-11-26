"""Regression tests for the defects of the hostile review of the analysis pipeline: silent pooling, unpaired scorers, empty
inputs that crashed a stage, NaN counted as agreement, and stale outputs."""
from dataclasses import replace
from types import SimpleNamespace
import numpy as np
from test_suite.study_data import load_study_or_skip
import pandas as pd
import pytest
from sqdlab import ablate, dimension_comparison, figures_diagnostics, parity, power, rounds, tables
from sqdlab.analysis import ablation_grid, main_subset, prepare, restrict, select, summarize_cells, unpooled_knobs
from sqdlab.columns import RUN_COLUMNS
from sqdlab.config import ConfigError, _check_analysis, load_study
from sqdlab.latex import escape
from sqdlab.references import attach_errors
from sqdlab.stats import paired_power


def runs(methods=('en',), shots=(10000, 100000), replicates=5, **fixed):
    """One system, ``methods`` at ``shots``; the error falls with shots. ``fixed`` sets knob columns."""
    rows = []
    for method in methods:
        for shot in shots:
            for rep in range(1, replicates + 1):
                row = dict.fromkeys(RUN_COLUMNS, np.nan)
                row.update(condition='c', group='g', system='s', frame='F', method=method, rounds=3, replicate=rep, seed=rep, shots=shot,
                           pp_rot='none', senset='0-2', kind='full', E_before=-10 + np.exp(.1 * rep) / shot, S2_before=0., dim=100,
                           t_total=1., t_sample_total=np.nan)
                rows.append({**row, **fixed})
    return attach_errors(pd.DataFrame(rows), {'s': SimpleNamespace(energy=-10.)})


def study_with(**sections):
    return replace(load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml'), sections=sections)


def test_summaries_refuse_to_pool_settings_that_vary_inside_a_cell():
    frame = pd.concat([runs(beta=0.), runs(beta=1.)], ignore_index=True)
    keys = ['system', 'shots']
    assert unpooled_knobs(frame, keys) == ['beta']
    with pytest.raises(ValueError, match="beta"):
        summarize_cells(frame, keys)
    assert len(summarize_cells(select(frame, {'beta': 0.}), keys)) == 2
    assert len(summarize_cells(frame, [*keys, 'beta'])) == 4


def test_unset_keeps_the_rows_left_at_the_drivers_default():
    frame = pd.concat([runs(shots=(10000,)), runs(shots=(10000,), tol=1e-6)], ignore_index=True)
    assert set(select(frame, {'tol': 'unset'}).tol.isna()) == {True}
    assert len(select(frame, {'tol': [1e-6]})) == len(frame)          # a listed value keeps the rows that do not set the knob too


def test_main_subset_uses_each_systems_own_preferred_rotation():
    frame = pd.concat([runs(pp_rot='analytical_max20'), runs(pp_rot='none').assign(system='t')], ignore_index=True)
    study = study_with(power={'filter': {'frame': 'F'}, 'pp_rot': ['analytical_max20', 'none']})
    subset = main_subset(study, frame)
    assert set(subset.system) == {'s', 't'} and set(subset.pp_rot) == {'analytical_max20', 'none'}


def test_scorer_ablation_pairs_scorers_whose_own_knobs_differ(tmp_path):
    frame = pd.concat([runs(('en',), amp_access=True), runs(('en_bandit_loo',), window=1., beta=0., skip_unfunded=False)], ignore_index=True)
    frame.loc[frame.method == 'en_bandit_loo', 'E_before'] -= 1e-6
    spec = {'name': 'scorer', 'factor': 'method', 'reference': 'en', 'levels': ['en', 'en_bandit_loo'],
            'defined_by': ['amp_access', 'window', 'beta', 'skip_unfunded']}
    result = ablate.run(study_with(ablation=[spec]), frame, output_dir=tmp_path)
    assert result[result.test == 'paired_wilcoxon'].iloc[0].matched_cells == 10


def test_fold_lies_inside_its_interval_when_replicates_have_unequal_pairs():
    unit = ['a'] * 6 + list('bcdef')
    pairs = pd.DataFrame({'system': 's', 'shots': 1, 'unit': unit, 'log_difference': [-2.] * 6 + [.1] * 5})
    effect = ablate.effects_by_shots(pairs, [])[0]
    assert effect['fold_low'] <= effect['fold'] <= effect['fold_high']


def test_dimension_comparison_survives_no_ucj_and_no_hci(tmp_path):
    (tmp_path / 'csv').mkdir()
    cells = pd.DataFrame({'curve_id': ['x'] * 2, 'system': 's', 'frame': 'F', 'scorer': 'en', 'rounds': 3., 'angles': 'en-csf', 'pp_rot': 'none',
                          'mean_dim': [10., 100.], 'geom_mean': [1e-2, 1e-4]})
    cells.to_csv(tmp_path / 'csv' / 'cells.csv', index=False)
    for name in ('ucj_variants', 'hci'):
        (tmp_path / 'csv' / f'{name}.csv').write_text('system,frame\n')
    table = dimension_comparison.run(study_with(), tmp_path)
    assert table.method.tolist() == ['QSENSE'] and table.status.iloc[0] == 'log-log interpolated first crossing'


def test_tables_survive_one_shot_budget_and_ablation_tests_without_a_fit(tmp_path):
    study = study_with()
    subset = prepare(runs(shots=(10000,)), study)
    assert tables.accuracy_tables(subset, study, tables.TableDir(tmp_path)) == ['shots_to_accuracy']            # no growth between budgets: no growth table
    tests = pd.DataFrame({'ablation': ['a'], 'test': ['ols'], 'level': ['unavailable'], 'fold': [np.nan], 'n': [2], 'p': [np.nan]})
    assert tables.ablation_tables(study, subset, tests, pd.DataFrame(), tables.TableDir(tmp_path)) == ['ablation_tests']


def test_power_analysis_of_an_unreplicated_pilot_writes_nothing(tmp_path):
    study = study_with(power={'filter': {'frame': 'F'}})
    with pytest.raises(ValueError, match='two or more replicates'):
        power.run(study, runs(replicates=1), output_dir=tmp_path)
    assert not (tmp_path / 'power' / 'power_table.csv').exists()


def test_a_missing_value_never_agrees_with_the_notebook():
    def table(ours, abs_diff, notebook=1.):
        return pd.DataFrame({'matched': [True], 'geom_mean_notebook': [notebook], 'geom_mean_ours': [ours], 'geom_mean_abs_diff': [abs_diff],
                             'n_notebook': [5], 'n_ours': [5]})
    assert parity.reaches_parity(table(1., 0.))
    assert parity.reaches_parity(table(0., 0., notebook=0.))
    assert not parity.reaches_parity(table(np.nan, np.nan))
    assert not parity.reaches_parity(table(1 + 1e-6, 1e-6))


def test_removing_the_parity_declaration_removes_its_report(tmp_path):
    (tmp_path / 'parity_report.md').write_text('# Parity\n')
    assert parity.run(study_with(), output_dir=tmp_path) == 0 and not (tmp_path / 'parity_report.md').exists()


def test_the_largest_budget_is_each_systems_own():
    frame = pd.DataFrame({'system': ['a', 'a', 'b', 'b'], 'shots': [1, 10, 1, 100]})
    assert figures_diagnostics.largest_budget(frame).shots.tolist() == [10, 100]


def test_round_shares_leave_missing_counts_missing():
    history = pd.DataFrame({'round': [1, 1], 'uid': ['a', 'b'], 'score': [1., 2.], 'shots_adapt': [1, 1], 'shots_round_total': [1, 1],
                            'shots_cumulative': [1, 1], 'new_dets_this_round': [np.nan, np.nan]})
    assert np.isnan(rounds.history_metrics(history)[0].funded_zero_new_share.iloc[0])
    history['new_dets_this_round'] = [0., np.nan]
    assert rounds.history_metrics(history)[0].funded_zero_new_share.iloc[0] == 1.


def test_latex_escapes_braces_dollars_and_tildes_and_labels_keep_their_digits():
    assert escape('{a} $b$ ~c') == r'\{a\} \$b\$ \textasciitilde{}c'
    assert tables.sig(999.6) == '1\\,000' and tables.sig(0.0123) == '0.0123'


def test_declarations_reject_a_factor_that_is_its_own_block_and_non_boolean_flags():
    ablation = {'name': 'a', 'factor': 'rounds', 'reference': 3, 'levels': [3, 9], 'blocks': ['rounds']}
    with pytest.raises(ConfigError, match='cannot also be a block'):
        _check_analysis({'ablation': [ablation]}, set(), set())
    with pytest.raises(ConfigError, match='true or false'):
        _check_analysis({'benchmark': {'ucj': {'include_legacy': 'false'}}}, set(), set())


def test_small_errors_keep_their_digits():
    assert tables.sig(2.5e-6) == '2.5e-06' and tables.sig(1234.5) == '1\\,234'
    assert not tables.error_cell(1e-9, 1.1, 1.6e-3).startswith(r'\underline{0')


def test_a_headline_restriction_needs_its_columns_except_processing_knobs_of_sampling_tables():
    selection = {'method': ['en'], 'pp_rot': 'analytical_max20'}
    sampling = pd.DataFrame({'method': ['en', 'uniform'], 'shots': [1, 1]})
    assert restrict(sampling, selection).method.tolist() == ['en']          # a sampling table has no rotation
    with pytest.raises(ValueError, match='window'):
        restrict(sampling, {'window': [1]})


def test_experiments_are_not_pooled_either():
    frame = pd.concat([runs(), runs().assign(condition='other')], ignore_index=True)
    with pytest.raises(ValueError, match='condition'):
        summarize_cells(frame, ['system', 'shots'])


def test_paired_power_is_finite_where_scipys_noncentral_t_fails():
    differences = np.log(np.linspace(.2, .6, 15))
    result = paired_power(differences)
    assert 0 < result['power_for_fold'] <= 1 and np.isfinite(result['mde_fold']) and result['n_needed'] >= 3


def test_round_histories_with_numeric_ids_are_still_read():
    history = pd.DataFrame({'round': [1, 1], 'uid': [1, 2], 'score': [1., 2.], 'shots_adapt': [1, 1], 'shots_round_total': [1, 1],
                            'shots_cumulative': [1, 1]})
    assert len(rounds.history_metrics(history)[0]) == 1


def test_per_seniority_table_keeps_each_systems_own_rotation():
    study = study_with(power={'filter': {'frame': 'F', 'senset': '0-2'}, 'pp_rot': ['analytical_max20', 'none']})
    frame = pd.concat([runs(pp_rot='analytical_max20', senset='0-2'), runs(pp_rot='analytical_max20', senset='0-2-4'),
                       runs(pp_rot='none', senset='0-2').assign(system='t'), runs(pp_rot='none', senset='0-2-4').assign(system='t')],
                      ignore_index=True)
    frame = attach_errors(frame, {'s': SimpleNamespace(energy=-10.), 't': SimpleNamespace(energy=-10.)})
    subset = main_subset(study, prepare(frame, study), free=('senset',))
    assert set(subset.system) == {'s', 't'} and set(subset.senset) == {'0-2', '0-2-4'}


def test_an_ablation_level_from_two_experiments_would_pool_their_replicates():
    frame = pd.concat([runs(('en',)), runs(('en',)).assign(condition='other')], ignore_index=True)
    frame = pd.concat([frame, runs(('uniform',))], ignore_index=True)
    spec = {'name': 'scorer', 'factor': 'method', 'reference': 'uniform', 'levels': ['uniform', 'en']}
    with pytest.raises(ValueError, match='several experiments'):
        ablation_grid(spec, prepare(frame, study_with()))


def test_parity_also_needs_the_mean_dimension():
    table = pd.DataFrame({'matched': [True], 'geom_mean_notebook': [1.], 'geom_mean_ours': [1.], 'geom_mean_abs_diff': [0.],
                          'mean_dim_notebook': [100.], 'mean_dim_ours': [999.], 'mean_dim_abs_diff': [899.], 'n_notebook': [5], 'n_ours': [5]})
    assert not parity.reaches_parity(table)
