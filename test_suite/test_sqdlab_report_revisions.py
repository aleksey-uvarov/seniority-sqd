"""The 2026-10-01 report revisions: per-angle declarations, the exact-PT toggle, CCSD status of UCJ runs, the wrong-spin table, folders."""
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
import pytest
from sqdlab import ablate, benchmark, diagnose, figures_ablations_and_comparisons, figures_shared, plots, report
from sqdlab.analysis import exact_pt_filter, prepare, rotation_before_after
from sqdlab.columns import RUN_COLUMNS
from sqdlab.config import ConfigError, contrast_specs, load_study
from sqdlab.layout import REPO_ROOT
from sqdlab.load import CCSD_JSON, CCSD_NOT_RECORDED, ccsd_status, load_ucj
from sqdlab.references import attach_errors

N2_DUMPS = 'hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes/n2_{}_ccpvdz_10o10e_FCIDUMP'


def study(name='n2'):
    return load_study(REPO_ROOT / 'studies' / 'old_adhoc_and_neg' / f'{name}_important_reruns.toml')


def test_by_angles_expands_one_declaration_per_angle_source_filtered_by_knobs():
    specs = {spec['name']: spec for spec in contrast_specs(study(), 'ablation')}
    assert {'csf_completion_between_rounds_en_csf', 'csf_completion_between_rounds_mp2'} <= set(specs)
    assert 'csf_completion_between_rounds' not in specs
    mp2, en_csf = specs['csf_completion_between_rounds_mp2'], specs['csf_completion_between_rounds_en_csf']
    assert mp2['filter']['angles'] == ['mp2'] and en_csf['filter']['angles'] == ['en-csf']
    assert 'condition' not in mp2['filter'] and 'by_angles' not in mp2
    assert specs['amplitude_access']['curves_by'] == 'angles'           # the angle sources as curves of one declaration instead
    plain = {spec['name'] for spec in contrast_specs(study(), 'comparison')}
    assert 'angle_source' in plain                                      # not expanded


def test_by_angles_rejects_a_filter_that_fixes_the_angle_source(tmp_path):
    text = (REPO_ROOT / 'studies' / 'old_adhoc_and_neg' / 'n2_important_reruns.toml').read_text()
    bad = tmp_path / 'bad.toml'
    old = 'filter = { senset = ["0-2-4-6"], method = ["en", "en_bandit_loo", "en_bandit_loo_goodturing"], amp_access = [false], rounds = [9], window = [1]'
    assert old in text
    bad.write_text(text.replace(old, old.replace('filter = {', 'filter = { angles = ["mp2"],')))
    with pytest.raises(ConfigError, match='by_angles'):
        load_study(bad)


def test_exact_pt_toggle_defaults_to_no_amplitude_access_and_is_validated(tmp_path):
    base = study()
    assert exact_pt_filter(base) == {'amp_access': [False]}
    with_sections = lambda value: replace(base, sections={'benchmark': {'exact_pt_amplitude_access': value}})      # noqa: E731
    assert exact_pt_filter(with_sections(True)) == {'amp_access': [True]} and exact_pt_filter(with_sections('both')) == {}
    text = (REPO_ROOT / 'studies' / 'old_adhoc_and_neg' / 'n2_important_reruns.toml').read_text()
    bad = tmp_path / 'bad.toml'
    bad.write_text(text.replace('exact_pt_amplitude_access = false', 'exact_pt_amplitude_access = "maybe"'))
    with pytest.raises(ConfigError, match='exact_pt_amplitude_access'):
        load_study(bad)


def runs():
    rows = []
    for method, access in (('en', True), ('en', False), ('en_bandit_loo', np.nan)):
        for rep in (1, 2, 3):
            row = dict.fromkeys(RUN_COLUMNS, np.nan)
            row.update(condition='c', group='g', system='fe2s2', frame='CASSCF', method=method, amp_access=access, rounds=3, replicate=rep, seed=rep,
                       shots=10000, pp_rot='none', senset='0-2-4-6-8-10', kind='full', E_before=-9.99, S2_before=0., dim=10)
            rows.append(row)
    return attach_errors(pd.DataFrame(rows), {'fe2s2': SimpleNamespace(energy=-10.)})


@pytest.mark.parametrize('variant,expected', [(False, {'en_noamp', 'en_bandit_loo'}), (True, {'en', 'en_bandit_loo'}), ('both', {'en', 'en_noamp', 'en_bandit_loo'})])
def test_headline_keeps_the_declared_exact_pt_variant(variant, expected):
    sty = replace(study('fe2s2'), sections={'benchmark': {'exact_pt_amplitude_access': variant}})
    q, selection = benchmark.headline_rows(sty, {'condition': 'c', 'method': ['en', 'en_bandit_loo']}, prepare(runs(), sty))
    assert set(q.scorer) == expected and ('amp_access' in selection) == (variant != 'both')


def test_ccsd_status_prefers_the_json_flag_then_the_log_then_says_it_is_not_recorded():
    assert ccsd_status(True, None) == ('CCSD converged', CCSD_JSON)
    assert ccsd_status(False, N2_DUMPS.format('1_10')) == ('CCSD NOT converged', CCSD_JSON)       # the flag wins over the log
    assert ccsd_status(None, N2_DUMPS.format('1_10')) == ('CCSD converged', 'n2_1_10_ccpvdz_10o10e_run.log')
    assert ccsd_status(None, N2_DUMPS.format('1_50'))[0] == 'CCSD converged, unstable RHF reference'
    assert ccsd_status(None, N2_DUMPS.format('2_50'))[0] == 'CCSD NOT converged, unstable RHF reference'
    assert ccsd_status(None, 'hamiltonians/does_not_exist_FCIDUMP') == (CCSD_NOT_RECORDED, 'none') and ccsd_status(None, None)[0] == CCSD_NOT_RECORDED


def test_spin_fractions_count_a_replicate_wrong_when_any_of_its_runs_is():
    base = dict(system='s', condition='c', angles='en-csf', scorer='en_noamp', rounds=3, shots=1e4, spin_unknown=False)
    spins = pd.DataFrame([{**base, 'replicate': 1, 'spin_mismatch': False}, {**base, 'replicate': 2, 'spin_mismatch': True},
                          {**base, 'replicate': 2, 'spin_mismatch': False}, {**base, 'replicate': 3, 'spin_mismatch': False},
                          {**base, 'replicate': 4, 'spin_mismatch': False, 'spin_unknown': True}])
    cell = diagnose.spin_fractions(spins).iloc[0]
    assert (cell.n, cell.n_target, cell.fraction) == (3, 2, 2 / 3)       # replicate 4 has an unknown spin: not counted


def test_ablation_residuals_say_what_they_pool(tmp_path):
    frame = runs()
    frame = frame[frame.method == 'en'].assign(amp_access=[True] * 3 + [False] * 3, scorer=None)
    frame['err'] = frame.err * np.where(frame.amp_access, 1., 2.)
    spec = {'name': 'amp', 'factor': 'amp_access', 'reference': False, 'levels': [False, True], 'blocks': ['system']}
    ablate.run(replace(study('fe2s2'), sections={'ablation': [spec]}, held_fixed={}), frame, output_dir=tmp_path)     # the runs are R = 3, the study's default R = 9
    residuals = pd.read_csv(tmp_path / 'csv' / 'ablation_residuals.csv')
    assert {'ablation', 'residual', 'system', 'rounds', 'scorer', 'senset', 'shots'} <= set(residuals)
    assert figures_ablations_and_comparisons.residual_label(residuals) == 'R=3; scorer PT, amplitude access/PT, no amplitude access; system fe2s2; set 0-2-4-6-8-10'


def test_an_ablation_without_data_prints_a_note_instead_of_skipping_silently(tmp_path, capsys):
    spec = {'name': 'empty', 'factor': 'enrich_between_rounds', 'reference': False, 'levels': [False, True], 'filter': {'senset': ['0-2']}}
    ablate.run(replace(study('fe2s2'), sections={'ablation': [spec]}), runs(), output_dir=tmp_path)
    assert 'no data for ablation_empty' in capsys.readouterr().out


def test_energy_before_reports_into_the_unrotated_folder_of_the_study(tmp_path):
    sty = study()
    assert report.report_dir(sty) == sty.output_dir and report.report_dir(sty, 'before') == sty.output_dir / 'unrotated'
    assert report.report_dir(sty, 'before', tmp_path) == tmp_path
    assert 'unrotated' not in report.GENERATED and 'unrotated' not in report.GENERATED_FILES


def test_legacy_studies_report_into_previous_data():
    # N2 and Fe2S2: the legacy study and its report moved to old_adhoc_and_neg on 2026-11-22, the re-runs' study stayed in studies/
    for name, legacy, reruns in (('n2', 'results/n2/old_adhoc_and_neg/previous_data', 'old_adhoc_and_neg/n2_important_reruns'),
                                 ('fe2s2', 'results/fe2s2/old_adhoc_and_neg/previous_data', 'old_adhoc_and_neg/fe2s2_important_reruns'),
                                 ('h2o', 'results/h2o/previous_data', 'old_adhoc_and_neg/h2o_important_reruns')):
        assert load_study(REPO_ROOT / 'studies' / 'old_adhoc_and_neg' / f'{name}.toml').output_dir == REPO_ROOT / legacy
        assert Path(load_study(REPO_ROOT / 'studies' / f'{reruns}.toml').output_dir).name == 'important_reruns'


@pytest.mark.parametrize('name', ['old_adhoc_and_neg/n2', 'old_adhoc_and_neg/fe2s2'])
def test_ucj_rows_carry_a_ccsd_status_on_frames_with_several_fcidumps(name):
    """fe2s2's CASSCF frame lists three FCIDUMPs, so the molecule lookup must not consume the row while scanning them."""
    ucj = load_ucj(load_study(REPO_ROOT / 'studies' / f'{name}.toml'))
    assert ucj.ccsd_status.notna().all() and ucj.ccsd_status_source.notna().all()


def test_legacy_studies_keep_both_exact_pt_variants():
    for name in ('old_adhoc_and_neg/n2', 'old_adhoc_and_neg/fe2s2', 'old_adhoc_and_neg/h2o'):
        assert exact_pt_filter(load_study(REPO_ROOT / 'studies' / f'{name}.toml')) == {}


def test_a_rotation_ablation_with_several_rotated_levels_uses_the_recorded_runs():
    frame = pd.DataFrame({'pp_rot': ['none', 'a', 'b'], 'err': [3., 2., 1.]})
    assert rotation_before_after(frame, 'pp_rot', ['none', 'a', 'b']) is frame


def test_a_log_without_a_ccsd_energy_is_not_reported_as_converged(tmp_path, monkeypatch):
    from sqdlab import load
    monkeypatch.setattr(load, 'REPO_ROOT', tmp_path)
    (tmp_path / 'x_run.log').write_text('Running CCSD calculation...\nTraceback: killed\n')
    assert ccsd_status(None, 'x_FCIDUMP') == (CCSD_NOT_RECORDED, 'none')


def test_the_exact_pt_toggle_rejects_numbers(tmp_path):
    text = (REPO_ROOT / 'studies' / 'old_adhoc_and_neg' / 'n2_important_reruns.toml').read_text()
    bad = tmp_path / 'bad.toml'
    bad.write_text(text.replace('exact_pt_amplitude_access = false', 'exact_pt_amplitude_access = 0'))
    with pytest.raises(ConfigError, match='exact_pt_amplitude_access'):
        load_study(bad)


def test_error_bars_are_one_standard_deviation_over_the_replicates_on_the_axis_they_are_drawn_on():
    frame = pd.DataFrame({'error_mean': [1e-3, 2e-3], 'error_low': [5e-4, 1e-3], 'error_high': [2e-3, 4e-3], 'std_dim': [30., 40.], 'n': [9, 4]})
    error = plots.uncertainty(frame, 'mean_dim', 'error_mean')
    assert error['ylow'].tolist() == [5e-4, 1e-3] and error['yhigh'].tolist() == [2e-3, 4e-3] and error['yerr'] is None
    assert error['xerr'].tolist() == [30., 40.]
    assert plots.uncertainty(frame, 'shots', 'mean_dim')['yerr'].tolist() == [30., 40.]
    assert plots.uncertainty(pd.DataFrame({'a': [1]}), 'shots', 'error_mean') == {'ylow': None, 'yhigh': None, 'yerr': None, 'xerr': None}
    # a curve draws its mean and the bars, never a shaded band (owner, 2026-11-23)
    fig, ax = plt.subplots()
    plots.curve(ax, [1e4, 1e5], frame.error_mean, **plots.uncertainty(frame, 'shots', 'error_mean'))
    assert not ax.collections or all(type(c).__name__ == 'LineCollection' for c in ax.collections)
    assert sum(type(c).__name__ == 'LineCollection' for c in ax.collections) == 1
    plt.close(fig)


def test_the_figure_mean_is_the_geometric_mean_with_a_factor_of_one_sd_and_switches_to_the_arithmetic_mean(monkeypatch):
    from sqdlab import stats
    x = np.array([1e-3, 4e-3])
    mean = stats.figure_error_mean(x)
    factor = np.exp(np.log(x).std(ddof=1))
    assert mean['error_mean'] == pytest.approx(2e-3) and mean['error_low'] == pytest.approx(2e-3 / factor) and mean['error_high'] == pytest.approx(2e-3 * factor)
    assert np.isnan(stats.figure_error_mean([1e-3, 0.])['error_mean'])            # no geometric mean over a value at or below zero
    monkeypatch.setattr(stats, 'FIGURE_ERROR_MEAN', 'arithmetic')
    mean = stats.figure_error_mean(x)
    assert mean['error_mean'] == pytest.approx(2.5e-3) and mean['error_high'] - mean['error_mean'] == pytest.approx(x.std(ddof=1))
    assert stats.figure_error_mean([1e-3, 0.])['error_mean'] == pytest.approx(5e-4) and stats.figure_error_mean_text() == 'arithmetic mean'


def test_geometric_summary_reports_the_sd_of_the_logs_and_replicate_points_keep_each_replicate():
    from sqdlab.analysis import replicate_points
    from sqdlab.stats import geometric_summary
    x = np.array([1e-3, 2e-3, 4e-3])
    out = geometric_summary(x)
    assert out['geom_sd_factor'] == pytest.approx(np.exp(np.log(x).std(ddof=1))) and out['geom_sem_factor'] == pytest.approx(out['geom_sd_factor'] ** (1 / np.sqrt(3)))
    runs = pd.DataFrame({'shots': [1e4] * 4, 'replicate': [1, 2, 3, 3], 'seed': [7, 8, 9, 9], 'err': [1., 2., 3., 5.], 'dim': [10., 20., 30., 50.]})
    points = replicate_points(runs, ['shots'])
    assert points.err.tolist() == [1., 2., 4.] and points.dim.tolist() == [10., 20., 40.]       # a repeated seed is one replicate, averaged


def test_ucj_legend_states_the_fixed_configuration_or_that_the_best_was_taken():
    rows = pd.DataFrame({'source': 'u', 'frame': 'CASSCF', 'reps': [3, 3], 'split_spins': [True, True], 'n': 5, 'system': 's'})
    assert figures_shared.ucj_names(rows)['u'] == 'UCJ-SQD, reps = 3, split spins on, 5 replicates'      # no CCSD angles or status: that is in the caption
    mixed = rows.assign(reps=[2, 3])
    assert 'best reps and split spins (reps annotated)' in figures_shared.ucj_names(mixed)['u']


def test_cache_warm_up_samples_the_smallest_declared_budget(tmp_path):
    """A fixed 1000-shot warm-up failed ("fewer shots than UCSFs") for a window with 1,486 states although its real budgets (>= 1e4) are fine."""
    from sqdlab.sweep import plan
    sty = load_study(REPO_ROOT / 'studies' / 'old_adhoc_and_neg' / 'n2_14o_pilot.toml')
    exp = replace(next(iter(sty.experiments.values())), cache_dir=str(tmp_path))        # an empty cache: every 1.10 A group needs its warm-up
    warm = [c for c in plan(sty, exp, replicates=[1], only=['1.10']) if c.stage == 'warmup']
    assert len(warm) == 3 and all(c.argv[c.argv.index('--shots') + 1] == str(min(exp.knobs['shots'])) for c in warm)
