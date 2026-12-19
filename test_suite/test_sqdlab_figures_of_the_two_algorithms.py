"""The figure sets of the two algorithms (owner, 2026-11-25/26): the benchmark after every round with every curve in the frame and an inset
at the ends of the runs, the fixed-round benchmark against the baselines, the ablation of the method, the heat maps over the grid's and
the extension's levels, and the admission threshold written as epsilon_2 in Ha everywhere."""
import os
import shutil
import sys
from dataclasses import replace

import numpy as np
import pandas as pd
import pytest

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from sqdlab import figures_benchmark_after_every_round as after  # noqa: E402
from sqdlab import plots  # noqa: E402
from sqdlab.config import ConfigError, load_study  # noqa: E402
from test_suite.study_data import load_study_or_skip  # noqa: E402

GRID = os.path.join(_ROOT, 'studies', 'n2_10o_rounds_and_shots_decided_during_the_run_grid.toml')
GRID_REPORT = os.path.join(_ROOT, 'results', 'n2', 'rounds_and_shots_decided_during_the_run_grid')
FIXED = os.path.join(_ROOT, 'studies', 'old_adhoc_and_neg', 'n2_10o_end_to_end.toml')
FIXED_REPORT = os.path.join(_ROOT, 'results', 'n2', 'end_to_end_admission_every_seniority_fixed_and_uniform_sen0-2-4-6_with_flat_draws_in_'
                            'headline_rounds_3_and_5_for_headline_only_with_uniform_over_active_states')


def _copy_csv(report, tmp_path, names):
    """Copy the named csv files of a stored report into ``tmp_path/csv`` under their bare names."""
    (tmp_path / 'csv').mkdir(exist_ok=True)
    for name in names:
        source = next(p for p in (os.path.join(report, 'csv', f) for f in os.listdir(os.path.join(report, 'csv'))) if p.endswith(f'_{name}.csv'))
        shutil.copy(source, tmp_path / 'csv' / f'{name}.csv')


def _by_suffix(made, suffix):
    """The one figure of ``made`` whose name ends with ``suffix`` (the prefix carries the sector kinds a test does not set)."""
    matches = [m for name, m in made.items() if name.endswith(suffix)]
    assert len(matches) == 1, (suffix, sorted(made))
    return matches[0]


def _hci(dims, errs):
    return pd.DataFrame({'system': '1.10', 'seed': 'hf', 'frame': 'HF', 'dim': dims, 'err': errs, 'eps': 1e-3})


def _qsense():
    means = pd.DataFrame({'system': '1.10', 'b': 1e3, 'round': [1, 2, 3], 'dimension': [1e2, 1e3, 1e4], 'dimension_sd': 1.0,
                          'shots_so_far': [1e3, 2e3, 3e3], 'shots_so_far_sd': 1.0, 'error_mean': [1e-2, 1e-3, 1e-4],
                          'error_low': [5e-3, 5e-4, 5e-5], 'error_high': [2e-2, 2e-3, 2e-4]})
    ends = pd.DataFrame({'system': ['1.10'], 'b': [1e3], 'seeds': [7], 'dimension': [1e4], 'dimension_sd': [1.0], 'shots_used': [3e3],
                         'shots_used_sd': [1.0], 'error_after': [5e-5], 'error_after_low': [4e-5], 'error_after_high': [6e-5], 'rounds': [[3]]})
    return means, ends


def test_the_frame_holds_every_curve():
    means, ends = _qsense()
    hci = _hci([10, 1e5], [1e-1, 1e-7])
    curves = pd.DataFrame({'baseline': 'x', 'system': '1.10', 'mean_dim': [5e5], 'error_mean': [1e-8]})
    (x0, x1), (y0, y1) = after.frame_of_everything(means, ends, 'dimension', 'dimension_sd', 'dimension', hci, curves, 'mean_dim', [6e4], 1.6e-3)
    assert x0 < 10 and x1 > 5e5 and y0 < 1e-8 and y1 > 1e-1
    # without HCI and curves: the QSENSE points, their bars and the extras alone
    (x0, x1), (y0, y1) = after.frame_of_everything(means, ends, 'dimension', 'dimension_sd', 'dimension', hci.iloc[0:0], curves.iloc[0:0],
                                                   'mean_dim', [], 1.6e-3)
    assert 10 < x0 < 1e2 and 1e4 < x1 < 1e5 and y0 < 4e-5 and 2e-2 < y1 < 1e-1


def test_the_inset_window_sits_around_the_stars_and_holds_hci_within_a_decade():
    means, ends = _qsense()
    hci = _hci([1e3, 3e3, 1e4, 3e4], [1e-3, 1e-5, 1e-7, 1e-9])      # HCI far below QSENSE at the stars
    window = after.inset_window(after.ENDS_OF_THE_RUNS, means, ends, 'dimension', 'dimension', hci)
    (x0, x1), (y0, y1) = window
    assert x0 == pytest.approx(10 ** (4 - after.INSET_HALF_WIDTH_DECADES)) and x1 == pytest.approx(10 ** (4 + after.INSET_HALF_WIDTH_DECADES))
    assert 2e-4 < y1 < 4e-4                      # the round at 1e4 with its bar; the round at 1e3 lies outside the window
    assert 4e-5 / 10 ** (after.INSET_HCI_DECADES + .2) < y0 < 4e-5 / 10 ** (after.INSET_HCI_DECADES - .2)     # one decade below QSENSE, not HCI's 1e-9
    # the window ends just past the Hilbert space
    (x0, x1), _ = after.inset_window(after.ENDS_OF_THE_RUNS, means, ends, 'dimension', 'dimension', hci, space=1.2e4)
    assert x1 == pytest.approx(1.2e4 * 10 ** after.INSET_WINDOW_MARGIN)
    assert after.inset_window(after.NO_INSET, means, ends, 'dimension', 'dimension', hci) is None
    assert after.inset_window(after.ENDS_OF_THE_RUNS, means, ends.iloc[0:0], 'dimension', 'dimension', hci) is None


def test_the_closest_to_hci_window_centres_on_the_smallest_error_ratio():
    means, ends = _qsense()
    hci = _hci([50, 1e2, 1e3, 1e4, 2e4], [2e-2, 1.5e-2, 1e-5, 1e-7, 1e-8])      # QSENSE nearest HCI at 1e2 (ratio 0.67), far at 1e4
    (x0, x1), _ = after.inset_window(after.CLOSEST_TO_HCI, means, ends, 'dimension', 'dimension', hci)
    assert np.sqrt(x0 * x1) == pytest.approx(1e2)
    assert after.inset_window(after.CLOSEST_TO_HCI, means, ends, 'dimension', 'dimension', hci.iloc[0:0]) is None


def test_the_inset_takes_the_emptiest_corner_and_never_its_window():
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots()
    ax.set(xscale='log', yscale='log', xlim=(1, 1e4), ylim=(1e-6, 1))
    ax.plot(np.logspace(2.5, 3.9, 60), np.logspace(-0.5, -1, 60), 'o')      # data in the upper right
    inset = after.inset_in_the_emptiest_corner(ax, ((2e3, 8e3), (1e-2, 5e-2)))
    x0, y0, _, _ = inset.get_position().bounds
    assert x0 < .5 and y0 < .5                                               # the lower-left corner
    plt.close(fig)
    fig, ax = plt.subplots()
    ax.set(xscale='log', yscale='log', xlim=(1, 1e4), ylim=(1e-6, 1))
    ax.plot(np.logspace(0.1, 1.5, 60), np.logspace(-5.9, -4.5, 60), 'o')    # data in the lower left; the window in the upper right
    inset = after.inset_in_the_emptiest_corner(ax, ((2e3, 8e3), (1e-1, 5e-1)))
    x0, y0, _, _ = inset.get_position().bounds
    assert not (x0 < .5 and y0 < .5) and not (x0 > .5 and y0 > .5)
    plt.close(fig)


@pytest.mark.skipif(not os.path.isdir(GRID_REPORT), reason='the N2 grid report is not here')
def test_the_benchmark_after_every_round_draws_three_b_levels_with_the_inset(tmp_path):
    import matplotlib.pyplot as plt
    from sqdlab import figures_shared
    from sqdlab.store import read
    study = load_study_or_skip(GRID)
    blocks = study.sections['rounds_decided_during_the_run']['benchmark_after_every_round']
    assert [block['b_levels'] for block in blocks] == [[10000]]      # owner, 2026-11-26: the headline b alone, one block
    block = dict(blocks[0], name='t')
    assert figures_shared.inset_variants(study) == (False,)        # owner, 2026-12-10: the study draws the _no_inset variant alone
    with_insets = {**study.sections['benchmark'], 'figures': {**study.sections['benchmark']['figures'], 'inset_variants': True}}
    study = replace(study, sections={**study.sections, 'benchmark': with_insets, 'rounds_decided_during_the_run': {
        **study.sections['rounds_decided_during_the_run'], 'benchmark_after_every_round': [block]}}, fixed_conditions_in_caption=True)
    _copy_csv(GRID_REPORT, tmp_path, ('factorial_runs', 'factorial_extension_runs', 'round_run_links', 'round_runs', 'round_metrics',
                                      'benchmark_curves', 'hci'))
    runs = pd.concat([read(tmp_path, 'factorial_runs'), read(tmp_path, 'factorial_extension_runs')], ignore_index=True)
    data = runs[['jsonl', 'line', 'system', 'condition']].assign(angles='en-csf')
    figures_shared._STUDY[:] = [study]
    try:
        made = {m.name: m for m in after.rounds_decided_during_the_run_benchmark_after_every_round(study, data, tmp_path)}
    finally:
        figures_shared._STUDY[:] = []
        plt.close('all')
    text = _by_suffix(made, 't_vs_dimension_en_csf').description
    assert 'a curve per $b$ ($b = 10^{4}$)' in text
    assert 'The frame of a panel holds every curve' in text and 'magnifies the ends of the runs' in text and 'the windows: N$_2$ 1.10 Å:' in text
    assert 'sets the number of rounds, not the error' in text
    shots = _by_suffix(made, 't_vs_shots_en_csf').description
    assert 'The inset' not in shots and 'The frame of a panel holds every curve' in shots


def test_the_ablation_arms_take_the_headline_at_the_other_arms_round_count():
    from sqdlab import figures_ablation_of_the_method as ablation
    cells = pd.DataFrame({'condition': ['h', 'h', 'f', 'u'], 'rounds': [3.0, 5.0, 5.0, np.nan], 'headline': [True, True, False, False],
                          'fixed_sectors': [False, False, True, False], 'uniform': [False, False, False, True],
                          'uniform_shots_over_active_states': False, 'flat_draws_within_each_state': False, 'variant': False,
                          'system': '1.10', 'frame': 'HF', 'senset': '0-2', 'scorer': 'en_noamp', 'angles': 'en-csf', 'pp_rot': 'x',
                          'shots': 1e4, 'n': 3, 'geom_mean': 1e-3, 'geom_sem_factor': 1.1, 'geom_sd_factor': 1.2, 'error_mean': 1e-3,
                          'error_low': 9e-4, 'error_high': 1.1e-3, 'mean_dim': 100.0, 'std_dim': 1.0, 'n_spin_unknown': 0, 'err_floor': 1e-8})
    rows = ablation.arm_rows(cells)
    assert sorted(rows) == ['fixed_sectors', 'headline', 'uniform'] and list(rows['headline']['rounds']) == [5.0]
    note = ablation.admission_note(pd.DataFrame({'sector_admission_threshold': [1e-6, 1e-6], 'initial_sectors': [0.0, 0.0]}))
    assert note == 'Adaptive sector admission: every seniority allowed, from the sectors {0}, $\\epsilon_2 = 10^{-3}$ Ha'


@pytest.mark.skipif(not os.path.isdir(FIXED_REPORT), reason='the N2 end-to-end report is not here')
def test_the_ablation_and_the_benchmark_against_the_baselines_are_drawn_from_a_fixed_round_report(tmp_path):
    import matplotlib.pyplot as plt
    from sqdlab import figures_ablation_of_the_method as ablation, figures_benchmark_against_the_baselines as against, figures_shared
    study = replace(load_study_or_skip(FIXED), fixed_conditions_in_caption=True)
    _copy_csv(FIXED_REPORT, tmp_path, ('cells', 'hci'))
    cells = pd.read_csv(tmp_path / 'csv' / 'cells.csv', dtype={'system': str})
    data = cells[['condition', 'system']].assign(angles='en-csf')
    pd.DataFrame({'baseline': 'ucj_sqd_pooled_alpha_and_beta_strings', 'system': ['1.10', '1.10'], 'frame': 'HF', 'shots': [1e4, 1e5],
                  'seeds': 7, 'geom_mean': [2e-2, 1.5e-2], 'error_mean': [2e-2, 1.5e-2], 'error_low': [1e-2, 1e-2],
                  'error_high': [3e-2, 2e-2], 'mean_dim': [300.0, 800.0], 'std_dim': [10.0, 10.0], 'source': 't'}).to_csv(
        tmp_path / 'csv' / 'benchmark_curves.csv', index=False)
    figures_shared._STUDY[:] = [study]
    try:
        made = {m.name: m for m in ablation.ablation_of_the_method(study, data, tmp_path)}
        benchmark = {m.name: m for m in against.benchmark_against_the_baselines(study, data, tmp_path)}
    finally:
        figures_shared._STUDY[:] = []
        plt.close('all')
    assert sorted(n.split('ablation_of_the_method')[-1] for n in made) == ['_vs_dimension_en_csf', '_vs_shots_en_csf']
    text = _by_suffix(made, 'ablation_of_the_method_vs_shots_en_csf')
    assert 'The headline at R = 5, the round count of the other adaptive arms' in text.description
    assert any(line.startswith('Adaptive sector admission: every seniority allowed, from the sectors {0}, $\\epsilon_2 = 10^{-3}$ Ha') for line in text.conditions)
    assert any(line.startswith('$\\epsilon_2$: a sector is admitted') for line in text.conditions)       # defined once where it appears
    assert sorted(n.split('error_vs_')[-1] for n in benchmark) == ['dimension_headline_against_the_baselines_en_csf',
                                                                   'dimension_headline_against_the_baselines_no_inset_en_csf',
                                                                   'shots_headline_against_the_baselines_en_csf']
    text = _by_suffix(benchmark, 'error_vs_dimension_headline_against_the_baselines_en_csf').description
    assert 'magnifies the headline\'s largest runs' in text
    assert 'Not drawn (no data yet): UCJ-SQD (sampled determinants only), Random-CR (product of strings), Random-CR (sampled determinants only).' in text


@pytest.mark.skipif(not os.path.isdir(GRID_REPORT), reason='the N2 grid report is not here')
def test_the_heat_maps_span_the_grid_and_the_extension_one_figure_per_system(tmp_path):
    import matplotlib.pyplot as plt
    from sqdlab import figures_configurations, figures_shared
    from sqdlab.store import read
    study = replace(load_study_or_skip(GRID), fixed_conditions_in_caption=True)
    _copy_csv(GRID_REPORT, tmp_path, ('factorial_runs', 'factorial_extension_runs'))
    runs = read(tmp_path, 'factorial_runs')
    data = runs[['condition', 'system']].drop_duplicates().assign(angles='en-csf')
    figures_shared._STUDY[:] = [study]
    try:
        made = {m.name: m for m in figures_configurations.rounds_decided_during_the_run_surfaces(study, data, tmp_path)}
    finally:
        figures_shared._STUDY[:] = []
        plt.close('all')
    names = sorted(n for n in made if 'highest_scored_state_gets_b' in n)
    assert [n.split('highest_scored_state_gets_b')[-1] for n in names] == ['_en_csf_1_10', '_en_csf_1_50', '_en_csf_2_50']
    text = made[names[0]].description
    assert "the grid's levels and the extension's together" in text and 'sets the number of rounds, not the error' in text


def test_the_admission_threshold_is_written_as_epsilon_2_in_ha_in_the_fixed_round_labels():
    assert plots.admission_threshold_text(1e-6) == '$\\epsilon_2 = 10^{-3}$ Ha'
    assert plots.admission_threshold_text(1e-7) == '$\\epsilon_2 = 3.2 \\times 10^{-4}$ Ha'
    assert plots.level_label('support_residual_norm_1e-06', 'sector_selection') == 'sector admission $\\epsilon_2 = 10^{-3}$ Ha'
    assert plots.level_label('two_state_energy_lowering_1e-06', 'sector_selection') == 'sector admission scorer: two-state lowering D_2state > 1e-06 Ha'


def test_the_box_defines_epsilon_2_only_where_a_figure_uses_it(tmp_path):
    import matplotlib.pyplot as plt
    from sqdlab import figures_shared, rounds_decided_during_the_run as decided
    study = replace(load_study_or_skip(FIXED), fixed_conditions_in_caption=True)
    figures_shared._STUDY[:] = [study]
    try:
        fig, ax = plt.subplots()
        ax.plot([1, 2], [1, 2], label='a curve')
        plain = figures_shared.emit(fig, tmp_path, 'x/plain', 'd', notes=('nothing of the threshold',))
        fig, ax = plt.subplots()
        ax.plot([1, 2], [1, 2], label='sector admission $\\epsilon_2 = 10^{-3}$ Ha')
        ax.legend()
        used = figures_shared.emit(fig, tmp_path, 'x/used', 'd')
    finally:
        figures_shared._STUDY[:] = []
        plt.close('all')
    assert decided.ADMISSION_DEFINITION not in plain.conditions and decided.ADMISSION_DEFINITION in used.conditions


def test_a_fixed_round_study_declares_its_benchmark_curves_under_benchmark(tmp_path):
    from sqdlab import benchmark_curves
    study = load_study_or_skip(FIXED)
    assert set(benchmark_curves.declared(study)) == {'ucj_sqd_pooled_alpha_and_beta_strings', 'ucj_sqd_sampled_determinants_only',
                                                     'random_cr_pooled_alpha_and_beta_strings', 'random_cr_sampled_determinants_only'}
    assert benchmark_curves.smallest_shots(study) == {'ucj_sqd_pooled_alpha_and_beta_strings': 1000.0, 'ucj_sqd_sampled_determinants_only': 1000.0}
    text = open(FIXED).read()
    bad = text.replace('benchmark_curves_smallest_shots = {', 'benchmark_curves_drawn = ["nope"]\nbenchmark_curves_smallest_shots = {')
    (tmp_path / 'bad.toml').write_text(bad)
    with pytest.raises(ConfigError, match='benchmark.benchmark_curves_drawn'):
        load_study(tmp_path / 'bad.toml')
    without_reps = text.replace('[benchmark.ucj.curve]\nreps = [3]', '[benchmark.ucj.curve]\nreps = []')
    assert without_reps != text
    (tmp_path / 'no_reps.toml').write_text(without_reps)
    with pytest.raises(ConfigError, match='needs \\[benchmark.ucj.curve\\] reps'):
        load_study(tmp_path / 'no_reps.toml')


@pytest.mark.skipif(not os.path.isdir(GRID_REPORT), reason='the N2 grid report is not here')
def test_the_policy_figure_draws_the_declared_arms_through_their_rounds(tmp_path):
    import matplotlib.pyplot as plt
    from sqdlab import benchmark_after_every_round as be, figures_policies_after_every_round as policies, figures_shared
    from sqdlab.store import read
    study = replace(load_study_or_skip(GRID), fixed_conditions_in_caption=True)
    block = study.sections['rounds_decided_during_the_run']['policies_after_every_round'][0]
    assert [arm['design'] for arm in block['arms']] == ['highest_scored_state_gets_b'] * 2 + ['lowest_scored_state_gets_b'] * 2
    # this test is about the first block: the ablation blocks after it have their own test (they read the ablation experiments' runs)
    section = {**study.sections['rounds_decided_during_the_run'], 'policies_after_every_round': [block]}
    with_insets = {**study.sections['benchmark'], 'figures': {**study.sections['benchmark']['figures'], 'inset_variants': True}}      # the study leaves them out
    study = replace(study, sections={**study.sections, 'benchmark': with_insets, 'rounds_decided_during_the_run': section})
    _copy_csv(GRID_REPORT, tmp_path, ('factorial_runs', 'factorial_extension_runs', 'round_run_links', 'round_runs', 'round_metrics', 'hci'))
    runs = pd.concat([read(tmp_path, 'factorial_runs'), read(tmp_path, 'factorial_extension_runs')], ignore_index=True)
    assert all(len(be.arm_runs(runs, arm, study)) == 21 for arm in block['arms'])      # 3 systems x 7 seeds each
    # an arm of an experiment, by knobs (the ablation arms to come): selected from every run of the study by its run columns
    extension = next(e for e in study.experiments if 'energy_lowering_threshold_1e-12' in e and 'exact_pt' in e)
    every_run = pd.DataFrame({'condition': [study.experiment(extension).name] * 3 + ['other'], 'scorer': ['en_noamp', 'en_noamp', 'uniform_sectors', 'en_noamp'],
                              'shots_per_round_policy_fixed_shots': [10000.0, 1000.0, 10000.0, 10000.0], 'jsonl': 'r', 'line': [0, 1, 2, 3]})
    by_experiment = {'label': 'x', 'experiment': extension, 'knobs': {'scorer': 'en_noamp', 'shots_per_round_policy_fixed_shots': 10000}}
    assert list(be.arm_runs(runs, by_experiment, study, every_run).line) == [0]
    data = runs.assign(angles='en-csf')
    figures_shared._STUDY[:] = [study]
    try:
        made = {m.name: m for m in policies.rounds_decided_during_the_run_policies_after_every_round(study, data, tmp_path)}
    finally:
        figures_shared._STUDY[:] = []
        plt.close('all')
    assert sorted(n.split('_vs_')[-1] for n in made) == ['dimension_en_csf', 'dimension_no_inset_en_csf', 'shots_en_csf']
    text = _by_suffix(made, '_vs_dimension_en_csf')
    assert 'a curve per arm (PT; highest-scored state gets $b = 10^{4}$; Residual norm' in text.description
    assert 'Each arm at the smallest $\\epsilon_1$ it ran at ($10^{-6}$ Ha, $10^{-12}$ Ha)' in text.description
    assert any(line.startswith('Setting: the shot allocation scorer and the shot policy') and '$\\epsilon_1$ per arm' in line for line in text.conditions)


def test_a_policy_arm_is_a_design_at_every_factor_or_an_experiment_with_knobs(tmp_path):
    text = open(GRID).read()
    block = next(part for part in text.split('[[rounds_decided_during_the_run.') if part.startswith('policies_after_every_round]]'))
    bad = text.replace(', admission_threshold = 1e-6 } },\n    { label = "Residual norm', ' } },\n    { label = "Residual norm', 1)
    assert bad != text
    (tmp_path / 'bad.toml').write_text(bad)
    with pytest.raises(ConfigError, match='policies_after_every_round\\[0\\].arms\\[0\\]'):
        load_study(tmp_path / 'bad.toml')
    unknown = text.replace('benchmark_curves = []\n', 'benchmark_curves = []\n', 1).replace(
        '{ label = "PT; highest-scored state gets $b = 10^{4}$", design', '{ label = "x", experiment = "nope", knobs = {} }, { label = "PT; highest-scored state gets $b = 10^{4}$", design', 1)
    (tmp_path / 'unknown.toml').write_text(unknown)
    with pytest.raises(ConfigError, match='not a declared experiment'):
        load_study(tmp_path / 'unknown.toml')


def test_an_arm_with_a_role_takes_the_headline_palette_and_a_block_has_its_own_figure_options(tmp_path):
    from sqdlab import plots
    from sqdlab.figures_policies_after_every_round import arm_curve
    study = load_study_or_skip(GRID)
    curve = arm_curve(2.0, {'label': 'x', 'role': 'fixed_sectors'}, study, 2)
    assert (curve.color, curve.marker, curve.linestyle) == (plots.HEADLINE_STYLES['fixed_sectors'][0][0], plots.HEADLINE_STYLES['fixed_sectors'][0][1], '--')      # sectors fixed: dashed (owner, 2026-12-09)
    ablations = [b for b in study.sections['rounds_decided_during_the_run']['policies_after_every_round'] if b['name'].startswith('ablation_of_the_method')]
    assert len(ablations) == 2 and all(b['inset'] is False and b['legend_columns'] == 2 and b['marker_size'] > 3 for b in ablations)
    assert [a['role'] for a in ablations[0]['arms']] == ['headline', 'uniform_shots_over_active_states', 'flat_draws_with_adaptive_admission',
                                                         'fixed_sectors', 'uniform']
    assert ablations[0]['arms'][-1]['fixed_total_shots'] is True and len(ablations[1]['benchmark_curves']) == 4
    text = open(GRID).read()
    (tmp_path / 'bad.toml').write_text(text.replace('role = "headline"', 'role = "nope"', 1))
    with pytest.raises(ConfigError, match='role: one of'):
        load_study(tmp_path / 'bad.toml')


def test_the_caption_variant_leaves_out_the_fixed_sectors_adaptive_allocation_arm_and_its_note():
    """2026-12-09 (owner): that arm in the box variants only; the caption variants stay clean and lean."""
    from sqdlab.benchmark_after_every_round import policy_blocks
    for path in (GRID, os.path.join(_ROOT, 'studies', 'n2_14o_window0-13_rounds_and_shots_decided_during_the_run.toml')):
        study = load_study_or_skip(path)
        box = {b['name']: b for b in policy_blocks(study) if b['name'].startswith('ablation_of_the_method')}
        caption = {b['name']: b for b in policy_blocks(replace(study, fixed_conditions_in_caption=True)) if b['name'].startswith('ablation_of_the_method')}
        assert box and box.keys() == caption.keys()
        for name in box:
            assert [a['role'] for a in box[name]['arms']] == [a['role'] for a in caption[name]['arms']][:3] + ['fixed_sectors', 'uniform']
            assert 'fixed_sectors' not in [a['role'] for a in caption[name]['arms']]
            assert not any(note.startswith('Fixed sectors + adaptive allocation') for note in caption[name].get('notes', ()))
    note = [b for b in policy_blocks(study) if b['name'].startswith('ablation_of_the_method')][0]['notes'][-1]
    assert note.startswith('Fixed sectors + adaptive allocation: round 1 has no scores yet')      # 14o: the arm's note, box variant only


def test_no_two_curves_of_a_benchmark_or_ablation_figure_share_a_marker_and_the_star_is_the_rotations_alone():
    """2026-11-27 (owner): one marker shape per curve; the star marks the energy after the orbital rotation and nothing else."""
    from sqdlab import benchmark_curves, figures_policies_after_every_round, figures_benchmark_after_every_round as after_every_round
    drawn_together = [marker for name, (_, marker, _) in benchmark_curves.STYLES.items() if 'ucj_sqd' in name or 'random_cr' in name
                      if name not in ('ucj_sqd', 'random_cr')]      # the A x B arms are drawn in the older figures only
    arms = [marker for pair in plots.HEADLINE_STYLES.values() for _, marker in pair]
    every = [*drawn_together, *arms, *plots.HCI_MARKERS, *figures_policies_after_every_round.POLICY_MARKERS,
             *(marker for _, marker in after_every_round.AFTER_EVERY_ROUND_STYLES), *(marker for _, marker in plots.UCJ_STYLES)]
    assert plots.AFTER_ROTATION_MARKER == '*' and plots.AFTER_ROTATION_MARKER not in every
    headline = [marker for _, marker in plots.HEADLINE_STYLES['headline']]
    assert len(drawn_together) == len(set(drawn_together)) == 4 and len(arms) == len(set(arms)) and len(plots.HCI_MARKERS) == len(set(plots.HCI_MARKERS))
    assert not {*drawn_together} & {*arms} and not {*drawn_together} & {*plots.HCI_MARKERS}        # the benchmark figures: baselines, HCI
    assert not {*headline} & {*plots.HCI_MARKERS} and not {*headline} & {*drawn_together}          # and the headline's two curves
    after_every_round_markers = [marker for _, marker in after_every_round.AFTER_EVERY_ROUND_STYLES]
    assert not {*after_every_round_markers} & {*drawn_together, *plots.HCI_MARKERS}
    assert not {*figures_policies_after_every_round.POLICY_MARKERS} & {*drawn_together}
    assert plots.AFTER_ROTATION_MARKER_SIZE == 1.1 * plots.MARKER_SIZE


def test_hyperparameter_figures_hold_the_other_levels_at_the_headline():
    """2026-11-27 (owner): one hyperparameter at a time around the headline of the first benchmark block; epsilon_2 on the axis in Ha."""
    from sqdlab import figures_hyperparameter_tuning as tuning
    study = load_study('studies/n2_10o_rounds_and_shots_decided_during_the_run_grid.toml')
    hypers = tuning.hyperparameters('fixed_shots_to_highest_scored_state')
    held = tuning.headline_setting(study, hypers[0].column)
    assert held == {'fixed_shots_to_highest_scored_state': 10000.0, 'energy_lowering_threshold': 1e-12, 'admission_threshold': 1e-6}
    assert np.isclose(hypers[2].value(1e-6), 1e-3) and hypers[0].value(1e4) == 1e4
    runs = pd.DataFrame({'fixed_shots_to_highest_scored_state': [100, 10000, 10000, 10000], 'energy_lowering_threshold': [1e-12, 1e-12, 1e-6, 1e-12],
                         'admission_threshold': [1e-6, 1e-6, 1e-6, 1e-8]})
    assert list(tuning.others_held(runs, hypers, held, hypers[0]).index) == [0, 1]       # b free, epsilon_1 and epsilon_2 held
    assert list(tuning.others_held(runs, hypers, held, None).index) == [1]
    assert tuning.at_level(pd.Series([1e-6, 1.0000001e-6, 1e-7]), 1e-6).tolist() == [True, True, False]


def test_the_two_cost_figure_names_its_levels_in_their_units_and_keeps_the_decades_of_epsilon_2():
    """2026-11-29 (owner's idea): the shots and the dimension against one error axis; b in shots, epsilon_2 in Ha on sqrt(D_res), three decades of epsilon_2."""
    from sqdlab import figures_hyperparameter_tuning as tuning
    b, _, epsilon_2 = tuning.hyperparameters('fixed_shots_to_highest_scored_state')
    assert tuning.level_label(b, 10000.0) == '$b = 10^{4}$ shots'
    assert tuning.level_label(epsilon_2, 1e-6) == '$\\epsilon_2 = 10^{-3}$ Ha'
    assert tuning.EPSILON_2_DRAWN == (1e-4, 1e-3, 1e-2) and len(set(tuning.LEVEL_COLOURS)) >= 4 and len(set(tuning.LEVEL_MARKERS)) == len(tuning.LEVEL_MARKERS)
