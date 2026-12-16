"""The benchmark figures with a QSENSE point after every round (sqdlab.benchmark_after_every_round, owner 2026-11-25): the runs of a block,
the error before rotation, dimension and shots after every round over the seeds (an ended run keeping its last round), the end of each curve
against the run tables, the study key, and the figures drawn from a report's csv files."""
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

from sqdlab import benchmark_after_every_round as be  # noqa: E402
from sqdlab.config import ConfigError, load_study  # noqa: E402
from sqdlab.store import read  # noqa: E402
from test_suite.study_data import load_study_or_skip  # noqa: E402

GRID = os.path.join(_ROOT, 'studies', 'n2_10o_rounds_and_shots_decided_during_the_run_grid.toml')
REPORT = os.path.join(_ROOT, 'results', 'n2', 'rounds_and_shots_decided_during_the_run_grid')
BLOCK = {'name': 'after_every_round', 'title': 't', 'design': 'highest_scored_state_gets_b',
         'held': {'allocation_scorer': 'en_noamp', 'energy_lowering_threshold': 1e-12, 'admission_threshold': 1e-4}, 'b_levels': [100, 100000],
         'benchmark_curves': ['ucj_sqd_pooled_alpha_and_beta_strings', 'ucj_sqd_sampled_determinants_only',
                              'random_cr_pooled_alpha_and_beta_strings', 'random_cr_sampled_determinants_only']}
BLOCK_TEXT = '''
[[rounds_decided_during_the_run.benchmark_after_every_round]]
name = "after_every_round"
title = "t"
design = "highest_scored_state_gets_b"
held = { allocation_scorer = "en_noamp", energy_lowering_threshold = 1e-12, admission_threshold = 0.0001 }
b_levels = [100, 100000]
benchmark_curves = ["ucj_sqd_pooled_alpha_and_beta_strings", "ucj_sqd_sampled_determinants_only"]
'''


def _two_seeds():
    """Two seeds of one b: the first ends after 2 rounds, the second after 3; the second's last error below its solver tolerance."""
    chosen = pd.DataFrame({'system': '1.10', 'seed': [1, 2], 'b': 100.0, 'jsonl': 'r.jsonl', 'line': [0, 1], 'err_after': [1e-3, 4e-3],
                           'err_before': [2e-3, 1e-8], 'dim': [30.0, 50.0], 'shots_used': [200.0, 300.0], 'rounds_used': [2, 3]})
    links = pd.DataFrame({'jsonl': 'r.jsonl', 'line': [0, 1], 'run': [7, 8]})
    round_runs = pd.DataFrame({'run': [7, 8], 'E_ref': -1.0, 'tol': [1e-8, 1e-8]})
    metrics = pd.DataFrame({'run': [7, 7, 8, 8, 8], 'round': [1, 2, 1, 2, 3], 'E0': [-0.99, -0.998, -0.98, -0.99, -1.0 + 1e-10],
                            'cumulative_unique_dets': [10, 30, 20, 40, 50], 'shots_cumulative': [100, 200, 100, 200, 300]})
    return chosen, links, round_runs, metrics


def test_the_mean_after_a_round_keeps_an_ended_seed_at_its_last_round():
    chosen, links, round_runs, metrics = _two_seeds()
    values = be.round_values(chosen, links, round_runs, metrics)
    assert list(values.columns) == be.ROUND_COLUMNS and len(values) == 5
    assert values.error_before_rotation.min() == pytest.approx(1e-8)           # below the solver tolerance: drawn at it
    means = be.round_means(values)
    assert list(means.columns) == be.MEAN_COLUMNS and list(means['round']) == [1, 2, 3] and list(means.running) == [2, 2, 1]
    third = means.iloc[2]
    assert third.dimension == pytest.approx(40.0) and third.shots_so_far == pytest.approx(250.0)      # seed 1 kept at round 2
    assert third.error_mean == pytest.approx(np.sqrt(2e-3 * 1e-8))                                       # the geometric mean
    checks = be.end_checks(means, be.end_points(chosen))
    assert (checks[['error_before_rotation', 'dimension', 'shots']] < 1e-9).all().all() and int(checks.last_round.iloc[0]) == 3
    with pytest.raises(ValueError, match='without a round history'):
        be.round_values(chosen, links.iloc[:1], round_runs, metrics)


def test_the_runs_of_a_block_are_its_design_at_every_held_level_and_its_b_levels():
    study = load_study_or_skip(GRID)
    runs = pd.DataFrame({'design': ['highest_scored_state_gets_b'] * 4 + ['lowest_scored_state_gets_b'],
                         'allocation_scorer': ['en_noamp', 'en_noamp', 'en_noamp', 'residual_norm_noamp', 'en_noamp'],
                         'energy_lowering_threshold': [1e-12, 1e-12, 1e-4, 1e-12, 1e-12], 'admission_threshold': 1e-4,
                         'fixed_shots_to_highest_scored_state': [100, 1000, 100, 100, 100]})
    chosen = be.selected_runs(runs, BLOCK, study)
    assert list(chosen.index) == [0] and list(chosen.b) == [100.0]
    assert be.held_levels(BLOCK, study) == {'scorer': 'en_noamp', 'epsilon_1_ha': 1e-12, 'epsilon_2_ha2': 1e-4}


def test_the_block_is_declared_explicitly(tmp_path):
    text = open(GRID).read() + BLOCK_TEXT
    (tmp_path / 'ok.toml').write_text(text)
    assert load_study(tmp_path / 'ok.toml').sections['rounds_decided_during_the_run']['benchmark_after_every_round'][-1]['b_levels'] == [100, 100000]
    held = 'held = { allocation_scorer = "en_noamp", energy_lowering_threshold = 1e-12, admission_threshold = 0.0001 }'
    for broken, message in ((text.replace(held, held.replace(' }', ', fixed_shots_to_highest_scored_state = 100 }')), 'other factors'),
                            (text.replace(held, held.replace(', admission_threshold = 0.0001', '')), 'other factors'),
                            (text.replace(held, held.replace('1e-12', '2e-12')), 'other factors'),
                            (text.replace('b_levels = [100, 100000]', 'b_levels = [100, 300]'), 'b_levels'),
                            (text.replace('b_levels = [100, 100000]', 'b_levels = []'), 'b_levels'),
                            (text.replace('name = "after_every_round"', 'name = "after every round"'), 'name'),
                            (text + BLOCK_TEXT, 'one per block'),
                            (text.replace('"ucj_sqd_sampled_determinants_only"]\n', '"ucj_sqd_sampled_determinant"]\n'), 'benchmark_curves'),
                            (text.replace('"ucj_sqd_sampled_determinants_only"]\n', '"ucj_sqd_pooled_alpha_and_beta_strings"]\n'), 'benchmark_curves'),
                            (text.replace('benchmark_curves = ["ucj_sqd_pooled_alpha_and_beta_strings", "ucj_sqd_sampled_determinants_only"]\n', ''),
                             'benchmark_curves')):
        assert broken != text
        (tmp_path / 's.toml').write_text(broken)
        with pytest.raises(ConfigError, match=message):
            load_study(tmp_path / 's.toml')


def test_stars_that_lie_on_each_other_are_named_in_the_caption():
    from sqdlab import figures_benchmark_after_every_round
    ends = pd.DataFrame({'b': [100.0, 1e5], 'dimension': [2732.0, 2732.0], 'shots_used': [685.0, 5.7e5], 'error_after': [9.99e-4, 9.99e-4]})
    assert 'The stars of $b = 100$ and $b = 10^{5}$ coincide' in figures_benchmark_after_every_round.coincident_stars_text(ends, 'dimension')
    assert figures_benchmark_after_every_round.coincident_stars_text(ends, 'shots_used') == ''


@pytest.mark.skipif(not os.path.isdir(REPORT), reason='the N2 grid report is not here')
def test_the_n2_curves_end_at_the_run_tables_and_are_drawn_from_the_report(tmp_path):
    import matplotlib.pyplot as plt
    from sqdlab import figures_benchmark_after_every_round, figures_shared
    study = load_study_or_skip(GRID)
    with_insets = {**study.sections['benchmark'], 'figures': {**study.sections['benchmark']['figures'], 'inset_variants': True}}      # the study leaves them out
    study = replace(study, sections={**study.sections, 'benchmark': with_insets, 'rounds_decided_during_the_run': {
        **study.sections['rounds_decided_during_the_run'], 'benchmark_after_every_round': [dict(BLOCK, held={**BLOCK['held'], 'admission_threshold': 0.0001})]}})
    runs = pd.concat([read(REPORT, 'factorial_runs'), read(REPORT, 'factorial_extension_runs')], ignore_index=True)
    chosen = be.selected_runs(runs, BLOCK, study)
    assert len(chosen) == 42                      # 3 systems x 2 b x 7 seeds
    values = be.round_values(chosen, read(REPORT, 'round_run_links'), read(REPORT, 'round_runs'), read(REPORT, 'round_metrics'))
    means, ends = be.round_means(values), be.end_points(chosen)
    every = read(REPORT, 'factorial_every_setting')
    checks = be.end_checks(means, ends, every[every.design == BLOCK['design']], be.held_levels(BLOCK, study))
    assert (checks[['dimension', 'shots']] == 0).all().all()
    assert (checks[['error_before_rotation', 'error_after_rotation']] < 1e-8).all().all()
    (tmp_path / 'csv').mkdir()
    for name in ('factorial_runs', 'factorial_extension_runs', 'round_run_links', 'round_runs', 'round_metrics', 'benchmark_curves', 'hci'):
        source = next(p for p in (os.path.join(REPORT, 'csv', f) for f in os.listdir(os.path.join(REPORT, 'csv'))) if p.endswith(f'_{name}.csv'))
        shutil.copy(source, tmp_path / 'csv' / f'{name}.csv')
    # the two sampled-determinants baselines left out of the copied curves: listed by the block, no rows, named as not drawn (no error)
    curves = pd.read_csv(tmp_path / 'csv' / 'benchmark_curves.csv', dtype={'system': str})
    curves[~curves.baseline.str.contains('sampled_determinants_only')].to_csv(tmp_path / 'csv' / 'benchmark_curves.csv', index=False)
    data = chosen[['jsonl', 'line', 'system', 'condition']].assign(angles='en-csf')
    made = {m.name: m for m in figures_benchmark_after_every_round.rounds_decided_during_the_run_benchmark_after_every_round(study, data, tmp_path)}
    plt.close('all')
    # one figure per axis, a panel per geometry (owner, 2026-11-25: "all three geometries of N2 in the same figure")
    assert sorted(made) == ['benchmark/after_every_round_vs_dimension_en_csf', 'benchmark/after_every_round_vs_dimension_no_inset_en_csf',
                            'benchmark/after_every_round_vs_shots_en_csf']
    text = made['benchmark/after_every_round_vs_dimension_en_csf'].description
    assert ('N$_2$ 1.10 Å: $b = 100$ after rounds 8, 11, 13, 13, 16, 16, 20, $b = 10^{5}$ after rounds 34, 36, 39, 39, 47, 50, 56; '
            'N$_2$ 1.50 Å:') in text, text[:400]
    assert 'a panel per system (N$_2$ 1.10 Å, N$_2$ 1.50 Å, N$_2$ 2.50 Å), one y axis for all' in text
    assert 'QSENSE is diagonalized in the span of its sampled determinants' in text
    # the two sampled-determinants baselines are listed but have no rows in this report yet: named, not drawn, no error
    assert 'Not drawn (no data yet): UCJ-SQD (sampled determinants only), Random-CR (sampled determinants only).' in text
    assert 'The runs at the smallest $\\epsilon_1$ ($10^{-12}$ Ha)' in text and 'the star: the end of the runs after it' in text
    # the box (here in the caption): the energies these figures draw, not the study's line, and the setting with its epsilon_1
    figures_shared._STUDY[:] = [replace(study, fixed_conditions_in_caption=True)]
    try:
        made = figures_benchmark_after_every_round.rounds_decided_during_the_run_benchmark_after_every_round(figures_shared._STUDY[0], data, tmp_path)
    finally:
        figures_shared._STUDY[:] = []
        plt.close('all')
    for m in made:
        energies = [line for line in m.conditions if 'energies:' in line]
        assert energies == [figures_benchmark_after_every_round.AFTER_EVERY_ROUND_ENERGIES]
        assert 'Setting: t, $\\epsilon_1 = 10^{-12}$ Ha' in m.conditions


def test_a_leaving_label_keeps_off_the_data_and_another_label():
    # the places beside the exit lie on data, so the label goes to a side of the panel (each place scored where it really is: a side
    # is in axes fraction), not onto the label already in the lower left corner
    import matplotlib.pyplot as plt
    from matplotlib.text import Text
    from sqdlab import figures_label_placement
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.set(xscale='log', yscale='log', xlim=(1, 1e4), ylim=(1e-4, 1))
    xs = np.logspace(2.5, 4, 60)
    for y in np.logspace(-4, -1.5, 25):
        ax.plot(xs, np.full_like(xs, y), color='k', lw=.5)
    taken = ax.annotate('Another curve passes outside this range', (.02, .03), xycoords='axes fraction')
    figures_label_placement.label_a_curve_where_it_leaves(ax, [3e3, 3e3], [1e-1, 1e-6], color='g', leaves='Random-CR leaves the frame here',
                                          outside='-', among_labels=True)
    label = ax.texts[-1]
    fig.draw_without_rendering()
    renderer = fig.canvas.get_renderer()
    label.update_positions(renderer)
    box, points = Text.get_window_extent(label, renderer), figures_label_placement._drawn_points(ax)
    covered = ((points[:, 0] >= box.x0) & (points[:, 0] <= box.x1) & (points[:, 1] >= box.y0) & (points[:, 1] <= box.y1)).sum()
    assert label.get_text() == 'Random-CR leaves the frame here' and label.anncoords == 'axes fraction' and covered == 0
    assert not box.overlaps(Text.get_window_extent(taken, renderer))
    plt.close(fig)


def test_stars_within_one_percent_coincide():
    from sqdlab import figures_benchmark_after_every_round
    ends = pd.DataFrame({'b': [100.0, 1e5], 'dimension': [2732.0, 2732.0], 'shots_used': [685.0, 5.7e5],
                         'error_after': [9.990702570475496e-4, 9.990964717729001e-4]})       # [2Fe-2S] at sqrt(D_res) > 1e-2 Ha
    assert 'coincide' in figures_benchmark_after_every_round.coincident_stars_text(ends, 'dimension')
    assert figures_benchmark_after_every_round.coincident_stars_text(ends.assign(error_after=[9.99e-4, 1.2e-3]), 'dimension') == ''


def test_the_panels_share_the_y_axis_unless_one_would_be_squeezed():
    from sqdlab import figures_benchmark_after_every_round
    near = [((1, 10), (1e-4, 1e-1)), ((1, 10), (1e-3, 2e-1))]          # 3.0 and 2.3 of 3.3 decades
    assert figures_benchmark_after_every_round.shared_y(near) == pytest.approx((1e-4, 2e-1))
    assert figures_benchmark_after_every_round.shared_y([((1, 10), (1e-6, 1e-1)), ((1, 10), (1e-2, 2e-1))]) is None      # 1.3 of 5.3 decades
    assert figures_benchmark_after_every_round.shared_y([((1, 10), (1e-3, 1e-1))]) == pytest.approx((1e-3, 1e-1))       # one panel: its own


def _both_kinds(system='1.10'):
    """Benchmark curve points of both kinds of UCJ-SQD and the product-of-strings random-CR for one system."""
    rows = []
    for baseline, errors in (('ucj_sqd_pooled_alpha_and_beta_strings', (3e-2, 2e-2, 1.5e-2)),
                             ('ucj_sqd_sampled_determinants_only', (4e-2, 3e-2, 2.5e-2)),
                             ('random_cr_pooled_alpha_and_beta_strings', (3e-2, 2e-3, 1e-8))):
        for shots, error in zip((1e3, 1e4, 1e5), errors):
            rows.append({'baseline': baseline, 'system': system, 'frame': 'HF', 'shots': shots, 'seeds': 7, 'geom_mean': error,
                         'error_mean': error, 'error_low': error / 1.2, 'error_high': error * 1.2, 'mean_dim': shots / 2, 'std_dim': 10.0,
                         'source': 'baseline_runs.csv'})
    return pd.DataFrame(rows)


def test_each_baseline_is_drawn_with_and_without_the_product_of_strings():
    import matplotlib.pyplot as plt
    from sqdlab import benchmark_curves, figures_configurations
    names = {b: benchmark_curves.KIND_NAMES[b] for b in BLOCK['benchmark_curves']}
    fig, ax = plt.subplots()
    figures_configurations.benchmark_curves_drawn(ax, _both_kinds(), '1.10', 'dimension', names=names)
    lines = {line.get_label(): line for line in ax.get_lines()}
    plt.close(fig)
    product, sampled = lines['UCJ-SQD (product of strings)'], lines['UCJ-SQD (sampled determinants only)']
    assert product.get_color() == sampled.get_color() and product.get_marker() != sampled.get_marker()      # one method one colour; no two curves share a marker shape (owner, 2026-11-27)
    assert product.get_linestyle() != sampled.get_linestyle() and sampled.get_markerfacecolor() == 'white'
    assert product.get_markerfacecolor() != 'white'
    assert 'Random-CR (product of strings)' in lines


def test_the_sampled_determinants_baselines_are_read_as_their_methods_are():
    from sqdlab import benchmark_curves
    study = load_study_or_skip(GRID)
    table = pd.DataFrame({'baseline': ['random_cr_sampled_determinants_only'] * 2 + ['ucj_sqd_sampled_determinants_only'] * 2,
                          'system': '1.10', 'frame': 'HF', 'replicate': 1, 'seed': 1, 'shots': 1000, 'ucj_repetitions': [np.nan, np.nan, 3, 1],
                          'recovery_iteration': [1, 2, np.nan, np.nan], 'is_last_recovery_iteration': [False, True, np.nan, np.nan]})
    random_cr = benchmark_curves.baseline_rows(table, 'random_cr_sampled_determinants_only', study)
    assert list(random_cr.recovery_iteration) == [2]                    # its last recovery iteration
    ucj = benchmark_curves.baseline_rows(table, 'ucj_sqd_sampled_determinants_only', study)
    assert list(ucj.ucj_repetitions) == benchmark_curves.ucj_curve_reps(study)     # the declared curve's repetitions
    assert 'sampled determinants only' in __import__('sqdlab.figures_configurations', fromlist=['x']).product_text('ucj_sqd_sampled_determinants_only')


def test_the_seeds_of_a_baseline_are_said_once_when_every_system_has_the_same():
    from sqdlab import benchmark_curves, figures_configurations
    study = load_study_or_skip(GRID)
    curves = pd.concat([_both_kinds(s) for s in ('1.10', '1.50', '2.50')], ignore_index=True)
    names = {b: benchmark_curves.KIND_NAMES[b] for b in BLOCK['benchmark_curves']}
    caption, counts, note = figures_configurations.benchmark_curves_text(study, curves, ['1.10', '1.50', '2.50'], 'dimension', frame='',
                                                          chosen=BLOCK['benchmark_curves'], names=names)
    # one line for the baselines that share their seeds (main session, 2026-11-25: the box said it once per geometry and baseline)
    assert counts == ('Seeds, UCJ-SQD (with and without the product of strings), Random-CR (product of strings): 7 at each shot budget and system',)
    assert not any('1.50' in line for line in counts)
    assert note == ('UCJ-SQD, Random-CR and HCI: energies without orbital rotation',)       # by method, the two kinds once
    uneven = curves[~((curves.system == '1.50') & (curves.shots == 1e5))]
    _, counts, _ = figures_configurations.benchmark_curves_text(study, uneven.assign(seeds=np.where(uneven.system == '2.50', 5, 7)), ['1.10', '1.50', '2.50'],
                                                 'dimension', frame='', chosen=BLOCK['benchmark_curves'], names=names)
    assert any('N$_2$ 1.10 Å: 7 at each shot budget; N$_2$ 1.50 Å' in line for line in counts)
    both = pd.concat([curves, curves[curves.baseline == 'random_cr_pooled_alpha_and_beta_strings'].assign(baseline='random_cr_sampled_determinants_only')])
    _, counts, _ = figures_configurations.benchmark_curves_text(study, both, ['1.10', '1.50', '2.50'], 'dimension', frame='', chosen=BLOCK['benchmark_curves'],
                                                 names=names)
    assert counts == ('Seeds, UCJ-SQD and Random-CR, each with and without the product of strings: 7 at each shot budget and system',)


def test_the_admission_threshold_is_written_as_epsilon_2_in_ha_when_the_study_says_so(tmp_path):
    # owner, 2026-11-25: "let's stop showing epsilon2 with the squared root: just epsilon2 now"; the threshold stays in Ha, never Ha^2
    from sqdlab import rounds_decided_during_the_run as decided
    text = open(GRID).read()
    switch = 'symbol_names_the_square_root = true\n'
    assert text.count(switch) == 1
    study = load_study(GRID)
    factor = decided.admission_factor(study)
    assert decided.level_label(factor, 1e-6) == '$\\epsilon_2 = 10^{-3}$ Ha' and decided.axis_label(factor) == '$\\epsilon_2$ (Ha)'
    assert decided.admission_symbol(study) == '$\\epsilon_2$' and decided.admission_text(study, 1e-8) == '$\\epsilon_2 = 10^{-4}$ Ha'
    (tmp_path / 'old.toml').write_text(text.replace(switch, ''))
    old = load_study(tmp_path / 'old.toml')          # without the switch: epsilon_2 in Ha too, the default since 2026-11-25
    factor = decided.admission_factor(old)
    assert decided.level_label(factor, 1e-6) == '$\\epsilon_2 = 10^{-3}$ Ha' and decided.admission_symbol(old) == '$\\epsilon_2$'
    (tmp_path / 'older.toml').write_text(text.replace(switch, 'symbol_names_the_square_root = false\n'))
    older = load_study(tmp_path / 'older.toml')      # false: the older notation, the square root written out
    factor = decided.admission_factor(older)
    assert decided.level_label(factor, 1e-6) == '$\\sqrt{\\epsilon_2} = 10^{-3}$ Ha' and decided.axis_label(factor) == '$\\sqrt{\\epsilon_2}$ (Ha)'
    assert decided.admission_symbol(older) == '$\\sqrt{\\epsilon_2}$'
    (tmp_path / 'bad.toml').write_text(text.replace('square_root_unit = "Ha"', '', 1))
    with pytest.raises(ConfigError, match='symbol_names_the_square_root'):
        load_study(tmp_path / 'bad.toml')


def test_a_table_that_uses_epsilon_2_defines_it_once(tmp_path):
    from sqdlab import rounds_decided_during_the_run as decided, tables
    out = tables.TableDir(tmp_path, None, '', definitions=(('\\epsilon_2', decided.ADMISSION_DEFINITION),))
    tables.write(out, 'with', pd.DataFrame({'$\\epsilon_2$ (Ha)': ['$10^{-3}$']}), 'A table.')
    tables.write(out, 'without', pd.DataFrame({'$b$': ['$100$']}), 'Another.')
    assert (tmp_path / 'with.tex').read_text().count('a sector is admitted when its residual norm') == 1
    assert 'a sector is admitted' not in (tmp_path / 'without.tex').read_text()


def test_an_experiment_arms_rows_may_carry_the_run_tables_reference_columns():
    """The rows of an experiment arm come from the run table, which has E_ref and tol; the round tables' own must win, not clash."""
    chosen, links, round_runs, metrics = _two_seeds()
    plain = be.round_values(chosen, links, round_runs, metrics)
    carrying = be.round_values(chosen.assign(E_ref=-5.0, tol=0.5), links, round_runs, metrics)
    pd.testing.assert_frame_equal(plain, carrying)


def test_a_fixed_budget_arm_is_a_point_per_shot_budget_in_the_order_of_the_budgets():
    rows = pd.DataFrame({'system': '1.10', 'shots': [1e5, 1e5, 1e4, 1e4], 'seed': [1, 2, 1, 2], 'err': [1e-3, 4e-3, 1e-2, 1e-2],
                         'dim': [200.0, 400.0, 100.0, 100.0]})
    means = be.fixed_budget_means(rows, 3.0)
    assert list(means.columns) == be.MEAN_COLUMNS and list(means['round']) == [1, 2] and set(means.b) == {3.0}
    assert list(means.shots_so_far) == [1e4, 1e5] and list(means.shots_so_far_sd) == [0.0, 0.0]
    assert list(means.seeds) == [2, 2] and list(means.dimension) == [100.0, 300.0]
    assert means.error_mean.iloc[1] == pytest.approx(np.sqrt(1e-3 * 4e-3))                  # the geometric mean, as the round curves


def test_actual_fixed_budget_draws_do_not_change_nominal_budget_selection():
    rows = pd.DataFrame({'system': ['fe2s2', 'fe2s2'], 'shots': [1000, 1000],
                         'shots_used': [512, 512], 'seed': [1, 2], 'err': [1e-3, 1e-3], 'dim': [100, 100]})
    selected = rows[rows.shots >= 1000]
    means = be.fixed_budget_means(selected, 3.0)
    assert len(means) == 1 and means.iloc[0].shots_so_far == 512
    assert means.iloc[0].shots_so_far_sd == 0
    assert selected.shots.tolist() == [1000, 1000]


def test_an_arm_of_an_experiment_without_runs_is_empty_and_not_an_error(tmp_path):
    study = load_study_or_skip(GRID)
    name = next(e for e in study.experiments if 'energy_lowering_threshold_1e-12' in e and 'exact_pt' in e)
    arm = {'label': 'x', 'experiment': name, 'knobs': {'scorer': 'en_noamp', 'shots_per_round_policy_fixed_shots': 10000}}
    frame = pd.DataFrame({'condition': ['another experiment'], 'jsonl': 'r', 'line': [0]})       # no run of this arm, no knob columns
    assert be.arm_runs(pd.DataFrame(), arm, study, frame).empty
