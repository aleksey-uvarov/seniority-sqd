"""Regressions of the 2026-10-26 hostile review of the plotting code: each test fails on the code before the fix."""
import numpy as np
import pandas as pd
import pytest
from matplotlib import pyplot as plt
from test_suite.study_data import load_study_or_skip
from sqdlab import benchmark, figures, figures_shared, figures_subspace_states_and_round_scores, plots, round_states
from sqdlab.analysis import add_scorer, sector_kinds


def test_a_scorer_name_with_a_comma_is_one_legend_part_and_stays_in_the_legend():
    label = 'D_res > 1e-6; shot allocation scorer: Exact PT, no amplitude access, 3 rounds'
    assert [text for _, text in plots.label_parts(label)] == ['D_res > 1e-6', 'shot allocation scorer: Exact PT, no amplitude access', '3 rounds']
    shortened, moved = plots.shared_legend_parts([label, label.replace('D_res > 1e-6', 'D_res > 1e-7')])
    assert all('no amplitude access' in entry for entry in shortened)          # before: the qualifier moved to the box on its own
    assert [text for _, _, text in moved] == ['3 rounds']


def test_round_score_rows_never_pool_two_configurations_of_a_system():
    study = load_study_or_skip('studies/old_adhoc_and_neg/fe2s2_important_reruns.toml')
    frame = pd.DataFrame({'system': 'fe2s2', 'condition': ['full', 'full', 'restricted'], 'senset': ['0-2-4-6-8-10', '0-2-4-6-8-10', '6-8-10'],
                          'seed': [1, 2, 1], 'shots': 1e5})
    rows = figures_subspace_states_and_round_scores.score_rows(study, frame)
    assert [(key, len(part)) for _, key, _, part in rows] == [(('full', '0-2-4-6-8-10'), 2), (('restricted', '6-8-10'), 1)]
    assert rows[1][2] == plots.system_title(study, 'fe2s2') + r', $\Omega \in \{6, 8, 10\}$'
    text = ' '.join(figures_shared.seed_lines(rows))           # counted per configuration: 2 and 1, never 2 for the pooled system
    assert '2 (' in text and '1 (' in text


def test_every_budget_from_1e4_has_its_own_colour():
    colours = [figures_subspace_states_and_round_scores.budget_color(shots) for shots in (1e4, 1e5, 1e6, 1e7, 1e8)]
    assert len({tuple(np.round(c, 6)) for c in colours}) == 5


def test_state_panels_name_the_allocation_scorer_with_its_amplitude_access():
    study = load_study_or_skip('studies/old_adhoc_and_neg/fe2s2_10o_end_to_end.toml')
    condition = next(iter(study.experiments))
    frame = add_scorer(pd.DataFrame({'condition': condition, 'method': ['en', 'residual_norm'], 'amp_access': [False, False]}))
    titles = [title.replace('\n', ' ') for _, title, _ in figures_subspace_states_and_round_scores.state_arms(study, frame)]      # titles wrap
    assert 'PT, no amplitude access' in titles[0] and 'Squared residual norm, no amplitude access' in titles[1]


def test_growth_runs_of_a_round_table_are_expanding_sectors():
    rows = pd.DataFrame({'condition': 'growth', 'method': 'en', 'gradual_sector_growth': [True], 'sector_admission_scorer': [np.nan]})
    assert sector_kinds(rows) == {'expanding'}


def test_a_role_that_keeps_part_of_a_cell_is_refused():
    cells = pd.DataFrame({'curve': ['a'], 'shots': [1e5], 'n': [5]})
    with pytest.raises(ValueError, match='only some replicates'):
        benchmark.mark(cells, pd.DataFrame({'curve': ['a'], 'shots': [1e5], 'n': [3]}), ['curve', 'shots'], 'headline')
    assert benchmark.mark(cells, cells, ['curve', 'shots'], 'headline').headline.tolist() == [True]


def test_figures_run_leaves_no_module_state_behind(tmp_path):
    from test_suite.test_sqdlab_figures import data, study_with
    frame, _ = data()
    frame['rounds'], frame['angles'] = 3, 'en-csf'
    (tmp_path / 'csv').mkdir()
    figures.run(study_with({}), frame, output_dir=tmp_path)
    assert plots.UNNAMED_ANGLES is None and not figures_shared._STUDY and not figures_shared._REPORT_PREFIX and not figures_shared._SECTOR_KINDS
    assert plots.curve_label('MLE deflated PT', pd.DataFrame({'angles': ['en-csf'], 'rounds': [3.], 'n': [5]})).startswith('MLE deflated PT, EN-CSF angles')


def test_variants_at_two_round_counts_differ_by_their_markers_when_the_line_style_is_the_admission_score():
    frame = pd.DataFrame({'condition': 'arm', 'scorer': 'en_noamp', 'rounds': [3., 3., 5., 5.], 'angles': 'en-csf', 'shots': [1e5, 1e6] * 2,
                          'geom_mean': [1e-3, 5e-4, 9e-4, 4e-4], 'n': 3})
    fig, ax = plt.subplots()
    figures_shared.variant_curves(ax, frame, 'shots', 'geom_mean', colors={'arm': 'C0'}, experiments={'arm': 'D_res > 1e-6'}, headline=set(),
                           styles=figures_shared.line_styles(frame), admission={'arm': 'support_residual_norm'})
    faces = [line.get_markerfacecolor() for line in ax.get_lines()]
    plt.close(fig)
    assert faces[0] != 'none' and faces[1] == 'none'


def test_uniform_reference_draws_one_curve_per_seniority_set():
    frame = pd.DataFrame({'senset': ['0-2-4-6', '0-2-4-6', '6-8', '6-8'], 'shots': [1e5, 1e6] * 2, 'geom_mean': [3e-4, 1e-4, 5e-4, 4e-4], 'n': 5})
    fig, ax = plt.subplots()
    figures_shared.uniform_curve(ax, frame, 'shots', 'geom_mean')
    labels = ax.get_legend_handles_labels()[1]
    plt.close(fig)
    assert len(labels) == 2 and r'\{6, 8\}' in labels[1]


def test_rotation_gain_is_stated_per_system():
    study = load_study_or_skip('studies/old_adhoc_and_neg/n2_14o_window0-13_end_to_end.toml')
    states = pd.DataFrame({'system': ['1.10', '1.10', '2.50', '2.50'], 'file': ['a', 'a', 'b', 'b'], 'rounds': 3.,
                           'state': ['final_before_rotation', 'final_after_rotation'] * 2, 'energy_error': [1e-3, 9e-4, 2e-3, 1.2e-3]})
    text = figures_subspace_states_and_round_scores.rotation_gain_text(study, states, 3.)
    assert 'lowers every run' in text and '1.10 Å: 10 % and 10 %' in text and '2.50 Å: 40 % and 40 %' in text


def test_a_state_file_naming_another_checkout_maps_into_this_one_or_reports_it():
    here = {'fcidump': '/scratch/someone/seniority-sqd/hamiltonians/N2_at_different_stretch_distances/14o/minimal_examples_no_cheating_orbenes/'
                       'n2_1_10_ccpvdz_14o10e_FCIDUMP'}
    assert round_states.exported_fcidump(here) == 'hamiltonians/N2_at_different_stretch_distances/14o/minimal_examples_no_cheating_orbenes/n2_1_10_ccpvdz_14o10e_FCIDUMP'
    assert round_states.exported_fcidump({'fcidump': '/scratch/someone/hamiltonians/missing/FCIDUMP'}) is None


def test_figures_run_leaves_no_module_state_behind_when_it_fails(tmp_path, monkeypatch):
    from test_suite.test_sqdlab_figures import data, study_with
    frame, _ = data()
    frame['rounds'], frame['angles'] = 3, 'en-csf'
    (tmp_path / 'csv').mkdir()

    def fail(*_args, **_kwargs):
        raise ValueError('several active spaces')
    monkeypatch.setattr(plots, 'report_prefix', fail)
    with pytest.raises(ValueError):
        figures.run(study_with({}), frame, output_dir=tmp_path)
    assert plots.UNNAMED_ANGLES is None and not figures_shared._STUDY and not figures_shared._SECTOR_KINDS and not figures_shared._SPIN_TARGETED


def test_the_state_figure_proxy_labels_stay_whole_in_the_legend():
    labels = [r'final energy after the orbital rotation ($E - E_\mathrm{FCI}$, at R + 0.25)', r'realized $E_0 - E_\mathrm{FCI}$ (shifted right by 0.08)',
              '$10^{5}$ shots']
    shortened, moved = plots.shared_legend_parts(labels)
    assert shortened == labels and moved == []


def test_a_finished_report_is_read_by_its_bare_csv_names(tmp_path):
    from sqdlab.store import read
    (tmp_path / 'csv').mkdir()
    pd.DataFrame({'a': [1, 2]}).to_csv(tmp_path / 'csv' / 'n2_10o10e_fixedsectors_cells.csv', index=False)
    pd.DataFrame({'a': [3]}).to_csv(tmp_path / 'csv' / 'n2_10o10e_fixedsectors_ucj_cells.csv', index=False)       # another table that ends the same
    assert len(read(tmp_path, 'cells')) == 2 and read(tmp_path, 'missing').empty
    pd.DataFrame({'a': [4]}).to_csv(tmp_path / 'csv' / 'n2_10o10e_expandingsectors_cells.csv', index=False)
    with pytest.raises(ValueError, match='several prefixed'):
        read(tmp_path, 'cells')


def test_round_score_rows_split_the_allocation_scorers_too():
    study = load_study_or_skip('studies/old_adhoc_and_neg/fe2s2_important_reruns.toml')
    frame = add_scorer(pd.DataFrame({'system': 'fe2s2', 'condition': 'full', 'senset': '0-2-4-6-8-10', 'method': 'en', 'amp_access': [True, False],
                                     'seed': 1, 'shots': 1e5}))
    titles = [title for _, _, title, _ in figures_subspace_states_and_round_scores.score_rows(study, frame)]
    assert len(titles) == 2 and 'PT, amplitude access' in titles[0] and 'PT, no amplitude access' in titles[1]


def test_a_single_initial_sector_read_back_from_a_csv_is_an_integer():
    assert figures_shared._fixed_value('initial_sectors', 0.0) == '{0}' and figures_shared._fixed_value('initial_sectors', '0-2') == '{0, 2}'


def test_round_score_rows_of_one_system_never_share_a_title_and_keep_rows_without_a_set():
    study = load_study_or_skip('studies/old_adhoc_and_neg/fe2s2_important_reruns.toml')
    frame = add_scorer(pd.DataFrame({'system': 'fe2s2', 'condition': ['c1', 'c2', 'c2'], 'senset': ['0-2-4-6-8-10', '0-2-4-6-8-10', None],
                                     'method': ['en', 'en', 'residual_norm'], 'amp_access': False, 'seed': 1, 'shots': 1e5}))
    rows = figures_subspace_states_and_round_scores.score_rows(study, frame)
    assert sum(len(part) for _, _, _, part in rows) == 3                        # the row without a set is kept
    titles = [title for _, _, title, _ in rows]
    assert len(set(titles)) == len(titles)                                      # the experiment joins a title the set and scorer leave ambiguous


def test_a_share_that_is_not_zero_never_prints_as_zero_percent():
    assert figures_subspace_states_and_round_scores.share_text(.003) == '<1%' and figures_subspace_states_and_round_scores.share_text(.25) == '25%' and figures_subspace_states_and_round_scores.share_text(0) == '0%'
