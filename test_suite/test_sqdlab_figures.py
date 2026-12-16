"""Figures: comparisons against ablations, legends, dimension lines, figure ``.tex`` files, DMRG weights."""
from dataclasses import replace
from math import comb
from types import SimpleNamespace
import numpy as np
from test_suite.study_data import load_study_or_skip
import pandas as pd
import pytest
from sqdlab import ablate, benchmark, figures, figures_ablations_and_comparisons, figures_benchmark, figures_configurations, figures_diagnostics, figures_label_placement, figures_rounds_decided_during_the_run, figures_shared, plots, seniority
from sqdlab.analysis import prepare
from sqdlab.columns import RUN_COLUMNS, UCJ_COLUMNS
from sqdlab.references import attach_errors
from sqdlab.config import ConfigError, load_study
from sqdlab.provenance import Provenance, all_figures_tex, figure_tex

def data():
    rows = []
    for method in ('uniform', 'en'):
        for rep in range(1, 6):
            for shots in (10000, 100000):
                row = dict.fromkeys(RUN_COLUMNS, np.nan)
                row.update(condition='synthetic', group='fe2s2', system='fe2s2', frame='CASSCF', method=method, replicate=rep, seed=rep,
                           shots=shots, pp_rot='none', senset='0-2-4-6-8-10', kind='full',
                           E_before=-10 + np.exp(.1 * rep) / shots * (2 if method == 'uniform' else 1), S2_before=0., dim=100,
                           t_total=rep + shots / 1000, t_sample_total=np.nan)
                rows.append(row)
    refs = {'fe2s2': SimpleNamespace(energy=-10.)}
    return attach_errors(pd.DataFrame(rows), refs), refs


N2_SECTOR_DIMENSIONS = {0: 252, 2: 6300, 4: 25200, 6: 25200, 8: 6300, 10: 252}


def test_sector_dimensions_are_the_known_ones_and_sum_to_the_hilbert_space():
    dims = {s: seniority.sector_dimension(10, (5, 5), s) for s in range(0, 11, 2)}
    assert dims == N2_SECTOR_DIMENSIONS and sum(dims.values()) == comb(10, 5) ** 2
    assert seniority.sector_dimension(10, (5, 5), 3) == 0


def test_dimension_lines_use_the_set_in_use():
    study = load_study_or_skip('studies/old_adhoc_and_neg/n2.toml')
    lines = dict(seniority.dimension_lines(study, '1.10', ['0-2-4-6', '0-2-4-6', '8-10']))
    assert lines['FCI dimension'] == comb(10, 5) ** 2
    assert lines[r'Seniority-sector dimension ($\Omega$ = 0-2-4-6)'] == 252 + 6300 + 25200 + 25200
    assert lines[r'Seniority-sector dimension ($\Omega$ = 8-10)'] == 6300 + 252 and len(lines) == 3


def test_scorer_names_apply_only_to_scorer_levels():
    """``en`` is a scorer and an angle source: the angle-source legend must not read 'Exact PT'."""
    assert plots.level_label('en', 'method') == 'PT, amplitude access'
    assert plots.level_label('en', 'angles') == 'EN angles'
    assert plots.level_label('en') == 'en' and plots.level_label('en-csf', 'angles') == 'EN-CSF angles'


def test_curve_label_states_angles_rounds_and_replicates():
    frame = pd.DataFrame({'angles': ['en-csf'] * 3, 'rounds': [3.] * 3, 'n': [5, 3, 5]})
    assert plots.curve_label('MLE deflated PT', frame) == 'MLE deflated PT, EN-CSF angles, 3 rounds, 3 or 5 replicates'     # exact, never a range
    frame['shots'] = [1e5, 1e6, 1e7]
    assert plots.curve_label('MLE deflated PT', frame) == 'MLE deflated PT, EN-CSF angles, 3 rounds, 5 replicates (3 at 1e6)'
    assert plots.curve_label('Uniform sampling', pd.DataFrame({'angles': ['mp2'], 'rounds': [np.nan], 'n': [5]})) == 'Uniform sampling, MP2 angles, 5 replicates'
    assert plots.curve_label('UCJ-SQD', pd.DataFrame({'n': [5]}), angles='CCSD') == 'UCJ-SQD, CCSD angles, 5 replicates'


def study_with(sections):
    return replace(load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml'), sections=sections)


def test_comparisons_get_a_figure_and_a_table_but_no_tests(tmp_path):
    from sqdlab import tables
    frame, _ = data()
    frame = pd.concat([frame.assign(rounds=3, angles='en-csf'), frame.assign(rounds=9, angles='en-csf')], ignore_index=True)
    spec = {'name': 'rounds', 'factor': 'rounds', 'reference': 3, 'levels': [3, 9], 'blocks': ['system'], 'filter': {'method': ['en']}}
    study = study_with({'ablation': [{**spec, 'name': 'rounds_on_off'}], 'comparison': [spec]})
    ablate.run(study, frame, output_dir=tmp_path)
    assert set(pd.read_csv(tmp_path / 'csv' / 'ablation_tests.csv').ablation) == {'rounds_on_off'}
    assert set(pd.read_csv(tmp_path / 'csv' / 'ablation_by_shots.csv').ablation) == {'rounds_on_off'}
    data_ = prepare(frame, study)
    made = figures_ablations_and_comparisons.ablations(study, data_, tmp_path) + figures_ablations_and_comparisons.comparisons(study, data_, tmp_path)
    names = {m.name for m in made}
    assert 'ablations/ablation_rounds_on_off_en_csf_vs_shots' in names and 'diagnostics/comparison_rounds_en_csf_vs_shots' in names     # angle source and view in every name
    assert 'ablations/comparison_rounds' not in names and not (tmp_path / 'figures' / 'ablations' / 'comparison_rounds.png').exists()
    out = tables.TableDir(tmp_path / 'tables')
    assert tables.ablation_table(study, spec, data_, out, 'comparison') == ['comparison_rounds_en_csf']


def test_every_figure_has_a_tex_with_provenance(tmp_path, monkeypatch):
    frame, refs = data()
    frame['rounds'] = 3
    frame['angles'] = 'en-csf'
    frame = attach_errors(frame, refs)
    sections = {'benchmark': {'qsense': {'condition': 'synthetic', 'method': 'en', 'rounds': [3]}},
                'power': {'filter': {'system': 'fe2s2'}, 'pp_rot': ['none']},
                'comparison': [{'name': 'scorers', 'factor': 'method', 'reference': 'uniform', 'levels': ['uniform', 'en'], 'blocks': ['system']}]}
    study = study_with(sections)
    ucj = frame[frame.method == 'uniform'].assign(source='new_ucj', legacy=False, reps=1, split_spins=False).reindex(columns=UCJ_COLUMNS)
    monkeypatch.setattr(benchmark, 'load_ucj', lambda s: ucj)
    benchmark.run(study, runs=frame, refs=refs, output_dir=tmp_path)
    index = figures.run(study, frame, output_dir=tmp_path, provenance=Provenance.build(study, {}))
    assert {'diagnostics/fe2s2_10o10e_fixedsectors_error_vs_shots_all_scorers_en_csf', 'diagnostics/fe2s2_10o10e_fixedsectors_error_vs_dimension_all_scorers_en_csf'} <= set(index.figure)     # one per angle source, named by the system and its fixed sectors (owner, 2026-10-25)
    assert not any('bars' in f or 'by_scorer' in f or f.startswith('convergence/') for f in index.figure)
    for name in index.figure:
        tex = (tmp_path / 'figures' / f'{name}.tex').read_text()
        assert (tmp_path / 'figures' / f'{name}.pdf').exists() and '\\includegraphics' in tex and '\\caption[' in tex
        assert 'Generated' in tex and 'git commit' in tex
    tex = (tmp_path / 'figures' / 'benchmark' / 'fe2s2_10o10e_fixedsectors_error_vs_shots_headline_en_csf.tex').read_text()
    assert 'synthetic' in tex and '5 replicates' in tex and 'Replicates: 5.' in tex and 'EN-CSF' in tex
    assert '\\graphicspath{{benchmark/}}' in (tmp_path / 'figures' / 'fe2s2_10o10e_fixedsectors_all_figures.tex').read_text()


def test_headline_figures_draw_the_declared_fixed_sector_curve(tmp_path, monkeypatch):
    """2026-10-26 (owner): [benchmark.fixed_sectors] adds adaptive sampling over every sector from round 1 to the two headline figures, so they
    draw a fixed and an expanding set of sectors (named so) and state its replicates."""
    frame, refs = data()
    en = frame[frame.method == 'en'].assign(rounds=3, angles='en-csf')
    admission = en.assign(condition='admission', gradual_sector_growth=True, initial_sectors='0',
                          sector_admission_scorer='support_residual_norm', sector_admission_threshold=1e-6)
    every = en.assign(condition='every_state', gradual_sector_growth=False).query('replicate <= 3')
    frame = attach_errors(pd.concat([frame[frame.method == 'uniform'].assign(angles='en-csf'), admission, every], ignore_index=True), refs)
    study = study_with({'benchmark': {'qsense': {'condition': 'admission', 'method': 'en', 'rounds': [3]},
                                      'fixed_sectors': {'condition': 'every_state', 'method': 'en', 'rounds': [3]},
                                      'headline_caption_note': 'Uniform curve: a floor the shots cannot pass.'}})
    monkeypatch.setattr(benchmark, 'load_ucj', lambda s: pd.DataFrame(columns=UCJ_COLUMNS))
    benchmark.run(study, runs=frame, refs=refs, output_dir=tmp_path)
    index = figures.run(study, frame, output_dir=tmp_path, provenance=Provenance.build(study, {}))
    headline = [f for f in index.figure if f.startswith('benchmark/') and '_headline' in f]
    assert len(headline) == 2 and all('fixed_and_expandingsectors_error_vs_' in f for f in headline)
    tex = (tmp_path / 'figures' / f'{headline[0]}.tex').read_text()
    assert 'fixed set of sectors' in tex and 'Replicates: 5; 3 for' in tex
    assert all('Uniform curve: a floor the shots cannot pass.' in (tmp_path / 'figures' / f'{f}.tex').read_text() for f in headline)     # headline_caption_note


def test_headline_figures_draw_the_declared_flat_draw_curve(tmp_path, monkeypatch):
    """2026-11-10 (owner): [benchmark.flat_draws_within_each_state] adds the headline with flat draws within each state to the two headline
    figures; their captions say what the draws are and name uniform sampling for its shot allocation."""
    frame, refs = data()
    frame = frame.assign(angles='en-csf', flat_sampling_within_each_state=False)
    admission = frame[frame.method == 'en'].assign(rounds=3, condition='admission', gradual_sector_growth=True, initial_sectors='0',
                                                   sector_admission_scorer='support_residual_norm', sector_admission_threshold=1e-6)
    flat = admission.assign(condition='admission_flat', flat_sampling_within_each_state=True)
    frame = attach_errors(pd.concat([frame[frame.method == 'uniform'], admission, flat], ignore_index=True), refs)
    study = study_with({'benchmark': {'qsense': {'condition': 'admission', 'method': 'en', 'rounds': [3]},
                                      'flat_draws_within_each_state': {'condition': 'admission_flat', 'method': 'en', 'rounds': [3]}}})
    monkeypatch.setattr(benchmark, 'load_ucj', lambda s: pd.DataFrame(columns=UCJ_COLUMNS))
    benchmark.run(study, runs=frame, refs=refs, output_dir=tmp_path)
    index = figures.run(study, frame, output_dir=tmp_path, provenance=Provenance.build(study, {}))
    headline = [f for f in index.figure if f.startswith('benchmark/') and '_headline' in f]
    assert len(headline) == 2
    for name in headline:
        tex = (tmp_path / 'figures' / f'{name}.tex').read_text()
        assert 'flat draws within each state' in tex and 'uniform shot allocation' in tex and 'uniform sampling' not in tex


def test_headline_figures_draw_the_declared_uniform_over_active_states_curve(tmp_path, monkeypatch):
    """2026-11-12 (owner): [benchmark.uniform_shots_over_active_states] adds the headline experiment's uniform_sectors runs to the two headline
    figures; their captions and boxes say how its shots are split."""
    frame, refs = data()
    frame = frame.assign(angles='en-csf')
    admission = frame[frame.method == 'en'].assign(rounds=3, condition='admission', gradual_sector_growth=True, initial_sectors='0',
                                                   sector_admission_scorer='support_residual_norm', sector_admission_threshold=1e-6)
    active = admission.assign(method='uniform_sectors', amp_access=None)
    frame = attach_errors(pd.concat([frame[frame.method == 'uniform'], admission, active], ignore_index=True), refs)
    study = study_with({'benchmark': {'qsense': {'condition': 'admission', 'method': 'en', 'rounds': [3]},
                                      'uniform_shots_over_active_states': {'condition': 'admission', 'method': 'uniform_sectors', 'rounds': [3]}}})
    monkeypatch.setattr(benchmark, 'load_ucj', lambda s: pd.DataFrame(columns=UCJ_COLUMNS))
    benchmark.run(study, runs=frame, refs=refs, output_dir=tmp_path)
    index = figures.run(study, frame, output_dir=tmp_path, provenance=Provenance.build(study, {}))
    headline = [f for f in index.figure if f.startswith('benchmark/') and '_headline' in f]
    assert len(headline) == 2
    for name in headline:
        tex = (tmp_path / 'figures' / f'{name}.tex').read_text()
        assert 'split equally over the active states' in tex and 'uniform shot allocation' in tex


def test_headline_curves_each_get_their_own_colour_and_marker():
    """2026-10-26 (owner): one colour and one marker per curve in the headline figures, uniform sampling among them."""
    q = pd.DataFrame({'condition': ['admission'] * 4, 'scorer': 'en_noamp', 'rounds': [5, 5, 3, 3]})
    fixed = pd.DataFrame({'condition': ['every_state'] * 2, 'scorer': 'en_noamp', 'rounds': [3, 3]})
    styles = figures_benchmark.headline_curve_styles(q, fixed)
    assert styles[('admission', 'en_noamp', 3)] == plots.HEADLINE_STYLES['headline'][0]         # the smallest round count first
    drawn = [*styles.values(), plots.HEADLINE_STYLES['uniform'][0]]
    assert len(styles) == 3 and len({c for c, _ in drawn}) == len({m for _, m in drawn}) == 4
    # 2026-11-10: the headline with flat draws within each state, R = 3 and 5, gets two more (none of them UCJ-SQD's)
    flat = pd.DataFrame({'condition': ['admission_flat'] * 2, 'scorer': 'en_noamp', 'rounds': [5, 3]})
    styles = figures_benchmark.headline_curve_styles(q, fixed, flat)
    assert styles[('admission_flat', 'en_noamp', 3)] == plots.HEADLINE_STYLES['flat_draws_within_each_state'][0]
    drawn = [*styles.values(), plots.HEADLINE_STYLES['uniform'][0], plots.UCJ_STYLES[0]]
    assert len(styles) == 5 and len({c for c, _ in drawn}) == len({m for _, m in drawn}) == 7
    # 2026-11-12: uniform over the active states in the headline's own experiment at R = 5: its own colour and marker, the headline's R = 5 kept
    active = pd.DataFrame({'condition': ['admission'], 'scorer': 'uniform_sectors', 'rounds': [5]})
    styles = figures_benchmark.headline_curve_styles(q, fixed, flat, active)
    assert styles[('admission', 'uniform_sectors', 5)] == plots.HEADLINE_STYLES['uniform_shots_over_active_states'][0]
    assert styles[('admission', 'en_noamp', 5)] == plots.HEADLINE_STYLES['headline'][1]
    drawn = [*styles.values(), plots.HEADLINE_STYLES['uniform'][0], plots.UCJ_STYLES[0]]
    assert len(styles) == 6 and len({c for c, _ in drawn}) == len({m for _, m in drawn}) == 8


def test_rounds_as_curves_keep_one_colour_per_level_and_draw_r_as_line_style():
    """2026-11-11 (owner): R = 3 and 5 overlaid in one ablation panel: the level is the colour, R the line style (solid, dashed), the
    legend names both."""
    import matplotlib.pyplot as plt
    frame, _ = data()
    frame = frame[frame.method == 'en']
    frame = pd.concat([frame.assign(rounds=r, cap=c, condition=f'{c}_{r}') for r in (5., 3.) for c in ('quarter_pi', 'sixth_pi')],
                      ignore_index=True)
    spec = {'factor': 'cap', 'levels': ['quarter_pi', 'sixth_pi'], 'curves_by': 'rounds'}
    fig, ax = plt.subplots()
    figures_ablations_and_comparisons.contrast_panel(ax, frame, spec, SimpleNamespace(sections={}, chem_acc_ha=1.6e-3), as_bars=False)
    drawn = {line.get_label().removesuffix(', 5 replicates'): (line.get_color(), line.get_linestyle())
             for line in ax.lines if not line.get_label().startswith('_')}
    plt.close(fig)
    assert drawn['quarter_pi, 3 rounds'][1] == drawn['sixth_pi, 3 rounds'][1] == '-'
    assert drawn['quarter_pi, 5 rounds'][1] == drawn['sixth_pi, 5 rounds'][1] == '--'
    assert drawn['quarter_pi, 3 rounds'][0] == drawn['quarter_pi, 5 rounds'][0] != drawn['sixth_pi, 3 rounds'][0]


def test_figure_tex_escapes_and_names_the_pdf():
    tex = figure_tex('error_vs_shots', 'Error against shots. Second sentence.', 'Experiment a_b.')
    assert '{error\\_vs\\_shots.pdf}' not in tex and '{error_vs_shots.pdf}' in tex       # a file name is not escaped
    assert '\\caption[{Error against shots}]{' in tex and 'a\\_b' in tex and '\\label{fig:error_vs_shots}' in tex
    assert '\\label{fig:benchmark:error_vs_shots}' in figure_tex('error_vs_shots', 'x', 'y', 'benchmark')
    assert '\\input{a/b.tex}' in all_figures_tex(['a/b'])


def test_config_validates_diagnostics_and_shared_declaration_names():
    from sqdlab.config import _check_analysis
    top = {'ablation': [{'name': 'x', 'factor': 'rounds', 'reference': 3, 'levels': [3, 9]}],
           'comparison': [{'name': 'x', 'factor': 'method', 'reference': 'en', 'levels': ['en', 'uniform']}]}
    with pytest.raises(ConfigError, match='unique'):
        _check_analysis(top, set(), set())
    for bad in ([1], [10.5], 'ten', [True]):
        with pytest.raises(ConfigError, match='dmrg_bond_dims'):
            _check_analysis({'diagnostics': {'dmrg_bond_dims': bad}}, set(), set())
    with pytest.raises(ConfigError):
        _check_analysis({'diagnostics': {'dmrg_bond_dim': [10]}}, set(), set())
    _check_analysis({'diagnostics': {'dmrg_bond_dims': [10, 20]}}, set(), set())


def test_dmrg_seniority_weights_approach_the_fci_ones(tmp_path):
    pytest.importorskip('block2')
    from sqdlab.dmrg import dmrg_weights
    from sqdlab.references import study_references
    study = load_study_or_skip('studies/old_adhoc_and_neg/n2.toml')
    system = study.systems['1.10']
    path = system.fcidump('HF')
    fci = seniority.sector_weights(study_references(study)['1.10'].frames['HF'].civec(), seniority.norbitals(path), system.nelec)
    table = dmrg_weights(path, system.nelec, 100, tmp_path)
    assert np.isclose(table.weight.sum(), 1) and (table.dimension.to_numpy() == fci.dimension.to_numpy()).all()
    assert np.allclose(table.weight.to_numpy(), fci.weight.to_numpy(), atol=2e-4)
    assert table.energy[0] - study_references(study)['1.10'].energy < 1e-3
    again = dmrg_weights(path, system.nelec, 100, tmp_path)          # the second call reads the cache
    assert again.weight.tolist() == table.weight.tolist()


def test_hci_curves_are_one_per_seed_and_frame():
    fig, axes = plots.grid(1, 1)
    hci = pd.DataFrame({'dim': [10, 20, 30, 12, 24, 36], 'err': [.1, .01, .001, .2, .02, .002], 'eps': [1e-2, 1e-3, 1e-4] * 2, 'seed': 'hf', 'frame': ['HF'] * 3 + ['DMRG'] * 3})
    figures_shared.hci_curves(axes[0, 0], hci)
    lines = axes[0, 0].get_lines()
    head = r'HCI ($\epsilon$ from 1e-2 to 1e-4)'
    assert [line.get_label() for line in lines] == [head + ', HF seed, HF frame', head + ', HF seed, DMRG frame']
    assert not axes[0, 0].texts          # the thresholds are in the legend, not on the points
    assert all(np.all(np.diff(line.get_xdata()) > 0) for line in lines)


def test_a_point_label_moves_off_the_points_of_another_curve():
    """2026-10-27 (owner): the AF seed's 1e-4 label sat on HF points above and to the right of it; it takes a free corner instead."""
    fig, axes = plots.grid(1, 1)
    ax = axes[0, 0]
    ax.plot([1000., 1e4, 1e5], [1e-2, 1e-3, 1e-4], 'o')
    figures_shared.point_label(ax, '1e-4', (1e4, 1e-3), 'gray')
    ax.set(xscale='log', yscale='log', xlim=(500, 2e5), ylim=(5e-5, 2e-2))
    label, = ax.texts
    fig.draw_without_rendering()
    box = label.get_window_extent(fig.canvas.get_renderer())
    ax.plot(*ax.transData.inverted().transform([(box.x0 + box.x1) / 2, (box.y0 + box.y1) / 2]), 'rs')     # a point under the label, above right
    plots.place_point_labels(fig)
    assert label.get_gid() == plots.POINT_LABEL and label.xyann != (4, 3)
    points = plots._data_points(ax)
    box = label.get_window_extent(fig.canvas.get_renderer())
    assert not ((points[:, 0] >= box.x0) & (points[:, 0] <= box.x1) & (points[:, 1] >= box.y0) & (points[:, 1] <= box.y1)).any()


def test_line_styles_follow_the_round_count_not_the_order_of_appearance():
    """R ascending: the smallest round count is solid, the next dashed, wherever it first appears; a missing one (uniform sampling) is solid."""
    frame = pd.DataFrame({'condition': ['a', 'a', 'b', 'b'], 'rounds': [9., 3., np.nan, 9.]})
    assert figures_shared.line_styles(frame) == {3.: 0, 9.: 1}
    assert plots.LINESTYLES == ('-', '--', '-.') and figures_shared.line_styles(frame.drop(columns='rounds')) == {}


def test_line_style_tells_the_admission_score_in_a_figure_with_admission_runs():
    """Dashed for the residual norm, dotted for the two-state lowering, solid without admission; the round count only when no run admits."""
    frame = pd.DataFrame({'condition': ['dres', 'd2', 'growth'], 'rounds': [3., 9., 3.],
                          'sector_admission_scorer': ['support_residual_norm', 'two_state_energy_lowering', np.nan]})
    admission = figures_shared.admission_scorers(frame)
    assert admission == {'dres': 'support_residual_norm', 'd2': 'two_state_energy_lowering'}
    styles = figures_shared.line_styles(frame)
    assert [figures_shared.curve_linestyle(r, styles, admission, c) for c, r in zip(frame.condition, frame.rounds)] == ['--', ':', '-']
    assert figures_shared.curve_linestyle(9., styles, {}, 'd2') == '--'          # no admission run: the round count again
    assert [plots.selection_admission_scorer(s) for s in ('support_residual_norm_1e-06', 'two_state_energy_lowering_1e-05', 'growth')] == \
        ['support_residual_norm', 'two_state_energy_lowering', None]


def test_subset_cells_refuse_a_filter_that_keeps_several_frames():
    frame, _ = data()
    frame = pd.concat([frame, frame.assign(frame='DMRG')], ignore_index=True)
    frame['rounds'] = 3
    frame['angles'] = 'en-csf'
    study = study_with({'power': {'filter': {'system': 'fe2s2'}, 'pp_rot': ['none']}})
    with pytest.raises(ValueError, match='several frames'):
        figures_shared.subset_cells(study, prepare(frame, study))


def test_figures_run_without_any_figure_and_captions_separate_ucj_from_qsense(tmp_path):
    study = study_with({})
    (tmp_path / 'csv').mkdir()
    assert figures.run(study, data()[0], output_dir=tmp_path).empty
    assert (tmp_path / 'figures' / 'fe2s2_10o10e_fixedsectors_all_figures.tex').exists()
    provenance = Provenance.build(study, {})
    rows = pd.DataFrame({'condition': ['x', None], 'n': [5, 3], 'pp_rot': ['analytical_max20', 'none'], 'reps': [np.nan, 2], 'source': [None, 'UCJ_SQD']})
    caption = provenance.caption(rows)
    assert 'post-sampling rotation: analytical_max20.' in caption and 'post-sampling rotation: none.' in caption
    assert 'analytical_max20/none' not in caption and 'UCJ-SQD data: UCJ_SQD' in caption


def test_ols_level_names_are_cleaned_in_one_place():
    assert ablate.clean_level("C(Q('rounds'), Treatment(reference=3))[T.9]") == '9' and ablate.clean_level('unavailable') == 'unavailable'
    assert ablate.clean_level("C(Q('window'), Treatment(reference=1.0))[T.3.0]") == '3'


def test_fixed_conditions_box_lists_constants_and_per_system_constants():
    from dataclasses import replace
    from sqdlab import figures_shared
    study = replace(load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml'), fixed_conditions=('Fe2S2 (30e, 20o)',))
    frame = pd.DataFrame({'system': ['a', 'a', 'b', 'b'], 'shots': [1e4, 1e5, 1e4, 1e5], 'angles': ['en-csf'] * 4, 'rounds': [3, 9, 3, 9],
                          'initial_sectors': ['0', '0', '0-2-4', '0-2-4'], 'senset': ['0-2-4-6'] * 4, 'round1_budget_share': [1 / 3, 1 / 9, 1 / 3, 1 / 9]})
    text = ' | '.join(figures_shared.fixed_conditions_lines(study, frame))
    assert text.startswith('Fe2S2 (30e, 20o)')
    assert 'pair angles: EN-CSF angles' in text
    assert 'initial sectors:' in text and '{0}' in text and '{0, 2, 4}' in text
    assert 'share of the budget in round 1: even split (1/R)' in text
    assert '$R$:' not in text          # rounds vary: they are drawn, not fixed
    assert text.endswith('shots: $10^{4}$ to $10^{5}$')
    arms = frame.assign(round1_budget_share=[0.25, 0.25, 1 / 3, 1 / 9])
    assert 'R = 3: 0.25, 0.333' in ' | '.join(figures_shared.fixed_conditions_lines(study, arms))


def test_a_contrast_figure_with_too_many_panels_is_drawn_once_per_system(tmp_path, monkeypatch):
    frame, _ = data()
    systems = ['1.10', '1.50', '2.50']
    frame = pd.concat([frame.assign(system=s, group=s, rounds=r, angles='en-csf') for s in systems for r in (3, 9)], ignore_index=True)
    spec = {'name': 'rounds', 'factor': 'rounds', 'reference': 3, 'levels': [3, 9], 'blocks': ['system'], 'filter': {'method': ['en']}}
    study = replace(load_study_or_skip('studies/old_adhoc_and_neg/n2.toml'), sections={'comparison': [spec]})
    monkeypatch.setattr(figures_ablations_and_comparisons, 'MAX_PANELS', 2)          # three systems x one block: 3 panels, more than 2
    names = {m.name for m in figures_ablations_and_comparisons.comparisons(study, prepare(frame, study), tmp_path)}
    assert {n.replace('n2_10o10e_fixedsectors_', '') for n in names} >= {f'diagnostics/comparison_rounds_{s}_en_csf_vs_shots' for s in ('1_10', '1_50', '2_50')}
    monkeypatch.setattr(figures_ablations_and_comparisons, 'MAX_PANELS', 6)
    assert len({m.name for m in figures_ablations_and_comparisons.comparisons(study, prepare(frame, study), tmp_path)}) == 1


def test_split_figures_name_their_experiment_by_what_tells_it_apart():
    long = 'n2_14o_window0-13_end_to_end_HF_sen0-2-4-6-8_angles-en-csf_window1_enrichrounds_enrich_nosplitspins_pprot-analytical_max20_spin_'
    tokens = figures_diagnostics.experiment_tokens([long + 'admission_support_residual_norm_1e-6_angleref_fixed_reference', long + 'all_states_from_round1'])
    assert list(tokens.values()) == ['_admission_support_residual_norm_1e_6_angleref_fixed_reference', '_all_states_from_round1']
    assert figures_diagnostics.experiment_tokens(['only']) == {'only': ''}


def test_one_font_scale_sets_every_text_size_and_the_default_keeps_todays(tmp_path):
    from matplotlib import pyplot as plt
    from sqdlab.config import ConfigError, _check_analysis
    for bad in ('big', True, 0, -1.):
        with pytest.raises(ConfigError, match='font_scale'):
            _check_analysis({'benchmark': {'figures': {'font_scale': bad}}}, set(), set())
    _check_analysis({'benchmark': {'figures': {'font_scale': 1.4}}}, set(), set())
    fig, _ = plots.grid(1, 1)
    default = {key: plt.rcParams[key] for key in ('axes.labelsize', 'xtick.labelsize', 'legend.fontsize', 'legend.title_fontsize')}
    plt.close(fig)
    try:
        plots.set_font_scale(1.4)
        fig, _ = plots.grid(1, 1)
        relative = 1.4 / plots.DEFAULT_FONT_SCALE
        assert all(plt.rcParams[key] == pytest.approx(value * relative) for key, value in default.items())
        assert plots.TITLE_SIZE == pytest.approx(14) and plots.REFERENCE_SIZE == pytest.approx(.75 * 9 * 1.4)
        assert plots.text_size(7) == pytest.approx(7 * relative)
        plt.close(fig)
        for _ in range(5):                     # scaled from the default sizes, never from the current ones: no compounding
            fig, _ = plots.grid(1, 1)
            plt.close(fig)
        assert all(plt.rcParams[key] == pytest.approx(value * relative) for key, value in default.items())
    finally:
        plots.set_font_scale()
    fig, _ = plots.grid(1, 1)
    assert {key: plt.rcParams[key] for key in default} == default and plots.text_size(7) == 7
    plt.close(fig)


def test_a_decision_between_threshold_levels_names_the_threshold_and_its_levels():
    # epsilon_1: sqrt(epsilon_1) is drawn at the levels; epsilon_2: the bound's lines (owner, 2026-11-23)
    def arm(e1, e2, admission='squared'):
        return pd.DataFrame({'rounds_policy_energy_lowering_threshold': [e1] * 2, 'sector_admission_threshold': [e2] * 2,
                             'sector_admission_scorer': [admission] * 2})

    eps1 = [('a', [arm(1e-4, 1e-6), arm(1e-6, 1e-6)]), ('b', [arm(1e-4, 1e-6), arm(1e-6, 1e-6)])]
    assert figures_rounds_decided_during_the_run.promised_errors(eps1) == ('\\epsilon_1', [pytest.approx(1e-4), pytest.approx(1e-6)])
    assert figures_rounds_decided_during_the_run.promised_errors([('a', [arm(1e-6, 1e-6), arm(1e-6, 1e-8)])]) == ('\\epsilon_2', [pytest.approx(1e-6), pytest.approx(1e-8)])
    # D_res against its square root: two thresholds in different units, no promise; the same levels in every arm (the scorer): none either
    assert figures_rounds_decided_during_the_run.promised_errors([('a', [arm(1e-6, 1e-6), arm(1e-6, 1e-3, 'not squared')])]) is None
    assert figures_rounds_decided_during_the_run.promised_errors([('a', [arm(1e-5, 1e-6), arm(1e-5, 1e-6)])]) is None


def test_hci_is_drawn_with_and_without_the_singlet_enforced_and_the_any_spin_cache_key_is_unchanged(tmp_path):
    # owner, 2026-11-23: both HCI curves in every figure that draws HCI; comparisons still read csv/hci.csv alone
    import hashlib
    import json
    from types import SimpleNamespace
    from unittest import mock
    import matplotlib.pyplot as plt
    from sqdlab import baselines
    (tmp_path / 'csv').mkdir()
    points = pd.DataFrame({'system': ['1.10'] * 2, 'frame': ['HF'] * 2, 'seed': ['hf'] * 2, 'eps': [1e-3, 1e-4], 'dim': [100, 1000],
                           'E': [-1., -1.1], 'err': [1e-2, 1e-3]})
    points.to_csv(tmp_path / 'csv' / 'hci.csv', index=False)
    points.assign(dim=[150, 1600], err=[2e-2, 2e-3]).to_csv(tmp_path / 'csv' / 'hci_singlet.csv', index=False)
    drawn = figures_shared.figure_hci(tmp_path)
    assert sorted(drawn.spin.unique()) == ['any', 'singlet'] and len(drawn) == 4
    fig, ax = plt.subplots()
    figures_shared.hci_curves(ax, drawn)
    labels = [t for t in ax.get_legend_handles_labels()[1]]
    plt.close(fig)
    assert any('lowest root of any spin' in t for t in labels) and any('singlet enforced' in t for t in labels)
    # the any-spin curve keeps the identity (cache key) it had before the singlet option
    path = tmp_path / 'FCIDUMP'
    path.write_text('x')
    system, settings = SimpleNamespace(nelec=(5, 5), af_blocks=None), {'eps': [1e-3], 'tol': 1e-9}
    old = {'sha256': hashlib.sha256(b'x').hexdigest(), 'nelec': (5, 5), 'eps': [1e-3], 'seed': 'hf', 'blocks': None, 'tol': 1e-9,
           'version': baselines.CACHE_VERSION}
    cached = tmp_path / 'cache'
    cached.mkdir()
    pd.DataFrame({'num_sds': [1], 'energy': [-1.], 'eps': [1e-3], 'iteration': [0]}).to_csv(
        cached / f'{hashlib.sha256(json.dumps(old, sort_keys=True).encode()).hexdigest()}.csv', index=False)
    with mock.patch('experiments.fe2s2_hci_seed_comparison.run_pyci_hci', side_effect=AssertionError('recomputed')):
        assert len(baselines.cached_curve(path, system, settings, 'hf', cached)) == 1


def test_hci_spin_completed_every_iteration_is_a_third_curve_with_its_own_cache_key_and_the_others_keep_theirs(tmp_path):
    # owner, 2026-12-11: HCI with the determinant set spin completed after every iteration (any-spin root), drawn beside the plain curve
    import hashlib
    import json
    from unittest import mock
    import matplotlib.pyplot as plt
    from sqdlab import baselines
    (tmp_path / 'csv').mkdir()
    points = pd.DataFrame({'system': ['1.10'] * 2, 'frame': ['HF'] * 2, 'seed': ['hf'] * 2, 'eps': [1e-3, 1e-4], 'dim': [100, 1000], 'E': [-1., -1.1], 'err': [1e-2, 1e-3]})
    points.to_csv(tmp_path / 'csv' / 'hci.csv', index=False)
    points.assign(dim=[140, 1300], err=[.8e-2, .7e-3]).to_csv(tmp_path / 'csv' / 'hci_completed.csv', index=False)
    drawn = figures_shared.figure_hci(tmp_path)
    assert sorted(drawn.spin.unique()) == ['any', 'completed'] and len(drawn) == 4
    fig, ax = plt.subplots()
    figures_shared.hci_curves(ax, drawn)
    lines = {line.get_label(): line for line in ax.get_lines()}
    plt.close(fig)
    completed, = (line for label, line in lines.items() if 'spin completed every iteration' in label)
    assert completed.get_linestyle() == '-.' and list(completed.get_xdata()) == [140, 1300] and any('lowest root of any spin' in label for label in lines)
    # every spin kind has a cache key of its own, the any-spin and singlet ones as before the completed kind existed
    path = tmp_path / 'FCIDUMP'
    path.write_text('x')
    system, settings = SimpleNamespace(nelec=(5, 5), af_blocks=None), {'eps': [1e-3], 'tol': 1e-9}
    identity = {'sha256': hashlib.sha256(b'x').hexdigest(), 'nelec': (5, 5), 'eps': [1e-3], 'seed': 'hf', 'blocks': None, 'tol': 1e-9, 'version': baselines.CACHE_VERSION}
    cached = tmp_path / 'cache'
    cached.mkdir()
    pd.DataFrame({'num_sds': [1], 'energy': [-1.], 'eps': [1e-3], 'iteration': [0]}).to_csv(
        cached / f'{hashlib.sha256(json.dumps({**identity, "spin": "singlet"}, sort_keys=True).encode()).hexdigest()}.csv', index=False)
    trajectory = pd.DataFrame({'num_dets': [1, 5], 'energy': [-1., -1.5]})
    with mock.patch('experiments.fe2s2_hci_seed_comparison.grow_pyci_hci_singlet', side_effect=AssertionError('recomputed')), \
            mock.patch('experiments.fe2s2_hci_seed_comparison.grow_pyci_hci_spin_completed', return_value=(trajectory, None, None)) as grown:
        assert len(baselines.cached_curve(path, system, settings, 'hf', cached, spin='singlet')) == 1
        assert baselines.cached_curve(path, system, settings, 'hf', cached, spin='completed').num_sds.tolist() == [1, 5] and grown.call_count == 1
        baselines.cached_curve(path, system, settings, 'hf', cached, spin='completed')
        assert grown.call_count == 1          # the second call reads the cache


def test_the_spin_completed_grid_runs_for_the_declared_seeds_only_and_the_other_kinds_for_every_seed(tmp_path):
    # owner, 2026-12-11: [2Fe-2S] draws the spin-completed HCI curve for the AF seed only
    from unittest import mock
    from sqdlab import baselines
    (tmp_path / 'csv').mkdir()
    system = SimpleNamespace(frames={'HF': 'x'}, fcidump=lambda frame: 'FCIDUMP', af_blocks=((0,), (1,)))
    study, refs = SimpleNamespace(systems={'1.10': system}), {'1.10': SimpleNamespace(energy=-1.1)}
    settings = {'frames': ['HF'], 'af_valid_frames': ['HF'], 'eps': [1e-3], 'seeds': ['hf', 'af'], 'spin_completion_every_iteration_seeds': ['af']}
    curve = pd.DataFrame({'num_sds': [5], 'energy': [-1.], 'eps': [1e-3], 'iteration': [0]})
    with mock.patch.object(baselines, 'cached_curve', return_value=curve):
        assert baselines.hci(study, settings, refs, tmp_path, spin='completed').seed.tolist() == ['af']
        assert baselines.hci(study, settings, refs, tmp_path, spin='any').seed.tolist() == ['hf', 'af']


GRID_STUDY = 'studies/n2_10o_rounds_and_shots_decided_during_the_run_grid.toml'


def _grid_runs(study):
    """A small factorial of the highest-scored design: two systems, one scorer, two b, three epsilon_1, two epsilon_2, two seeds."""
    from sqdlab import rounds_decided_during_the_run as decided
    design = next(d for d in decided.designs(study) if d['name'] == 'highest_scored_state_gets_b')
    rows = []
    for system in ('1.10', '2.50'):
        for b in (100, 1000):
            for k, eps1 in enumerate((1e-4, 1e-5, 1e-6)):
                for eps2 in (1e-6, 1e-7):
                    for seed in (1, 2):
                        rows.append({'design': design['name'], 'condition': design['condition'], 'system': system, 'frame': 'HF', 'seed': seed,
                                     'replicate': seed, 'allocation_scorer': 'en_noamp', 'fixed_shots_to_highest_scored_state': b,
                                     'energy_lowering_threshold': eps1, 'admission_threshold': eps2, 'scorer': 'en_noamp',
                                     'err_after': 1e-3 / (k + 1) / (b / 100) ** .5 * (1 + .1 * seed), 'err_before': 2e-3,
                                     'shots_used': 1e3 * b * (k + 1) * (1 + .05 * seed), 'dim': 300.0 * (k + 1) * (b / 100) ** .3 + seed,
                                     'rounds_used': 3 + k, 'jsonl': f'{system}_{b}_{eps1}_{eps2}', 'line': seed})
    return pd.DataFrame(rows), design


def test_the_configurations_figures_draw_the_benchmark_curves_and_one_figure_per_system(tmp_path):
    # owner, 2026-11-25: UCJ-SQD and random-CR beside HCI; "more figures, not more panels" with legible epsilon_1 labels
    import matplotlib.pyplot as plt
    study = load_study_or_skip(GRID_STUDY)
    runs, design = _grid_runs(study)
    (tmp_path / 'csv').mkdir()
    runs.to_csv(tmp_path / 'csv' / 'factorial_runs.csv', index=False)
    pd.DataFrame({'baseline': 'ucj_sqd_pooled_alpha_and_beta_strings', 'system': ['1.10', '1.10', '2.50'], 'frame': 'HF', 'shots': [1e4, 1e5, 1e4], 'seeds': 5,
                  'geom_mean': [2e-2, 1.5e-2, 1.7e-2], 'error_mean': [2e-2, 1.5e-2, 1.7e-2], 'error_low': [1.9e-2, 1.4e-2, 1.6e-2],
                  'error_high': [2.1e-2, 1.6e-2, 1.8e-2], 'mean_dim': [264.4, 817.8, 422.0], 'std_dim': [24.6, 63.1, 84.8],
                  'source': 'baseline_runs.csv'}).to_csv(tmp_path / 'csv' / 'benchmark_curves.csv', index=False)
    sections = dict(study.sections)
    sections['rounds_decided_during_the_run'] = dict(sections['rounds_decided_during_the_run'], configurations_figures='one_figure_per_system',
                                                     benchmark_curves={'ucj_sqd_pooled_alpha_and_beta_strings': 'baseline_runs.csv',
                                                                       'random_cr_pooled_alpha_and_beta_strings': 'experiments/not_there_yet.csv'},
                                                     benchmark_curves_drawn=['ucj_sqd_pooled_alpha_and_beta_strings', 'random_cr_pooled_alpha_and_beta_strings'],
                                                     benchmark_curves_smallest_shots={'ucj_sqd_pooled_alpha_and_beta_strings': 1000})
    data = runs[['condition', 'system', 'scorer']].assign(angles='en-csf')
    made = figures_configurations.rounds_decided_during_the_run_configurations(replace(study, sections=sections), data, tmp_path)
    plt.close('all')
    names = sorted(m.name for m in made)
    assert names == [f'rounds_decided_during_the_run/configurations_vs_{axis}_en_csf_{s}' for axis in ('dimension', 'shots') for s in ('1_10', '2_50')]
    caption = next(m.description for m in made if m.name.endswith('dimension_en_csf_1_10'))
    assert 'N$_2$ 1.10 Å, per $\\epsilon_2$ (a column)' in caption          # the grid study writes epsilon_2 in Ha (owner, 2026-11-25)
    assert ('UCJ-SQD (black squares, solid line; 3 UCJ repetitions, split spins on, diagonalized in U x U, U the sampled alpha and beta strings '
            'pooled (the published SQD recipe), no rotation; shots $10^{4}$ to $10^{5}$ (from $10^{3}$: the study\'s benchmark_curves_smallest_shots)') in caption
    assert 'Not drawn (no data yet): Random-CR (uniform random bitstrings + configuration recovery).' in caption
    assert next(m for m in made if m.name.endswith('dimension_en_csf_1_10')).replicates[-1] == 'Seeds, UCJ-SQD: 5 at each shot budget'
    # without the new keys: one figure of every system, its caption as before
    sections['rounds_decided_during_the_run'] = {k: v for k, v in sections['rounds_decided_during_the_run'].items()
                                                 if k not in ('configurations_figures', 'benchmark_curves', 'every_setting_table', 'benchmark_curves_drawn',
                                                              'benchmark_curves_smallest_shots', 'setting_diagnostics')}
    made = figures_configurations.rounds_decided_during_the_run_configurations(replace(study, sections=sections), data, tmp_path)
    plt.close('all')
    assert sorted(m.name for m in made) == [f'rounds_decided_during_the_run/configurations_vs_{axis}_en_csf' for axis in ('dimension', 'shots')]
    assert all('Benchmark curves' not in m.description and 'per system (a row) and' in m.description for m in made)


def test_a_benchmark_curve_is_drawn_against_its_mean_dimension_or_its_shot_budget():
    import matplotlib.pyplot as plt
    curves = pd.DataFrame({'baseline': ['random_cr_pooled_alpha_and_beta_strings', 'random_cr_pooled_alpha_and_beta_strings',
                                        'ucj_sqd_pooled_alpha_and_beta_strings'], 'system': ['1.10', '1.10', '1.10'], 'shots': [1e3, 1e2, 1e4],
                           'error_mean': [1e-3, 1e-2, 2e-2], 'error_low': [8e-4, 8e-3, 1.9e-2], 'error_high': [1.2e-3, 1.2e-2, 2.1e-2],
                           'mean_dim': [4e3, 5e2, 264.4], 'std_dim': [100., 20., 24.6]})
    for axis, xs in (('dimension', [5e2, 4e3]), ('shots', [1e2, 1e3])):
        fig, ax = plt.subplots()
        figures_configurations.benchmark_curves_drawn(ax, curves, '1.10', axis)
        line = next(l for l in ax.get_lines() if l.get_label().startswith('Random-CR'))
        assert list(line.get_xdata()) == xs and line.get_color() == '#009E73' and line.get_gid() == plots.REFERENCE
        assert [l.get_label() for l in ax.get_lines() if not l.get_label().startswith('_')] == [
            'Random-CR (uniform random bitstrings + configuration recovery)', 'UCJ-SQD']
        plt.close(fig)


def test_the_short_epsilon_1_labels_name_the_power_of_ten_alone():
    assert figures_configurations.epsilon_1_text([1e-2], short=True) == '$10^{-2}$'
    assert figures_configurations.epsilon_1_text([1e-1, 1e-2, 1e-3], short=True) == '$10^{-1}$–$10^{-3}$'
    assert figures_configurations.epsilon_1_text([1e-2], short=False) == '$\\epsilon_1 = 10^{-2}$ Ha'
    assert figures_configurations.epsilon_1_text([1e-1, 1e-3], short=False) == '$\\epsilon_1 = 10^{-1}$ to $10^{-3}$ Ha'


def _random_cr_curve(baseline='random_cr_pooled_alpha_and_beta_strings'):
    shots = [10, 100, 1000, 2000, 5000, 10000]
    return pd.DataFrame({'baseline': baseline, 'system': '1.10', 'frame': 'HF', 'shots': [float(v) for v in shots], 'seeds': 7,
                         'geom_mean': [9e-2, 5e-2, 1e-4, 3e-6, 1e-8, 1e-8], 'error_mean': [9e-2, 5e-2, 1e-4, 3e-6, 1e-8, 1e-8],
                         'error_low': [8e-2, 4e-2, 5e-5, 1e-6, 1e-8, 1e-8], 'error_high': [1e-1, 6e-2, 2e-4, 8e-6, 1e-8, 1e-8],
                         'mean_dim': [104.0, 5473.0, 53823.0, 61821.0, 63468.0, 63504.0], 'std_dim': [10.0, 167.0, 1331.0, 668.0, 95.0, 0.0],
                         'source': 'baseline_runs.csv'})


def test_on_the_shots_axis_random_cr_leaves_a_frame_kept_to_the_other_curves_and_is_labelled_where_it_leaves():
    # main session, 2026-11-25: the panels keep the range of the QSENSE, headline and UCJ-SQD points; random-CR is labelled where it leaves
    import matplotlib.pyplot as plt
    study = load_study_or_skip(GRID_STUDY)
    fig, axes = plt.subplots(1, 2, squeeze=False, sharex='row', sharey='row')
    frames = {}
    for ax in axes[0]:
        ax.set(xscale='log', yscale='log')
        ax.plot([300, 3e4, 1e7], [1e-2, 1e-3, 4e-5])
        frames[ax] = ((ax.dataLim.x0, ax.dataLim.x1, ax.dataLim.y0, ax.dataLim.y1), '1.10')
        figures_configurations.benchmark_curves_drawn(ax, _random_cr_curve(), '1.10', 'shots')
    figures_label_placement.keep_the_frame(axes, frames)
    low, high = axes[0, 0].get_ylim()
    assert low < 4e-5 < high < 2e-2 and low > 1e-5          # kept to the other curve's range plus a small margin
    figures_label_placement.label_where_it_leaves(axes[0, 0], _random_cr_curve(), '1.10', study)
    texts = [t.get_text() for t in axes[0, 0].texts]
    plt.close(fig)
    assert texts == ['Random-CR: the whole FCI space\n(63,504 determinants) from 5,000 draws']
    sentence = figures_configurations.random_cr_text(study, _random_cr_curve(), ['1.10'], 'shots')
    assert '53,823 determinants at 1,000 draws, the whole FCI space (63,504) from 5,000 draws (mean 63,468)' in sentence
    assert figures_configurations.random_cr_text(study, _random_cr_curve(), ['1.10'], 'dimension') == ''


def test_a_benchmark_curve_left_out_of_the_drawn_list_is_named_in_the_caption_and_not_drawn(tmp_path):
    import matplotlib.pyplot as plt
    study = load_study_or_skip(GRID_STUDY)
    runs, _ = _grid_runs(study)
    (tmp_path / 'csv').mkdir()
    runs.to_csv(tmp_path / 'csv' / 'factorial_runs.csv', index=False)
    pd.concat([_random_cr_curve(), _random_cr_curve('random_cr')]).to_csv(tmp_path / 'csv' / 'benchmark_curves.csv',
                                                                                                       index=False)
    sections = dict(study.sections)
    sections['rounds_decided_during_the_run'] = dict(sections['rounds_decided_during_the_run'], benchmark_curves_drawn=['random_cr_pooled_alpha_and_beta_strings'],
                                                     benchmark_curves={'random_cr': 'x.csv', 'random_cr_pooled_alpha_and_beta_strings': 'x.csv'},
                                                     benchmark_curves_smallest_shots={})
    data = runs[['condition', 'system', 'scorer']].assign(angles='en-csf')
    made = {m.name: m for m in figures_configurations.rounds_decided_during_the_run_configurations(replace(study, sections=sections), data, tmp_path)}
    plt.close('all')
    shots = made['rounds_decided_during_the_run/configurations_vs_shots_en_csf_1_10'].description
    assert ('In csv/benchmark_curves.csv and the ratio csv only, not drawn: Random-CR, A x B (alpha and beta strings apart; uniform random '
            'bitstrings + configuration recovery) (the same samples diagonalized in A x B).') in shots
    assert 'At 10 orbitals random-CR diagonalizes (means over its seeds) N$_2$ 1.10 Å, Random-CR: 53,823 determinants at 1,000 draws' in shots
    assert 'At 10 orbitals' not in made['rounds_decided_during_the_run/configurations_vs_dimension_en_csf_1_10'].description


def test_a_random_cr_curve_that_passes_outside_the_panel_is_labelled_in_a_corner_and_one_that_crosses_it_where_it_leaves():
    import matplotlib.pyplot as plt
    study = load_study_or_skip(GRID_STUDY)
    outside = _random_cr_curve().assign(shots=[10., 100., 500., 1000., 2000., 5000.], error_mean=[.4, .04, 3.6e-4, 1.5e-5, 6e-8, 1e-8])
    fig, ax = plt.subplots()
    ax.set(xscale='log', yscale='log', xlim=(750, 4e7), ylim=(1e-4, 3e-2))
    figures_label_placement.label_where_it_leaves(ax, outside, '1.10', study)
    assert [t.get_text() for t in ax.texts] == ['Random-CR passes outside this range;\nthe whole FCI space (63,504 determinants) from 2,000 draws']
    plt.close(fig)
    crossing = outside.assign(error_mean=[.4, .04, 5e-3, 1.5e-5, 6e-8, 1e-8])       # in through the left edge, out through the bottom
    fig, ax = plt.subplots()
    ax.set(xscale='log', yscale='log', xlim=(750, 4e7), ylim=(1e-4, 3e-2))
    figures_label_placement.label_where_it_leaves(ax, crossing, '1.10', study)
    assert [t.get_text() for t in ax.texts] == ['Random-CR: the whole FCI space\n(63,504 determinants) from 2,000 draws']
    plt.close(fig)


def test_the_error_floor_is_a_decade_below_the_lowest_point_and_a_curve_below_it_is_a_triangle():
    """2026-11-27 (owner): a Random-CR curve falling to 1e-8 no longer stretches the frame; its points below the floor are triangles on the bottom axis."""
    assert figures_shared.error_floor([3e-4, 8e-5], [1e-2]) == pytest.approx(1e-6) and figures_shared.error_floor([], [0.0, np.nan]) is None
    from sqdlab.figures_configurations import benchmark_curves_drawn
    curves = pd.DataFrame({'system': '1.10', 'baseline': 'random_cr_pooled_alpha_and_beta_strings', 'shots': [10, 100, 1000], 'mean_dim': [10., 100., 1000.],
                           'error_mean': [1e-1, 1e-4, 1e-8], 'error_low': [1e-1, 1e-4, 1e-8], 'error_high': [1e-1, 1e-4, 1e-8], 'std_dim': 0.0})
    fig, axes = plots.grid(1, 1)
    benchmark_curves_drawn(axes[0, 0], curves, '1.10', 'dimension', floor=1e-6)
    marks = [line for line in axes[0, 0].get_lines() if line.get_marker() == 'v']
    assert len(marks) == 1 and list(marks[0].get_xdata()) == [1000.]
