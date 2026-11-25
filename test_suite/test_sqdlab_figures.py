"""Figures: comparisons against ablations, legends, dimension lines, figure ``.tex`` files, DMRG weights."""
from dataclasses import replace
from math import comb
from types import SimpleNamespace
import numpy as np
from test_suite.study_data import load_study_or_skip
import pandas as pd
import pytest
from sqdlab import ablate, benchmark, figures, plots, seniority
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
    assert lines['Hilbert-space dimension'] == comb(10, 5) ** 2
    assert lines[r'Seniority-sector dimension ($\Omega$ = 0-2-4-6)'] == 252 + 6300 + 25200 + 25200
    assert lines[r'Seniority-sector dimension ($\Omega$ = 8-10)'] == 6300 + 252 and len(lines) == 3


def test_scorer_names_apply_only_to_scorer_levels():
    """``en`` is a scorer and an angle source: the angle-source legend must not read 'Exact PT'."""
    assert plots.level_label('en', 'method') == 'Exact PT, amplitude access'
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
    made = figures.ablations(study, data_, tmp_path) + figures.comparisons(study, data_, tmp_path)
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
    styles = figures.headline_curve_styles(q, fixed)
    assert styles[('admission', 'en_noamp', 3)] == plots.HEADLINE_STYLES['headline'][0]         # the smallest round count first
    drawn = [*styles.values(), plots.HEADLINE_STYLES['uniform'][0]]
    assert len(styles) == 3 and len({c for c, _ in drawn}) == len({m for _, m in drawn}) == 4
    # 2026-11-10: the headline with flat draws within each state, R = 3 and 5, gets two more (none of them UCJ-SQD's)
    flat = pd.DataFrame({'condition': ['admission_flat'] * 2, 'scorer': 'en_noamp', 'rounds': [5, 3]})
    styles = figures.headline_curve_styles(q, fixed, flat)
    assert styles[('admission_flat', 'en_noamp', 3)] == plots.HEADLINE_STYLES['flat_draws_within_each_state'][0]
    drawn = [*styles.values(), plots.HEADLINE_STYLES['uniform'][0], plots.UCJ_STYLES[0]]
    assert len(styles) == 5 and len({c for c, _ in drawn}) == len({m for _, m in drawn}) == 7
    # 2026-11-12: uniform over the active states in the headline's own experiment at R = 5: its own colour and marker, the headline's R = 5 kept
    active = pd.DataFrame({'condition': ['admission'], 'scorer': 'uniform_sectors', 'rounds': [5]})
    styles = figures.headline_curve_styles(q, fixed, flat, active)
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
    figures.contrast_panel(ax, frame, spec, SimpleNamespace(sections={}, chem_acc_ha=1.6e-3), as_bars=False)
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
    hci = pd.DataFrame({'dim': [10, 20, 30, 12, 24, 36], 'err': [.1, .01, .001, .2, .02, .002], 'seed': 'hf', 'frame': ['HF'] * 3 + ['DMRG'] * 3})
    figures.hci_curves(axes[0, 0], hci)
    lines = axes[0, 0].get_lines()
    eps = r' (points: selection threshold $\epsilon$)'
    assert [line.get_label() for line in lines] == ['HCI, HF seed, HF frame' + eps, 'HCI, HF seed, DMRG frame' + eps]
    assert all(np.all(np.diff(line.get_xdata()) > 0) for line in lines)


def test_a_point_label_moves_off_the_points_of_another_curve():
    """2026-10-27 (owner): the AF seed's 1e-4 label sat on HF points above and to the right of it; it takes a free corner instead."""
    fig, axes = plots.grid(1, 1)
    ax = axes[0, 0]
    hci = pd.DataFrame({'dim': [1000., 1e4, 1e5], 'err': [1e-2, 1e-3, 1e-4], 'eps': [1e-3, 1e-4, 1e-5], 'seed': 'af', 'frame': 'CASSCF'})
    figures.hci_curves(ax, hci, label_eps=True, lines=False, labelled=[1e-4])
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
    assert figures.line_styles(frame) == {3.: 0, 9.: 1}
    assert plots.LINESTYLES == ('-', '--', '-.') and figures.line_styles(frame.drop(columns='rounds')) == {}


def test_line_style_tells_the_admission_score_in_a_figure_with_admission_runs():
    """Dashed for the residual norm, dotted for the two-state lowering, solid without admission; the round count only when no run admits."""
    frame = pd.DataFrame({'condition': ['dres', 'd2', 'growth'], 'rounds': [3., 9., 3.],
                          'sector_admission_scorer': ['support_residual_norm', 'two_state_energy_lowering', np.nan]})
    admission = figures.admission_scorers(frame)
    assert admission == {'dres': 'support_residual_norm', 'd2': 'two_state_energy_lowering'}
    styles = figures.line_styles(frame)
    assert [figures.curve_linestyle(r, styles, admission, c) for c, r in zip(frame.condition, frame.rounds)] == ['--', ':', '-']
    assert figures.curve_linestyle(9., styles, {}, 'd2') == '--'          # no admission run: the round count again
    assert [plots.selection_admission_scorer(s) for s in ('support_residual_norm_1e-06', 'two_state_energy_lowering_1e-05', 'growth')] == \
        ['support_residual_norm', 'two_state_energy_lowering', None]


def test_subset_cells_refuse_a_filter_that_keeps_several_frames():
    frame, _ = data()
    frame = pd.concat([frame, frame.assign(frame='DMRG')], ignore_index=True)
    frame['rounds'] = 3
    frame['angles'] = 'en-csf'
    study = study_with({'power': {'filter': {'system': 'fe2s2'}, 'pp_rot': ['none']}})
    with pytest.raises(ValueError, match='several frames'):
        figures.subset_cells(study, prepare(frame, study))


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
    from sqdlab import figures
    study = replace(load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml'), fixed_conditions=('Fe2S2 (30e, 20o)',))
    frame = pd.DataFrame({'system': ['a', 'a', 'b', 'b'], 'shots': [1e4, 1e5, 1e4, 1e5], 'angles': ['en-csf'] * 4, 'rounds': [3, 9, 3, 9],
                          'initial_sectors': ['0', '0', '0-2-4', '0-2-4'], 'senset': ['0-2-4-6'] * 4, 'round1_budget_share': [1 / 3, 1 / 9, 1 / 3, 1 / 9]})
    text = ' | '.join(figures.fixed_conditions_lines(study, frame))
    assert text.startswith('Fe2S2 (30e, 20o)')
    assert 'pair angles: EN-CSF angles' in text
    assert 'initial sectors:' in text and '{0}' in text and '{0, 2, 4}' in text
    assert 'share of the budget in round 1: even split (1/R)' in text
    assert '$R$:' not in text          # rounds vary: they are drawn, not fixed
    assert text.endswith('shots: $10^{4}$ to $10^{5}$')
    arms = frame.assign(round1_budget_share=[0.25, 0.25, 1 / 3, 1 / 9])
    assert 'R = 3: 0.25, 0.333' in ' | '.join(figures.fixed_conditions_lines(study, arms))


def test_a_contrast_figure_with_too_many_panels_is_drawn_once_per_system(tmp_path, monkeypatch):
    frame, _ = data()
    systems = ['1.10', '1.50', '2.50']
    frame = pd.concat([frame.assign(system=s, group=s, rounds=r, angles='en-csf') for s in systems for r in (3, 9)], ignore_index=True)
    spec = {'name': 'rounds', 'factor': 'rounds', 'reference': 3, 'levels': [3, 9], 'blocks': ['system'], 'filter': {'method': ['en']}}
    study = replace(load_study_or_skip('studies/old_adhoc_and_neg/n2.toml'), sections={'comparison': [spec]})
    monkeypatch.setattr(figures, 'MAX_PANELS', 2)          # three systems x one block: 3 panels, more than 2
    names = {m.name for m in figures.comparisons(study, prepare(frame, study), tmp_path)}
    assert {n.replace('n2_10o10e_fixedsectors_', '') for n in names} >= {f'diagnostics/comparison_rounds_{s}_en_csf_vs_shots' for s in ('1_10', '1_50', '2_50')}
    monkeypatch.setattr(figures, 'MAX_PANELS', 6)
    assert len({m.name for m in figures.comparisons(study, prepare(frame, study), tmp_path)}) == 1


def test_split_figures_name_their_experiment_by_what_tells_it_apart():
    long = 'n2_14o_window0-13_end_to_end_HF_sen0-2-4-6-8_angles-en-csf_window1_enrichrounds_enrich_nosplitspins_pprot-analytical_max20_spin_'
    tokens = figures.experiment_tokens([long + 'admission_support_residual_norm_1e-6_angleref_fixed_reference', long + 'all_states_from_round1'])
    assert list(tokens.values()) == ['_admission_support_residual_norm_1e_6_angleref_fixed_reference', '_all_states_from_round1']
    assert figures.experiment_tokens(['only']) == {'only': ''}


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
