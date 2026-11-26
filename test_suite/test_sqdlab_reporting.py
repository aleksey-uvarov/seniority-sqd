from dataclasses import replace
from types import SimpleNamespace
import re
import numpy as np
from test_suite.study_data import load_study_or_skip
import pandas as pd
import pytest
from sqdlab.analysis import ablation_grid
from sqdlab.columns import RUN_COLUMNS, UCJ_COLUMNS
from sqdlab.config import load_study
from sqdlab.references import attach_errors
from sqdlab import benchmark, diagnose, ablate


def data():
    rows = []
    for method in ('uniform', 'en'):
        for rep in range(1, 6):
            for shots in (10000, 100000):
                row = dict.fromkeys(RUN_COLUMNS, np.nan)
                row.update(condition='synthetic', group='fe2s2', system='fe2s2', frame='CASSCF', method=method,
                           replicate=rep, seed=rep, shots=shots, pp_rot='none', senset='0-2-4-6-8-10', kind='full',
                           E_before=-10 + np.exp(.1 * rep) / shots * (2 if method == 'uniform' else 1),
                           S2_before=0., dim=100, t_total=rep + shots / 1000, t_sample_total=np.nan)
                rows.append(row)
    refs = {'fe2s2': SimpleNamespace(energy=-10.)}
    return attach_errors(pd.DataFrame(rows), refs), refs


def test_report_statistics_and_headline_use_replicates(tmp_path, monkeypatch):
    frame, refs = data()
    study = load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml')
    study = replace(study, sections={'benchmark': {'qsense': {'condition': 'synthetic', 'method': 'en'}}})
    ucj = frame[frame.method == 'uniform'].copy()
    ucj = ucj.assign(source='new_ucj', legacy=False, reps=1, split_spins=False).reindex(columns=UCJ_COLUMNS)
    monkeypatch.setattr(benchmark, 'load_ucj', lambda s: ucj)
    benchmark.run(study, runs=frame, refs=refs, output_dir=tmp_path)
    result = pd.read_csv(tmp_path / 'csv' / 'headline_comparison.csv')
    assert np.allclose(result.error_ratio_ucj_over_qsense, 2)
    assert result.n_qsense.tolist() == [5, 5]
    with pytest.warns(UserWarning):
        normal, times = diagnose.run(study, frame, output_dir=tmp_path)
    assert set(normal.n) == {5}
    assert np.allclose(normal.paired_min_two_sided_p, .0625)
    assert times.query("metric=='t_end_to_end'").geom_mean.notna().all()


def test_headline_may_differ_only_in_scorer_and_rounds():
    frame, _ = data()
    study = load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml')
    two_rounds = pd.concat([frame.assign(rounds=3), frame.assign(rounds=9)], ignore_index=True)
    q, _ = benchmark.headline_rows(study, {'condition': 'synthetic', 'method': 'en'}, benchmark.prepare(two_rounds, study))
    assert set(q.rounds) == {3, 9}
    other_window = pd.concat([frame.assign(window=1.), frame.assign(window=3.)], ignore_index=True)
    with pytest.raises(ValueError, match='multiple configurations'):
        benchmark.headline_rows(study, {'condition': 'synthetic'}, benchmark.prepare(other_window, study))


def test_paired_ablation_does_not_count_shot_budgets_as_replicates(tmp_path):
    frame, _ = data()
    study = load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml')
    study = replace(study, sections={'ablation': [{'name': 'method', 'factor': 'method', 'reference': 'uniform', 'levels': ['uniform', 'en']}]})
    result = ablate.run(study, frame, output_dir=tmp_path)
    pair = result[result.test == 'paired_wilcoxon'].iloc[0]
    assert pair['n'] == 5 and pair.matched_cells == 10
    assert pair['fold'] == pytest.approx(.5)
    assert pair['p'] == pytest.approx(.0625)
    by_shots = pd.read_csv(tmp_path / 'csv' / 'ablation_by_shots.csv')
    assert by_shots.shots.tolist() == [10000, 100000] and np.allclose(by_shots.fold, .5) and np.allclose(by_shots.win_rate, 1)


def test_ablation_coefficients_are_matched_by_exact_term(tmp_path):
    import statsmodels.formula.api as smf
    rng = np.random.default_rng(0)
    frame = pd.DataFrame({'rounds': rng.choice([3, 9], 80), 'enrich_between_rounds': rng.choice([False, True], 80),
                          'y': rng.normal(size=80)})
    names = smf.ols("y ~ C(Q('rounds'), Treatment(reference=3)) + C(Q('enrich_between_rounds'))", frame).fit().model.exog_names
    assert len(names) == 3
    picked = [names[i] for i in ablate.factor_terms(names, 'rounds')]
    assert len(picked) == 1 and 'enrich' not in picked[0]
    assert [names[i] for i in ablate.factor_terms(names, 'enrich_between_rounds')] == [names[2]]
    # the ablation table reports the declared factor only, not a block that contains its name
    base, _ = data()
    parts = []
    for rounds in (3, 9):
        for completion in (False, True):
            part = base.copy()
            part['rounds'] = rounds
            part['enrich_between_rounds'] = completion
            part['E_before'] += 1e-5 * (rounds + 2 * completion)
            parts.append(part)
    study = replace(load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml'), sections={'ablation': [
        {'name': 'rounds', 'factor': 'rounds', 'reference': 3, 'levels': [3, 9], 'blocks': ['enrich_between_rounds']}]})
    result = ablate.run(study, pd.concat(parts, ignore_index=True), output_dir=tmp_path)
    levels = result[result.test == 'ols'].level
    assert len(levels) == 1 and "Q('rounds')" in levels.iloc[0]


def test_missing_seeds_do_not_establish_pairs(tmp_path):
    frame, _ = data()
    frame['seed'] = np.nan
    study = replace(load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml'), sections={'ablation': [
        {'name': 'method', 'factor': 'method', 'reference': 'uniform', 'levels': ['uniform', 'en']}]})
    result = ablate.run(study, frame, output_dir=tmp_path)
    pair = result[result.test == 'paired_wilcoxon'].iloc[0]
    assert pair['n'] == 0 and pair.matched_cells == 0
    assert pair.rows_missing_pair_seed == len(frame)


@pytest.mark.parametrize('factor,reference,levels', [('method', 'uniform', ['uniform', 'en']),
                                                    ('rounds', 3, [3, 9]), ('avo', False, [False, True])])
def test_partial_ablation_does_not_fit_missing_reference(tmp_path, factor, reference, levels):
    frame, _ = data()
    frame = frame[frame.method == 'en'].copy()
    frame[factor] = levels[1]
    study = replace(load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml'), sections={'ablation': [
        {'name': 'partial', 'factor': factor, 'reference': reference, 'levels': levels}]})
    result = ablate.run(study, frame, output_dir=tmp_path)
    ols = result[result.test == 'ols'].iloc[0]
    assert pd.isna(ols.fold) and pd.isna(ols.p) and 'unavailable' in ols.warning


def test_attach_errors_sets_err_once_from_the_reported_energy():
    frame = pd.DataFrame({'system': ['s', 's'], 'pp_rot': ['none', 'analytical_max20'],
                          'E_before': [-9.9, -9.9], 'E_after': [np.nan, -9.99]})
    out = attach_errors(frame, {'s': SimpleNamespace(energy=-10.)})
    assert out.err.tolist() == pytest.approx([.1, .01])


def test_figure_names_are_knob_tokens_not_hashes():
    from sqdlab import plots
    identity = {'system': 'fe2s2', 'frame': 'CASSCF', 'senset': '0-2-4-6', 'pp_rot': 'analytical_max20',
                'enrich': True, 'theta_ref': np.nan}
    assert plots.identity_name(identity) == 'fe2s2_CASSCF_sen0-2-4-6_pprot-analytical_max20'      # spin completion on: not named
    assert plots.identity_name({**identity, 'enrich': np.bool_(True)}) == 'fe2s2_CASSCF_sen0-2-4-6_pprot-analytical_max20'
    assert plots.identity_name({'shots': np.int64(10000), 'enrich': np.bool_(False)}) == 'shots10000_noenrich'


def test_stale_optional_headline_outputs_are_removed_when_the_declaration_goes(tmp_path, monkeypatch):
    frame, refs = data()
    study = replace(load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml'), sections={})
    monkeypatch.setattr(benchmark, 'load_ucj', lambda s: pd.DataFrame(columns=UCJ_COLUMNS))
    (tmp_path / 'csv').mkdir()
    stale = [tmp_path / 'csv' / f'{name}.csv' for name in ('headline_comparison', 'ucj_variants', 'replicates')]
    for path in stale:
        path.write_text('old result')
    with pytest.warns(UserWarning, match='No benchmark.qsense'):
        benchmark.run(study, runs=frame, refs=refs, output_dir=tmp_path)
    assert not any(path.read_text() == 'old result' for path in stale if path.exists())
    assert not (tmp_path / 'csv' / 'headline_comparison.csv').exists()
    cells = pd.read_csv(tmp_path / 'csv' / 'cells.csv')          # the headline curves are cells marked by role (2026-10-26): none without a headline
    assert {'headline', 'uniform', 'variant'} <= set(cells) and not cells[['headline', 'uniform', 'variant']].any().any()


def test_plot_helpers_handle_object_dtype_and_decimal_system_names(tmp_path):
    from sqdlab import plots
    fig, axes = plots.grid(1, 1)
    # Concatenating a missing baseline can leave numeric data with object dtype; zero errors stay off log axes.
    frame = pd.DataFrame({'shots': [10000, 100000, 1000000], 'err': [.01, .001, 0.], 'low': [.005, .0005, np.nan], 'high': [.02, .002, np.nan]},
                         dtype=object)
    plots.curve(axes[0, 0], frame.shots, frame.err, ylow=frame.low, yhigh=frame.high, label='QSENSE')
    assert len(axes[0, 0].lines[0].get_xdata()) == 2
    plots.save(fig, tmp_path / 'benchmark_error_vs_shots_1.10')
    assert (tmp_path / 'benchmark_error_vs_shots_1.10.png').exists() and (tmp_path / 'benchmark_error_vs_shots_1.10.pdf').exists()


def test_minimum_shots_is_applied_to_diagnostics(tmp_path):
    frame, _ = data()
    study = replace(load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml'), min_shots=100000)
    with pytest.warns(UserWarning):
        normal, times = diagnose.run(study, frame, output_dir=tmp_path)
    assert set(normal.shots) == {100000}
    assert set(times.shots) == {100000}


def test_curated_report_is_a_few_named_files(tmp_path, monkeypatch):
    """The figures and tables of a study are a handful of files named by content, however many configurations it has."""
    from sqdlab import figures, tables
    frame, refs = data()
    frame['rounds'] = 3
    extra = frame.copy()
    extra['rounds'] = 9
    extra['E_before'] += .0001
    frame = attach_errors(pd.concat([frame, extra], ignore_index=True), refs)
    sections = {'benchmark': {'qsense': {'condition': 'synthetic', 'method': 'en', 'rounds': [3, 9]}},
                'ablation': [{'name': 'rounds', 'factor': 'rounds', 'reference': 3, 'levels': [3, 9], 'blocks': ['system'],
                              'filter': {'method': ['en']}, 'description': 'R = 3 against R = 9.'}]}
    study = replace(load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml'), sections=sections)
    ucj = frame[frame.method == 'uniform'].copy()
    ucj = ucj.assign(source='new_ucj', legacy=False, reps=ucj['rounds'] / 3, split_spins=False).reindex(columns=UCJ_COLUMNS)
    monkeypatch.setattr(benchmark, 'load_ucj', lambda s: ucj)
    benchmark.run(study, runs=frame, refs=refs, output_dir=tmp_path)
    ablate.run(study, frame, output_dir=tmp_path)
    with pytest.warns(UserWarning):
        diagnose.run(study, frame, output_dir=tmp_path)
    index = figures.run(study, frame, output_dir=tmp_path)
    made = sorted(p.relative_to(tmp_path / 'figures').as_posix() for p in (tmp_path / 'figures').rglob('*.png'))
    assert 'benchmark/fe2s2_10o10e_fixedsectors_error_vs_shots_headline.png' in made and 'ablations/fe2s2_10o10e_fixedsectors_ablation_rounds_vs_shots.png' in made
    assert len(made) == len(index) <= 20 and all(not re.search(r'[0-9a-f]{12}', name) for name in made)
    cells = pd.read_csv(tmp_path / 'csv' / 'cells.csv')
    assert len(cells) == 8 and cells.curve_id.nunique() == 4 and (cells['n'] == 5).all()
    assert cells.curve_id.str.startswith('synthetic_fe2s2_CASSCF_').all() and not cells.curve_id.str.contains(r'[0-9a-f]{12}').any()
    variants = pd.read_csv(tmp_path / 'csv' / 'ucj_variants.csv')
    assert set(variants.reps) == {1, 3} and len(variants) == 4
    written = tables.run(study, frame, output_dir=tmp_path)
    assert 'fe2s2_10o10e_fixedsectors_headline' in written['benchmark'] and 'fe2s2_10o10e_fixedsectors_ablation_tests' in written['ablations']
    assert '\\input{fe2s2_10o10e_fixedsectors_headline.tex}' in (tmp_path / 'tables' / 'fe2s2_10o10e_fixedsectors_all_tables.tex').read_text()


def test_ablation_that_leaves_a_knob_varying_in_a_panel_is_an_error():
    from sqdlab.analysis import prepare
    frame, _ = data()
    frame = pd.concat([frame.assign(rounds=3, window=1.), frame.assign(rounds=9, window=3.)], ignore_index=True)
    study = load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml')
    spec = {'name': 'rounds', 'factor': 'rounds', 'reference': 3, 'levels': [3, 9], 'blocks': ['system'], 'filter': {'method': ['en']}}
    with pytest.raises(ValueError, match=r"\['window'\] vary inside a panel"):
        ablation_grid(spec, prepare(frame, study))
    _, combos = ablation_grid({**spec, 'defined_by': ['window']}, prepare(frame, study))
    assert combos == [{}]


def test_hci_keeps_all_seeds_thresholds_and_growth_iterations(tmp_path, monkeypatch):
    from sqdlab.baselines import hci
    from experiments import fe2s2_hci_seed_comparison as engine
    frame, refs = data()
    study = load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml')
    calls = []

    def fake(path, nelec, eps, **kw):
        calls.append((eps, kw['seed']))
        return pd.DataFrame({'num_dets': [1, 10, 10], 'energy': [-9., -9.9, -9.9]})
    monkeypatch.setattr(engine, 'run_pyci_hci', fake)
    (tmp_path / 'csv').mkdir()
    settings = {'frames': ['CASSCF'], 'eps': [1e-3, 1e-4], 'seeds': ['hf', 'af'], 'af_valid_frames': ['CASSCF']}
    result = hci(study, settings, refs, tmp_path)
    assert len(result) == 4 and set(result.seed) == {'hf', 'af'}
    trajectory = pd.read_csv(tmp_path / 'csv' / 'hci_trajectories.csv')
    assert len(trajectory) == 12 and trajectory.groupby(['seed', 'eps']).size().eq(3).all()
    hci(study, settings, refs, tmp_path)
    assert len(calls) == 4  # unchanged science and tolerance reuse the cache


def test_optional_hci_outputs_are_removed(tmp_path, monkeypatch):
    from sqdlab.baselines import hci
    frame, refs = data()
    study = replace(load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml'), sections={})
    monkeypatch.setattr(benchmark, 'load_ucj', lambda s: pd.DataFrame(columns=UCJ_COLUMNS))
    with pytest.warns(UserWarning):
        benchmark.run(study, runs=frame, refs=refs, output_dir=tmp_path)
    trajectory = tmp_path / 'csv/hci_trajectories.csv'
    trajectory.write_text('obsolete')
    hci(study, None, refs, tmp_path)
    assert not trajectory.exists()


def test_hci_failure_cannot_publish_partial_cache(tmp_path, monkeypatch):
    from sqdlab.baselines import hci
    from experiments import fe2s2_hci_seed_comparison as engine
    _, refs = data()
    study = load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml')

    def fail(*args, **kw):
        raise RuntimeError('interrupted calculation')
    monkeypatch.setattr(engine, 'run_pyci_hci', fail)
    settings = {'frames': ['CASSCF'], 'eps': [1e-3], 'seeds': ['hf']}
    with pytest.raises(RuntimeError):
        hci(study, settings, refs, tmp_path)
    assert not list((tmp_path / 'cache/hci').glob('*.csv'))


def test_curve_roles_mark_one_cell_each_and_refuse_a_pooled_point():
    """2026-10-26: the benchmark curves are rows of cells.csv marked by role, which must be the summarize(rows, CURVE + shots) points one to one."""
    from sqdlab.benchmark import CURVE, SUMMARY_STATS, mark, role_curves
    base = {c: 'x' for c in CURVE} | {'rounds': 3.0, 'shots': 1000}
    cells = pd.DataFrame([{**base, 'group': g, **{k: 1.0 for k in SUMMARY_STATS}} for g in ('a', 'b')])
    one = pd.DataFrame([base])
    with pytest.raises(ValueError, match='pools several cells'):        # two cells (groups) behind one curve point
        mark(cells, one, [*CURVE, 'shots'], 'headline')
    single = mark(cells.iloc[:1], one, [*CURVE, 'shots'], 'headline')
    assert single.headline.tolist() == [True] and list(role_curves(single, 'headline').columns) == [*CURVE, 'shots', *SUMMARY_STATS]


def admission_and_every_state():
    """data() as three experiments at R = 3: uniform sampling, exact PT with sector admission (the headline) and exact PT over every sector
    from round 1."""
    frame, refs = data()
    en = frame[frame.method == 'en']
    admission = en.assign(condition='admission', rounds=3., gradual_sector_growth=True, initial_sectors='0',
                          sector_admission_scorer='support_residual_norm', sector_admission_threshold=1e-6)
    every = en.assign(condition='every_state', rounds=3., gradual_sector_growth=False)
    return pd.concat([frame[frame.method == 'uniform'], admission, every], ignore_index=True), refs


def test_fixed_sector_curve_is_marked_only_when_declared(tmp_path, monkeypatch):
    """2026-10-26 (owner): [benchmark.fixed_sectors] marks its experiment's cells as a curve role beside the headline; absent, nothing is marked."""
    frame, refs = admission_and_every_state()
    monkeypatch.setattr(benchmark, 'load_ucj', lambda s: pd.DataFrame(columns=UCJ_COLUMNS))
    headline = {'qsense': {'condition': 'admission', 'method': 'en', 'rounds': [3]}}
    study = load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml')
    benchmark.run(replace(study, sections={'benchmark': headline}), runs=frame, refs=refs, output_dir=tmp_path)
    assert not pd.read_csv(tmp_path / 'csv' / 'cells.csv').fixed_sectors.any()
    declared = {**headline, 'fixed_sectors': {'condition': 'every_state', 'method': 'en', 'rounds': [3]}}
    benchmark.run(replace(study, sections={'benchmark': declared}), runs=frame, refs=refs, output_dir=tmp_path)
    cells = pd.read_csv(tmp_path / 'csv' / 'cells.csv')
    assert set(cells[cells.fixed_sectors].condition) == {'every_state'} and cells.fixed_sectors.sum() == 2      # two budgets
    assert set(cells[cells.headline].condition) == {'admission'}
    points = pd.read_csv(tmp_path / 'csv' / 'replicates.csv')
    assert len(points[points.curves == 'fixed_sectors']) == 10        # 5 replicates x 2 budgets
    with pytest.raises(ValueError, match='grow or admit sectors'):      # the admission arm is not a fixed set of sectors
        benchmark.fixed_sector_rows(study, {'condition': 'admission', 'method': 'en'}, benchmark.prepare(frame, study))


def test_fixed_sector_declaration_needs_a_declared_experiment():
    from sqdlab.config import ConfigError, _check_analysis
    with pytest.raises(ConfigError, match='needs `experiment`'):
        _check_analysis({'benchmark': {'fixed_sectors': {'method': ['en']}}}, set(), set(), {'every_state'})
    with pytest.raises(ConfigError, match='names no declared experiment'):
        _check_analysis({'benchmark': {'fixed_sectors': {'experiment': ['typo']}}}, set(), set(), {'every_state'})
    _check_analysis({'benchmark': {'fixed_sectors': {'experiment': ['every_state'], 'method': ['en'], 'rounds': [3]}}}, set(), set(), {'every_state'})


def test_flat_draw_curve_is_marked_only_when_declared_and_only_for_flat_draws(tmp_path, monkeypatch):
    """2026-11-10 (owner): [benchmark.flat_draws_within_each_state] marks the headline with flat draws within each state as a curve role beside
    the headline; absent, nothing is marked; an experiment that drew |c|^2 is refused, and the uniform curve keeps the headline's |c|^2 draws."""
    frame, refs = admission_and_every_state()
    frame = frame.assign(flat_sampling_within_each_state=False)
    flat = frame[frame.condition == 'admission'].assign(condition='admission_flat', flat_sampling_within_each_state=True)
    uniform_flat = frame[frame.method == 'uniform'].assign(condition='uniform_flat', flat_sampling_within_each_state=True)
    frame = pd.concat([frame, flat, uniform_flat], ignore_index=True)
    monkeypatch.setattr(benchmark, 'load_ucj', lambda s: pd.DataFrame(columns=UCJ_COLUMNS))
    headline = {'qsense': {'condition': 'admission', 'method': 'en', 'rounds': [3]}}
    study = load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml')
    benchmark.run(replace(study, sections={'benchmark': headline}), runs=frame, refs=refs, output_dir=tmp_path)
    assert not pd.read_csv(tmp_path / 'csv' / 'cells.csv').flat_draws_within_each_state.any()
    declared = {**headline, 'flat_draws_within_each_state': {'condition': 'admission_flat', 'method': 'en', 'rounds': [3]}}
    benchmark.run(replace(study, sections={'benchmark': declared}), runs=frame, refs=refs, output_dir=tmp_path)
    cells = pd.read_csv(tmp_path / 'csv' / 'cells.csv')
    assert set(cells[cells.flat_draws_within_each_state].condition) == {'admission_flat'} and cells.flat_draws_within_each_state.sum() == 2
    assert set(cells[cells.headline].condition) == {'admission'} and not cells[cells.uniform].flat_sampling_within_each_state.any()
    points = pd.read_csv(tmp_path / 'csv' / 'replicates.csv')
    assert len(points[points.curves == 'flat_draws_within_each_state']) == 10        # 5 replicates x 2 budgets
    with pytest.raises(ValueError, match='with \\|c\\|\\^2 draws'):
        benchmark.flat_draw_rows(study, {'condition': 'admission', 'method': 'en'}, benchmark.prepare(frame, study))


def test_flat_draw_declaration_needs_a_declared_experiment():
    from sqdlab.config import ConfigError, _check_analysis
    with pytest.raises(ConfigError, match='flat_draws_within_each_state needs `experiment`'):
        _check_analysis({'benchmark': {'flat_draws_within_each_state': {'method': ['en']}}}, set(), set(), {'flat'})
    with pytest.raises(ConfigError, match='flat_draws_within_each_state.experiment names no declared experiment'):
        _check_analysis({'benchmark': {'flat_draws_within_each_state': {'experiment': ['typo']}}}, set(), set(), {'flat'})
    with pytest.raises(ConfigError, match='amp_access is set by'):
        _check_analysis({'benchmark': {'flat_draws_within_each_state': {'experiment': ['flat'], 'amp_access': [False]}}}, set(), set(), {'flat'})
    _check_analysis({'benchmark': {'flat_draws_within_each_state': {'experiment': ['flat'], 'method': ['en'], 'rounds': [3, 5]}}}, set(), set(), {'flat'})


def test_uniform_over_active_states_curve_is_marked_only_when_declared_and_only_for_uniform_sectors(tmp_path, monkeypatch):
    """2026-11-12 (owner): [benchmark.uniform_shots_over_active_states] marks the headline experiment's uniform_sectors runs as a curve role
    beside the headline (same experiment, so the headline keeps its exact PT cells); absent, nothing is marked; selecting exact PT is refused."""
    frame, refs = admission_and_every_state()
    active = frame[(frame.condition == 'admission') & (frame.method == 'en')].assign(method='uniform_sectors', amp_access=None)
    frame = pd.concat([frame, active], ignore_index=True)
    monkeypatch.setattr(benchmark, 'load_ucj', lambda s: pd.DataFrame(columns=UCJ_COLUMNS))
    headline = {'qsense': {'condition': 'admission', 'method': 'en', 'rounds': [3]}}
    study = load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml')
    benchmark.run(replace(study, sections={'benchmark': headline}), runs=frame, refs=refs, output_dir=tmp_path)
    assert not pd.read_csv(tmp_path / 'csv' / 'cells.csv').uniform_shots_over_active_states.any()
    declared = {**headline, 'uniform_shots_over_active_states': {'condition': 'admission', 'method': 'uniform_sectors', 'rounds': [3]}}
    benchmark.run(replace(study, sections={'benchmark': declared}), runs=frame, refs=refs, output_dir=tmp_path)
    cells = pd.read_csv(tmp_path / 'csv' / 'cells.csv')
    marked = cells[cells.uniform_shots_over_active_states]
    assert set(marked.scorer) == {'uniform_sectors'} and set(marked.condition) == {'admission'} and len(marked) == 2
    assert set(cells[cells.headline].scorer) <= {'en', 'en_noamp'}
    points = pd.read_csv(tmp_path / 'csv' / 'replicates.csv')
    assert len(points[points.curves == 'uniform_shots_over_active_states']) == 10        # 5 replicates x 2 budgets
    with pytest.raises(ValueError, match='declare method = \\["uniform_sectors"\\]'):
        benchmark.uniform_over_active_state_rows(study, {'condition': 'admission', 'method': 'en'}, benchmark.prepare(frame, study))


def test_uniform_over_active_states_declaration_needs_a_declared_experiment():
    from sqdlab.config import ConfigError, _check_analysis
    with pytest.raises(ConfigError, match='uniform_shots_over_active_states needs `experiment`'):
        _check_analysis({'benchmark': {'uniform_shots_over_active_states': {'method': ['uniform_sectors']}}}, set(), set(), {'admission'})
    with pytest.raises(ConfigError, match='uniform_shots_over_active_states.experiment names no declared experiment'):
        _check_analysis({'benchmark': {'uniform_shots_over_active_states': {'experiment': ['typo']}}}, set(), set(), {'admission'})
    _check_analysis({'benchmark': {'uniform_shots_over_active_states': {'experiment': ['admission'], 'method': ['uniform_sectors'], 'rounds': [5]}}},
                    set(), set(), {'admission'})


def test_round_tables_join_their_runs_settings(tmp_path):
    from sqdlab.store import read_rounds
    (tmp_path / 'csv').mkdir()
    pd.DataFrame({'run': [0, 1], 'system': ['1.10', '2.50'], 'history_file': ['a.csv', 'b.csv']}).to_csv(tmp_path / 'csv' / 'round_runs.csv', index=False)
    pd.DataFrame({'run': [1, 1, 0], 'round': [1, 2, 1]}).to_csv(tmp_path / 'csv' / 'round_metrics.csv', index=False)
    joined = read_rounds(tmp_path, 'round_metrics')
    assert joined.system.tolist() == ['2.50', '2.50', '1.10'] and joined.history_file.tolist() == ['b.csv', 'b.csv', 'a.csv']
    assert read_rounds(tmp_path, 'sector_shots').empty


def test_figures_and_tables_refuse_csv_files_of_an_incomplete_or_stale_report(tmp_path):
    """--only figures_and_tables (report.redraw) reads the csv files of the last complete report: refused without its README's list,
    with a listed file missing, or with one older than a run record."""
    import os
    from sqdlab.report import CSV_LINE, why_not_redrawn
    record = tmp_path / 'runs.jsonl'
    record.write_text('{}\n')
    runs, samples = pd.DataFrame({'jsonl': [str(record)]}), pd.DataFrame(columns=['jsonl'])
    assert 'no complete report' in why_not_redrawn(tmp_path, runs, samples)
    (tmp_path / 'csv').mkdir()
    (tmp_path / 'README.md').write_text(f'# x\n\n{CSV_LINE}`a.csv`, `b.csv`).\n')
    (tmp_path / 'csv' / 'a.csv').write_text('x\n1\n')
    assert 'lacks b.csv' in why_not_redrawn(tmp_path, runs, samples)
    (tmp_path / 'csv' / 'b.csv').write_text('x\n1\n')
    assert why_not_redrawn(tmp_path, runs, samples) is None
    # a declared table of baseline runs newer than the csv files (sqdlab.benchmark_curves, 2026-11-25) is a stale input too
    table = tmp_path / 'baseline_runs.csv'
    table.write_text('x\n1\n')
    os.utime(table, ((tmp_path / 'csv' / 'a.csv').stat().st_mtime + 60,) * 2)
    assert 'older than the run record' in why_not_redrawn(tmp_path, runs, samples, inputs=[table])
    assert why_not_redrawn(tmp_path, runs, samples) is None
    os.utime(tmp_path / 'csv' / 'a.csv', (record.stat().st_mtime - 60,) * 2)
    assert 'older than the run record' in why_not_redrawn(tmp_path, runs, samples)


def test_the_redraw_names_no_local_after_a_module_it_calls():
    # 2026-11-25: a local list named `tables` in report.redraw hid the tables module (AttributeError in --only figures_and_tables)
    from sqdlab import report
    assert not {'tables', 'figures', 'benchmark_curves', 'plots'} & set(report.redraw.__code__.co_varnames)
