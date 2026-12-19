"""Manuscript-style table cells, the per-ablation tables, and the audit-round additions (logs, UCJ rotation option)."""
from dataclasses import replace
from types import SimpleNamespace
import numpy as np
from test_suite.study_data import load_study_or_skip
import pandas as pd
import pytest
from sqdlab import ablate, benchmark, logs, tables
from sqdlab.analysis import prepare, select, shots_label
from sqdlab.columns import RUN_COLUMNS, UCJ_COLUMNS
from sqdlab.config import load_study
from sqdlab.latex import escape, escape_outside_math, write_table
from sqdlab.references import attach_errors


def synthetic(rounds=(3, 9), replicates=6):
    """Errors that fall with shots and with rounds; dimension grows with shots."""
    rng = np.random.default_rng(3)
    rows = []
    for r in rounds:
        for shots in (10000, 100000):
            for rep in range(1, replicates + 1):
                row = dict.fromkeys(RUN_COLUMNS, np.nan)
                err = 1e-3 * (1e5 / shots) ** .5 / (1 + .5 * (r == 9)) * np.exp(.05 * rng.normal())
                row.update(condition='synthetic', group='fe2s2', system='fe2s2', frame='CASSCF', method='en', amp_access=True,
                           rounds=r, replicate=rep, seed=rep, shots=shots, pp_rot='none', senset='0-2-4-6-8-10', kind='full',
                           E_before=-10 + err, S2_before=0., dim=100 * np.log10(shots) + rep, t_total=1., t_sample_total=np.nan)
                rows.append(row)
    return attach_errors(pd.DataFrame(rows), {'fe2s2': SimpleNamespace(energy=-10.)})


def test_cells_follow_the_manuscript_conventions():
    assert tables.sig(6.7345) == '6.73' and tables.sig(2127.4) == r'2\,127' and tables.sig(np.nan) == '--'
    assert tables.error_cell(6.73e-3, 1.10, 1.6e-3) == r'6.73\,($\times$1.10)'
    assert tables.error_cell(0.47e-3, 1.07, 1.6e-3) == r'\underline{0.47\,($\times$1.07)}'        # at or below chemical accuracy
    assert tables.error_cell(0.47e-3, 1.07, 1.6e-3, bold=True).startswith(r'\textbf{\underline{')
    assert tables.dim_cell(16518, 335) == r'16\,518 $\pm$ 335' and tables.dim_cell(5376, np.nan) == '5376'
    assert shots_label(10 ** 6) == '$10^{6}$' and shots_label(5 * 10 ** 5) == '500,000'
    assert escape('a_b <S^2> 50%') == r'a\_b $\langle$S\^{}2$\rangle$ 50\%'
    assert escape('D_res > 1e-6, n < 5') == r'D\_res \textgreater{} 1e-6, n \textless{} 5'      # a comparison, not an angle bracket
    assert escape('5 for \u201cUCJ-SQD\u201d, [2Fe\u20132S]') == r"5 for ``UCJ-SQD'', [2Fe--2S]"      # the caption fonts lack curly quotes, dashes
    # captions and table labels: matplotlib math kept as math; a lone dollar escaped with the rest
    assert escape_outside_math('D$_\\mathrm{res}$ > 1e-6, $\\psi_0$ angles') == r'D$_\mathrm{res}$ \textgreater{} 1e-6, $\psi_0$ angles'
    assert escape_outside_math('costs $5 > $4 or $3') == r'costs \$5 \textgreater{} \$4 or \$3'


def test_raw_tables_are_written_as_given_and_plain_ones_are_escaped(tmp_path):
    frame = pd.DataFrame({'x_y': [r'\underline{1}']})
    write_table(frame, tmp_path / 'raw.tex', r'A caption with $\pm$', raw=True)
    write_table(frame, tmp_path / 'plain.tex', 'A_caption', raw=False)
    assert r'\underline{1}' in (tmp_path / 'raw.tex').read_text() and r'$\pm$' in (tmp_path / 'raw.tex').read_text()
    assert r'A\_caption' in (tmp_path / 'plain.tex').read_text() and r'\textbackslash' in (tmp_path / 'plain.tex').read_text()


def test_ablation_table_has_a_column_group_per_level_and_ratios_to_the_reference(tmp_path):
    study = load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml')
    spec = {'name': 'rounds', 'factor': 'rounds', 'reference': 3, 'levels': [3, 9], 'blocks': ['system'],
            'description': 'Rounds 3 against 9.'}
    study = replace(study, sections={'ablation': [spec]})
    made = tables.ablation_table(study, spec, prepare(synthetic(), study), tables.TableDir(tmp_path))
    assert made == ['ablation_rounds']
    text = (tmp_path / 'ablation_rounds.tex').read_text()
    for header in (r'3 $|\Delta E|$', r'9 $D$', r'9 / 3: $|\Delta E|$', r'9 / 3: $D$'):
        assert header in text
    assert text.count(r'$10^{4}$') == 1 and text.count(r'$10^{5}$') == 1
    # the level with more rounds has a lower error (ratio below 1) at the same dimension (ratio 1)
    row = [line for line in text.splitlines() if r'$10^{4}$' in line][0].split('&')
    assert float(row[-2]) < 1 and float(row[-1].split('\\\\')[0]) == pytest.approx(1, abs=.05)


def test_effects_by_shots_carry_an_interval_and_the_row_knobs():
    study = load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml')
    frame = prepare(synthetic(), study)
    frame['unit'] = frame.seed.astype(str)
    pairs, _, _ = ablate.paired_cells(frame, 'rounds', 3, 9, ['system', 'shots', 'method', 'seed', 'replicate'])
    effects = pd.DataFrame(ablate.effects_by_shots(pairs, ['method']))
    assert set(effects.shots) == {10000, 100000} and set(effects.method) == {'en'} and (effects.n_units == 6).all()
    assert (effects.fold < 1).all() and (effects.fold_low < effects.fold).all() and (effects.fold < effects.fold_high).all()


def test_select_lets_a_knob_that_does_not_apply_pass_but_not_other_columns():
    frame = pd.DataFrame({'method': ['en', 'en_bandit_loo'], 'window': [np.nan, 1.], 'condition': ['a', 'b'], 'frame': ['x', 'x']})
    assert list(select(frame, {'window': [1]}).method) == ['en', 'en_bandit_loo']        # exact PT has no window
    assert list(select(frame, {'window': [3]}).method) == ['en']
    assert list(select(frame, {'condition': ['a']}).method) == ['en']                    # a provenance column is exact


def test_ucj_keeps_its_own_rotation_and_a_declared_rotation_pins_it(tmp_path, monkeypatch):
    frame = synthetic()
    frame['pp_rot'] = 'analytical_max20'
    frame['E_after'] = frame.E_before
    refs = {'fe2s2': SimpleNamespace(energy=-10.)}
    frame = attach_errors(frame, refs)
    ucj = frame.copy().assign(source='ucj', legacy=False, reps=1, split_spins=False, pp_rot='none').reindex(columns=UCJ_COLUMNS)
    monkeypatch.setattr(benchmark, 'load_ucj', lambda s: ucj)
    headline = {'condition': 'synthetic', 'method': 'en', 'pp_rot': 'analytical_max20'}
    for pinned, expect_rows in (({}, 4), ({'pp_rot': 'none'}, 4), ({'pp_rot': 'analytical_max20'}, 0)):
        name = str(pinned.get('pp_rot'))
        study = replace(load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml'), sections={'benchmark': {'qsense': headline, 'ucj': pinned, 'exact_pt_amplitude_access': True}})
        benchmark.run(study, runs=frame, refs=refs, output_dir=tmp_path / name)
        comparison = pd.read_csv(tmp_path / name / 'csv' / 'headline_comparison.csv')
        assert comparison.geom_mean_ucj.notna().sum() == expect_rows
        assert set(comparison.pp_rot_ucj.dropna()) <= {'none'}


def test_rotation_logs_come_from_the_result_file_of_the_frames_last_attempt():
    table = logs.rotation_logs(load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml'))
    assert list(table.columns) == logs.COLUMNS and len(table) == 1
    row = table.iloc[0]
    assert row.frame == 'DMRG' and row.bond_dim == 100 and row.F_after < row.F_before and row.F_change_percent < 0
    assert len(logs.rotation_logs(load_study_or_skip('studies/old_adhoc_and_neg/n2.toml'))) == 3


def test_software_table_lists_the_running_environment(tmp_path):
    import platform
    assert tables.software(tables.TableDir(tmp_path)) == ['software']
    text = (tmp_path / 'software.tex').read_text()
    assert platform.python_version() in text and 'PySCF' in text


def test_final_state_table_gives_each_state_of_the_round_figure_at_R(tmp_path, monkeypatch):
    """One headline cell (two seeds, R = 3): psi_0 of round R, the state after the rotation and the whole-run preparations as geometric means
    over the seeds, the UCJ circuit, the UCJ-SQD final states at the same budget and the HCI state nearest in size with its size ratio; a seed
    whose whole-run F_prep is missing leaves the preparation entry empty; no headline, no table."""
    import json
    study = load_study_or_skip('studies/old_adhoc_and_neg/n2_14o_window0-13_end_to_end.toml')
    condition = next(iter(study.experiments))
    (tmp_path / 'csv').mkdir()
    (tmp_path / 'fairness_manifest.json').write_text(json.dumps({'qsense_selection': {'condition': [condition], 'method': ['en'], 'rounds': [3]}}))
    cell = dict(system='1.10', frame='HF', condition=condition, method='en', amp_access=False, rounds=3, shots=100000)
    states = pd.DataFrame([{**cell, 'seed': seed, 'history_file': f'h{seed}', 'state': state, 'round': r, 'infidelity': value, 'bag_size': 1000}
                           for seed, scale in ((1, 1.0), (2, 4.0))
                           for state, r, value in (('round_psi0', 3, 1e-3 * scale), ('final_before_rotation', np.nan, 1e-3 * scale),
                                                   ('final_after_rotation', np.nan, 1e-4 * scale))])
    states.to_csv(tmp_path / 'csv' / 'round_state_fidelity.csv', index=False)
    pd.DataFrame({'history_file': ['h1', 'h2'], 'scope': 'through_round', 'round': 3, 'preparation_fidelity': [.5, .875]}).to_csv(
        tmp_path / 'csv' / 'preparation_state_fidelity.csv', index=False)
    pd.DataFrame([dict(system='1.10', frame='HF', state='ucj_circuit', infidelity=.03, reps=3),
                  dict(system='1.10', frame='HF', state='ucj_sqd', shots=100000, seed=1, infidelity=.01),
                  dict(system='1.10', frame='HF', state='ucj_sqd', shots=100000, seed=2, infidelity=.04),
                  dict(system='1.10', frame='HF', state='ucj_sqd', shots=1000000, seed=1, infidelity=.5),
                  dict(system='1.10', frame='HF', state='hci', hci_seed='hf', bag_size=500, infidelity=2e-3),
                  dict(system='1.10', frame='HF', state='hci', hci_seed='hf', bag_size=4000, infidelity=1e-5)]).to_csv(
        tmp_path / 'csv' / 'baseline_state_fidelity.csv', index=False)
    out = tables.TableDir(tmp_path / 'tables')
    [name] = tables.final_state_table(study, tmp_path, out)
    text = (tmp_path / 'tables' / f'{name}.tex').read_text()
    row = next(line for line in text.splitlines() if line.startswith('{N'))
    cells = [c.strip() for c in row.rstrip('\\ ').split('&')]
    assert cells[1:] == ['3', '$10^{5}$', '2', '0.03', '0.25', r'$2.0\times10^{-3}$', r'$2.0\times10^{-4}$', '0.02', r'$2.0\times10^{-3}$ ($\times$0.5)']
    pd.DataFrame({'history_file': ['h1', 'h2'], 'scope': 'through_round', 'round': 3, 'preparation_fidelity': [.5, np.nan]}).to_csv(
        tmp_path / 'csv' / 'preparation_state_fidelity.csv', index=False)
    tables.final_state_table(study, tmp_path, out)
    assert [c.strip() for c in next(line for line in (tmp_path / 'tables' / f'{name}.tex').read_text().splitlines() if line.startswith('{N')).split('&')][5] == '--'
    (tmp_path / 'fairness_manifest.json').write_text(json.dumps({}))
    assert tables.final_state_table(study, tmp_path, out) == []


def test_the_table_of_every_setting_writes_each_setting_with_its_ratios_and_says_which_baselines_have_none(tmp_path):
    # 2026-11-25: one table of every setting without a score floor; a declared baseline without data yet is named, not scored
    study = load_study_or_skip('studies/fe2s2_10o_rounds_and_shots_decided_during_the_run_grid.toml')
    (tmp_path / 'csv').mkdir()
    (tmp_path / 'tables').mkdir()
    row = {'design': 'highest_scored_state_gets_b', 'system': 'fe2s2', 'scorer': 'en_noamp', 'b': 100, 'epsilon_1_ha': 1e-2,
           'epsilon_2_ha2': 1e-4, 'sqrt_epsilon_2_ha': 1e-2, 'extension': True, 'seeds': 7, 'seeds_at_chemical_accuracy': 7,
           'error_after_rotation': 9.99e-4, 'error_after_rotation_low': 9.5e-4, 'error_after_rotation_high': 1.05e-3,
           'error_before_rotation': 2e-3, 'error_before_rotation_low': 1.9e-3, 'error_before_rotation_high': 2.1e-3,
           'dimension': 2732.0, 'dimension_sd': 40.0, 'shots_used': 685.0, 'shots_used_sd': 56.0, 'rounds_run': 3.0, 'rounds_run_sd': 0.0,
           'error_over_hci_error_at_the_same_dimension': 0.5, 'error_over_hci_error_at_the_same_dimension_seeds': 7,
           'error_over_ucj_sqd_pooled_alpha_and_beta_strings_error_at_the_same_dimension': 0.0055,
           'error_over_ucj_sqd_pooled_alpha_and_beta_strings_error_at_the_same_dimension_seeds': 5,
           'error_over_ucj_sqd_pooled_alpha_and_beta_strings_error_at_the_same_shots': np.nan,
           'error_over_ucj_sqd_pooled_alpha_and_beta_strings_error_at_the_same_shots_seeds': 0,
           'error_over_ucj_sqd_error_at_the_same_dimension': 0.0066, 'error_over_ucj_sqd_error_at_the_same_dimension_seeds': 5}
    pd.DataFrame([row, dict(row, b=1000, extension=False)]).to_csv(tmp_path / 'csv' / 'factorial_every_setting.csv', index=False)
    names = tables.rounds_decided_during_the_run_every_setting_table(study, tmp_path, tables.TableDir(tmp_path / 'tables'))
    assert names == ['rounds_decided_during_the_run/every_setting']
    text = (tmp_path / 'tables' / 'rounds_decided_during_the_run' / 'every_setting.tex').read_text()
    assert '0.999 [0.95, 1.05]' in text and '2732 $\\pm$ 40' in text and '685 $\\pm$ 56' in text
    assert '0.0055 (5)' in text and '$10^{-2}$$^*$' in text          # 5 of 7 seeds scored; a setting of the extension
    assert 'Benchmark curves: UCJ-SQD' in text and 'Not scored (no data yet): Random-CR' in text and '0.0066' not in text      # A x B: csv only
    assert 'The ratios to UCJ-SQD, A x B (alpha and beta strings apart)' in text
