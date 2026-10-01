"""The 2026-10-01 report revisions: per-angle declarations, the exact-PT toggle, CCSD status of UCJ runs, the wrong-spin table, folders."""
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pandas as pd
import pytest
from sqdlab import ablate, benchmark, diagnose, figures, report
from sqdlab.analysis import exact_pt_filter, prepare, rotation_before_after
from sqdlab.columns import RUN_COLUMNS
from sqdlab.config import ConfigError, contrast_specs, load_study
from sqdlab.layout import REPO_ROOT
from sqdlab.load import CCSD_JSON, CCSD_NOT_RECORDED, ccsd_status, load_ucj
from sqdlab.references import attach_errors

N2_DUMPS = 'hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes/n2_{}_ccpvdz_10o10e_FCIDUMP'


def study(name='n2'):
    return load_study(REPO_ROOT / 'studies' / f'{name}_important_reruns.toml')


def test_by_angles_expands_one_declaration_per_angle_source_filtered_by_knobs():
    specs = {spec['name']: spec for spec in contrast_specs(study(), 'ablation')}
    assert {'amplitude_access_en_csf', 'amplitude_access_mp2', 'rotation_en_csf', 'rotation_mp2'} <= set(specs)
    assert 'amplitude_access' not in specs
    assert specs['rotation_mp2']['filter']['angles'] == ['mp2'] and specs['rotation_en_csf']['filter']['angles'] == ['en-csf']
    assert 'condition' not in specs['rotation_mp2']['filter'] and 'by_angles' not in specs['rotation_mp2']
    plain = {spec['name'] for spec in contrast_specs(study(), 'comparison')}
    assert 'angle_source' in plain                                      # not expanded


def test_by_angles_rejects_a_filter_that_fixes_the_angle_source(tmp_path):
    text = (REPO_ROOT / 'studies' / 'n2_important_reruns.toml').read_text()
    bad = tmp_path / 'bad.toml'
    bad.write_text(text.replace('filter = { senset = ["0-2-4-6"], enrich_between_rounds = [false], method = ["en"], rounds = [9] }',
                                'filter = { angles = ["mp2"], senset = ["0-2-4-6"], method = ["en"], rounds = [9] }'))
    with pytest.raises(ConfigError, match='by_angles'):
        load_study(bad)


def test_exact_pt_toggle_defaults_to_no_amplitude_access_and_is_validated(tmp_path):
    base = study()
    assert exact_pt_filter(base) == {'amp_access': [False]}
    with_sections = lambda value: replace(base, sections={'benchmark': {'exact_pt_amplitude_access': value}})      # noqa: E731
    assert exact_pt_filter(with_sections(True)) == {'amp_access': [True]} and exact_pt_filter(with_sections('both')) == {}
    text = (REPO_ROOT / 'studies' / 'n2_important_reruns.toml').read_text()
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


def test_ccsd_text_is_one_status_when_systems_agree_and_names_the_source():
    ucj = pd.DataFrame({'system': ['1.10', '1.50'], 'ccsd_status': ['CCSD converged'] * 2, 'ccsd_status_source': ['a_run.log', 'b_run.log']})
    assert figures.ccsd_text(ucj) == 'CCSD converged, from text log'
    ucj.loc[1, 'ccsd_status'] = 'CCSD NOT converged'
    assert figures.ccsd_text(ucj) == '1.10: CCSD converged; 1.50: CCSD NOT converged, from text log'
    assert figures.ccsd_text(pd.DataFrame({'system': ['s']})) == CCSD_NOT_RECORDED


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
    ablate.run(replace(study('fe2s2'), sections={'ablation': [spec]}), frame, output_dir=tmp_path)
    residuals = pd.read_csv(tmp_path / 'csv' / 'ablation_residuals.csv')
    assert {'ablation', 'residual', 'system', 'rounds', 'scorer', 'senset', 'shots'} <= set(residuals)
    assert figures.residual_label(residuals) == 'R=3; scorer Exact PT, amplitude access/Exact PT, no amplitude access; system fe2s2; set 0-2-4-6-8-10'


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
    for name in ('n2', 'fe2s2', 'h2o'):
        assert load_study(REPO_ROOT / 'studies' / f'{name}.toml').output_dir == REPO_ROOT / 'results' / name / 'previous_data'
        assert Path(load_study(REPO_ROOT / 'studies' / f'{name}_important_reruns.toml').output_dir).name == 'important_reruns'


@pytest.mark.parametrize('name', ['n2', 'fe2s2'])
def test_ucj_rows_carry_a_ccsd_status_on_frames_with_several_fcidumps(name):
    """fe2s2's CASSCF frame lists three FCIDUMPs, so the molecule lookup must not consume the row while scanning them."""
    ucj = load_ucj(load_study(REPO_ROOT / 'studies' / f'{name}.toml'))
    assert ucj.ccsd_status.notna().all() and ucj.ccsd_status_source.notna().all()


def test_legacy_studies_keep_both_exact_pt_variants():
    for name in ('n2', 'fe2s2', 'h2o'):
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
    text = (REPO_ROOT / 'studies' / 'n2_important_reruns.toml').read_text()
    bad = tmp_path / 'bad.toml'
    bad.write_text(text.replace('exact_pt_amplitude_access = false', 'exact_pt_amplitude_access = 0'))
    with pytest.raises(ConfigError, match='exact_pt_amplitude_access'):
        load_study(bad)
