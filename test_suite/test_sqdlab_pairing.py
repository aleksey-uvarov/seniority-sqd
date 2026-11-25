"""Paired ablations: the replicates they read, the scorers they keep apart, and the captions that state both."""
from dataclasses import replace

import numpy as np
import pandas as pd

from sqdlab import ablate, tables
from sqdlab.analysis import contrast_rows, pairing_keys, prepare, summarize
from sqdlab.latex import write_table
from sqdlab.provenance import Provenance, contrast_text
from sqdlab.store import read
from test_suite.study_data import load_study_or_skip
from test_suite.test_sqdlab_tables import synthetic

SPEC = {'name': 'rounds', 'factor': 'rounds', 'reference': 3, 'levels': [3, 9], 'blocks': ['system'], 'description': 'Rounds 3 against 9.'}


def rounds_study():
    study = load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml')
    return replace(study, sections={'ablation': [SPEC]})


def unequal_replicates():
    """R = 9 lacks replicates 5 and 6 at 1e4 shots only."""
    runs = synthetic()
    return runs[~((runs.rounds == 9) & (runs.shots == 10000) & runs.replicate.isin([5, 6]))]


def test_a_paired_ablation_reads_the_replicates_present_at_every_level_of_each_cell():
    study = rounds_study()
    paired = contrast_rows(SPEC, prepare(unequal_replicates(), study), paired=True)
    assert sorted(paired[paired.shots == 10000].replicate.unique()) == [1, 2, 3, 4]
    assert sorted(paired[paired.shots == 100000].replicate.unique()) == [1, 2, 3, 4, 5, 6]        # another cell keeps all of its replicates


def test_the_table_ratio_is_the_paired_fold(tmp_path):
    study = rounds_study()
    ablate.run(study, unequal_replicates(), output_dir=tmp_path)
    effects = read(tmp_path, 'ablation_by_shots').set_index('shots').fold
    paired = contrast_rows(SPEC, prepare(unequal_replicates(), study), paired=True)
    means = {r: summarize(paired[paired.rounds == r], ['shots']).set_index('shots').geom_mean for r in (3, 9)}
    assert np.allclose((means[9] / means[3]).sort_index(), effects.sort_index())


def test_pairing_keeps_the_scorers_apart_unless_the_factor_sets_the_scorer():
    frame = pd.DataFrame(columns=['system', 'shots', 'method', 'amp_access', 'rounds', 'scorer'])
    assert 'scorer' in pairing_keys(SPEC, frame)
    assert 'scorer' not in pairing_keys({**SPEC, 'factor': 'amp_access'}, frame)
    assert 'scorer' not in pairing_keys({**SPEC, 'defined_by': ['method']}, frame)


def test_the_caption_states_the_left_out_replicates_and_the_result(tmp_path):
    study = rounds_study()
    ablate.run(study, unequal_replicates(), output_dir=tmp_path)
    data = prepare(unequal_replicates(), study)
    text = contrast_text(study, SPEC, contrast_rows(SPEC, data, paired=True), contrast_rows(SPEC, data),
                         read(tmp_path, 'ablation_by_shots'), read(tmp_path, 'ablation_tests'))
    assert 'left out: fe2s2: folders 5, 6 in 1 cell(s) (only at rounds 3)' in text and 'single level' not in text
    assert 'Result, rounds 9 over rounds 3:' in text and 'below 1 in 1 of 1 panels' in text


def test_every_table_caption_states_its_provenance_and_a_long_one_still_compiles(tmp_path):
    study = rounds_study()
    out = tables.TableDir(tmp_path, Provenance.build(study, {}))
    assert tables.write(out, 'plain', pd.DataFrame({'x': [1]}), 'A table.') == ['plain']
    assert 'Generated ' in (tmp_path / 'plain.tex').read_text()
    write_table(pd.DataFrame({'x': [1, 2]}), tmp_path / 'long.tex', 'First sentence. ' + 'word ' * 2000, long=True)
    text = (tmp_path / 'long.tex').read_text()
    assert r'\caption[{First sentence}]{\parbox[t]{\linewidth}{First sentence.' in text and r'\caption[]{(continued)}' in text


def test_prepare_derives_the_round_one_columns_when_no_run_declares_them():
    study = rounds_study()
    runs = synthetic().assign(first_round_share=None, initial_sectors=None)
    data = prepare(runs, study)
    assert set(data.round1_share) == {'none'} and not data.gradual_sector_growth.any()
    assert np.allclose(data.round1_budget_share, (1 / data.rounds).round(4))


def test_cells_with_a_single_level_are_no_inference_clusters(tmp_path):
    """R = 12 run only without amplitude access, on more replicates: those replicates must not reach the OLS (they inflated its clusters)."""
    both = pd.concat([synthetic(rounds=(3,), replicates=3).assign(amp_access=flag) for flag in (False, True)])
    only_off = synthetic(rounds=(12,), replicates=12).assign(amp_access=False)
    spec = {'name': 'amp', 'factor': 'amp_access', 'reference': False, 'levels': [False, True], 'blocks': ['system'], 'interaction': 'rounds'}
    study = replace(load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml'), sections={'ablation': [spec]})
    ablate.run(study, pd.concat([both, only_off], ignore_index=True), output_dir=tmp_path)
    ols = read(tmp_path, 'ablation_tests').query("test == 'ols'")
    assert set(ols.n) == {3} and ols.p.isna().all()          # three paired replicates: descriptive only


def test_the_result_sentence_separates_every_setting_that_differs():
    study = rounds_study()
    runs = synthetic()
    runs = pd.concat([runs.assign(enrich_between_rounds=False), runs.assign(enrich_between_rounds=True, err=.5 * runs.err)],
                     ignore_index=True)
    text = Provenance.build(study, {}).result_text(prepare(runs, study))
    assert '4 of 4 have a geometric mean at or below chemical accuracy' in text and 'between-round spin completion on' in text and '(x1.' in text and 'n = 6' in text


def test_a_contrast_blocked_on_the_scorer_keeps_the_scorers_apart(tmp_path):
    runs = pd.concat([synthetic().assign(method=method) for method in ('en', 'en_bandit_loo')], ignore_index=True)
    spec = {**SPEC, 'blocks': ['system', 'scorer']}
    study = replace(load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml'), sections={'ablation': [spec]})
    ablate.run(study, runs, output_dir=tmp_path)
    assert set(read(tmp_path, 'ablation_by_shots').scorer) == {'en', 'en_bandit_loo'}


def test_the_result_sentence_keeps_experiments_apart_and_names_an_unset_setting():
    """Two experiments with the same knobs (saddle and stable HF orbitals) are two combinations, never one average by folder number."""
    study = rounds_study()
    good = synthetic(rounds=(3,)).assign(condition='good')
    bad = synthetic(rounds=(3,)).assign(condition='bad', err=lambda f: 20 * f.err, seed=lambda f: f.seed + 100)
    text = Provenance.build(study, {}).result_text(prepare(pd.concat([good, bad], ignore_index=True), study))
    assert '1 of 2 have a geometric mean at or below chemical accuracy' in text and ', good' in text
    growth = synthetic(rounds=(3,)).assign(initial_sectors='0', err=lambda f: 2 * f.err)
    text = Provenance.build(study, {}).result_text(prepare(pd.concat([synthetic(rounds=(3,)), growth], ignore_index=True), study))
    assert 'initial sectors not set' in text


def test_errors_stop_at_the_solver_tolerance_and_differences_below_it_are_ties(tmp_path):
    """Significant figures: a 1e-11 Ha error reads as the 1e-8 Ha eigensolver tolerance, and two 15.8 mHa errors 4e-11 Ha apart are a tie."""
    from types import SimpleNamespace
    from sqdlab.references import attach_errors
    runs = synthetic().drop(columns=['err', 'dE'], errors='ignore')
    runs = runs.assign(E_before=-10 + np.where(runs.rounds == 3, 1e-11, 1.58e-2), E_after=np.nan, tol=None)      # legacy runs record no tol
    errors = attach_errors(runs, {'fe2s2': SimpleNamespace(energy=-10.)})
    assert errors.err.dtype == float and np.isclose(errors[errors.rounds == 3].err, 1e-8).all() and (errors.err_floor == 1e-8).all()
    study = rounds_study()
    noisy = synthetic().assign(err=np.where(synthetic().rounds == 9, 1.58e-2 + 4e-11, 1.58e-2), err_floor=1e-8)
    ablate.run(study, noisy, output_dir=tmp_path)
    assert read(tmp_path, 'ablation_tests').query("test == 'paired_wilcoxon'").p.iloc[0] == 1.0
