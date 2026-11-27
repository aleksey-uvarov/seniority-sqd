"""The benchmark curves of the configurations figures (sqdlab.benchmark_curves, 2026-11-25): the reader of the baseline agent's table
(against its declared column list, on the fixture test_suite/data/baseline_runs_fixture.csv), the curve points, the declared UCJ-SQD
curve of a report, and each run's error over a baseline's at the same dimension and shots."""
import os
import sys
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from sqdlab import benchmark_curves as bc  # noqa: E402

FIXTURE = os.path.join(_ROOT, "test_suite", "data", "baseline_runs_fixture.csv")
EXACT = {"1.10": -109.1, "fe2s2": -116.6}


def _study(curves, reps=(3,), systems=("1.10", "fe2s2")):
    return SimpleNamespace(sections={"rounds_decided_during_the_run": {"benchmark_curves": dict(curves)},
                                     "benchmark": {"ucj": {"curve": {"reps": list(reps), "split_spins": [True]}}}},
                           systems={s: None for s in systems})


def test_the_reader_keeps_the_systems_as_text_and_refuses_a_table_without_a_declared_column(tmp_path):
    table = bc.read_baseline_runs(FIXTURE)
    assert list(table.columns) == list(bc.BASELINE_RUNS_COLUMNS)
    assert set(table.system) == {"1.10", "fe2s2"}          # not 1.1
    assert bc.read_baseline_runs(tmp_path / "not_there_yet.csv") is None
    table.drop(columns=["is_last_recovery_iteration"]).to_csv(tmp_path / "t.csv", index=False)
    with pytest.raises(ValueError, match="is_last_recovery_iteration"):
        bc.read_baseline_runs(tmp_path / "t.csv")


def test_random_cr_is_its_last_recovery_iteration_and_ucj_sqd_the_declared_repetitions():
    table = bc.read_baseline_runs(FIXTURE)
    study = _study({"random_cr": FIXTURE, "ucj_sqd": FIXTURE})
    rows = bc.baseline_rows(table, "random_cr", study)
    assert len(rows) == 4 and set(rows.recovery_iteration) == {1}
    ucj = bc.baseline_rows(table, "ucj_sqd", study)
    assert set(ucj.ucj_repetitions) == {3} and len(ucj) == 12
    with pytest.raises(ValueError, match="one run each"):
        bc.baseline_rows(pd.concat([table, table.iloc[[1]]]), "random_cr", study)


def test_the_curve_points_are_the_geometric_mean_over_the_seeds_and_the_mean_dimension():
    study = _study({"random_cr": FIXTURE})
    curves = bc.curves(study, "unused", EXACT)
    assert list(curves.columns) == bc.CURVE_COLUMNS
    first = curves.iloc[0]
    assert (first.baseline, first.system, first.shots, first.seeds) == ("random_cr", "1.10", 100.0, 2)
    assert first.geom_mean == pytest.approx(np.sqrt(0.01 * 0.015))
    assert first.error_mean == pytest.approx(first.geom_mean)          # the figure mean is the geometric one
    assert first.error_low < first.geom_mean < first.error_high
    assert first.mean_dim == pytest.approx(499.0) and first.std_dim == pytest.approx(np.std([494, 504], ddof=1))
    # a system the study does not have is left out; a baseline whose table does not exist yet has no points (no error)
    assert set(bc.curves(_study({"ucj_sqd": FIXTURE}, systems=("1.10",)), "unused", EXACT).system) == {"1.10"}
    assert bc.curves(_study({"random_cr": "experiments/not_there_yet/baseline_runs.csv"}), "unused", EXACT).empty


def test_a_table_measured_from_another_exact_energy_is_refused():
    with pytest.raises(ValueError, match="energy - E_ref"):
        bc.curves(_study({"random_cr": FIXTURE}), "unused", {"1.10": -109.2})


def test_the_declared_ucj_sqd_curve_of_a_report(tmp_path):
    (tmp_path / "csv").mkdir()
    pd.DataFrame({"system": ["1.10", "1.10", "1.10"], "frame": "HF", "source": "ucj_experiment", "reps": [1, 3, 3],
                  "shots": [1e4, 1e4, 1e5], "n": 5, "geom_mean": [3e-2, 2e-2, 1.5e-2], "error_mean": [3e-2, 2e-2, 1.5e-2],
                  "error_low": [2.9e-2, 1.9e-2, 1.4e-2], "error_high": [3.1e-2, 2.1e-2, 1.6e-2], "mean_dim": [70.0, 264.4, 817.8],
                  "std_dim": [16.0, 24.6, 63.1], "headline_best": [False, True, True]}).to_csv(tmp_path / "csv" / "ucj_variants.csv", index=False)
    curves = bc.curves(_study({"ucj_sqd": "ucj_variants"}), tmp_path)
    assert curves.shots.tolist() == [1e4, 1e5] and curves.seeds.tolist() == [5, 5] and set(curves.system) == {"1.10"}
    assert curves.source.iloc[0] == "csv/ucj_variants.csv (ucj_experiment)"


def test_a_run_over_a_baseline_at_its_own_dimension_and_shots():
    curves = pd.DataFrame({"baseline": "random_cr", "system": "1.10", "shots": [1e2, 1e4], "mean_dim": [1e2, 1e4],
                           "geom_mean": [1e-2, 1e-4]})
    runs = pd.DataFrame({"jsonl": ["a", "b", "c"], "line": [1, 2, 3], "system": ["1.10", "1.10", "2.50"], "err_after": [1e-3, 1e-3, 1e-3],
                         "dim": [1e3, 1e5, 1e3], "shots_used": [1e4, 1e3, 1e3]})
    out = bc.ratios(runs, curves, ["random_cr", "ucj_sqd"])
    assert out[bc.column("random_cr", "dimension")].tolist()[0] == pytest.approx(1.0)       # 1e-3 at dimension 1e3 on the curve
    assert np.isnan(out[bc.column("random_cr", "dimension")].tolist()[1])                     # outside the curve's dimensions
    assert out[bc.column("random_cr", "shots")].tolist()[:2] == pytest.approx([10.0, 1.0])
    assert np.isnan(out[bc.column("random_cr", "shots")].tolist()[2])                         # no curve for that system
    assert out[bc.column("ucj_sqd", "dimension")].isna().all()                                # no curve at all


def test_seeds_text_states_every_count():
    assert bc.seeds_text(pd.DataFrame({"seeds": [5, 5], "shots": [1e4, 1e5]})) == "5 at each shot budget"
    assert bc.seeds_text(pd.DataFrame({"seeds": [7, 5, 7], "shots": [1e2, 1e4, 1e5]})) == "7 (5 at 1e4)"


# ── the U x U column of the UCJ-SQD rows (pool_alpha_and_beta_strings, 2026-11-25) in the report code ────────────────────────────────

def _ucj_variants(pooled=None):
    frame = pd.DataFrame({'system': ['1.10'] * 4, 'frame': 'HF', 'source': 's', 'reps': 3, 'split_spins': True, 'pp_rot': 'none', 'tol': 1e-8,
                          'shots': [1e3, 1e4, 1e3, 1e4], 'n': 7, 'geom_mean': [3e-2, 2e-2, 1e-2, 5e-3], 'geom_sem_factor': 1.1,
                          'error_mean': [3e-2, 2e-2, 1e-2, 5e-3], 'mean_dim': [250., 800., 400., 1200.], 'declared_frame': True})
    if pooled is not None:
        frame.insert(5, 'pool_alpha_and_beta_strings', pooled)
    return frame


def test_a_ucj_table_written_before_the_pooled_column_reads_as_a_x_b():
    from sqdlab import benchmark
    old = benchmark.ucj_role(_ucj_variants(), 'declared_frame')
    assert old['pool_alpha_and_beta_strings'].tolist() == [False] * 4
    assert list(old.columns).index('pool_alpha_and_beta_strings') == list(old.columns).index('split_spins') + 1
    points = pd.DataFrame({'curves': 'ucj', 'system': '1.10', 'frame': 'HF', 'source': 's', 'reps': 3, 'split_spins': True, 'pp_rot': 'none',
                           'tol': 1e-8, 'shots': 1e3, 'err': [1e-2], 'dim': [250.]})
    assert benchmark.role_points(points, 'ucj')['pool_alpha_and_beta_strings'].tolist() == [False]
    read_back = benchmark.with_ucj_solve_settings(_ucj_variants(['True', 'False', 'True', 'False']))      # as a csv reads back
    assert read_back['pool_alpha_and_beta_strings'].tolist() == [True, False, True, False]
    assert benchmark.with_ucj_solve_settings(pd.DataFrame()).empty


def test_no_a_x_b_curve_name_changes_and_a_pooled_curve_is_named_apart():
    from sqdlab import benchmark
    from sqdlab.plots import identity_name
    row = dict(_ucj_variants(False).iloc[0])
    before = identity_name({c: row[c] for c in benchmark.UCJ_VARIANT if c not in benchmark.UCJ_SOLVE_COLUMNS})
    assert benchmark.ucj_curve_name(row) == before == '1.10_HF_source-s_reps-3_splitspins_pprot-none_tol1e-08'
    assert benchmark.ucj_curve_name({**row, 'pool_alpha_and_beta_strings': True}) == '1.10_HF_source-s_reps-3_splitspins_poolalphaandbetastrings_pprot-none_tol1e-08'


def test_a_study_with_both_solves_must_pin_the_one_it_draws():
    from sqdlab import benchmark
    both = _ucj_variants([False, False, True, True])
    with pytest.raises(ValueError, match='pin one in \\[benchmark.ucj.curve\\]'):
        benchmark.solve_settings_pinned('s', both, {'reps': [3]})
    benchmark.solve_settings_pinned('s', both, {'reps': [3], 'pool_alpha_and_beta_strings': [True]})
    benchmark.solve_settings_pinned('s', _ucj_variants([False] * 4), {'reps': [3]})


def test_the_soft_singlet_penalty_reads_0_where_unrecorded_and_names_a_curve_only_when_set():
    from sqdlab import benchmark
    old = benchmark.with_ucj_solve_settings(_ucj_variants([False, True, False, True]))
    assert old['soft_singlet_penalty'].tolist() == [0.0] * 4
    assert list(old.columns).index('soft_singlet_penalty') == list(old.columns).index('pool_alpha_and_beta_strings') + 1
    row = dict(old.iloc[0])
    assert benchmark.ucj_curve_name(row) == '1.10_HF_source-s_reps-3_splitspins_pprot-none_tol1e-08'
    assert (benchmark.ucj_curve_name({**row, 'pool_alpha_and_beta_strings': True, 'soft_singlet_penalty': 0.2})
            == '1.10_HF_source-s_reps-3_splitspins_poolalphaandbetastrings_softsingletpenalty0.2_pprot-none_tol1e-08')
    assert benchmark.ucj_solve_label({**row, 'soft_singlet_penalty': '0.2'}) == ', soft singlet penalty 0.2 Ha'
    both = old.assign(soft_singlet_penalty=[0.0, 0.0, 0.2, 0.2], pool_alpha_and_beta_strings=False)
    with pytest.raises(ValueError, match='soft_singlet_penalty'):
        benchmark.solve_settings_pinned('s', both, {'reps': [3]})
    benchmark.solve_settings_pinned('s', both, {'reps': [3], 'soft_singlet_penalty': [0.2]})


def test_the_dimension_comparison_reads_a_folder_written_before_the_column_and_keeps_pooled_rows_apart(tmp_path):
    from sqdlab import dimension_comparison
    (tmp_path / 'csv').mkdir()
    study = SimpleNamespace(chem_acc_ha=1.6e-3)
    _ucj_variants().to_csv(tmp_path / 'csv' / 'ucj_variants.csv', index=False)
    old, _ = dimension_comparison.compare(study, tmp_path)
    assert old.curve_id.tolist() == ['ucj_1.10_HF_source-s_reps-3_splitspins_pprot-none_tol1e-08']        # the four rows: one A x B curve
    _ucj_variants([False, False, True, True]).to_csv(tmp_path / 'csv' / 'ucj_variants.csv', index=False)
    both, _ = dimension_comparison.compare(study, tmp_path)
    assert len(both) == 2 and both.label.tolist() == ['UCJ reps=3, none', 'UCJ reps=3, strings pooled, none']


def test_the_ucj_table_has_a_pooled_column_only_when_some_rows_are_pooled(tmp_path):
    from sqdlab import tables
    from test_suite.study_data import load_study_or_skip
    study = load_study_or_skip(os.path.join(_ROOT, 'studies', 'n2_10o_rounds_and_shots_decided_during_the_run_grid.toml'))
    for pooled, expected in ((None, False), ([False, False, True, True], True)):
        out = tables.TableDir(tmp_path / f'{expected}')
        out.path.mkdir()
        tables.baseline_tables(tables.ucj_role(_ucj_variants(pooled), 'declared_frame'), pd.DataFrame(), study, out)
        text = next(out.path.glob('*ucj_reps.tex')).read_text()
        assert ('Strings pooled' in text) is expected and text.count('\\\\\n') - text.count('\\toprule') >= (4 if expected else 2)


def test_a_curve_keeps_its_points_from_the_smallest_shots_the_study_declares():
    study = _study({"ucj_sqd": FIXTURE})
    study.sections["rounds_decided_during_the_run"]["benchmark_curves_smallest_shots"] = {"ucj_sqd": 1e5}
    curves = bc.curves(study, "unused", EXACT)
    assert set(curves.shots) == {1e5} and bc.smallest_shots(study) == {"ucj_sqd": 1e5}
