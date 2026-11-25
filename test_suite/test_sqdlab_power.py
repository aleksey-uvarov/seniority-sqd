"""Pilot power analysis: the calculators against statsmodels / scipy / brute-force simulation, and the pipeline."""
from dataclasses import replace
from types import SimpleNamespace
import json
import math

import numpy as np
from test_suite.study_data import load_study_or_skip
import pandas as pd
import pytest
from scipy import stats
from statsmodels.stats.power import TTestPower

from sqdlab import power
from sqdlab.analysis import select_subset
from sqdlab.columns import RUN_COLUMNS
from sqdlab.config import load_study
from sqdlab.references import attach_errors


def test_paired_t_power_matches_statsmodels_where_that_is_finite():
    reference, worst = TTestPower(), 0.0
    for effect in (0.1, 0.3, 0.6, 1.0, 1.5, 2.3):
        for n in (2, 3, 5, 8, 12, 20, 40, 100, 200):
            expected = float(reference.power(effect, n, power.ALPHA, alternative="two-sided"))
            if np.isfinite(expected):        # scipy's noncentral t returns NaN at moderate noncentrality
                worst = max(worst, abs(expected - power.paired_t_power(effect, n)))
    assert worst < 1e-4


def test_paired_t_replicates_agree_with_brute_force_simulation():
    delta, sd = 0.3, 0.5
    n = power.paired_t_n(delta, sd)
    rng = np.random.default_rng(0)

    def simulated(pairs):
        d = rng.normal(delta, sd, (20000, pairs))
        return float((stats.ttest_1samp(d, 0.0, axis=1).pvalue < power.ALPHA).mean())
    assert simulated(n) > power.POWER - 0.02
    assert simulated(n - 1) < power.POWER + 0.02
    assert power.paired_t_power(delta / sd, n) >= power.POWER > power.paired_t_power(delta / sd, n - 1)


def test_signed_rank_p_matches_scipy_and_the_floor_is_six_pairs():
    rng = np.random.default_rng(1)
    d = rng.normal(0.3, 1.0, (40, 12))
    ours = power.signed_rank_p(d)
    theirs = [stats.wilcoxon(row, method="exact").pvalue for row in d]
    assert np.allclose(ours, theirs, atol=1e-9)
    huge = lambda rng, shape: rng.normal(size=shape)          # noqa: E731
    assert power.wilcoxon_power(5, 100.0, huge, 1) == 0.0     # smallest attainable p is 2/32 = 0.0625
    assert power.wilcoxon_power(6, 100.0, huge, 1) == 1.0     # 2/64 < 0.05


def test_ols_power_matches_noncentral_t_and_a_brute_force_regression():
    import statsmodels.api as sm
    n, delta, sigma, cells, per_level = 8, 1.2, 1.0, 4, 2
    df = cells * (n - 1)
    ncp = delta / (sigma * math.sqrt(2 / (n * per_level)))
    critical = stats.t.ppf(1 - power.ALPHA / 2, df)
    exact = stats.nct.sf(critical, df, ncp) + stats.nct.cdf(-critical, df, ncp)
    assert power.ols_power(n, delta, sigma, cells, per_level, 3) == pytest.approx(exact, abs=0.03)
    # full regression: cell means, contrast = mean of scorer A's two cells - mean of scorer B's two cells
    rng = np.random.default_rng(2)
    design = pd.get_dummies(np.repeat(np.arange(cells), n)).to_numpy(float)
    contrast = np.array([0.5, 0.5, -0.5, -0.5])
    rejected = 0
    for _ in range(1500):
        y = rng.normal(0, sigma, cells * n) + delta * (np.repeat(np.arange(cells), n) < per_level)
        rejected += sm.OLS(y, design).fit().t_test(contrast).pvalue < power.ALPHA
    assert rejected / 1500 == pytest.approx(exact, abs=0.05)


def test_ols_replicates_agree_with_the_f_test_check():
    for delta, sigma in ((0.3, 0.4), (0.15, 0.25), (0.5, 0.2)):
        simulated = power.smallest_n(lambda n: power.ols_power(n, delta, sigma, 30, 6, 5))
        checked = power.ftest_n(delta, sigma, 6)
        assert abs(simulated - checked) <= max(1, 0.15 * checked)
    assert power.ftest_n(1e-4, 1.0, 6) is None                 # far beyond the grid, not a root-finder failure


def test_pooled_sigma_upper_limit_and_the_cells_it_leaves_out():
    cells = pd.DataFrame({"n": [5, 5, 1, 5, 4], "sd_log10_err": [0.1, 0.2, np.nan, 0.0, 0.3],
                          "mean_log10_err": [-3.0, -3.0, -3.0, -1.8, -2.0]})
    got = power.pooled_sigma(cells)
    df = 4 + 4 + 3
    sigma = math.sqrt((4 * 0.1 ** 2 + 4 * 0.2 ** 2 + 3 * 0.3 ** 2) / df)
    assert got["sigma_point"] == pytest.approx(sigma) and got["df"] == df
    assert got["sigma_ucl80"] == pytest.approx(sigma * math.sqrt(df / stats.chi2.ppf(0.2, df)))
    assert got["sigma_typical"] == pytest.approx(0.2) and got["sd_cell_max"] == pytest.approx(0.3)
    assert got["n_cells_stuck"] == 1 and got["n_cells_used"] == 3        # the sd = 0 cell; the n = 1 cell is no cell at all
    assert got["e0_mHa"] == pytest.approx(1000 * 10 ** np.mean([-3.0, -3.0, -2.0]))
    assert math.isnan(power.pooled_sigma(cells.iloc[[2]])["sigma_point"])


def test_effects_are_log_changes_at_the_baseline_and_large_ones_do_not_apply():
    rows = {r["effect"]: r for r in power.effects(1.0)}
    assert rows["0.5 mHa"]["delta"] == pytest.approx(math.log10(1.0) - math.log10(0.5))
    assert rows["2x"]["delta"] == pytest.approx(math.log10(2)) and rows["2x"]["applicable"]
    assert not rows["1 mHa"]["applicable"] and not rows["1.6 mHa"]["applicable"]
    assert not any(r["applicable"] for r in power.effects(float("nan")) if r["kind"] == "mHa")


def frame_of(rows):
    base = dict.fromkeys(RUN_COLUMNS, np.nan)
    return pd.DataFrame([{**base, **row} for row in rows])


def test_subset_keeps_inapplicable_knobs_takes_lists_and_records_the_rotation_fallback():
    frame = frame_of([dict(system="a", window=1, angles="x", pp_rot="analytical_max20"),
                      dict(system="a", window=np.nan, angles="y", pp_rot="analytical_max20"),     # uniform: no window
                      dict(system="a", window=3, angles="x", pp_rot="analytical_max20"),
                      dict(system="a", window=1, angles="z", pp_rot="analytical_max20"),
                      dict(system="b", window=1, angles="x", pp_rot="analytical_max20"),
                      dict(system="a", window=1, angles="x", pp_rot="none")])
    settings = {"filter": {"system": "a", "window": 1, "angles": ["x", "y"]}, "pp_rot": ["analytical_max20", "none"]}
    rows, rotation = select_subset(frame, settings)
    assert rotation == "analytical_max20" and list(rows.index) == [0, 1]
    rows, rotation = select_subset(frame[frame.pp_rot == "none"], settings)
    assert rotation == "none" and list(rows.index) == [5]                                   # falls back, and says so
    rows, rotation = select_subset(frame, settings, {"window": 3})
    assert list(rows.index) == [1, 2]
    assert select_subset(frame.iloc[0:0], settings)[1] is None


def synthetic_runs(sigma=0.2, rho=0.5, replicates=8):
    """Two scorers x two rounds x two angle sources x two budgets; seeds shared by every cell of the experiment,
    log10 errors of known spread whose within-cell correlation across cells is ``rho``."""
    rng = np.random.default_rng(7)
    common = rng.normal(size=replicates)
    rows = []
    for shots, level in ((10000, -2.0), (100000, -3.0)):
        for method in ("en", "en_bandit_loo"):
            for rounds in (3, 9):
                for angles in ("en-csf", "mp2"):
                    for rep in range(replicates):
                        z = math.sqrt(rho) * common[rep] + math.sqrt(1 - rho) * rng.normal()
                        rows.append(dict(condition="synthetic", group="fe2s2", system="fe2s2", frame="CASSCF", method=method,
                                         rounds=rounds, angles=angles, window=1.0, enrich_between_rounds=False,
                                         senset="0-2-4-6", pp_rot="analytical_max20", amp_access=True, shots=shots,
                                         replicate=rep + 1, seed=1000 + rep, kind="pp",
                                         E_after=-10.0 + 10 ** (level + sigma * z)))
    refs = {"fe2s2": SimpleNamespace(energy=-10.0)}
    return attach_errors(frame_of(rows), refs)


POWER_SECTION = {"filter": {"system": "fe2s2", "frame": "CASSCF", "senset": "0-2-4-6", "window": 1,
                            "enrich_between_rounds": False, "angles": ["en-csf", "mp2", "uniform"]},
                 "pp_rot": ["analytical_max20", "none"], "levels": {"scorer": 5, "rounds": 2, "angles": 3}}


def test_analysis_recovers_the_pilot_spread_and_is_monotone_in_the_effect(monkeypatch):
    monkeypatch.setattr(power, "N_SIMULATIONS", 150)
    study = replace(load_study_or_skip("studies/old_adhoc_and_neg/fe2s2.toml"), sections={"power": POWER_SECTION})
    result = power.analyse(study, synthetic_runs())
    sigma = result["sigma"]
    assert list(sigma.shots) == [10000, 100000] and (sigma.n_cells_used == 8).all() and (sigma.n_cells_stuck == 0).all()
    assert sigma.sigma_point.between(0.15, 0.25).all() and (sigma.sigma_ucl80 > sigma.sigma_point).all()
    assert sigma.rho_estimated.between(0.3, 0.65).all() and (sigma.n_pairs > 100).all()
    assert sigma.e0_mHa.iloc[0] == pytest.approx(10 ** -2.0 * 1000, rel=0.15)
    assert result["record"]["pp_rot_used"] == "analytical_max20" and result["record"]["stuck_cells"] == 0
    table = result["table"]
    assert set(table.test) == set(power.TESTS) and set(table.sigma_variant) == set(power.SIGMA_VARIANTS)
    # analytic tests: a larger effect never needs more replicates; conservative sigma never needs fewer than typical
    for (shots, variant, test), block in table[table.status == "ok"].groupby(["shots", "sigma_variant", "test"]):
        if test in ("paired_t_rho_estimated", "paired_t_rho_zero", "ftest_check"):
            ordered = block.sort_values("delta_log10")
            assert (np.diff(ordered.replicates_per_cell.to_numpy()) <= 0).all(), (shots, variant, test)
    at = table[(table.shots == 10000) & (table.effect == "1.25x") & (table.test == "paired_t_rho_zero")].set_index("sigma_variant")
    assert at.loc["ucl80", "replicates_per_cell"] >= at.loc["typical", "replicates_per_cell"]
    assert (table[(table.effect == "1.6 mHa") & (table.shots == 100000)].status == "not_applicable").all()   # e0 ~ 1 mHa
    assert (table[(table.effect == "1.6 mHa") & (table.shots == 10000)].status == "ok").all()               # e0 ~ 10 mHa
    # the Wilcoxon floor
    wilcoxon = table[table.test.str.startswith("wilcoxon") & (table.status == "ok")]
    assert (wilcoxon.replicates_per_cell >= 6).all()


def test_run_writes_every_output_and_the_report_flag_exists(tmp_path, monkeypatch):
    monkeypatch.setattr(power, "N_SIMULATIONS", 100)
    study = replace(load_study_or_skip("studies/old_adhoc_and_neg/fe2s2.toml"), sections={"power": POWER_SECTION})
    power.run(study, synthetic_runs(), output_dir=tmp_path)
    written = {p.name for p in (tmp_path / "power").iterdir()}
    assert written == {"pilot_cells.csv", "pilot_sigma.csv", "pilot_sigma_by_factor.csv", "power_table.csv",
                       "power_table.md", "robustness.csv", "subset.json"}
    assert json.loads((tmp_path / "power" / "subset.json").read_text())["pp_rot_used"] == "analytical_max20"
    text = (tmp_path / "power" / "power_table.md").read_text()
    assert "conservative" in text and "typical" in text and "Assumptions and caveats" in text
    from sqdlab import report
    with pytest.raises(SystemExit):
        report.main(["studies/old_adhoc_and_neg/n2.toml", "--only", "nonsense"])
    with pytest.raises(ValueError, match=r"\[power\]"):
        power.run(replace(study, sections={}), synthetic_runs(), output_dir=tmp_path)


def test_robustness_moves_one_nuisance_at_a_time(monkeypatch):
    runs = synthetic_runs()
    other = runs.assign(window=3.0, err=runs.err * 3)                # the same design at another window, 3x the error
    runs = pd.concat([runs, other], ignore_index=True)
    study = replace(load_study_or_skip("studies/old_adhoc_and_neg/fe2s2.toml"), sections={"power": POWER_SECTION})
    monkeypatch.setattr(power, "N_SIMULATIONS", 50)
    result = power.analyse(study, runs)
    rob = result["robustness"]
    assert set(rob.nuisance) == {"window"}                            # only nuisances with pilot data at another value
    assert (rob.value == 3.0).all()
    assert rob.ratio_to_default.between(0.5, 2.0).all()              # a multiplicative shift leaves log spread alone
