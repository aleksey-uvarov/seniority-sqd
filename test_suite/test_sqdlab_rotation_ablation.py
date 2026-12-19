"""The ``pp_rot`` ablation compares each rotated run with itself: err_before is the unrotated level, err_after the rotated one."""
import numpy as np
import pandas as pd
import pytest

from sqdlab.analysis import rotation_before_after

SPEC = {"factor": "pp_rot", "levels": ["none", "analytical_max20"], "reference": "none"}


def frame():
    return pd.DataFrame({
        "pp_rot": ["analytical_max20", "analytical_max20", "none", "none", "fd_max5"],
        "seed": [1, 2, 1, 2, 1],
        "err_before": [4e-3, 5e-3, 4e-3, 5e-3, 4e-3], "err_after": [1e-3, 2e-3, np.nan, np.nan, 3e-3],
        "dE_before": [4e-3, 5e-3, 4e-3, 5e-3, 4e-3], "dE_after": [1e-3, 2e-3, np.nan, np.nan, 3e-3],
        "S2_before": [0.0] * 5, "S2_after": [0.1] * 5,
        "err": [1e-3, 2e-3, 4e-3, 5e-3, 3e-3], "dE": [1e-3, 2e-3, 4e-3, 5e-3, 3e-3],
        "S2_headline": [0.1, 0.1, 0.0, 0.0, 0.1],
        "t_total": [90.0, 80.0, 5.0, 6.0, 70.0], "t_end_to_end": [190.0, 180.0, 105.0, 106.0, 170.0],
    })


def test_unrotated_level_is_the_rotated_runs_own_before_energy():
    out = rotation_before_after(frame(), SPEC["factor"], SPEC["levels"])
    none, rotated = out[out.pp_rot == "none"], out[out.pp_rot == "analytical_max20"]
    assert len(none) == len(rotated) == 2                       # one pair per rotated run; the real `none` rows are dropped
    assert none.sort_values("seed").err.tolist() == [4e-3, 5e-3]
    assert rotated.sort_values("seed").err.tolist() == [1e-3, 2e-3]
    assert none.S2_headline.eq(0.0).all() and rotated.S2_headline.eq(0.1).all()


def test_unrotated_copy_has_no_runtime_and_other_rotations_are_ignored():
    out = rotation_before_after(frame(), SPEC["factor"], SPEC["levels"])
    assert out[out.pp_rot == "none"][["t_total", "t_end_to_end"]].isna().all(axis=None)
    assert out[out.pp_rot == "analytical_max20"].t_total.notna().all()
    assert "fd_max5" not in set(out.pp_rot)                     # not a declared level


@pytest.mark.parametrize("spec", [
    {"factor": "rounds", "levels": [3, 9], "reference": 3},
    {"factor": "pp_rot", "levels": ["analytical_max20", "fd_max5"], "reference": "fd_max5"},
])
def test_other_ablations_pass_through(spec):
    data = frame()
    assert rotation_before_after(data, spec["factor"], spec["levels"]) is data


def test_ablation_grid_runs_on_the_declared_rotation_spec():
    """Exact PT with and without amplitude access share one panel row each (blocks), so the grid neither raises nor pools them."""
    from sqdlab.analysis import ablation_grid
    spec = {"name": "rotation", "factor": "pp_rot", "levels": ["none", "analytical_max20"], "reference": "none",
            "filter": {"method": ["en"]}, "blocks": ["system", "amp_access"]}
    rows = frame().drop(index=[2, 3, 4]).assign(system="s", shots=1e6, condition="c", group="g", method="en",
                                                 amp_access=[True, False])
    grid, combos = ablation_grid(spec, rows)
    assert sorted(set(grid.pp_rot)) == ["analytical_max20", "none"] and len(grid) == 4
    assert sorted(combo["amp_access"] for combo in combos) == [False, True]


def test_important_reruns_studies_load_and_reject_a_misspelt_condition(tmp_path):
    from sqdlab.config import ConfigError, load_study
    from sqdlab.layout import REPO_ROOT
    for name in ("n2", "fe2s2"):
        load_study(REPO_ROOT / "studies" / "old_adhoc_and_neg" / f"{name}_important_reruns.toml")
    text = (REPO_ROOT / "studies" / "old_adhoc_and_neg" / "n2_important_reruns.toml").read_text()
    typo = tmp_path / "typo.toml"
    typo.write_text(text.replace('filter = { condition = ["n2_HF', 'filter = { condition = ["TYPO_n2_HF', 1))
    with pytest.raises(ConfigError, match="names no declared experiment"):
        load_study(typo)


def test_energy_before_reports_the_unrotated_energy_of_every_run():
    from sqdlab.analysis import prepare
    from sqdlab.references import SystemReference, attach_errors
    from types import SimpleNamespace
    runs = pd.DataFrame({"system": ["s", "s"], "pp_rot": ["analytical_max20", "none"], "shots": [1e6, 1e6],
                         "E_before": [-1.0, -1.0], "E_after": [-1.2, np.nan], "S2_before": [0.0, 0.0], "S2_after": [2.0, np.nan]})
    refs = {"s": SimpleNamespace(energy=-1.3)}
    after = attach_errors(runs, refs)
    before = attach_errors(runs, refs, energy="before")
    assert after.err.round(9).tolist() == [0.1, 0.3] and before.err.round(9).tolist() == [0.3, 0.3]
    assert set(before.energy_reported) == {"before"}
    study = SimpleNamespace(min_shots=0)
    assert prepare(after, study).S2_headline.tolist() == [2.0, 0.0]
    assert prepare(before, study).S2_headline.tolist() == [0.0, 0.0]
    with pytest.raises(ValueError):
        attach_errors(runs, refs, energy="mid")


CELLS = pd.DataFrame({"angles": ["mp2", "mp2", "en-csf", "en-csf", "en-csf"],
                      "scorer": ["en", "en_bandit_loo", "en", "en_noamp", "en_bandit_loo_goodturing"]})


def test_benchmark_figures_split_by_angle_by_default_and_by_family_on_request():
    from sqdlab.figures_benchmark import figure_groups
    by_angle = figure_groups(CELLS, by_angles=True, by_scorer=False)
    assert [(suffix, title, len(rows)) for suffix, title, rows in by_angle] == [("_mp2", "MP2 angles", 2), ("_en_csf", "EN-CSF angles", 3)]
    both = {(suffix, len(rows)) for suffix, _, rows in figure_groups(CELLS, by_angles=True, by_scorer=True)}
    assert both == {("_mp2_exact_pt", 1), ("_mp2_mle_deflated_pt", 1), ("_en_csf_exact_pt", 2), ("_en_csf_good_turing_deflated_pt", 1)}
    family = figure_groups(CELLS, by_angles=False, by_scorer=True)
    assert {suffix for suffix, _, _ in family} == {"_exact_pt", "_mle_deflated_pt", "_good_turing_deflated_pt"}
    assert [(s, t, len(r)) for s, t, r in figure_groups(CELLS, by_angles=False, by_scorer=False)] == [("_all_scorers", "", 5)]


def test_benchmark_figures_section_is_validated():
    from sqdlab.config import ConfigError, _check_analysis
    _check_analysis({"benchmark": {"figures": {"by_angles": True, "by_scorer": False, "filter": {"orbene": ["sidecar"]}}}}, set(), set())
    for bad in ({"by_angle": True}, {"by_scorer": "yes"}, {"filter": {"nonsense": 1}}):
        with pytest.raises(ConfigError):
            _check_analysis({"benchmark": {"figures": bad}}, set(), set())


def test_dimension_lines_merge_a_sector_as_large_as_the_hilbert_space_and_colour_sets(monkeypatch):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from sqdlab import figures_shared
    monkeypatch.setattr(figures_shared, "sector_dimension_lines", lambda study, system, sensets: [
        ("FCI dimension", 100), *[(f"Seniority-sector dimension ($\\Omega$ = {s})", {"0-2": 100, "6-8": 40, "8": 7}[s]) for s in sensets]])
    frame = pd.DataFrame({"senset": ["0-2", "6-8", "8", "8"]})
    ax = plt.figure().subplots()
    figures_shared.dimension_lines(ax, None, "s", frame, colors={"6-8": "#ff0000"})
    lines = {line.reference_name: (line.get_xdata()[0], line.get_color()) for line in ax.lines}       # named on the line (2026-10-26)
    assert all(line.get_label().startswith("_") for line in ax.lines)        # no legend entry
    assert len(lines) == 3                                          # the full set is folded into the Hilbert-space line
    assert lines["FCI dimension"] == (100, "black")
    assert lines["$\\Omega \\in \\{6, 8\\}$ sectors"] == (40, "#ff0000")
    assert lines["$\\Omega \\in \\{8\\}$ sectors"][0] == 7
    assert lines["$\\Omega \\in \\{8\\}$ sectors"][1] in figures_shared.DIMENSION_COLORS
    plt.close("all")


def test_ucj_is_unrotated_by_default_and_a_run_recorded_both_ways_counts_once():
    from sqdlab.analysis import unrotated_rows
    ucj = pd.DataFrame({"system": ["s"] * 3, "reps": [1, 1, 1], "seed": [7, 7, 8], "shots": [1e6] * 3,
                        "pp_rot": ["fd_max20", "none", "fd_max20"],
                        "err_before": [0.01, 0.01, 0.02], "err_after": [0.004, np.nan, 0.008],
                        "dE_before": [0.01, 0.01, 0.02], "dE_after": [0.004, np.nan, 0.008], "S2_before": [0.0] * 3,
                        "err": [0.004, 0.01, 0.008], "dE": [0.004, 0.01, 0.008]})
    out = unrotated_rows(ucj, ["system", "reps", "seed", "shots"])
    assert set(out.pp_rot) == {"none"} and sorted(out.err) == [0.01, 0.02]      # seed 7 appears once; both seeds report err_before


def test_unseeded_runs_of_one_replicate_stay_apart_by_their_unrotated_energy():
    from sqdlab.analysis import unrotated_rows
    ucj = pd.DataFrame({"system": ["s"] * 3, "reps": [1, 1, 1], "seed": [np.nan] * 3, "shots": [1e6] * 3, "pp_rot": ["fd_max20", "none", "fd_max20"],
                        "E_before": [-1.0, -1.0, -1.1], "err_before": [0.01, 0.01, 0.02], "dE_before": [0.01, 0.01, 0.02], "S2_before": [0.0] * 3})
    assert sorted(unrotated_rows(ucj, ["system", "reps", "seed", "shots"]).err) == [0.01, 0.02]


def test_benchmark_ucj_rotation_switch_is_validated():
    from sqdlab.config import ConfigError, _check_analysis
    _check_analysis({"benchmark": {"ucj": {"rotated": True, "pp_rot": "fd_max20"}}}, set(), set())
    _check_analysis({"benchmark": {"ucj": {"rotated": False, "reps": [1]}}}, set(), set())
    for bad in ({"pp_rot": "fd_max20"}, {"rotated": "yes"}):
        with pytest.raises(ConfigError):
            _check_analysis({"benchmark": {"ucj": bad}}, set(), set())
