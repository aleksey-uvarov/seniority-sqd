"""The sweep driver and sqdlab under the rounds and shots-per-round policies (adaptive_round_policies, 2026-11-19): the knobs and file tokens,
the driver's command and record of a run that ends by a threshold, the outcome columns, the placement of such a run on the shot axis, and the
[rounds_decided_during_the_run] declaration."""
import itertools
import os
import sys

import numpy as np
import pandas as pd
import pytest

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for path in (_ROOT, os.path.join(_ROOT, "experiments")):
    if path not in sys.path:
        sys.path.insert(0, path)

from sqdlab.analysis import place_runs_that_end_by_a_threshold  # noqa: E402
from sqdlab.config import ConfigError, load_study  # noqa: E402
from sqdlab.layout import parse_round_file  # noqa: E402
from sqdlab.load import _rounds_outcomes  # noqa: E402
from sqdlab.registry import KNOBS, METHOD_OF_SCORER_FILE_TOKEN, normalize_config  # noqa: E402
from sqdlab.rounds_decided_during_the_run import level_text  # noqa: E402

THRESHOLD = dict(rounds_policy="until_energy_lowering_below_threshold", rounds_policy_energy_lowering_threshold=1e-05,
                 shots_per_round_policy="fixed_shots_to_lowest_scored_state", shots_per_round_policy_fixed_shots=10,
                 shots_per_round_policy_score_floor=0.001)
STUDY = os.path.join(_ROOT, "studies", "old_adhoc_and_neg", "n2_10o_rounds_and_shots_decided_during_the_run.toml")


def _config(**extra):
    return {"input_molecule": "hamiltonians/x/n2_1_50_ccpvdz_10o10e_FCIDUMP", "lowest_mo_csf": 0, "highest_mo_csf": 9, "lowest_mo_ucsf": 0,
            "highest_mo_ucsf": 9, "max_seniority": 10, "pair_amplitude_source": "en-csf", "theta_ref_seniority": 0, "adaptive_sampling": True,
            "adaptive_sampling_scorer": "residual_norm_not_squared", "explicit_access_to_qsense_amplitudes": False, "adaptation": 1.0,
            "exploration": 0.0, "initial_sectors": "0", "sector_admission_scorer": "support_residual_norm", "sector_admission_threshold": 1e-06,
            "seed": 7, "sample_only": True, **extra}


def test_the_scorer_file_tokens_agree_with_main():
    import main
    assert METHOD_OF_SCORER_FILE_TOKEN == {token: scorer for scorer, token in main.ADAPTIVE_SAMPLING_SCORER_FILE_TOKENS.items()}


def test_the_policy_knobs_read_the_default_policies_as_none_and_take_shots_and_rounds_away():
    stored = normalize_config(_config(shots=100000, adaptive_n_rounds=5), kind="sample")
    assert stored["rounds_policy"] is None and stored["shots_per_round_policy"] is None
    assert (stored["shots"], stored["rounds"]) == (100000, 5)
    written = normalize_config(_config(shots=100000, adaptive_n_rounds=5, rounds_policy="fixed_number_of_rounds",
                                       shots_per_round_policy="even_split_of_total_shots"), kind="sample")
    assert written == stored
    late = normalize_config(_config(**THRESHOLD), kind="sample")
    assert late["rounds_policy"] == THRESHOLD["rounds_policy"] and late["shots_per_round_policy_score_floor"] == 0.001
    assert (late["shots"], late["rounds"]) == (None, None)
    with pytest.raises(Exception, match="not among"):
        KNOBS["rounds_policy"].check(["fixed_number_of_rounds"])      # the default is left unset, not declared


def test_round_file_names_of_both_kinds_parse():
    tail = "_uniform_adaptive_scorer{}_expl0.0_adapt1.0_rounds{}_tol1e-08_enrichrounds_spinS0_sectors0_admit{}_anglerefpsi0_noqsenseamp.csv"
    new = parse_round_file("round_summary_n2_1_50_ccpvdz_10o10e_FCIDUMP_csf0-9_ucsf0-9_sen10_shotsbmin10f0.001"
                           + tail.format("rootresnorm", "dE1e-05", "rootDres0.001"))
    assert new["method"] == "residual_norm_not_squared" and new["sector_admission_scorer"] == "support_residual_norm_not_squared"
    assert {k: new[k] for k in THRESHOLD} == THRESHOLD and (new["shots"], new["rounds"]) == (None, None)
    old = parse_round_file("round_summary_n2_1_50_ccpvdz_10o10e_FCIDUMP_csf0-9_ucsf0-9_sen10_shots100000" + tail.format("en", "5", "Dres1e-06"))
    assert (old["method"], old["shots"], old["rounds"], old["rounds_policy"], old["shots_per_round_policy"]) == ("en", 100000, 5, None, None)


def test_the_driver_command_and_record_of_a_run_that_ends_by_a_threshold():
    import parameter_sweep_naive_grid_search as driver
    config = _config(**THRESHOLD, shots=None, adaptive_n_rounds=None)
    command, unique_id = driver.main_command(config, "out")
    assert "--shots" not in command and "--adaptive_n_rounds" not in command and "_shotsbmin10f0.001_" in unique_id
    for key, value in THRESHOLD.items():
        assert command[command.index(f"--{key}") + 1] == str(value)
    assert "--no_explicit_access_to_qsense_amplitudes" in command
    stderr = "x\n[ROUNDS] rounds=12 shots=73751 stop=energy_lowering_below_threshold\n"
    record = driver.record_of_run(config, 0, "", stderr, 3.0, "sampled_sds_x.txt")
    assert record["rounds_info"] == {"rounds": 12, "shots": 73751, "stop": "energy_lowering_below_threshold"}
    assert driver.parse_rounds_info_from_stderr("[ROUNDS] rounds=4 shots=10000 stop=None") == {"rounds": 4, "shots": 10000, "stop": None}
    assert driver.config_to_key(dict(config, rounds_policy=None)) != driver.config_to_key(config)
    fixed = _config(shots=1000, adaptive_n_rounds=3)
    assert driver.config_to_key(fixed) == driver.config_to_key(dict(fixed, rounds_policy="fixed_number_of_rounds",
                                                                    shots_per_round_policy="even_split_of_total_shots"))
    assert driver.validate_config(config, 10, 10)
    assert not driver.validate_config(dict(config, shots_per_round_policy="fixed_shots_to_highest_scored_state"), 10, 10)   # a floor with b_max
    assert not driver.validate_config(dict(config, shots=1000), 10, 10)


def test_shots_and_rounds_used_and_the_placement_of_a_cell_on_the_shot_axis():
    assert _rounds_outcomes({"config": _config(**THRESHOLD), "rounds_info": {"rounds": 12, "shots": 70, "stop": "no_score_left"}}) == {
        "shots_used": 70.0, "rounds_used": 12.0, "stop_reason": "no_score_left"}
    assert _rounds_outcomes({"config": _config(shots=1000, adaptive_n_rounds=3)}) == {"shots_used": 1000.0, "rounds_used": 3.0, "stop_reason": None}
    runs = pd.DataFrame({"condition": "c", "system": "1.50", "replicate": [1, 2, 3, 1], "method": "en",
                         "rounds_policy": [THRESHOLD["rounds_policy"]] * 3 + [None], "shots": [np.nan] * 3 + [1000.0],
                         "shots_used": [10.0, 30.0, 20.0, 1000.0]})
    placed = place_runs_that_end_by_a_threshold(runs)
    assert placed.shots.tolist() == [20.0, 20.0, 20.0, 1000.0] and placed.shots_used.tolist() == runs.shots_used.tolist()


def test_the_declaration_of_the_figure_groups(tmp_path):
    study = load_study(STUDY)
    groups = study.sections["rounds_decided_during_the_run"]["figure"]
    assert [g["name"] for g in groups] == ["highest_scored_state_gets_b", "lowest_scored_state_gets_b"]
    text = open(STUDY).read().replace('name = "lowest_scored_state_gets_b"', 'name = "Lowest scored"')
    (tmp_path / "s.toml").write_text(text.replace('sweep_root = "', f'sweep_root = "{os.path.relpath(tmp_path, _ROOT)}/x').replace(
        "experiments/N2_sweep_final", f"{_ROOT}/experiments/N2_sweep_final"))
    with pytest.raises(ConfigError, match="lowercase"):
        load_study(tmp_path / "s.toml")


def test_the_sweep_plans_no_shots_for_a_run_that_ends_by_a_threshold():
    from sqdlab.sweep import plan
    study = load_study(STUDY)
    experiment = next(e for e in study.experiments.values() if e.generate and e.name.endswith("lowest_scored_state_gets_b_with_floor"))
    sample = next(c for c in plan(study, experiment) if c.stage == "sample")
    argv = list(sample.argv)
    assert "--shots" not in argv and "--adaptive-n-rounds" not in argv
    assert argv[argv.index("--shots-per-round-policy-fixed-shots") + 1] == "1,10,100"


def test_level_text():
    assert level_text({"shots_per_round_policy_fixed_shots": 1.0, "rounds_policy_energy_lowering_threshold": 1e-05},
                      ["shots_per_round_policy_fixed_shots", "rounds_policy_energy_lowering_threshold"]) == "$b = 1$, $\\epsilon_1 = 10^{-5}$"
    assert level_text({"shots_per_round_policy_score_floor": np.nan}, ["shots_per_round_policy_score_floor"]) == "no score floor"
    assert level_text({"sector_admission_threshold": 1e-06}, ["sector_admission_threshold"]) == "$\\epsilon_2 = 10^{-3}$ Ha"
    assert level_text({"sector_admission_threshold": 1e-08}, ["sector_admission_threshold"]) == "$\\epsilon_2 = 10^{-4}$ Ha"


# ── the factorial grid (plan docs/solved/plan_2026-11-20_analysis_of_the_factorial_grid_of_the_new_loop.md, section 7) ────────────

from types import SimpleNamespace  # noqa: E402

from sqdlab import rounds_decided_during_the_run as decided  # noqa: E402
from sqdlab.stats import sign_flip_p  # noqa: E402

GRID_STUDIES = [os.path.join(_ROOT, "studies", f"{s}_10o_rounds_and_shots_decided_during_the_run_grid.toml") for s in ("n2", "fe2s2")]
PLANTED = {("s1", "x"): 0.5, ("s1", "z"): 1.0, ("s2", "x"): 2.0, ("s2", "z"): 1.0}      # A / B against level y, per system
SCATTER = np.array([0.01, -0.01, 0.02, -0.02, 0.0])          # zero mean over the five seeds: the planted ratio exactly
WIDE = np.array([0.3, -0.3, 0.2, -0.2, 0.0])                 # zero mean, wide: an interval around 1


def _synthetic_study():
    section = {"factor": [{"name": "f", "column": "f_column", "label": "F", "unit": "", "levels": ["x", "y", "z"], "reference": "y"},
                          {"name": "g", "column": "g_column", "label": "G", "unit": "", "levels": ["g1", "g2"], "reference": "g1"}],
               "design": [{"name": "d", "experiment": "c", "factors": ["f", "g"]}],
               "decision": [{"name": "f_decision", "title": "F", "kind": "factor", "factor": "f", "split_by": ["g"]}]}
    return SimpleNamespace(sections={"rounds_decided_during_the_run": section}, systems={"s1": None, "s2": None},
                           experiment=lambda name: SimpleNamespace(name=name))


def _synthetic_runs():
    """Two systems, five seeds, F at x, y, z crossed with G at g1, g2; log value = seed block + G block + the planted log ratio of F's
    level against y + a per-seed scatter of zero mean (SCATTER; WIDE for z on s1, so that it is not separated)."""
    rows = []
    for system, (seed_index, seed), (g_index, g), level in itertools.product(("s1", "s2"), enumerate(range(100, 105)), enumerate(("g1", "g2")),
                                                                         ("x", "y", "z")):
        planted = 0.0 if level == "y" else np.log(PLANTED[(system, level)]) + (WIDE if (system, level) == ("s1", "z") else SCATTER)[seed_index]
        value = float(np.exp(-7 + 0.3 * seed_index + 0.5 * g_index + planted))
        rows.append({"design": "d", "system": system, "seed": seed, "f": level, "g": g,
                     **{column: value for column, _ in decided.CRITERIA.values()}})
    return pd.DataFrame(rows)


def _row(effects, system, a, criterion="error_after_rotation", split=None, b="y"):
    rows = effects[(effects.system == system) & (effects.level_a == a) & (effects.level_b == b) & (effects.criterion == criterion)]
    rows = rows[rows.split_level == split] if split else rows[rows.split_factor.isna()]
    assert len(rows) == 1
    return rows.iloc[0]


def test_the_planted_ratios_and_verdicts_of_a_synthetic_factorial():
    effects, seeds = decided.factor_effects(_synthetic_runs(), _synthetic_study(), _synthetic_study().sections["rounds_decided_during_the_run"]["decision"][0])
    assert decided.level_pairs({"levels": ["x", "y", "z"], "reference": "y"}) == [("x", "y"), ("z", "y"), ("x", "z")]
    for (system, a), ratio in PLANTED.items():
        row = _row(effects, system, a)
        assert row.effect == pytest.approx(ratio, rel=1e-12) and row.units == 5 and row.pairs == 10
    assert _row(effects, "s1", "x").verdict == "A better" and _row(effects, "s2", "x").verdict == "B better"
    assert _row(effects, "s1", "z").verdict == "not separated"
    # z on s2: the planted ratio 1 with the narrow scatter, an interval around 1 as well
    assert _row(effects, "s2", "z").verdict == "not separated" and _row(effects, "s2", "z").within_ten_percent
    # five seeds of one sign: the exact sign-flip p is its floor, 2 / 32
    assert _row(effects, "s1", "x").p == pytest.approx(0.0625) and _row(effects, "s1", "x").p_floor == pytest.approx(0.0625)
    pooled = _row(effects, decided.POOLED, "x")
    assert pooled.units == 10 and pooled.effect == pytest.approx(1.0) and pooled.p_floor == pytest.approx(2 / 2 ** 10)
    # within each level of G the planted ratio holds (the G block cancels in a pair)
    assert _row(effects, "s1", "x", split="g2").effect == pytest.approx(0.5) and _row(effects, "s1", "x", split="g2").pairs == 5
    over = decided.verdicts_over_systems(effects)
    over = over[(over.level_a == "x") & (over.level_b == "y") & (over.criterion == "error_after_rotation")].over_the_systems.iloc[0]
    assert over == "depends on the system: s1: A better; s2: B better"
    assert decided.verdict_over_systems({"s1": "A better", "s2": "not separated"}) == "A better or not separated everywhere"
    assert decided.verdict_over_systems({"s1": "B better", "s2": "B better"}) == "B better everywhere"
    assert decided.verdict_over_systems({"s1": "not separated", "s2": "not separated"}) == "not separated everywhere"
    unit = seeds[(seeds.system == "s1") & (seeds.level_a == "x") & (seeds.level_b == "y") & (seeds.criterion == "error_after_rotation")].sort_values("seed")
    assert np.allclose(unit.log_difference, np.log(0.5) + SCATTER)


def test_a_missing_combination_a_tie_and_a_nonpositive_value_are_counted():
    runs = _synthetic_runs()
    column = decided.CRITERIA["error_after_rotation"][0]
    runs = runs.drop(runs[(runs.system == "s1") & (runs.seed == 100) & (runs.f == "x") & (runs.g == "g1")].index)        # missing at x
    tied = (runs.system == "s1") & (runs.seed == 101) & (runs.g == "g2")
    runs.loc[tied & (runs.f == "x"), column] = runs.loc[tied & (runs.f == "y"), column].to_numpy()                          # a tie
    runs.loc[(runs.system == "s2") & (runs.seed == 100) & (runs.f == "x") & (runs.g == "g1"), column] = 0.0                # not positive
    effects, _ = decided.factor_effects(runs, _synthetic_study(), _synthetic_study().sections["rounds_decided_during_the_run"]["decision"][0])
    row = _row(effects, "s1", "x")
    assert (row.pairs, row.missing_combinations, row.equal, row.a_lower, row.a_higher, row.units) == (9, 1, 1, 8, 0, 5)
    bad = _row(effects, "s2", "x")
    assert bad.nonpositive == 1 and np.isnan(bad.effect) and bad.verdict == "not computable"
    assert _row(effects, "s2", "x", criterion="shots_used").verdict == "B better"       # the other criteria keep their effect
    assert decided.verdict({"pairs": 0, "nonpositive": 0}) == "no pair scored"
    assert decided.verdict({"pairs": 3, "nonpositive": 0, "low": np.nan, "high": np.nan}) == "one seed"


def test_sign_flip_p():
    assert sign_flip_p([1, 2, 3, 4, 5]) == {"p": pytest.approx(2 / 32), "floor": pytest.approx(2 / 32)}
    assert sign_flip_p([1, -1, 1, -1, 0])["p"] == pytest.approx(1.0) and sign_flip_p([1, 1, 0])["floor"] == pytest.approx(0.5)
    assert sign_flip_p([0.0, 0.0])["p"] == 1.0
    # by enumeration: |mean| of [3, -1, 2] is 4/3; the patterns as far from zero: (+,+,+), (+,-,+), and their negatives
    assert sign_flip_p([3, -1, 2])["p"] == pytest.approx(4 / 8)


def test_the_reference_curves_put_a_run_on_their_scale_and_leave_it_out_of_their_range():
    assert np.allclose(decided.log_log_interpolation([1e5, 1e3, 1e7], [1e6, 1e4], [1e-5, 1e-3])[:1], [1e-4])
    assert np.isnan(decided.log_log_interpolation([1e3, 1e7], [1e4, 1e6], [1e-3, 1e-5])).all()
    study = _synthetic_study()
    study.sections["rounds_decided_during_the_run"]["design"][0]["factors"] = ["f"]
    data = pd.DataFrame({"condition": "c", "system": "s1", "frame": "HF", "seed": 1, "replicate": 1, "f_column": ["x", "y"],
                         "err_after": [5e-5, 1e-3], "shots_used": [1e5, 1e3], "dim": [200.0, 50.0], "rounds_used": 4.0, "t_end_to_end": 1.0})
    headline = pd.DataFrame({"system": "s1", "shots": [1e4, 1e6], "mean_dim": [100.0, 400.0], "geom_mean": [1e-3, 1e-5]})
    hci = pd.DataFrame({"system": "s1", "frame": "HF", "seed": ["hf", "hf", "af"], "dim": [100, 400, 100], "err": [1e-3, 1e-5, 1e-9]})
    runs = decided.factorial_runs(study, data, headline, hci)
    assert runs.error_over_headline_error_at_the_same_shots.tolist()[0] == pytest.approx(0.5)
    assert np.isnan(runs.error_over_headline_error_at_the_same_shots.tolist()[1])
    assert runs.error_over_hci_error_at_the_same_dimension.tolist()[0] == pytest.approx(5e-5 / 1e-4)     # the HF-seeded curve
    with pytest.raises(ValueError, match="no factor"):
        decided.factorial_runs(study, data.assign(f_column=["x", "w"]), headline, hci)


def test_the_score_floor_is_read_by_level_for_each_scorer():
    floor = {"name": "score_floor", "column": "floor", "levels": ["low", "middle", "high"],
             "values": {"en_noamp": [1e-7, 1e-6, 1e-5], "residual_norm_not_squared_noamp": [0.000316, 0.001, 0.00316]}}
    frame = pd.DataFrame({"scorer": ["en_noamp", "residual_norm_not_squared_noamp", "en_noamp"], "floor": [1e-6, 0.000316, 0.001]})
    levels = decided.factor_level(frame, floor)
    assert levels[:2].tolist() == ["middle", "low"] and pd.isna(levels[2])


def test_the_grid_studies_declare_the_factors_of_their_designs(tmp_path):
    for path in GRID_STUDIES:
        study = load_study(path)
        assert {d["name"]: len(d["factors"]) for d in decided.designs(study)} == {"highest_scored_state_gets_b": 4, "lowest_scored_state_gets_b": 5}
        assert decided.decisions(study) == []
        assert [d["factor"] for d in decided.factor_decisions(study)] == ["allocation_scorer", "fixed_shots_to_highest_scored_state",
                                                                          "fixed_shots_to_lowest_scored_state", "score_floor",
                                                                          "energy_lowering_threshold", "admission_threshold"]
        assert [(d["designs"], d["each_level_of"]) for d in decided.policy_decisions(study)] == [
            (["highest_scored_state_gets_b", "lowest_scored_state_gets_b"], "score_floor")]
    text = open(GRID_STUDIES[0]).read()
    assert "factor = \"energy_lowering_threshold\"" in text
    for broken, message in ((text.replace('reference = 1e-05\n', 'reference = 3e-05\n', 1), "reference among them"),
                            (text.replace('"admission_threshold"]\n\n[[rounds_decided_during_the_run.design]]', '"epsilon_3"]\n\n[[rounds_decided_during_the_run.design]]', 1),
                             "declared factors"),
                            (text.replace('each_level_of = "score_floor"', 'each_level_of = "allocation_floor"', 1), "each_level_of a factor"),
                            (text.replace('rank_by_least_work = [0, 1]\n', 'rank_by_least_work = [0]\n', 1), "one rank each"),
                            (text.replace('held = { admission_threshold = 1e-06 }', 'held = { admission_threshold = 3e-06 }', 1),
                             "a declared factor and one of its levels"),
                            (text.replace('stops_marked = "energy_lowering_threshold"', 'stops_marked = "admission_threshold"', 1),
                             "the declared factor of epsilon_1")):
        assert broken != text
        (tmp_path / "s.toml").write_text(broken)
        with pytest.raises(ConfigError, match=message):
            load_study(tmp_path / "s.toml")


def test_a_design_joins_the_run_folders_of_its_scorers_and_a_factor_may_have_one_level(tmp_path):
    path = "studies/n2_14o_window0-13_rounds_and_shots_decided_during_the_run.toml"
    study = load_study(path)
    (design,) = decided.designs(study)
    assert design["name"] == "highest_scored_state_gets_b" and len(design["joined_conditions"]) == 1
    assert design["condition"] != design["joined_conditions"][0] and design["extension_conditions"] == []
    assert decided.factors(study)["energy_lowering_threshold"]["levels"] == [1e-05]      # run at one level so far
    text = open(path).read()
    broken = text.replace('joined_experiments = ["', 'joined_experiments = ["not_an_experiment", "', 1)
    assert broken != text
    (tmp_path / "s.toml").write_text(broken)
    with pytest.raises(ConfigError, match="joined_experiments"):
        load_study(tmp_path / "s.toml")


def _verdicts(a, b, **by_criterion):
    """Unsplit effect rows of one system and design comparing ``a`` with ``b``: every criterion not separated unless given."""
    return pd.DataFrame([{"level_a": a, "level_b": b, "criterion": c, "verdict": by_criterion.get(c, "not separated")} for c in decided.CRITERIA])


def test_the_owners_rule_from_the_verdicts_to_a_pick():
    eps1 = {"levels": [1e-4, 1e-5, 1e-6], "rank_by_least_work": [0, 1, 2]}
    rule = decided.preferred_level
    assert rule(_verdicts(1e-6, 1e-5, energy_for_the_shots="A better"), eps1, 1e-6, 1e-5) == (1e-6, 1)
    assert rule(_verdicts(1e-6, 1e-5, energy_for_the_shots="A better"), eps1, 1e-5, 1e-6) == (1e-6, 1)        # asked the other way round
    # energy in opposite directions: not separated; the cost then decides, a conflict there too leaves step 3 (the largest epsilon_1)
    conflict = dict(energy_for_the_shots="A better", energy_for_the_dimension="B better")
    assert rule(_verdicts(1e-6, 1e-5, **conflict, shots_used="B better"), eps1, 1e-6, 1e-5) == (1e-5, 2)
    assert rule(_verdicts(1e-6, 1e-5, **conflict, shots_used="B better", wall_time_with_every_state_rebuild_charged="A better"),
                eps1, 1e-6, 1e-5) == (1e-5, 3)
    # the measured wall time depends on the order the runs ran in (the shared state cache): read, never picked by (owner, 2026-11-21)
    assert rule(_verdicts(1e-6, 1e-5, **conflict, wall_time="A better"), eps1, 1e-6, 1e-5) == (1e-5, 3)
    assert rule(_verdicts(1e-4, 1e-6), eps1, 1e-4, 1e-6) == (1e-4, 3)
    scorer = {"levels": ["en_noamp", "residual_norm_noamp", "residual_norm_not_squared_noamp"], "rank_by_least_work": [0, 0, 1]}
    assert rule(_verdicts("residual_norm_noamp", "en_noamp"), scorer, "residual_norm_noamp", "en_noamp") == (None, 3)     # the owner chooses
    effects = pd.concat([_verdicts(1e-4, 1e-5, energy_for_the_shots="B better"), _verdicts(1e-6, 1e-5),
                         _verdicts(1e-4, 1e-6, energy_for_the_shots="B better")]).assign(decision="d", design="p", system="s1", split_factor=None)
    study = SimpleNamespace(sections={"rounds_decided_during_the_run": {"factor": [dict(eps1, name="e", column="c", reference=1e-5)],
                                                                         "decision": [{"name": "d", "kind": "factor", "factor": "e"}]}})
    pick = decided.picks(effects, study, {"name": "d", "factor": "e"})
    assert pick.pick.tolist() == [1e-5]      # 1e-5 against 1e-6 by step 3, against 1e-4 by step 1; 1e-6 loses to 1e-5
    effects.loc[(effects.level_a == 1e-6) & (effects.criterion == "energy_for_the_shots"), "verdict"] = "A better"
    assert decided.picks(effects, study, {"name": "d", "factor": "e"}).pick.tolist() == [1e-6]      # now preferred to both others
    effects.loc[(effects.level_a == 1e-4) & (effects.level_b == 1e-6) & (effects.criterion == "energy_for_the_shots"), "verdict"] = "A better"
    cycle = decided.picks(effects, study, {"name": "d", "factor": "e"})       # 1e-5 > 1e-4, 1e-6 > 1e-5, 1e-4 > 1e-6
    assert cycle.pick.isna().all() and cycle.pairwise.iloc[0] == "0.0001 vs 1e-05: 1e-05 (step 1); 1e-06 vs 1e-05: 1e-06 (step 1); 0.0001 vs 1e-06: 0.0001 (step 1)"


def test_the_wall_time_charges_every_state_rebuild_and_leaves_out_the_one_off_setup(tmp_path):
    # two runs that rebuilt the same states: the first built them (and the setup), the second read them; charged alike, they cost alike
    (tmp_path / "csv").mkdir()
    pd.DataFrame({"run": [0, 0, 0, 1, 1, 1], "round": [1, 2, 3] * 2, "rebuild_seconds_total": [np.nan, 2.0, 3.0, np.nan, 2.0, 3.0],
                  "rebuild_cache": [np.nan, "miss", "miss", np.nan, "hit", "hit"]}).to_csv(tmp_path / "csv" / "round_metrics.csv", index=False)
    pd.DataFrame({"run": [0, 1], "jsonl": ["a.jsonl", "a.jsonl"], "line": [1, 2]}).to_csv(tmp_path / "csv" / "round_run_links.csv", index=False)
    data = pd.DataFrame({"jsonl": ["a.jsonl", "a.jsonl", "b.jsonl"], "line": [1, 2, 1], "t_end_to_end": [20.0, 6.0, 9.0],
                         "t_setup_not_read_from_the_cache": [9.0, 0.0, 0.0]})
    charged = decided.with_every_state_rebuild_charged(data, tmp_path)["t_end_to_end_with_every_state_rebuild_charged"]
    assert charged.iloc[0] == pytest.approx(11.0) and charged.iloc[1] == pytest.approx(11.0)
    assert np.isnan(charged.iloc[2])        # no matched round files: not scored
    assert decided.with_every_state_rebuild_charged(data, tmp_path / "nothing")["t_end_to_end_with_every_state_rebuild_charged"].isna().all()


def test_the_per_round_figure_draws_the_smallest_epsilon_1_at_the_held_levels_and_means_over_the_seeds_still_running():
    study = SimpleNamespace(sections={"rounds_decided_during_the_run": {"factor": [
        {"name": "e1", "column": "rounds_policy_energy_lowering_threshold", "levels": [1e-4, 1e-6], "reference": 1e-4},
        {"name": "e2", "column": "sector_admission_threshold", "levels": [1e-6, 1e-8], "reference": 1e-6}]}})
    group = {"conditions": ["c"], "held": {"e2": 1e-6}, "stops_marked": "e1"}
    # two seeds at epsilon_1 = 1e-6 (rounds 1-3 and 1-2), the first one's run at 1e-4 (rounds 1-2), and one run at a held-out epsilon_2
    rows = [(run, seed, e1, e2, r) for run, seed, e1, e2, last in ((0, 1, 1e-6, 1e-6, 3), (1, 2, 1e-6, 1e-6, 2), (2, 1, 1e-4, 1e-6, 2),
                                                                   (3, 1, 1e-6, 1e-8, 3)) for r in range(1, last + 1)]
    rounds = pd.DataFrame(rows, columns=["run", "seed", "rounds_policy_energy_lowering_threshold", "sector_admission_threshold", "round"]).assign(
        condition="c", scorer="en_noamp", shots_per_round_policy_fixed_shots=100.0)
    rounds["err_E0"] = np.where(rounds.seed == 1, 1e-2, 4e-2) / rounds["round"]
    rounds["shots_cumulative"] = 100.0 * rounds["round"] * np.where(rounds.seed == 1, 1, 4)
    drawn, stopped = decided.trajectory_selection(rounds, study, group)
    assert sorted(drawn.run.unique()) == [0, 1] and sorted(stopped.run.unique()) == [2]
    means = decided.mean_trajectories(drawn, ["condition", "scorer"]).set_index("round")
    # the error averaged geometrically, the shots arithmetically (owner, 2026-11-23): (200 + 800) / 2
    assert means.loc[2, "err_E0"] == pytest.approx(np.sqrt(1e-2 * 4e-2) / 2) and means.loc[2, "shots_cumulative"] == pytest.approx(500.0)
    assert (means.loc[3, "seeds"], means.loc[3, "seeds_of_curve"]) == (1, 2) and means.loc[3, "err_E0"] == pytest.approx(1e-2 / 3)
    nonpositive = decided.means_over_seeds(drawn.assign(err_E0=drawn.err_E0.where(drawn.run != 1, 0.0)), ["round"], ["err_E0"]).set_index("round")
    assert np.isnan(nonpositive.loc[1, "err_E0"]) and nonpositive.loc[3, "err_E0"] == pytest.approx(1e-2 / 3)      # never over the others


def test_where_a_level_beats_the_stored_headline():
    curves = pd.DataFrame({"design": "p", "system": "s1", "level": [1, 1, 1, 2, 2, 3], "b": [10, 100, 1000, 10, 100, 10],
                           "shots_used": [1e3, 1e5, 1e7, 1e3, 1e5, 1e3],
                           "against_headline": ["no headline data", "below", "not separated", "below", "below", "above"]})
    beats = decided.beats_the_headline(curves).set_index("level")
    assert beats.loc[1, "beats_the_headline"] == "over b = 100 (1e+05 shots)" and beats.loc[1, "not_compared"] == "b = 10"
    assert beats.loc[2, "beats_the_headline"] == "always" and beats.loc[3, "beats_the_headline"] == "never"


# ── step 2 of the plan: the policy decision (D3), the first runs' arms (D2, D5 "none", D10), D8, D9 and the supporting measures ─────

def _two_policy_study():
    """Two designs that share a factor e and differ in their b (p's b in 10, 100; q's in 1, 2) and q's floor (lo, hi)."""
    section = {"factor": [{"name": "e", "column": "e_column", "label": "E", "unit": "", "levels": ["e1", "e2"], "reference": "e1"},
                          {"name": "bp", "column": "shots_per_round_policy_fixed_shots", "label": "$b$", "unit": "shots", "levels": [10, 100], "reference": 10},
                          {"name": "bq", "column": "shots_per_round_policy_fixed_shots", "label": "$b$", "unit": "shots", "levels": [1, 2], "reference": 1},
                          {"name": "floor", "column": "floor_column", "label": "Score floor", "unit": "", "levels": ["lo", "hi"], "reference": "lo"}],
               "design": [{"name": "p", "experiment": "cp", "factors": ["e", "bp"]}, {"name": "q", "experiment": "cq", "factors": ["e", "bq", "floor"]}],
               "decision": [{"name": "policy", "title": "P", "kind": "policy", "designs": ["p", "q"], "each_level_of": "floor",
                             "rank_by_least_work": [0, 1]}]}
    return SimpleNamespace(sections={"rounds_decided_during_the_run": section}, systems={"s1": None}, experiment=lambda name: SimpleNamespace(name=name))


def _two_policy_runs():
    """Log criterion = seed block + e block + a b term within each policy; q at the floor lo planted 0.5 times p (every b, the mean over
    the b of each), at hi equal to p; the best b of p is 100 and of q is 2 (their lower values)."""
    rows = []
    for (k, seed), e_index in itertools.product(enumerate(range(200, 205)), (0, 1)):
        base = -6 + 0.3 * k + 0.4 * e_index
        for b, b_term in ((10, 0.2), (100, -0.2)):
            rows.append({"design": "p", "system": "s1", "seed": seed, "e": f"e{e_index + 1}", "bp": b, "value": base + b_term + SCATTER[k]})
        for (b, b_term), floor in itertools.product(((1, 0.1), (2, -0.1)), ("lo", "hi")):
            rows.append({"design": "q", "system": "s1", "seed": seed, "e": f"e{e_index + 1}", "bq": b, "floor": floor,
                         "value": base + b_term + (np.log(0.5) if floor == "lo" else 0.0)})
    frame = pd.DataFrame(rows)
    for column, _ in decided.CRITERIA.values():
        frame[column] = np.exp(frame["value"])
    return frame.drop(columns="value")


def test_the_policy_decision_pairs_two_designs_that_share_no_b():
    study, runs = _two_policy_study(), _two_policy_runs()
    decision = study.sections["rounds_decided_during_the_run"]["decision"][0]
    effects = decided.policy_effects(runs, study, decision)
    at = lambda comparison, floor, criterion="energy_for_the_shots": effects[(effects.comparison == comparison)
                                                                            & (effects.level_b == f"q at the {floor} score floor")
                                                                            & (effects.criterion == criterion)].iloc[0]
    # every b: (mean over p's b of log p) - (mean over q's b of log q) = -(-0.5 log 2) + (0 - 0) - scatter; p / q at lo = 2 x exp(scatter)
    assert at("every b", "lo").effect == pytest.approx(2.0, rel=1e-12) and at("every b", "lo").pairs == 5 * 2 * 4
    assert at("every b", "lo").verdict == "B better" and at("every b", "hi").effect == pytest.approx(1.0)
    # best b: p at 100 (log term -0.2), q at 2 (-0.1): p / q at hi = exp(-0.1)
    best = at("best b", "hi")
    assert best.effect == pytest.approx(np.exp(-0.1), rel=1e-12) and best.pairs == 10 and best.verdict == "A better"
    pairs = decided.policy_pairs(runs, study, decision, "energy_for_the_shots", "best b", "hi")
    assert set(pairs.b_a) == {100} and set(pairs.b_b) == {2}
    # the cost is compared at the best b only; the pick (at the best b) by step 1 here
    assert set(effects[effects.comparison == "every b"].criterion) <= set(decided.ENERGY_CRITERIA)
    assert "shots_used" in set(effects[effects.comparison == "best b"].criterion)
    picks = decided.policy_picks(effects, decision).set_index("level_b")
    assert picks.loc["q at the hi score floor", "pick"] == "p" and picks.loc["q at the hi score floor", "step"] == 1
    assert picks.loc["q at the lo score floor", "pick"] == "q at the lo score floor"
    # a combination q does not run is counted, not paired: p's two b there have no partner
    dropped = decided.policy_effects(runs.drop(runs[(runs.design == "q") & (runs.seed == 200) & (runs.e == "e1")].index), study, decision)
    row = dropped[(dropped.comparison == "every b") & (dropped.level_b == "q at the lo score floor") & (dropped.criterion == "energy_for_the_shots")].iloc[0]
    assert (row.missing_combinations, row.pairs, row.units) == (2, 5 * 2 * 4 - 4, 5)


def _arms(tmp_path):
    """Arms X (B) and Y (A) of one series on two systems and three seeds; Y is half of X on s1; on s2 one seed only. Their sampled
    determinant files: the same on s1 (seed 1 also byte for byte), one determinant apart on s2."""
    rows = []
    for arm, system, seed in itertools.product(("X", "Y"), ("s1", "s2"), (1, 2, 3)):
        if system == "s2" and seed > 1:
            continue
        lines = ["1 1 0 0", "1 0 1 0"] + (["0 1 1 0"] if (arm, system) == ("Y", "s2") else [])
        if (system, seed) == ("s1", 2) and arm == "Y":
            lines = lines[::-1]          # the same set in another order
        folder = tmp_path / arm / system / str(seed)
        folder.mkdir(parents=True)
        (folder / "sds.txt").write_text("\n".join(lines) + "\n")
        value = (0.5 if arm == "Y" else 1.0) * np.exp(0.1 * seed) if system == "s1" else (2.0 if arm == "Y" else 1.0)
        rows.append({"arm": arm, "system": system, "seed": seed, "sds_file": "sds.txt", "sample_jsonl": str(folder / "record.jsonl"),
                     **{column: value for column, _ in decided.CRITERIA.values()}})
    return pd.DataFrame(rows)


def test_the_first_runs_arms_are_read_by_the_plans_rule(tmp_path):
    arms = _arms(tmp_path)
    study = SimpleNamespace(systems={"s1": None, "s2": None})
    decision = {"name": "d", "levels": ["level X", "level Y"], "series": [{"label": "series", "arms": ["X", "Y"]}], "same_samples": True}
    effects = decided.arm_effects(arms, study, decision)
    row = effects[(effects.system == "s1") & (effects.criterion == "error_after_rotation")].iloc[0]
    assert (row.arm_a, row.arm_b, row.level_a) == ("Y", "X", "level Y") and row.effect == pytest.approx(0.5) and row.units == 3
    assert row.verdict == "A better" and row.direction == "A lower"
    one = effects[(effects.system == "s2") & (effects.criterion == "error_after_rotation")].iloc[0]
    assert one.units == 1 and one.verdict == "one seed" and one.direction == "A higher" and one.effect == pytest.approx(2.0)
    same = decided.same_sampled_determinants(arms, decision).set_index(["system", "seed"])
    assert same.loc[("s1", 1), "identical_files"] and same.loc[("s1", 1), "same_determinants"]
    assert not same.loc[("s1", 2), "identical_files"] and same.loc[("s1", 2), "same_determinants"]
    assert not same.loc[("s2", 1), "same_determinants"] and (same.loc[("s2", 1), "only_in_a"], same.loc[("s2", 1), "only_in_b"]) == (1, 0)
    assert decided.direction(1.0) == "equal" and decided.direction(np.nan) is None


def _configuration_runs():
    """One design (factor f at x, y) on two systems and seven seeds: x reaches 1e-4 Ha in 6 of 7 seeds on s1 and in 7 of 7 on s2, y in
    none; x uses fewer shots."""
    rows = []
    for system, level, seed in itertools.product(("s1", "s2"), ("x", "y"), range(7)):
        error = (5e-5 if not (system == "s1" and seed == 0) else 5e-4) if level == "x" else 5e-3
        rows.append({"design": "d", "system": system, "seed": seed, "f": level, "g": "g1", "err_after": error,
                     "shots_used": 1e4 if level == "x" else 1e5, "dim": 300.0 if level == "x" else 100.0, "rounds_used": 3.0,
                     "error_over_headline_error_at_the_same_shots": 0.8, "error_over_hci_error_at_the_same_dimension": 1.5})
    return pd.DataFrame(rows)


def test_the_configurations_that_reach_a_target_and_the_fronts():
    study = _synthetic_study()
    configs = decided.configurations(_configuration_runs(), study)
    assert len(configs) == 4 and set(configs.seeds) == {7}
    x = configs[configs.f == "x"].set_index("system")
    assert x.loc["s1", "seeds_reaching_0.0001_ha"] == 6 and x.loc["s2", "seeds_reaching_0.0001_ha"] == 7
    reached = decided.target_configurations(configs, 1e-4)
    assert set(reached.f) == {"x"} and set(reached.ranked_by) == {"shots", "dimension"}
    assert reached.set_index(["system", "ranked_by"]).loc[("s1", "shots"), "every_seed"] == False  # noqa: E712
    served = decided.serving_every_system(configs, 1e-4)
    assert served.configuration.tolist() == ["d; f = x; g = g1"] and served.shots_over_the_systems.iloc[0] == pytest.approx(1e4)
    assert decided.serving_every_system(configs, 1e-5).empty      # 0.01 mHa: no configuration reaches it
    # the fronts: against the shots x beats y on both (y is off the front); against the dimension each wins on one axis (both on it)
    front = decided.fronts(configs)
    assert set(front[front.axis == "shots"].f) == {"x"} and set(front[front.axis == "dimension"].f) == {"x", "y"}
    verdicts = decided.front_verdicts(front).set_index(["system", "axis", "criterion"])
    assert verdicts.loc[("s2", "shots", "energy_for_the_shots"), "below_one"] == 1
    assert verdicts.loc[("s2", "dimension", "energy_for_the_dimension"), "below_one"] == 0
    assert np.isnan(verdicts.loc[("s2", "dimension", "energy_for_the_dimension_against_af_seeded_hci"), "smallest"])
    assert decided.on_the_front(pd.Series([1.0, 2.0, 3.0, np.nan]), pd.Series([3.0, 1.0, 2.0, 0.1])).tolist() == [True, True, False, False]


def test_the_variance_shares_of_a_planted_factorial():
    runs = _synthetic_runs()
    shares = decided.variance_shares(runs, _synthetic_study())
    one = shares[(shares.system == "s1") & (shares.outcome == "error_after_rotation")].set_index("term").share
    assert one.sum() == pytest.approx(1.0) and set(one.index) == {"seed", "f", "g", "f x g", "rest"}
    # the planted blocks: G adds 0.5 to the log, the seed 0.3 per index; F the planted ratios; nothing interacts but the scatter
    assert one["f x g"] == pytest.approx(0.0, abs=1e-12) and one["g"] > 0 and one["seed"] > one["g"]
    assert set(shares.cells_not_one_run) == {0}
    unbalanced = decided.variance_shares(runs.drop(runs.index[0]), _synthetic_study())
    assert unbalanced[unbalanced.system == "s1"].cells_not_one_run.iloc[0] == 1


def test_the_af_seeded_hci_curve_is_a_second_dimension_reference():
    data = pd.DataFrame({"system": "s1", "frame": "CASSCF", "err_after": [1e-4], "shots_used": [1e5], "dim": [200.0]})
    hci = pd.DataFrame({"system": "s1", "frame": "CASSCF", "seed": ["hf", "hf", "af", "af"], "dim": [100, 400, 100, 400],
                        "err": [1e-3, 1e-5, 1e-2, 1e-4]})
    runs = decided.with_criteria(data, pd.DataFrame(), hci)
    assert runs.error_over_hci_error_at_the_same_dimension.iloc[0] == pytest.approx(1e-4 / 1e-4)
    assert runs.error_over_af_seeded_hci_error_at_the_same_dimension.iloc[0] == pytest.approx(1e-4 / 1e-3)
    assert "energy_for_the_dimension_against_af_seeded_hci" in decided.scored_criteria(runs)
    assert "energy_for_the_dimension_against_af_seeded_hci" not in decided.scored_criteria(decided.with_criteria(data, pd.DataFrame(), hci[hci.seed == "hf"]))
    # the owner's step 1 counts both HCI curves: one separating and none against separates
    against = _verdicts("a", "b", energy_for_the_dimension_against_af_seeded_hci="A better")
    assert decided.preferred_level(against, {"levels": ["a", "b"]}, "a", "b") == ("a", 1)
    conflict = _verdicts("a", "b", energy_for_the_dimension="A better", energy_for_the_dimension_against_af_seeded_hci="B better")
    assert decided.preferred_level(conflict, {"levels": ["a", "b"]}, "a", "b") == ("a", 3)


def test_seeds_text_and_smallest_p():
    runs = _synthetic_runs()
    assert decided.seeds_text(runs, _synthetic_study()) == "5 per system, shared by every configuration of it"
    partial = runs.drop(runs[(runs.seed == 104) & (runs.f == "x")].index)        # seed 104 ran only part of the configurations
    assert decided.seeds_text(partial, _synthetic_study()) == "5 per system; 4 to 5 per configuration (not every seed ran every one)"
    assert decided.smallest_p(7) == pytest.approx(0.015625) and decided.smallest_p(5) == pytest.approx(0.0625)


def test_a_surface_is_the_geometric_mean_over_the_seeds_at_each_b_epsilon_1_and_epsilon_2_with_the_other_factors_held():
    study = SimpleNamespace(sections={"rounds_decided_during_the_run": {
        "factor": [{"name": "s", "column": "scorer", "levels": ["en_noamp", "residual_norm_noamp"], "reference": "en_noamp"},
                   {"name": "b", "column": "shots_per_round_policy_fixed_shots", "levels": [100, 1000], "reference": 100},
                   {"name": "e1", "column": "rounds_policy_energy_lowering_threshold", "levels": [1e-4, 1e-6], "reference": 1e-4},
                   {"name": "e2", "column": "sector_admission_threshold", "levels": [1e-6, 1e-8], "reference": 1e-6}],
        "design": [{"name": "p", "experiment": "x", "factors": ["s", "b", "e1", "e2"]}],
        "surface": [{"name": "p", "title": "t", "design": "p", "held": {"s": "en_noamp"}}]}}, experiment=lambda name: SimpleNamespace(name=name))
    runs = pd.DataFrame([{"design": "p", "system": "s1", "seed": seed, "s": s, "b": b, "e1": e1, "e2": e2,
                          "err_after": (1e-3 if s == "en_noamp" else 1.0) * seed * (100 / b)}
                         for seed in (1, 4) for s in ("en_noamp", "residual_norm_noamp") for b in (100, 1000) for e1 in (1e-4, 1e-6)
                         for e2 in (1e-6, 1e-8)])
    group = decided.surface_groups(study)[0]
    assert decided.surface_factors(decided.designs(study)[0], study) == ["b", "e1", "e2"]
    cells = decided.surface_cells(runs, study, group)
    assert len(cells) == 8 and (cells.seeds == 2).all()        # the held scorer only: 2 x 2 x 2 cells of two seeds each
    at = cells[(cells.b == 1000) & (cells.e1 == 1e-6) & (cells.e2 == 1e-8)]
    assert at.error_after_rotation.iloc[0] == pytest.approx(1e-3 * 2 * 0.1)        # sqrt(1 x 4) = 2, times 100 / 1000


def _every_setting_study():
    """Two designs on one system: "high" varies the scorer, b, epsilon_1 and epsilon_2; "low" also a score floor (not in the table)."""
    factor = lambda name, column, levels: {"name": name, "column": column, "label": name, "unit": "", "levels": levels,  # noqa: E731
                                           "reference": levels[0]}
    section = {"factor": [factor("scorer_f", "scorer", ["en_noamp", "residual_norm_not_squared_noamp"]),
                          factor("b_f", "shots_per_round_policy_fixed_shots", [100, 1000]),
                          factor("eps1_f", "rounds_policy_energy_lowering_threshold", [1e-4, 1e-5]),
                          factor("eps2_f", "sector_admission_threshold", [1e-6, 1e-8]),
                          factor("floor_f", "shots_per_round_policy_score_floor", ["low", "high"])],
               "design": [{"name": "high", "experiment": "c_high", "factors": ["scorer_f", "b_f", "eps1_f", "eps2_f"]},
                          {"name": "low", "experiment": "c_low", "factors": ["scorer_f", "b_f", "eps1_f", "eps2_f", "floor_f"]}]}
    return SimpleNamespace(sections={"rounds_decided_during_the_run": section}, systems={"s1": None}, chem_acc_ha=1.6e-3,
                           experiment=lambda name: SimpleNamespace(name=name))


def test_every_setting_is_one_row_per_setting_without_a_score_floor_over_its_seeds():
    study = _every_setting_study()
    rows = []
    for design, scorer, b, eps1, eps2, seed in itertools.product(("high", "low"), ("en_noamp", "residual_norm_not_squared_noamp"), (100, 1000),
                                                                (1e-4, 1e-5), (1e-6, 1e-8), (1, 2, 3)):
        error = 1e-3 * seed if b == 100 else 2e-3
        rows.append({"design": design, "system": "s1", "seed": seed, "scorer_f": scorer, "b_f": b, "eps1_f": eps1, "eps2_f": eps2,
                     "floor_f": "low" if design == "low" else None, "err_after": error, "err_before": 2 * error, "dim": 100.0 * seed,
                     "shots_used": 1e4, "rounds_used": 3.0, "jsonl": f"{design}{scorer}{b}{eps1}{eps2}", "line": seed,
                     "extension": eps1 == 1e-5 and design == "high", "error_over_hci_error_at_the_same_dimension": 2.0 if seed < 3 else np.nan,
                     "error_over_af_seeded_hci_error_at_the_same_dimension": np.nan})
    runs = pd.DataFrame(rows)
    ratios = runs[["jsonl", "line"]].assign(error_over_ucj_sqd_error_at_the_same_dimension=0.5,
                                            error_over_random_cr_error_at_the_same_shots=np.nan)
    table = decided.every_setting(study, runs, ratios)
    assert len(table) == 16 and set(table.design) == {"high"}          # 2 x 2 x 2 x 2 settings of the design without a floor
    # declared order: the scorers, then epsilon_2 largest first, b smallest first, epsilon_1 largest first
    assert table[["scorer", "epsilon_2_ha2", "b", "epsilon_1_ha"]].iloc[:3].values.tolist() == [
        ["en_noamp", 1e-6, 100, 1e-4], ["en_noamp", 1e-6, 100, 1e-5], ["en_noamp", 1e-6, 1000, 1e-4]]
    first = table.iloc[0]
    assert (first.seeds, first.seeds_at_chemical_accuracy, first.extension, table.iloc[1].extension) == (3, 1, False, True)
    assert first.error_after_rotation == pytest.approx(1e-3 * 6 ** (1 / 3))          # the geometric mean over the seeds
    assert first.error_after_rotation_low < first.error_after_rotation < first.error_after_rotation_high
    assert (first.dimension, first.dimension_sd) == (200.0, 100.0) and first.sqrt_epsilon_2_ha == pytest.approx(1e-3)
    assert first.error_over_hci_error_at_the_same_dimension == pytest.approx(2.0)
    assert first.error_over_hci_error_at_the_same_dimension_seeds == 2      # the third seed lies outside HCI's points
    assert first.error_over_ucj_sqd_error_at_the_same_dimension == pytest.approx(0.5)
    # a reference scale no run has (no AF-seeded HCI; a baseline without data yet) is no column
    assert "error_over_af_seeded_hci_error_at_the_same_dimension" not in table and "error_over_random_cr_error_at_the_same_shots" not in table
    with pytest.raises(ValueError, match="a seed twice"):
        decided.every_setting(study, pd.concat([runs, runs.iloc[[0]].assign(line=99, jsonl="x")]), None)


def test_the_benchmark_curves_and_the_table_of_every_setting_are_declared_explicitly(tmp_path):
    text = open(GRID_STUDIES[0]).read()
    section = "[rounds_decided_during_the_run]\n"
    assert text.count(section) == 1
    for added, message in (('benchmark_curves = { random_cr = "ucj_variants" }\n', "only ucj_sqd"),
                           ('benchmark_curves = { ucj_sqd_with_another_name = "ucj_variants" }\n', "a baseline"),
                           ('every_setting_table = "yes"\n', "every_setting_table must be true or false"),
                           ('configurations_figures = "one_per_geometry"\n', "configurations_figures must be"),
                           ('benchmark_curves_drawn = ["random_cr"]\n', "a list of declared benchmark curves")):
        (tmp_path / "s.toml").write_text(_without_new_keys(text).replace(section, section + added, 1))
        with pytest.raises(ConfigError, match=message):
            load_study(tmp_path / "s.toml")
    (tmp_path / "s.toml").write_text(_without_new_keys(text).replace(section, section + 'benchmark_curves = { ucj_sqd = "ucj_variants", '
                                                                     'random_cr = "experiments/not_there_yet/baseline_runs.csv" }\n', 1))
    assert list(load_study(tmp_path / "s.toml").sections["rounds_decided_during_the_run"]["benchmark_curves"]) == ["ucj_sqd", "random_cr"]


def _without_new_keys(text):
    """A grid study's text without the keys of 2026-11-25 (benchmark_curves, benchmark_curves_drawn, every_setting_table,
    configurations_figures)."""
    import re
    text = re.sub(r"\n\[rounds_decided_during_the_run\.benchmark_curves\]\n(?:(?:#.*|[a-z_]+ = .*)\n)+", "\n", text)
    return re.sub(r"\n(?:every_setting_table|configurations_figures|benchmark_curves_drawn|benchmark_curves_smallest_shots) = .*", "", text)
