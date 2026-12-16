"""sqdlab.registry: knob normalization and checking, driver argv, experiment-name tokens."""
import re
from typing import Any

import pytest

from sqdlab.layout import DRIVER, REPO_ROOT
from sqdlab.registry import (KNOBS, METHODS, SchemaError, applicable_knobs, contiguous_senset, driver_args,
                             format_senset, normalize_config, ucj_driver_args)

# A post-2026-09-22 en-csf bandit pp config, verbatim keys as the driver writes them.
PP_CFG: dict[str, Any] = {
    "lowest_mo_ucsf": 0, "highest_mo_ucsf": 9, "max_seniority": 10, "shots": 10000,
    "mp2_ampld_thrsh": 0.0, "no_pairs": False, "avo": False, "pair_amplitude_source": "en-csf",
    "seed": 2267170198, "eigensolver_tol": None, "sample_only": False, "seniorities": [6, 8, 10],
    "theta_ref_seniority": None, "adaptive_sampling": True, "supplement_en_by_mp2": False,
    "adaptive_sampling_scorer": "en_bandit_loo_goodturing", "exploration": 0.0, "adaptation": 1.0,
    "adaptive_n_rounds": 3, "en_bandit_window": 3, "en_bandit_beta": 0.0,
    "en_bandit_skip_unfunded": True, "lowest_mo_csf": 0, "highest_mo_csf": 9,
    "orbene_source": "diag_h1", "explicit_access_to_qsense_amplitudes": None, "read_only": True,
    "split_spins": False, "enrich_samples": True, "sen_greater_than": None, "rotate_orbitals": False,
    "rotation_gradient_method": None, "rotation_max_macro": None,
}


def test_normalize_pp_record() -> None:
    row = normalize_config(PP_CFG, kind="pp")
    assert row["method"] == "en_bandit_loo_goodturing"
    assert row["senset"] == "6-8-10"
    assert row["window"] == 3 and row["beta"] == 0.0 and row["skip_unfunded"] is True
    assert row["amp_access"] is None          # only the en scorer reads it
    assert row["theta_ref"] == "max"          # en-csf, no explicit sector -> main.py's max seniority
    assert row["supplement_mp2"] is False
    assert row["pp_rot"] == "none" and row["enrich"] is True
    assert row["csf_space"] == "0-9" and row["prior"] == "uniform"


def test_sample_only_record_leaves_processing_knobs_empty() -> None:
    cfg = {k: v for k, v in PP_CFG.items() if k not in ("read_only", "split_spins", "enrich_samples", "rotate_orbitals")}
    row = normalize_config({**cfg, "sample_only": True}, kind="sample")
    assert all(row[k.name] is None for k in KNOBS.values() if k.stage == "processing")


def test_older_records_get_the_behaviour_they_ran_with() -> None:
    old = {"max_seniority": 6, "shots": 1000, "adaptive_sampling": True, "adaptive_sampling_scorer": "en",
           "adaptive_n_rounds": 3, "lowest_mo_csf": 0, "highest_mo_csf": 9, "lowest_mo_ucsf": 0,
           "highest_mo_ucsf": 9, "rotate_orbitals": True, "rotation_gradient_method": "analytical",
           "enrich_samples": True, "split_spins": False}
    row = normalize_config(old, kind="pp")
    assert row["angles"] == "mp2"             # pair_amplitude_source predates 2026-08-31
    assert row["orbene"] == "auto"
    assert row["amp_access"] is True          # main.py's default before the ablation flag existed
    assert row["senset"] == "0-2-4-6"         # main.py: range(0, max_seniority + 1, 2)
    assert row["pp_rot"] == "analytical_max1"  # rotation_max_macro predates 2026-08-26 -> 1 cycle
    assert row["window"] is None and row["theta_ref"] is None
    pre_flag = {k: v for k, v in PP_CFG.items() if k != "supplement_en_by_mp2"}
    assert normalize_config(pre_flag, kind="pp")["supplement_mp2"] is True   # MP2 fallback was always on


def test_driver_booleans_are_parsed_not_truth_tested() -> None:
    assert normalize_config({**PP_CFG, "adaptive_sampling": "false"}, kind="pp")["method"] == "uniform"


def test_uniform_record_has_no_adaptive_knobs() -> None:
    row = normalize_config({**PP_CFG, "adaptive_sampling": False, "adaptive_sampling_scorer": None}, kind="pp")
    assert row["method"] == "uniform"
    assert row["rounds"] is None and row["window"] is None and row["exploration"] is None


def test_theta_ref_variants() -> None:
    assert normalize_config({**PP_CFG, "theta_ref_hf": True}, kind="pp")["theta_ref"] == "hf"
    assert normalize_config({**PP_CFG, "theta_ref_seniority": 0}, kind="pp")["theta_ref"] == "0"
    assert normalize_config({**PP_CFG, "pair_amplitude_source": "mp2"}, kind="pp")["theta_ref"] is None


def test_senset_labels_are_order_free() -> None:
    assert format_senset([10, 6, 8]) == "6-8-10"
    assert contiguous_senset(10) == "0-2-4-6-8-10"
    assert KNOBS["senset"].check(["10-8-6"]) == ["6-8-10"]


def test_adaptive_record_without_scorer_is_rejected() -> None:
    with pytest.raises(SchemaError):
        normalize_config({**PP_CFG, "adaptive_sampling_scorer": None}, kind="pp")


@pytest.mark.parametrize("knob, values, message", [
    ("orbene", ["diag_hl"], "not among"),
    ("angles", ["mp3"], "not among"),
    ("pp_rot", ["analytic_max20"], "not 'none'"),
    ("theta_ref", ["3"], "even seniority"),
    ("senset", ["6-8-10", "8-10"], "exactly one value"),
    ("shots", [], "empty value list"),
    ("prior", ["uniform"], "read-only"),
    ("shots", [10.7], "not an integer"),
    ("shots", ["abc"], "not an integer"),
    ("mp2_thrsh", [True], "not a number"),
])
def test_knob_check_rejects_bad_values(knob: str, values: list, message: str) -> None:
    with pytest.raises(SchemaError, match=message):
        KNOBS[knob].check(values)


def _launcher_knobs(**extra: list) -> dict[str, list]:
    knobs = {"csf_space": ["0-9"], "ucsf_space": ["0-9"], "senset": ["6-8-10"],
             "shots": [10000, 100000], "angles": ["en-csf"], "orbene": ["diag_h1"],
             "rounds": [3, 9], "window": [1, 3], "skip_unfunded": [False, True], "beta": [0.0],
             "enrich": [True], "split_spins": [False], "pp_rot": ["none", "analytical_max20"]}
    knobs.update(extra)
    return knobs


def _flag(argv: list[str], name: str) -> str:
    return argv[argv.index(name) + 1]


def test_single_determinant_angle_reference_is_forwarded_as_a_distinct_cache_knob():
    knobs = {"csf_space": ["0-9"], "ucsf_space": ["0-9"], "senset": ["0-2-4-6-8-10"],
             "shots": [1000], "angles": ["en-csf"], "orbene": ["diag_h1"],
             "theta_ref_determinant": ["aaaaabbbbb"]}
    argv = driver_args(knobs, "uniform", call="sample_only")
    assert _flag(argv, "--theta-ref-determinant") == "aaaaabbbbb"
    assert KNOBS["theta_ref_determinant"].ucsf_key


def test_sample_only_argv_matches_the_goodturing_launcher() -> None:
    argv = driver_args(_launcher_knobs(), "en_bandit_loo_goodturing", call="sample_only")
    assert _flag(argv, "--adaptive-sampling-scorer") == "en_bandit_loo_goodturing"
    assert _flag(argv, "--seniorities-sets") == "[[6, 8, 10]]"
    assert _flag(argv, "--en-bandit-window") == "1,3"
    assert _flag(argv, "--en-bandit-skip-unfunded") == "false,true"
    assert _flag(argv, "--exploration") == "0.0" and _flag(argv, "--adaptation") == "1.0"
    assert _flag(argv, "--csf-active-spaces") == "[[0, 9]]"
    assert _flag(argv, "--rotate-orbitals") == "false"      # one processing value, rotation left to pp
    assert "--export-round-history" in argv
    assert "--explicit-access-to-qsense-amplitudes" not in argv   # en-only knob
    assert "--theta-ref-seniority" not in argv and "--theta-ref-hf" not in argv  # "max" -> omit
    assert "--eigensolver-tol" not in argv                        # Default.OMIT


def test_processing_argv_matches_the_pp_launcher() -> None:
    argv = driver_args(_launcher_knobs(), "en_bandit_loo_goodturing", call="processing")
    for absent in ("--adaptive-sampling", "--adaptive-sampling-scorer", "--en-bandit-window",
                   "--adaptive-n-rounds", "--exploration", "--export-round-history"):
        assert absent not in argv, absent
    assert _flag(argv, "--rotate-orbitals") == "false,true"
    assert _flag(argv, "--rotation-gradient-method") == "analytical"
    assert _flag(argv, "--shots") == "10000,100000" and _flag(argv, "--pair-amplitude-source") == "en-csf"


def test_sampling_calls_cannot_sweep_knobs_missing_from_round_file_names() -> None:
    with pytest.raises(SchemaError, match="round-file names"):
        driver_args(_launcher_knobs(supplement_mp2=[False, True]), "en", call="sample_only")
    with pytest.raises(SchemaError, match="round-file names"):     # full mode really runs both rotations
        driver_args(_launcher_knobs(), "en_bandit_loo", call="full")
    driver_args(_launcher_knobs(pp_rot=["none"]), "en_bandit_loo", call="full")
    # main.py writes _tol only inside the adaptive infix, so uniform cannot sweep it in one call
    with pytest.raises(SchemaError, match="round-file names"):
        driver_args(applicable_knobs(_launcher_knobs(tol=[1e-8, 1e-10]), "uniform"), "uniform", call="sample_only")
    driver_args(_launcher_knobs(tol=[1e-8, 1e-10]), "en_bandit_loo", call="sample_only")


def test_uniform_gets_only_its_knobs() -> None:
    knobs = applicable_knobs(_launcher_knobs(senset=["0-2-4-6-8-10"]), "uniform")
    assert "rounds" not in knobs and "window" not in knobs and "shots" in knobs
    argv = driver_args(knobs, "uniform", call="sample_only")
    assert _flag(argv, "--max-seniority") == "10" and "--seniorities-sets" not in argv
    assert _flag(argv, "--adaptive-sampling") == "false" and "--export-round-history" not in argv


def test_applicable_knobs_follow_dependencies() -> None:
    knobs = {"angles": ["mp2"], "theta_ref": ["0"], "amp_access": [True, False]}
    assert applicable_knobs(knobs, "en") == {"angles": ["mp2"], "amp_access": [True, False]}
    assert "theta_ref" in applicable_knobs({**knobs, "angles": ["en-csf"]}, "uniform")


def test_driver_args_reject_inapplicable_missing_and_unknown_knobs() -> None:
    with pytest.raises(SchemaError, match="does not apply"):
        driver_args(_launcher_knobs(window=[1]), "uniform", call="sample_only")
    knobs = _launcher_knobs()
    del knobs["shots"]
    with pytest.raises(SchemaError, match="must set knob 'shots'"):
        driver_args(knobs, "en_bandit_loo", call="sample_only")
    with pytest.raises(SchemaError, match="unknown knob"):
        driver_args({**knobs, "windw": [1]}, "en_bandit_loo", call="sample_only")


def test_pp_rot_product_rule() -> None:
    assert KNOBS["pp_rot"].argv(["none", "analytical_max20"]) == [
        "--rotate-orbitals", "false,true", "--rotation-gradient-method", "analytical", "--rotation-max-macro", "20"]
    with pytest.raises(SchemaError, match="full gradient x max_macro product"):
        KNOBS["pp_rot"].argv(["analytical_max20", "fd_max1"])


def test_registry_flags_and_methods_exist_in_the_driver_and_main() -> None:
    """Lockstep with experiments/parameter_sweep_naive_grid_search.py and main.py."""
    driver = DRIVER.read_text()
    flags = set(re.findall(r"add_argument\(\s*['\"](--[\w-]+)", driver))
    wanted = {k.flag for k in KNOBS.values() if k.flag} | {
        "--adaptive-sampling", "--adaptive-sampling-scorer", "--export-round-history", "--max-seniority",
        "--seniorities-sets", "--csf-active-spaces", "--lowest-mo-ucsf", "--highest-mo-ucsf", "--theta-ref-hf",
        "--theta-ref-seniority", "--rotate-orbitals", "--rotation-gradient-method", "--rotation-max-macro"}
    assert wanted <= flags, sorted(wanted - flags)
    missing_keys = [k.config_key for k in KNOBS.values() if k.config_key and f"'{k.config_key}'" not in driver
                    and f'"{k.config_key}"' not in driver]
    assert not missing_keys, missing_keys
    main = (REPO_ROOT / "main.py").read_text()
    for key, method in METHODS.items():
        if method.adaptive:      # dispatched alone or with another scorer of the same branch (residual_norm, residual_norm_not_squared)
            assert re.search(rf'args\.adaptive_sampling_scorer (?:== "{key}"|in \([^)]*"{key}"[^)]*\))', main), key


def test_name_tokens() -> None:
    assert KNOBS["csf_space"].name_token("0-9") == "csf0-9"
    assert KNOBS["angles"].name_token("en-csf") == "angles-en-csf"
    assert KNOBS["theta_ref"].name_token("0") == "thetaref0" and KNOBS["theta_ref"].name_token("hf") == "thetaref-hf"
    assert KNOBS["enrich"].name_token(True) == "enrich" and KNOBS["split_spins"].name_token(False) == "nosplitspins"
    assert KNOBS["amp_access"].name_token(False) == "noqsenseamp"          # main.py's round-file token
    assert KNOBS["orbene_file"].name_token("hamiltonians/x/fe_mo_energy.npy") == "orbenefile-fe_mo_energy"
    assert KNOBS["pp_rot"].name_token("analytical_max20") == "pprot-analytical_max20"


def test_orbene_file_is_read_repo_relative_and_passed_through() -> None:
    row = normalize_config({**PP_CFG, "orbene_input": "/workspace/hamiltonians/Fe2S2/a.npy"}, kind="pp")
    assert row["orbene_file"] == "hamiltonians/Fe2S2/a.npy"
    assert normalize_config(PP_CFG, kind="pp")["orbene_file"] is None
    argv = driver_args({**_launcher_knobs(), "orbene_file": ["hamiltonians/Fe2S2/a.npy"], "pp_rot": ["none"]}, "en_bandit_loo", call="full")
    assert _flag(argv, "--orbene-input") == "hamiltonians/Fe2S2/a.npy"


def test_ucj_driver_args() -> None:
    argv = ucj_driver_args({"reps": [1, 2], "shots": [1000], "split_spins": [False],
                            "pp_rot": ["none", "analytical_max20"]})
    assert _flag(argv, "--reps") == "1,2" and _flag(argv, "--split-spins") == "false"
    assert _flag(argv, "--rotate-orbitals") == "false,true" and _flag(argv, "--rotation-max-macro") == "20"
    assert "--eigensolver-tol" not in argv
    knobs = {"reps": [1], "shots": [1000], "split_spins": [False], "tol": [1e-8]}
    assert float(_flag(ucj_driver_args(knobs), "--eigensolver-tol")) == 1e-8
    with pytest.raises(SchemaError, match="exactly one value"):
        ucj_driver_args({**knobs, "tol": [1e-8, 1e-9]})
    with pytest.raises(SchemaError, match="must set 'reps'"):
        ucj_driver_args({"shots": [1000], "split_spins": [False]})
    with pytest.raises(SchemaError, match="unknown UCJ knob"):
        ucj_driver_args({"reps": [1], "shots": [1], "split_spins": [False], "window": [1]})


def test_ucj_pooled_strings_knob_is_off_unless_declared_true() -> None:
    from sqdlab.registry import UCJ_KNOBS
    knobs = {"reps": [3], "shots": [100, 1000], "split_spins": [True], "pp_rot": ["none"]}
    plain = ucj_driver_args(knobs)
    assert "--pool-alpha-and-beta-strings" not in plain             # a study without the knob: the call it always made
    pooled = ucj_driver_args({**knobs, "pool_alpha_and_beta_strings": [True]})
    assert _flag(pooled, "--pool-alpha-and-beta-strings") == "true"
    i = pooled.index("--pool-alpha-and-beta-strings")
    assert pooled[:i] + pooled[i + 2:] == plain                     # the flag is the only difference
    with pytest.raises(SchemaError):
        ucj_driver_args({**knobs, "pool_alpha_and_beta_strings": [False]})      # off is the absence of the knob
    assert UCJ_KNOBS["pool_alpha_and_beta_strings"].name_token(True) == "poolalphaandbetastrings"


def test_distinct_sidecars_cannot_alias_sweep_output_directory():
    from sqdlab.config import _groups, ConfigError
    with pytest.raises(ConfigError, match='duplicate directory'):
        _groups(('system',), {'orbene_file': ('dirA/mo_energy.npy','dirB/mo_energy.npy')}, ['orbene_file'], KNOBS)
