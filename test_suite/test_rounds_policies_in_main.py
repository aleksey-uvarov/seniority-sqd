"""main.py under the rounds and shots-per-round policies (--rounds_policy, --shots_per_round_policy; adaptive_round_policies):
the validation, a sampling call and its --read_only post-processing call with the orbital rotation on H4, and the length of
the longest file name the first runs write (plan docs/unsolved/plan_2026-11-19_rounds_and_shots_per_round_decided_during_the_run.md
section 3.3)."""
import glob
import os
import shutil
import subprocess
import sys

import pytest

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

BENCH_H4 = os.path.join(_ROOT, "benchmark_parallelizations", "bench_h4.fcidump")
FE2S2_STEM = "fe2s2_10e10o_casscf_FCIDUMP_20260805"
POLICIES = ("--rounds_policy", "until_energy_lowering_below_threshold", "--rounds_policy_energy_lowering_threshold", "1e-05",
            "--shots_per_round_policy", "fixed_shots_to_lowest_scored_state", "--shots_per_round_policy_fixed_shots", "10",
            "--shots_per_round_policy_score_floor", "0.001")


def _args(*extra):
    from main import make_parser
    return make_parser().parse_args(["x", "0", "9", "0", "9", "--adaptive_sampling", "--adaptive_sampling_scorer", "en", *extra])


def test_the_default_policies_fill_shots_and_rounds():
    from main import validate_arguments
    args = _args()
    validate_arguments(args)
    assert (args.shots, args.adaptive_n_rounds) == (10000, 4)
    args = _args("--shots", "500", "--adaptive_n_rounds", "3")
    validate_arguments(args)
    assert (args.shots, args.adaptive_n_rounds) == (500, 3)


def test_the_threshold_policies_take_neither_shots_nor_rounds():
    from main import validate_arguments
    args = _args(*POLICIES)
    validate_arguments(args)
    assert (args.shots, args.adaptive_n_rounds) == (None, None)
    for extra, message in ((("--shots", "1000"), "give neither --shots nor --adaptive_n_rounds"),
                           (("--adaptive_n_rounds", "3"), "give neither --shots nor --adaptive_n_rounds"),
                           (("--adaptation", "0.5"), "needs adaptation 1"),
                           (("--adaptive_sampling_scorer", "en_bandit_loo"), "it is refused with rounds_policy"),
                           (("--adaptive_sampling_scorer", "uniform_sectors"), "uniform_sectors solves no round")):
        with pytest.raises(ValueError, match=message):
            validate_arguments(_args(*POLICIES, *extra))
    with pytest.raises(ValueError, match="do not go together"):
        validate_arguments(_args(*POLICIES[:4]))
    with pytest.raises(ValueError, match="needed by, and only by, rounds_policy"):
        validate_arguments(_args(*POLICIES[2:4]))


def _h4_command(fcidump, out, cache, *extra):
    # the final configuration of the first runs (plan section 5) on H4: sector admission from the closed-shell sector
    return [sys.executable, "main.py", fcidump, "0", "3", "0", "3", "--mp2_ampld_thrsh", "0.0", "--max_seniority", "4",
            "--nparal", "1", "--orbene_source", "diag_h1", "--pair_amplitude_source", "en-csf", "--theta_ref_seniority", "0",
            "--eigensolver_tol", "1e-08", "--cache_dir", str(cache), "--seed", "3", "--export_allocation",
            "--export_round_history", "--export_subspace_ground_states", "--adaptive_sampling", "--per_state_seeding",
            "--enforce_spin_symmetry", "--en_csf_angle_cap_magnitude", "fifth_pi", "--ucsf_pair_excitation_order",
            "fermi_level_distance", "--exploration", "0.0", "--adaptation", "1.0", "--no_explicit_access_to_qsense_amplitudes",
            "--enrich_between_rounds", "--initial_sectors", "0", "--sector_admission_scorer", "support_residual_norm",
            "--sector_admission_threshold", "1e-06", "--en_csf_angle_reference", "previous_round_psi0", *POLICIES,
            "--output_dir", str(out), *extra]


@pytest.mark.skipif(not os.path.exists(BENCH_H4), reason="H4 benchmark FCIDUMP not present")
def test_a_sampling_call_and_its_post_processing_with_the_rotation_under_the_threshold_policies(tmp_path):
    """H4 under the [2Fe-2S] file stem, with the allocation scorer of the longest names of the first runs (the not-squared
    residual norm with a floor, arm D5): the run ends by itself, writes its reason, and every file name it writes, with the
    [2Fe-2S] window and seed sector in place of H4's, stays within the 255-character limit. The --read_only call on its sample
    runs the spin completion, the final solve and the rotation, with the same tags in its file names."""
    from experiments.parameter_sweep_naive_grid_search import parse_energy_from_stdout
    fcidump = str(tmp_path / FE2S2_STEM)
    shutil.copy(BENCH_H4, fcidump)
    out, sample = tmp_path / "out", tmp_path / "out" / "sampled_sds.txt"
    sampling = subprocess.run(_h4_command(fcidump, out, tmp_path / "cache", "--adaptive_sampling_scorer",
                                          "residual_norm_not_squared", "--sample_only", "--sample_output", str(sample)),
                              cwd=_ROOT, capture_output=True, text=True, timeout=600)
    assert sampling.returncode == 0, sampling.stderr[-3000:]
    [rounds_line] = [line for line in sampling.stderr.splitlines() if line.startswith("[ROUNDS]")]
    assert "stop=" in rounds_line and "stop=None" not in rounds_line
    [summary] = glob.glob(str(out / "round_summary_*.csv"))
    header, *rows = open(summary).read().splitlines()
    assert header.endswith("summed_dres_newly_admitted,summed_dres_left_outside,shots_round,stop_reason")
    assert rows[-1].split(",")[-1] == rounds_line.split("stop=")[1] and all(r.split(",")[-1] == "" for r in rows[:-1])
    names = [os.path.basename(p) for p in glob.glob(str(out / "*"))]
    assert any(n.startswith("scorer_diagnostics_") for n in names)
    assert all("_shotsbmin10f0.001_" in n and "_roundsdE1e-05_" in n and "_scorerrootresnorm_" in n
               for n in names if n.startswith(("round_", "shot_allocation_", "scorer_diagnostics_", "ucsf_states_")))
    for name in names:
        fe2s2_name = name.replace("_csf0-3_ucsf0-3_sen4_", "_csf0-9_ucsf0-9_sen10_").replace("_sectors0_", "_sectors10_")
        assert len(fe2s2_name) <= 255, (len(fe2s2_name), fe2s2_name)
    (tmp_path / "rotation").mkdir()          # made by the sweep driver; main.py writes into it
    processing = subprocess.run(
        [a for a in _h4_command(fcidump, out, tmp_path / "cache", "--adaptive_sampling_scorer", "residual_norm_not_squared")]
        + ["--enrich_samples", "--rotate_orbitals", "--rotation_gradient_method", "analytical", "--rotation_max_macro", "2",
           "--rotation_output_dir", str(tmp_path / "rotation"), "--read_only", "--read_from", str(sample)],
        cwd=_ROOT, capture_output=True, text=True, timeout=600)
    assert processing.returncode == 0, processing.stderr[-3000:]
    assert parse_energy_from_stdout(processing.stdout) < 0
    rotated = [os.path.basename(p) for p in glob.glob(str(tmp_path / "rotation" / "*"))]
    assert rotated and all("shotsbmin10f0.001" in n for n in rotated)


def test_a_stop_file_ends_the_rounds_at_the_round_it_names_and_the_rule_still_ends_them_first(tmp_path):
    from adaptive_round_policies import ENERGY_LOWERING_BELOW_THRESHOLD, STOP_FILE, stop_reason_or_a_stop_file
    stop_file = tmp_path / "stop"
    rule = stop_reason_or_a_stop_file(lambda rows: ENERGY_LOWERING_BELOW_THRESHOLD if rows[-1]["E0"] == 0 else None,
                                      str(stop_file))
    two_rounds = [{"E0": -1.0}, {"E0": -2.0}]
    assert rule(two_rounds) is None                                  # no file
    stop_file.write_text("3\n")
    assert rule(two_rounds) is None                                  # round 3 not reached
    stop_file.write_text("2\n")
    assert rule(two_rounds) == STOP_FILE
    stop_file.write_text("")
    assert rule(two_rounds[:1]) == STOP_FILE                         # no number: after the round in progress
    assert rule([{"E0": -1.0}, {"E0": 0}]) == ENERGY_LOWERING_BELOW_THRESHOLD
    with pytest.raises(ValueError, match="needs --rounds_policy until_energy_lowering_below_threshold"):
        from main import validate_arguments
        validate_arguments(_args("--file_that_stops_the_rounds", str(stop_file)))


@pytest.mark.skipif(not os.path.exists(BENCH_H4), reason="H4 benchmark FCIDUMP not present")
def test_a_run_stopped_by_its_stop_file_writes_every_output_equal_to_the_same_rounds_of_the_run_without_it(tmp_path):
    """H4: the stop file names round 1, so the run ends after it with stop_reason stop_file and writes its round files and its
    sample; round 1's psi_0, energy and bag equal those of the same run without a stop file, which goes on to round 2 or more."""
    import numpy as np
    runs = {}
    for name, extra in (("full", ()), ("stopped", ("--file_that_stops_the_rounds", str(tmp_path / "stop")))):
        (tmp_path / "stop").write_text("1\n")
        out = tmp_path / name
        run = subprocess.run(_h4_command(str(BENCH_H4), out, tmp_path / f"cache_{name}", "--adaptive_sampling_scorer", "en",
                                         "--sample_only", "--sample_output", str(out / "sampled_sds.txt"), *extra),
                             cwd=_ROOT, capture_output=True, text=True, timeout=600)
        assert run.returncode == 0, run.stderr[-3000:]
        [psi0_file] = glob.glob(str(out / "round_psi0_*.npz"))
        runs[name] = (np.load(psi0_file), open(glob.glob(str(out / "round_summary_*.csv"))[0]).read().splitlines(),
                      os.path.exists(out / "sampled_sds.txt"))
    (full, full_rows, _), (stopped, stopped_rows, stopped_sample) = runs["full"], runs["stopped"]
    assert len(full_rows) >= 3 and len(stopped_rows) == 2 and stopped_rows[-1].split(",")[-1] == "stop_file"
    assert stopped_sample and list(stopped["round"]) == [1]
    assert stopped["energy"].tobytes() == full["energy"][:1].tobytes()
    assert stopped["coefficients_round1"].tobytes() == full["coefficients_round1"].tobytes()
    n = int(stopped["bag_size"][0])
    for strings in ("alpha_strings", "beta_strings"):
        assert stopped[strings].tobytes() == full[strings][:n].tobytes()


def _fe2s2_admission_arguments(*extra):
    """Arguments of a [2Fe-2S] grid cell's sampling call (or --read_only call); ``extra`` replaces or adds options."""
    from main import make_parser
    command = _h4_command(f"/stored/{FE2S2_STEM}", "out", "cache")[2:]
    command += [] if "--read_only" in extra else ["--sample_only", "--sample_output", "sample.txt"]
    command[1:5] = ["0", "9", "0", "9"]
    command[command.index("--max_seniority") + 1] = "10"
    command[command.index("--initial_sectors") + 1] = "10"
    flags = [option for option in extra if option == "--read_only"]
    pairs = [option for option in extra if option != "--read_only"]
    command += flags
    for option, value in zip(pairs[::2], pairs[1::2]):
        if option in command:
            command[command.index(option) + 1] = value
        else:
            command += [option, value]
    return make_parser().parse_args(command)


def test_a_run_whose_export_file_names_pass_255_bytes_is_refused_before_anything_is_built():
    """Names past 255 bytes are refused up front; the stored 255-byte grid names pass, with res_norm."""
    from main import export_file_names_over_the_limit, export_file_stem, validate_arguments
    too_long = _fe2s2_admission_arguments("--adaptive_sampling_scorer", "residual_norm_not_squared",
                                          "--shots_per_round_policy_fixed_shots", "10000",
                                          "--sector_admission_scorer", "support_residual_norm_not_squared",
                                          "--sector_admission_threshold", "0.001", "--shots_per_round_policy_score_floor", "1e-06")
    with pytest.raises(ValueError, match="longer than 255 bytes.*scorer_diagnostics_"):
        validate_arguments(too_long)
    stored = _fe2s2_admission_arguments("--adaptive_sampling_scorer", "residual_norm", "--shots_per_round_policy_fixed_shots", "10",
                                        "--shots_per_round_policy_score_floor", "1e-06")
    validate_arguments(stored)
    assert export_file_names_over_the_limit(stored) == []
    stem = export_file_stem(stored)
    assert "_scorerres_norm_" in stem and "_shotsbmin10f1e-06_" in stem and stem.startswith(f"_{FE2S2_STEM}_csf0-9_ucsf0-9_sen10_")
    stored_name = ("scorer_diagnostics_fe2s2_10e10o_casscf_FCIDUMP_20260805_csf0-9_ucsf0-9_sen10_shotsbmin10f1e-06_uniform_adaptive"
                   "_scorerresidual_norm_expl0.0_adapt1.0_roundsdE1e-05_tol1e-08_enrichrounds_spinS0_sectors10_admitDres1e-06"
                   "_anglerefpsi0_donorsadm_noqsenseamp.csv")       # a stored grid run, 255 bytes
    assert len(stored_name) == 255
    assert f"scorer_diagnostics{stem}.csv" == stored_name.replace("_scorerresidual_norm_", "_scorerres_norm_")
    # a --read_only run writes none of these files: not checked
    assert export_file_names_over_the_limit(_fe2s2_admission_arguments(
        "--adaptive_sampling_scorer", "residual_norm_not_squared", "--shots_per_round_policy_fixed_shots", "10000",
        "--sector_admission_scorer", "support_residual_norm_not_squared", "--sector_admission_threshold", "0.001",
        "--shots_per_round_policy_score_floor", "1e-06", "--read_only", "--read_from", "sample.txt")) == []


def test_the_sweep_driver_refuses_what_main_refuses_under_the_threshold_policies():
    """The driver refuses the scorers main.py refuses under the threshold policy."""
    import experiments.parameter_sweep_naive_grid_search as driver
    config = dict(adaptive_sampling=True, adaptive_sampling_scorer="en_bandit_loo", rounds_policy="until_energy_lowering_below_threshold",
                  rounds_policy_energy_lowering_threshold=1e-3, shots_per_round_policy="fixed_shots_to_highest_scored_state",
                  shots_per_round_policy_fixed_shots=1000)
    assert any("reads the number of rounds" in e for e in driver.round_policy_errors_of_config(config))
    config["adaptive_sampling_scorer"] = "uniform_sectors"
    assert any("uniform_sectors solves no round" in e for e in driver.round_policy_errors_of_config(config))
    assert driver.round_policy_errors_of_config(dict(config, sector_admission_scorer="support_residual_norm")) == []


def _driver_ranges(monkeypatch, *argv):
    import experiments.parameter_sweep_naive_grid_search as driver
    monkeypatch.setattr(sys, "argv", ["parameter_sweep_naive_grid_search.py", "--molecule", BENCH_H4, "--lowest-mo-csf", "0",
                                      "--highest-mo-csf", "3", "--lowest-mo-ucsf", "0", "--highest-mo-ucsf", "3", "--max-seniority",
                                      "2", *argv])
    return driver.build_param_ranges_from_args(driver.parse_args(), 4)


def test_the_sweep_driver_refuses_a_threshold_sweep_that_also_runs_without_adaptive_sampling(monkeypatch):
    """A threshold sweep with runs without adaptive sampling would pass main.py --shots None."""
    threshold = ("--adaptive-sampling-scorer", "en", "--rounds-policy", "until_energy_lowering_below_threshold",
                 "--rounds-policy-energy-lowering-threshold", "1e-5", "--shots-per-round-policy",
                 "fixed_shots_to_highest_scored_state", "--shots-per-round-policy-fixed-shots", "100")
    with pytest.raises(ValueError, match="needs --adaptive-sampling true only"):
        _driver_ranges(monkeypatch, "--adaptive-sampling", "true,false", *threshold)
    ranges = _driver_ranges(monkeypatch, "--adaptive-sampling", "true", *threshold)
    assert ranges["shots"] == [None] and ranges["adaptive_n_rounds"] == [None]


def test_a_sample_only_grid_is_the_full_grid_without_its_post_processing_keys(monkeypatch):
    """--sample-only drops the post-processing keys, adds sample_only, and keeps every other key in order."""
    common = ("--adaptive-sampling", "true,false", "--adaptive-sampling-scorer", "en,en_bandit_loo", "--pair-amplitude-source",
              "en-csf,mp2", "--seed", "1,2")
    full = _driver_ranges(monkeypatch, *common, "--rotate-orbitals", "true", "--split-spins", "false,true")
    sample_only = _driver_ranges(monkeypatch, *common, "--sample-only")
    post_processing = {"enrich_samples", "split_spins", "rotate_orbitals", "rotation_gradient_method", "rotation_max_macro"}
    assert [k for k in full if k not in post_processing] == [k for k in sample_only if k != "sample_only"]
    assert sample_only["sample_only"] == [True] and not post_processing & set(sample_only)
    assert list(sample_only).index("sample_only") == list(sample_only).index("eigensolver_tol") + 1
