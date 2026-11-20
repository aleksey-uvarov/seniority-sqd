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
                           (("--adaptive_sampling_scorer", "en_bandit_loo"), "it is refused with --rounds_policy"),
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
