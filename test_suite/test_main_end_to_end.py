"""main.py end to end on small FCIDUMPs (H4, H6, N2 (10e,10o)), one run per production path: sector
admission, spin targeting, psi_0-referenced angles, the seed determinant, fixed sectors, the threshold
rounds with the orbital rotation, and a run stopped and resumed. Each checks the stdout/file contract
the sweep driver parses and, where stated, that two routes give the same bytes.
"""
import glob
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

import psi0_referenced_angles


# --- Threshold rounds, orbital rotation, stop file


_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


BENCH_H4 = os.path.join(_ROOT, "benchmark_parallelizations", "bench_h4.fcidump")


FE2S2_STEM = "fe2s2_10e10o_casscf_FCIDUMP_20260805"


POLICIES = ("--rounds_policy", "until_energy_lowering_below_threshold", "--rounds_policy_energy_lowering_threshold", "1e-05",
            "--shots_per_round_policy", "fixed_shots_to_lowest_scored_state", "--shots_per_round_policy_fixed_shots", "10",
            "--shots_per_round_policy_score_floor", "0.001")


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


# --- Sector admission


ADMISSION = ("--initial_sectors", "0", "--sector_admission_scorer", "support_residual_norm", "--sector_admission_threshold", "1e-6",
             "--pair_amplitude_source", "en-csf", "--en_csf_angle_reference", "previous_round_psi0",
             "--ucsf_pair_excitation_order", "fermi_level_distance",
             "--enforce_spin_symmetry", "--enrich_samples", "--enrich_between_rounds")


def test_main_runs_sector_admission_end_to_end(tmp_path):
    import pandas as pd
    if not os.path.exists(BENCH_H4):
        pytest.skip("H4 benchmark FCIDUMP not present")
    def run(out, *extra):
        return subprocess.run(
            [sys.executable, "main.py", BENCH_H4, "0", "3", "0", "3", "--max_seniority", "4", "--shots", "600", "--seed", "3",
             "--per_state_seeding", "--theta_ref_seniority", "0", "--orbene_source", "diag_h1", "--nparal", "1",
             "--adaptive_sampling", "--adaptive_sampling_scorer", "en", "--no_explicit_access_to_qsense_amplitudes",
             "--adaptive_n_rounds", "3", "--export_round_history", *ADMISSION,
             "--cache_dir", str(tmp_path / "cache"), "--output_dir", str(out), *extra],
            cwd=_ROOT, capture_output=True, text=True, timeout=300)

    result = run(tmp_path / "plain")
    assert result.returncode == 0, result.stderr[-3000:]
    [history_file] = glob.glob(str(tmp_path / "plain" / "round_history_*.csv"))
    # the seed sectors, the admission score and threshold, the angle reference with the donors that go with it
    assert "_spinS0_sectors0_admitDres1e-06_anglerefpsi0_donorsadm_noqsenseamp.csv" in history_file and "_step" not in history_file
    history = pd.read_csv(history_file)
    summary = pd.read_csv(history_file.replace("round_history_", "round_summary_"))
    states = pd.read_csv(history_file.replace("round_history_", "ucsf_states_"))
    assert {"active", "admission_score", "admission_two_state_energy_lowering", "admission_support_residual_norm",
            "admission_capture_fraction"} <= set(history) and {"n_admitted", "n_candidates", "n_newly_admitted"} <= set(summary)
    # one row per sector that was ever active or scored: round 1 has the seed sector alone, a state exists from its admission on
    assert len(states) == history.uid.nunique() and (history[history["round"] == 1].uid.nunique() == 1)
    assert (states.first_active_round == 1).sum() == (history[history["round"] == 1].active == 1).sum() == 1
    assert (states.shots_total.sum() == 600) and (history[history.active == 0].shots_round_total == 0).all()
    assert summary.n_newly_admitted.iloc[1] > 0 and summary.n_admitted.iloc[-1] == states.first_active_round.notna().sum()
    scored = history[history.admission_score.notna()]
    assert (scored.admission_score == scored.admission_support_residual_norm).all() and scored.admission_capture_fraction.isna().all()
    assert not glob.glob(str(tmp_path / "cache" / "*" / "ucsf_diagonal_energies.npy"))        # no state of a candidate is read
    assert (summary.active_sectors.isna()).all()          # the column of the growth schedule's open sectors stays, empty

    # a command written for the pool of states (until 2026-11-17) carried its growth schedule: main.py no longer takes it
    as_before = run(tmp_path / "growth", "--gradual_sector_growth", "--sector_step", "4")
    assert as_before.returncode != 0 and "unrecognized arguments: --gradual_sector_growth --sector_step 4" in as_before.stderr


# --- Spin-targeted solves


@pytest.mark.parametrize("adaptive", [True, False])
def test_main_runs_spin_targeted_solves_end_to_end(tmp_path, adaptive):
    import glob
    import re
    import subprocess

    import pandas as pd

    bench_h4 = os.path.join(_ROOT, "benchmark_parallelizations", "bench_h4.fcidump")
    if not os.path.exists(bench_h4):
        pytest.skip("H4 benchmark FCIDUMP not present")
    rounds = ["--adaptive_sampling", "--adaptive_sampling_scorer", "en", "--adaptive_n_rounds", "3", "--export_round_history",
              "--enrich_between_rounds"] if adaptive else []
    result = subprocess.run(
        [sys.executable, "main.py", bench_h4, "0", "3", "0", "3", "--max_seniority", "4", "--shots", "600", "--seed", "3",
         "--per_state_seeding", "--pair_amplitude_source", "mp2", "--orbene_source", "diag_h1", "--nparal", "1", *rounds,
         "--enrich_samples", "--enforce_spin_symmetry", "--cache_dir", str(tmp_path / "cache"), "--output_dir", str(tmp_path)],
        cwd=_ROOT, capture_output=True, text=True, timeout=300)
    assert result.returncode == 0, result.stderr[-3000:]
    [spin] = re.findall(r"\[SPIN\] <S\^2>=(\S+) .*\(enforced S=0\)", result.stderr)
    assert abs(float(spin)) < 1e-6
    if adaptive:
        [summary_file] = glob.glob(str(tmp_path / "round_summary_*.csv"))
        assert "_enrichrounds_spinS0" in summary_file
        assert pd.read_csv(summary_file).E0.notna().all()


# --- Seed given as one determinant


def _h4(out, *seed):
    return subprocess.run(
        [sys.executable, "main.py", BENCH_H4, "0", "3", "0", "3", "--max_seniority", "4", "--shots", "600", "--seed", "3",
         "--per_state_seeding", "--pair_amplitude_source", "en-csf", "--orbene_source", "diag_h1", "--nparal", "1",
         "--adaptive_sampling", "--adaptive_sampling_scorer", "en", "--adaptive_n_rounds", "3", "--export_round_history",
         "--cache_dir", str(out / "cache"), "--output_dir", str(out / "files"), "--sector_admission_scorer",
         "support_residual_norm", "--sector_admission_threshold", "1e-8", "--enforce_spin_symmetry", "--enrich_samples",
         "--enrich_between_rounds", "--en_csf_angle_reference", "previous_round_psi0", "--ucsf_pair_excitation_order",
         "two_state_lowering_vs_own_csf", *seed], cwd=_ROOT, capture_output=True, text=True, timeout=600)


@pytest.mark.skipif(not os.path.exists(BENCH_H4), reason="H4 benchmark FCIDUMP not present")
def test_main_the_hf_determinant_reproduces_the_sector_seed_byte_for_byte(tmp_path):
    sector = _h4(tmp_path / "sector", "--initial_sectors", "0", "--theta_ref_seniority", "0")
    determinant = _h4(tmp_path / "determinant", "--seed_reference_determinant", "2200", "--seed_reference_name", "HF_seed",
                      "--theta_ref_seniority", "0")
    assert sector.returncode == 0 and determinant.returncode == 0, determinant.stderr[-3000:]
    assert sector.stdout.strip().splitlines()[-1] == determinant.stdout.strip().splitlines()[-1]
    assert "WARNING: --theta_ref_seniority 0 is ignored" in determinant.stderr and "WARNING" not in sector.stderr.replace(
        "DeprecationWarning", "")
    assert ("[SEED] reference_determinant=2200 name=HF_seed seniority=0 sector=ucsf_0|ndets=6|lead_sen=0 seed_state_ndets=6 "
            "selected_pairs=4" in determinant.stderr)
    for kind in ("round_history", "round_summary", "scorer_diagnostics", "ucsf_states"):
        [a] = (tmp_path / "sector" / "files").glob(f"{kind}_*_sectors0_*")
        [b] = (tmp_path / "determinant" / "files").glob(f"{kind}_*_HF_seed_*")
        assert a.name.replace("_sectors0_", "_HF_seed_") == b.name
        assert a.read_bytes() == b.read_bytes(), kind
    [a] = (tmp_path / "sector" / "cache").glob("ucsf__*")
    [b] = (tmp_path / "determinant" / "cache").glob("ucsf__*__seeddet2200__*")
    for name in ("dets.npy", "coeffs.npy"):
        assert (a / name).read_bytes() == (b / name).read_bytes()


# --- psi_0-referenced angles


ADMITTED_STATES = ["--en_csf_angle_reference", "previous_round_psi0", "--ucsf_pair_excitation_order", "two_state_lowering_vs_own_csf"]


def _h4_command_psi0_referenced_angles(out, cache, *extra, spin=True, admission=True):
    """main.py on H4: with sector admission from the closed-shell sector (its states are built at admission), or over the
    fixed set of every sector up to seniority 4."""
    return ([sys.executable, "main.py", BENCH_H4, "0", "3", "0", "3", "--max_seniority", "4", "--shots", "600", "--seed", "3",
             "--per_state_seeding", "--pair_amplitude_source", "en-csf", "--theta_ref_seniority", "0",
             "--orbene_source", "diag_h1", "--nparal", "1",
             "--adaptive_sampling", "--adaptive_sampling_scorer", "en", "--adaptive_n_rounds", "3", "--export_round_history",
             "--cache_dir", str(cache), "--output_dir", str(out)]
            + (["--initial_sectors", "0", "--sector_admission_scorer", "support_residual_norm",
                "--sector_admission_threshold", "1e-8"] if admission else [])
            + (["--enforce_spin_symmetry", "--enrich_samples", "--enrich_between_rounds"] if spin else []) + list(extra))


@pytest.mark.skipif(not os.path.exists(BENCH_H4), reason="H4 benchmark FCIDUMP not present")
def test_main_runs_with_psi0_referenced_angles_end_to_end(tmp_path):
    import pandas as pd
    import csf_ucsf_cache
    from sqdlab.layout import parse_round_file
    reference, donor_source, token = "previous_round_psi0", "round_admitted_candidates", "_anglerefpsi0_donorsadm"

    def run(out):
        return subprocess.run(_h4_command_psi0_referenced_angles(out, tmp_path / "cache", *ADMITTED_STATES),
                              cwd=_ROOT, capture_output=True, text=True, timeout=600)

    first = run(tmp_path / "first")
    assert first.returncode == 0, first.stderr[-3000:]
    [summary_file] = glob.glob(str(tmp_path / "first" / "round_summary_*.csv"))
    assert re.search(rf"_admitDres1e-08{token}[_.]", summary_file)
    parsed = parse_round_file(os.path.basename(summary_file))
    assert parsed["en_csf_angle_reference"] == reference
    assert parsed["en_csf_angle_donor_source"] == donor_source
    summary = pd.read_csv(summary_file)
    assert {f"rebuild_{k}" for k in psi0_referenced_angles.Psi0ReferencedUcsfBuilder.SUMMARY_FIELDS} <= set(summary)
    assert summary.rebuild_rebuilt.iloc[1] > 0 and summary.rebuild_cache.iloc[1] == "miss"
    assert summary.rebuild_rebuilt.iloc[1] == summary.n_newly_admitted.iloc[1]        # only the admitted sectors are built
    # the cache holds the seed sector's state alone, with its pair selection: no state of another sector was built before
    # the round that admitted it
    [entry] = glob.glob(str(tmp_path / "cache" / "ucsf__*"))
    assert os.path.exists(os.path.join(entry, psi0_referenced_angles.PAIR_SELECTION_FILE))
    assert len(csf_ucsf_cache.load_entries(str(tmp_path / "cache"), os.path.basename(entry))[0]) == 1
    history = pd.read_csv(summary_file.replace("round_summary_", "round_history_"))
    states = pd.read_csv(summary_file.replace("round_summary_", "ucsf_states_"))
    assert (history[history["round"] == 1].active == 1).sum() == 1 and set(states.uid) == set(history.uid)
    assert (states.first_active_round.notna().sum() == summary.n_admitted.iloc[-1]) and states.shots_total.sum() == 600
    assert re.search(r"\[THETA_REBUILD\] round=2 rebuilt=\d+ direct=\d+ donor=\d+ discarded=\d+ capped=\d+ cache=miss",
                     first.stderr)
    assert re.search(r"\[THETA\] .* capped=\d+", first.stderr)
    second = run(tmp_path / "second")
    assert second.returncode == 0, second.stderr[-3000:]
    [summary_file] = glob.glob(str(tmp_path / "second" / "round_summary_*.csv"))
    assert pd.read_csv(summary_file).rebuild_cache.iloc[1] == "hit"
    energy = lambda r: float(r.stdout.strip().splitlines()[-1])   # main.py prints the energy last
    assert energy(second) == energy(first)


# --- Fixed sectors with a one-determinant angle reference


ROOT = Path(__file__).resolve().parents[1]


H4 = ROOT / 'benchmark_parallelizations/bench_h4.fcidump'


def test_fixed_sector_cli_keeps_all_sectors_and_cache_replays_identical_draws(tmp_path):
    env = {**os.environ, 'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1', 'PYCI_NUM_THREADS': '1'}
    samples = []
    for name in ['cold', 'warm']:
        sample = tmp_path / f'{name}.txt'
        command = [sys.executable, str(ROOT / 'main.py'), str(H4), '0', '3', '0', '3',
                   '--shots', '64', '--seed', '7', '--nparal', '1', '--pair_amplitude_source', 'en-csf',
                   '--theta_ref_determinant', 'aabb', '--orbene_source', 'diag_h1',
                   '--en_csf_angle_cap_magnitude', 'fifth_pi',
                   '--mp2_ampld_thrsh', '0', '--ucsf_pair_excitation_order', 'fermi_level_distance',
                   '--cache_dir', str(tmp_path / 'cache'), '--output_dir', str(tmp_path / name),
                   '--sample_only', '--sample_output', str(sample)]
        done = subprocess.run(command, cwd=ROOT, env=env, capture_output=True, text=True, check=True)
        samples.append(sample.read_bytes())
        if name == 'cold':
            assert '[ANGLE_REFERENCE] determinant=aabb ndets=1' in done.stdout
        else:
            assert 'Loaded 8 UCSFs from cache' in done.stdout
    assert samples[0] == samples[1]
    manifests = list((tmp_path / 'cache').rglob('manifest.json'))
    assert any('det_aabb' in json.dumps(json.loads(f.read_text())) for f in manifests)
    from sqdlab.sweep import cache_key
    knobs = dict(csf_space='0-3', ucsf_space='0-3', senset='0-2-4', angles='en-csf',
                 theta_ref_determinant='aabb', orbene='diag_h1', mp2_thrsh=0.0,
                 en_csf_angle_cap_magnitude='fifth_pi', pair_order='fermi_level_distance')
    predicted = cache_key(H4, knobs)
    assert (tmp_path / 'cache' / predicted / 'manifest.json').is_file()
    assert predicted != cache_key(H4, {k: v for k, v in knobs.items() if k != 'theta_ref_determinant'})


# --- Resume after saved rounds


N2_10O = os.path.join(_ROOT, "hamiltonians", "n2_1.2_ccpvdz_10o10e_FCIDUMP")


ADMISSION_resume_after_the_rounds_of_a_saved_run = ("--sector_admission_scorer", "support_residual_norm_not_squared", "--sector_admission_threshold", "1e-3")


def _untimed(column: str) -> bool:
    """A round summary column other than a rebuild's seconds or cache hit: equal in a rerun of the same work."""
    return not (column.startswith("rebuild_seconds") or column == "rebuild_cache")


def _command(out, cache, *extra):
    """A score-driven run with sector admission and exact PT, as the (22e,16o) run, sized to finish in seconds."""
    return [sys.executable, "main.py", N2_10O, "0", "9", "0", "9", "--mp2_ampld_thrsh", "0.0", "--max_seniority", "10",
            "--nparal", "1", "--orbene_source", "diag_h1", "--pair_amplitude_source", "en-csf", "--theta_ref_seniority", "0",
            "--eigensolver_tol", "1e-08", "--cache_dir", str(cache), "--seed", "7", "--export_allocation",
            "--export_round_history", "--export_subspace_ground_states", "--adaptive_sampling", "--per_state_seeding",
            "--enforce_spin_symmetry", "--en_csf_angle_cap_magnitude", "fifth_pi", "--ucsf_pair_excitation_order",
            "fermi_level_distance", "--exploration", "0.0", "--adaptation", "1.0", "--no_explicit_access_to_qsense_amplitudes",
            "--enrich_between_rounds", "--initial_sectors", "0", "--en_csf_angle_reference", "previous_round_psi0",
            "--rounds_policy", "until_energy_lowering_below_threshold", "--rounds_policy_energy_lowering_threshold", "1e-05",
            "--shots_per_round_policy", "fixed_shots_to_highest_scored_state", "--shots_per_round_policy_fixed_shots", "1000",
            "--adaptive_sampling_scorer", "en", "--residual_couplings_kept_across_rounds_gib", "0", "--sample_only",
            "--output_dir", str(out), "--sample_output", str(out / "sampled_sds.txt"), *extra]


def _run(out, cache, *extra) -> subprocess.CompletedProcess:
    return subprocess.run(_command(out, cache, *extra), cwd=_ROOT, capture_output=True, text=True, timeout=600)


def _round_psi0_file(out) -> str:
    [path] = glob.glob(str(out / "round_psi0_*.npz"))
    return path


def _outputs(out) -> dict:
    """Every file a run wrote, by name: the npz arrays as bytes, the text files as lines (untimed summary columns)."""
    outputs = {}
    for path in glob.glob(str(out / "*")):
        name = os.path.basename(path)
        if name == "rounds_so_far":
            assert not os.listdir(path), f"{path} keeps round files after the run's end"     # the parent stays empty (O-74)
            continue
        if name.endswith(".npz"):
            saved = np.load(path)
            outputs[name] = {key: saved[key].tobytes() for key in saved.files}
            continue
        lines = open(path).read().splitlines()
        if name.startswith("round_summary"):
            kept = [i for i, column in enumerate(lines[0].split(",")) if _untimed(column)]
            lines = [[cell for i, cell in enumerate(line.split(",")) if i in kept] for line in lines]
        outputs[name] = lines
    return outputs


@pytest.fixture(scope="module")
def uninterrupted(tmp_path_factory):
    out = tmp_path_factory.mktemp("uninterrupted")
    run = _run(out / "out", out / "cache", *ADMISSION_resume_after_the_rounds_of_a_saved_run)
    assert run.returncode == 0, run.stderr[-3000:]
    return out / "out"


def _stopped_after(tmp_path, round_number: int):
    """A run stopped by its stop file after ``round_number``, and its cache."""
    (tmp_path / "stop").write_text(f"{round_number}\n")
    run = _run(tmp_path / "stopped", tmp_path / "cache", *ADMISSION_resume_after_the_rounds_of_a_saved_run, "--file_that_stops_the_rounds", str(tmp_path / "stop"))
    assert run.returncode == 0, run.stderr[-3000:]
    return tmp_path / "stopped"


@pytest.mark.long
@pytest.mark.parametrize("round_number", [1, 3, 5])
def test_a_run_resumed_after_a_saved_round_writes_every_output_of_the_uninterrupted_run(uninterrupted, tmp_path, round_number):
    """Round 1: the next solve is ARPACK from the saved psi_0; round 3: admission rounds replayed; round 5: none admits."""
    stopped = _stopped_after(tmp_path, round_number)
    run = _run(tmp_path / "resumed", tmp_path / "cache", *ADMISSION_resume_after_the_rounds_of_a_saved_run,
               "--resume_after_the_rounds_in_round_psi0_file", _round_psi0_file(stopped))
    assert run.returncode == 0, run.stderr[-3000:]
    assert f"[RESUME] rounds 1-{round_number} replayed" in run.stderr
    assert run.stdout.count("(replayed)") == round_number
    expected, resumed = _outputs(uninterrupted), _outputs(tmp_path / "resumed")
    assert sorted(resumed) == sorted(expected)
    for name in expected:
        assert resumed[name] == expected[name], name
