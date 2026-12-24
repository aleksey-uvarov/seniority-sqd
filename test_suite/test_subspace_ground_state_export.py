"""main.py --export_subspace_ground_states: the exported states reproduce their energies on the exported determinants (every
round's psi_0, the final eigenvector before and after the orbital rotation, the rotation matrix against the rotated FCIDUMP),
the run's results are unchanged by the flag, and the sweep (sqdlab.sweep -> parameter_sweep_naive_grid_search -> main.py) forwards it."""
import glob
import os
import re
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

BENCH_H4 = os.path.join(_ROOT, "benchmark_parallelizations", "bench_h4.fcidump")
H4_CELL = [BENCH_H4, "0", "3", "0", "3", "--max_seniority", "4", "--shots", "600", "--seed", "3", "--per_state_seeding",
           "--pair_amplitude_source", "mp2", "--orbene_source", "diag_h1", "--nparal", "1", "--adaptive_sampling",
           "--adaptive_sampling_scorer", "en", "--adaptive_n_rounds", "3", "--enrich_between_rounds", "--enforce_spin_symmetry"]


def _run(args):
    result = subprocess.run([sys.executable, "main.py", *args], cwd=_ROOT, capture_output=True, text=True, timeout=300)
    assert result.returncode == 0, result.stderr[-3000:]
    return result


def _run_h4(tmp_path, name, export):
    """An adaptive, spin-targeted H4 cell (3 rounds of exact PT), sampled and then post-processed with a rotation, as the
    sweeps' sample and pp calls do; every output in tmp_path/name."""
    out = tmp_path / name
    flag = ["--export_subspace_ground_states"] if export else []
    sample = _run([*H4_CELL, "--export_round_history", "--cache_dir", str(out / "cache"), "--output_dir", str(out),
                   "--sample_only", "--sample_output", str(out / "sampled_sds_h4_cell.txt"), *flag])
    pp = _run([*H4_CELL, "--read_only", "--read_from", str(out / "sampled_sds_h4_cell.txt"), "--enrich_samples",
               "--rotate_orbitals", "--rotation_gradient_method", "analytical", "--rotation_max_macro", "3",
               "--rotation_output_dir", str(out), "--output_dir", str(out), *flag])
    return out, sample, pp


def _energy(fcidump, alpha, beta, coefficients):
    """<psi|H|psi> + E_core on the given determinants, in PyCI's phase convention (independent of main.py's solve)."""
    import pyci
    ham = pyci.hamiltonian(str(fcidump))
    wfn = pyci.fullci_wfn(ham.nbasis, int(alpha[0]).bit_count(), int(beta[0]).bit_count())
    for a, b in zip(alpha, beta):
        wfn.add_det([int(a), int(b)])
    return float(coefficients @ pyci.sparse_op(ham, wfn)(coefficients)) + ham.ecore


def test_the_exported_states_reproduce_their_energies_and_change_no_result(tmp_path):
    if not os.path.exists(BENCH_H4):
        pytest.skip("H4 benchmark FCIDUMP not present")
    from pyscf.tools import fcidump

    plain, *plain_runs = _run_h4(tmp_path, "plain", export=False)
    exported, *exported_runs = _run_h4(tmp_path, "exported", export=True)

    # results unchanged: stdout but the rounds' start times and the lines naming files, the spin and rotation lines, the round summary and the bag
    def stdout(run):
        return [re.sub(r" \[started_epoch=[\d.]+\]", "", line) for line in run.stdout.splitlines() if not re.search(r"(written to|Writing).*(plain|exported)", line)]
    def numbers(run):
        return re.findall(r"\[(?:SPIN|ROTATION)\] (?!Rotated)(.*)", run.stderr)
    for plain_run, exported_run in zip(plain_runs, exported_runs):
        assert stdout(plain_run) == stdout(exported_run) and numbers(plain_run) == numbers(exported_run)
    assert len(numbers(exported_runs[1])) == 4          # [SPIN], the rotation's energies, its <S^2>, its engine
    [plain_summary] = glob.glob(str(plain / "round_summary_*.csv"))
    [summary_file] = glob.glob(str(exported / "round_summary_*.csv"))
    assert open(plain_summary).read() == open(summary_file).read()
    assert (plain / "sampled_sds_h4_cell.txt").read_text() == (exported / "sampled_sds_h4_cell.txt").read_text()
    assert not glob.glob(str(plain / "*.npz"))

    summary = pd.read_csv(summary_file)
    rounds = np.load(str(summary_file).replace("round_summary_", "round_psi0_").replace(".csv", ".npz"))
    assert "alpha 0..n-1 then beta 0..n-1" in str(rounds["phase_convention"])
    assert list(rounds["round"]) == list(summary["round"]) and list(rounds["bag_size"]) == list(summary.cumulative_unique_dets)
    assert np.allclose(rounds["energy"], summary.E0, rtol=0, atol=1e-11)          # the CSV keeps 12 decimals
    alpha, beta, first_drawn = rounds["alpha_strings"], rounds["beta_strings"], rounds["first_drawn_round"]
    assert len(alpha) == len(first_drawn) == summary.cumulative_unique_dets.iloc[-1]
    for row in summary.itertuples():
        n, psi0 = row.cumulative_unique_dets, rounds[f"coefficients_round{row.round}"]
        assert len(psi0) == n and abs(np.linalg.norm(psi0) - 1) < 1e-10
        assert abs(_energy(BENCH_H4, alpha[:n], beta[:n], psi0) - rounds["energy"][row.round - 1]) < 1e-9
        assert rounds[f"active_shots_round{row.round}"].sum() == 600 // 3
        # the round's active set (the scorer may give some of its states no shots)
        assert len(rounds[f"active_uids_round{row.round}"]) == len(rounds[f"active_shots_round{row.round}"]) == row.n_admitted
        assert (rounds[f"active_shots_round{row.round}"] > 0).sum() == row.n_active
        # every determinant of the round's bag was drawn by now, or added by spin completion
        drawn = ((first_drawn[:n] > 0) & (first_drawn[:n] <= row.round)).sum()
        assert drawn >= summary.new_this_round[:row.round].sum() and n - drawn <= summary.enriched_this_round[:row.round].sum()

    [final_file] = glob.glob(str(exported / "final_state_h4_cell_enrich_rotated_analytical_mm3.npz"))
    final = np.load(final_file)
    pp_run = exported_runs[1]
    [(e_before, e_after)] = [tuple(map(float, pair)) for pair in
                             re.findall(r"\[ROTATION\] E_before=(\S+)\s+E_after=(\S+)", pp_run.stderr)]
    assert abs(float(final["energy_before_rotation"]) - e_before) < 1e-9
    # the sweep driver reads the energy from the last stdout line
    assert float(pp_run.stdout.strip().splitlines()[-1]) == float(final["energy_before_rotation"])
    assert abs(_energy(BENCH_H4, final["alpha_strings"], final["beta_strings"], final["coefficients_before_rotation"])
               - final["energy_before_rotation"]) < 1e-9
    # the rotation matrix carries the integrals into the rotated FCIDUMP's, and the rotated eigenvector (put back in the
    # unrotated determinant order) gives E_after there
    [rotated_fcidump] = re.findall(r"\[ROTATION\] Rotated FCIDUMP: (\S+)", pp_run.stderr)
    rotation = final["orbital_rotation"]
    assert np.allclose(rotation.T @ rotation, np.eye(len(rotation)), atol=1e-12)
    assert np.allclose(rotation.T @ fcidump.read(BENCH_H4)["H1"] @ rotation, fcidump.read(rotated_fcidump)["H1"], atol=1e-8)
    assert abs(float(final["energy_after_rotation"]) - e_after) < 1e-9
    assert abs(_energy(rotated_fcidump, final["alpha_strings"], final["beta_strings"], final["coefficients_after_rotation"])
               - final["energy_after_rotation"]) < 1e-8
    assert int(final["rotation_macro_iterations"]) >= 1


def test_an_error_of_the_round_callback_stops_the_run_instead_of_passing_for_a_diag_hiccup():
    """A swallowed error would clear psi_0 and change the next round's allocation."""
    import itertools

    import utils_sample_reallocation_optimized as sampler
    from main import ab_bitstrings_to_spinorb
    if not os.path.exists(BENCH_H4):
        pytest.skip("H4 benchmark FCIDUMP not present")
    strings = [sum(1 << p for p in pair) for pair in itertools.combinations(range(4), 2)]
    states = [[[occ], [int("".join(map(str, occ)), 2)], np.array([1.0])]
              for occ in (ab_bitstrings_to_spinorb(a, b, 4) for a in strings for b in strings)]
    args = sampler.ReoptScorerArgs(Enuc=0.0, obt=np.zeros(1), tbt=np.zeros(1), fcidump_path=BENCH_H4, nelec=4,
                                   diagonalize_fn=sampler.make_pyci_diagonalizer(BENCH_H4, 4))

    def failing_callback(**round_state):
        raise RuntimeError("the callback failed")

    with pytest.raises(RuntimeError, match="the callback failed"):
        sampler.adaptive_sample(tagged_states=[(state, f"s{i}") for i, state in enumerate(states)], total_shots=300,
                                wisdom={f"s{i}": 1.0 for i in range(len(states))}, scorer=sampler.make_uniform_scorer(),
                                rng=np.random.default_rng(0), scorer_args=args, n_rounds=2,
                                on_round_ground_state=failing_callback)


def test_the_flag_needs_a_sample_or_post_processing_call_without_split_spins(monkeypatch):
    import main
    for extra, error, message in [(["--split_spins", "--read_only", "--read_from", "x"], NotImplementedError, "split_spins"),
                                  ([], ValueError, "needs --sample_only")]:
        monkeypatch.setattr(sys, "argv", ["main.py", BENCH_H4, "0", "3", "0", "3", "--export_subspace_ground_states", *extra])
        with pytest.raises(error, match=message):
            main.validate_arguments(main.make_parser().parse_args())


def test_the_sweep_forwards_the_flag_to_sampling_and_processing_calls(monkeypatch):
    from dataclasses import replace
    from pathlib import Path

    from sqdlab.sweep import plan
    from test_suite.study_data import load_study_or_skip
    sys.path.insert(0, os.path.join(_ROOT, "experiments"))
    import parameter_sweep_naive_grid_search as driver

    study = load_study_or_skip("studies/fe2s2_10o_end_to_end.toml")
    exp = next(e for e in study.experiments.values() if e.generate and e.driver == "qsense" and e.post is not None)

    # refused where main.py would refuse it, a call that both samples and diagonalizes: by sqdlab (no post section) and the driver
    import tomllib
    from sqdlab.config import ConfigError, _parse_generated, _parse_system
    with open(os.path.join(_ROOT, "studies", "fe2s2_10o_end_to_end.toml"), "rb") as fh:
        raw = tomllib.load(fh)
    systems = {name: _parse_system(name, system) for name, system in raw["systems"].items()}
    without_post = {k: v for k, v in raw["experiment"][0].items() if k != "post"}
    _parse_generated(without_post, "experiment[0]", raw["study"], systems)
    with pytest.raises(ConfigError, match="needs a post section"):
        _parse_generated({**without_post, "export_subspace_ground_states": True}, "experiment[0]", raw["study"], systems)
    monkeypatch.setattr(sys, "argv", ["driver", "--molecule-input", BENCH_H4, "--export-subspace-ground-states"])
    with pytest.raises(SystemExit):
        driver.parse_args()
    assert not exp.export_subspace_ground_states
    for switched_on in (False, True):
        calls = plan(study, replace(exp, export_subspace_ground_states=switched_on), replicates=[1])
        for call in calls:
            monkeypatch.setattr(sys, "argv", list(call.argv[1:]))
            assert driver.parse_args().export_subspace_ground_states == (switched_on and call.stage in ("sample", "pp"))
        assert {c.stage for c in calls} >= {"sample", "pp"}

    if not os.path.exists(BENCH_H4):
        pytest.skip("H4 benchmark FCIDUMP not present")
    ranges = {'csf_active_space': [(0, 3)], 'lowest_mo_ucsf': [0], 'highest_mo_ucsf': [3], 'max_seniority': [4], 'shots': [100],
              'mp2_ampld_thrsh': [1e-2], 'no_pairs': [False], 'enrich_samples': [True], 'avo': [False],
              'pair_amplitude_source': ['mp2'], 'split_spins': [False], 'seed': [1], 'nparal': [1],
              'allocation_mode': [('uniform',)], 'adaptive_sampling': [False], 'export_subspace_ground_states': [False, True]}
    configs = driver.generate_parameter_grid(Path(BENCH_H4), ranges)
    # not part of the resume key: a run with the export resumes (is skipped by) the same run without it
    assert len({driver.config_to_key(c) for c in configs}) == 1
    commands = []

    class _Result:
        returncode = 0
        stdout = "Generated 1 CSFs\n1\n-1.0\n"
        stderr = ""

    monkeypatch.setattr(driver.subprocess, "run", lambda cmd, **kwargs: commands.append(cmd) or _Result())
    for config in configs:
        driver.run_single_experiment(dict(config), results_dir="results_here")
    assert sorted("--export_subspace_ground_states" in cmd for cmd in commands) == [False, True]
    exported = next(cmd for cmd in commands if "--export_subspace_ground_states" in cmd)
    assert exported[exported.index("--output_dir") + 1] == "results_here"
