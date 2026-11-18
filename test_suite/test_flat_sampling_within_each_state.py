"""--flat_sampling_within_each_state (owner, 2026-11-04): each state's shots with probability 1/n over the n determinants it lists instead
of |c|^2. Checked here: the law itself (main.sample_from_csf), that adaptive_sample draws by it and keeps it through a rebuild, that the
|c|^2 law is the one recorded runs drew (bit for bit), the plumbing (main.py flag, sweep driver key and forwarding, sqdlab registry),
and both main.py paths end to end.
"""
import glob
import os
import re
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _p in (_ROOT, os.path.join(_ROOT, "experiments")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import utils_sample_reallocation_optimized as sampler  # noqa: E402

BENCH_H4 = os.path.join(_ROOT, "benchmark_parallelizations", "bench_h4.fcidump")


def _state(n, decay=0.5):
    """A normalized state over n determinants (4 spatial orbitals, 2 alpha + 2 beta) with fast-decaying amplitudes: under |c|^2 the
    last ones are never drawn in a few hundred shots, under flat draws every one is."""
    dets = [np.array([int(b) for b in f"{i:08b}"]) for i in range(n)]
    amps = decay ** np.arange(n)
    return [dets, [int("".join(map(str, d)), 2) for d in dets], amps / np.linalg.norm(amps)]


def test_without_the_flag_sample_from_csf_draws_exactly_as_before():
    from main import sample_from_csf
    state = _state(18)
    drawn = [sd[1][0] for sd in sample_from_csf(state, n_shots=500, rng=np.random.default_rng(4))]
    before = np.random.default_rng(4).choice(18, 500, p=np.abs(np.array(state[2])) ** 2)     # the code of every recorded run
    assert drawn == [state[1][i] for i in before]


def test_sample_from_csf_draws_every_determinant_alike():
    from main import sample_from_csf
    state = _state(18)
    draws = sample_from_csf(state, n_shots=18_000, rng=np.random.default_rng(0), flat=True)
    counts = pd.Series([sd[1][0] for sd in draws]).value_counts()
    assert len(counts) == 18 and (counts - 1000).abs().max() < 5 * np.sqrt(1000)       # binomial sd about sqrt(N p) = 31
    squared = pd.Series([sd[1][0] for sd in sample_from_csf(state, n_shots=18_000, rng=np.random.default_rng(0))]).value_counts()
    assert squared.max() > 10_000        # |c_0|^2 = 0.75
    with pytest.raises(ValueError, match="pick_top"):
        sample_from_csf(state, n_shots=10, method="pick_top", flat=True)


def _drawn(flat, shots=400):
    states = [(_state(18), "a"), (_state(18, decay=0.4), "b")]
    states[1][0][1] = [d + 1000 for d in states[1][0][1]]          # disjoint keys
    args = sampler.ReoptScorerArgs(Enuc=0.0, obt=np.zeros(1), tbt=np.zeros(1), fcidump_path="", nelec=4)
    sds, used, history, _ = sampler.adaptive_sample(
        tagged_states=states, total_shots=shots, wisdom={"a": 0.5, "b": 0.5}, scorer=sampler.make_uniform_scorer(),
        rng=np.random.default_rng(1), scorer_args=args, adaptation=0.0, n_rounds=1, per_state_seed=7,
        flat_sampling_within_each_state=flat)
    return {sd[1][0] for sd in sds}, used


def test_adaptive_sample_draws_by_the_flat_law():
    flat, used = _drawn(True)
    assert used == {"a": 200, "b": 200} and len(flat) == 36          # 18 ln 18 = 52 shots collect a state's 18 determinants
    squared, _ = _drawn(False)
    assert len(squared) < 20


def test_a_rebuild_keeps_the_flat_law_and_the_squared_law_follows_the_new_amplitudes():
    old, new = _state(4), _state(4, decay=0.9)
    for flat in (True, False):
        info = dict(state=old, probs=np.full(4, 0.25) if flat else np.abs(old[2]) ** 2, flat=flat, det_arrays=old[0],
                    det_decimals=np.array(old[1], dtype=np.int64), seen=set())
        sampler._replace_state(info, new, "u")
        assert np.allclose(info["probs"], np.full(4, 0.25) if flat else np.abs(new[2]) ** 2)


def test_main_parses_the_flag():
    from main import make_parser
    parser = make_parser()
    base = ["x", "0", "3", "0", "3", "--shots", "100"]
    assert parser.parse_args(base + ["--flat_sampling_within_each_state"]).flat_sampling_within_each_state is True
    assert parser.parse_args(base).flat_sampling_within_each_state is False


def test_sweep_keys_it_and_treats_false_and_absent_alike():
    import parameter_sweep_naive_grid_search as sw
    base = {"input_molecule": "x", "shots": 10, "seed": 1}
    assert sw.config_to_key(base) == sw.config_to_key({**base, "flat_sampling_within_each_state": False})
    assert sw.config_to_key(base) != sw.config_to_key({**base, "flat_sampling_within_each_state": True})


@pytest.mark.parametrize("value, expected", [(True, True), (False, False), (None, False)])
def test_sweep_forwards_it_only_when_set(monkeypatch, value, expected):
    import parameter_sweep_naive_grid_search as sw
    box = {}

    class _Result:
        returncode = 0
        stdout = "Generated 1 CSFs\n1\n-1.0\n"
        stderr = ""

    def _fake_run(cmd, **kwargs):
        box["cmd"] = cmd
        return _Result()

    monkeypatch.setattr(sw.subprocess, "run", _fake_run)
    sw.run_single_experiment(dict(
        input_molecule=BENCH_H4, lowest_mo_csf=0, highest_mo_csf=3, lowest_mo_ucsf=0, highest_mo_ucsf=3, max_seniority=2,
        shots=1000, mp2_ampld_thrsh=0.0, nparal=1, pair_amplitude_source="mp2", avo=False, seed=5,
        flat_sampling_within_each_state=value))
    assert ("--flat_sampling_within_each_state" in box["cmd"]) is expected


def test_the_registry_knob_reads_old_records_as_squared_amplitudes():
    from sqdlab.registry import KNOBS
    knob = KNOBS["flat_sampling_within_each_state"]
    assert knob.read({}) is False and knob.read({"flat_sampling_within_each_state": True}) is True
    assert knob.argv([True]) == ["--flat-sampling-within-each-state", "true"]
    assert knob.name_token(True) == "flatwithinstate"


def _main(tmp_path, flat, adaptive):
    rounds = ["--adaptive_sampling", "--adaptive_sampling_scorer", "en", "--no_explicit_access_to_qsense_amplitudes",
              "--adaptive_n_rounds", "2", "--export_round_history", "--enrich_between_rounds"] if adaptive else []
    out = tmp_path / f"flat{flat}_adaptive{adaptive}"
    result = subprocess.run(
        [sys.executable, "main.py", BENCH_H4, "0", "3", "0", "3", "--max_seniority", "4", "--shots", "300", "--seed", "3",
         "--per_state_seeding", "--pair_amplitude_source", "mp2", "--orbene_source", "diag_h1", "--nparal", "1", *rounds,
         *(["--flat_sampling_within_each_state"] if flat else []), "--enrich_samples", "--enforce_spin_symmetry",
         "--cache_dir", str(tmp_path / "cache"), "--output_dir", str(out)],
        cwd=_ROOT, capture_output=True, text=True, timeout=300)
    assert result.returncode == 0, result.stderr[-3000:]
    return result, out


@pytest.mark.parametrize("adaptive", [True, False])
def test_main_runs_flat_draws_end_to_end(tmp_path, adaptive):
    if not os.path.exists(BENCH_H4):
        pytest.skip("H4 benchmark FCIDUMP not present")
    runs = {flat: _main(tmp_path, flat, adaptive) for flat in (False, True)}
    if adaptive:
        seen = {}
        for flat, (_, out) in runs.items():
            [history_file] = glob.glob(str(out / "round_history_*.csv"))
            history = pd.read_csv(history_file)
            last = history.groupby("uid").last()
            seen[flat] = int(last.seen_count.sum())
            if flat:
                support = last.index.str.extract(r"ndets=(\d+)", expand=False).astype(int).to_numpy()
                saturated = last.shots_cumulative.to_numpy() >= 5 * support        # missing one of n in 5n flat draws: n e^-5, <4 % here
                assert saturated.any() and (last.seen_count.to_numpy()[saturated] == support[saturated]).all()
        assert seen[True] > seen[False]
    else:
        drawn = {flat: int(re.search(r"unique SDs \(pre-enrichment\) =+\n(?:.*\n)*?Total (\d+)", result.stdout).group(1))
                 for flat, (result, _) in runs.items()}
        assert drawn[True] > drawn[False]
