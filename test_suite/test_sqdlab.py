"""sqdlab, the analysis behind the paper's figures and tables: statistics, the error bound, pairing of
replicates, loading and validation of runs, round-file names, and the expected draws of a round.

Statistics are checked against statsmodels, scipy or hand values; the study files in studies/ must parse
in the drivers that would regenerate their runs. Figure appearance is not tested.
"""
import glob
import itertools
import json
import os
from dataclasses import replace
from datetime import datetime, timezone
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import numpy as np
import pandas as pd
import pytest
from statsmodels.stats.power import TTestPower

from sqdlab import (
    ablate,
    benchmark_curves as bc,
    error_bound as bound,
    power,
    references,
    rounds_decided_during_the_run as decided,
    subspace_states as kernel,
)
from sqdlab.analysis import contrast_rows, prepare, select, summarize_cells, unpooled_knobs
from sqdlab.columns import RUN_COLUMNS
from sqdlab.config import ConfigError, load_study
from sqdlab.layout import parse_round_file, REPO_ROOT
from sqdlab.load import load_runs
from sqdlab.references import attach_errors, FciResult, ReferenceEnergyError, system_reference
from sqdlab.registry import driver_args, SchemaError
from sqdlab.seniority import sector_weights
from sqdlab.stats import bh_adjust, geometric_summary, paired_effect
from test_suite.study_data import load_study_or_skip


# --- Statistics


def test_geometric_summary_and_zero_policy():
    assert geometric_summary([1,4])['geom_mean']==2
    assert np.isnan(geometric_summary([0,4])['geom_mean'])


def test_paired_exact_resolution_and_bh():
    r=paired_effect(np.ones(5),np.exp(-np.arange(1,6)))
    assert r['p']==pytest.approx(0.0625)
    assert r['win_rate']==1
    assert np.allclose(bh_adjust([.01,.04,.03]),[.03,.04,.04])


# --- Error bound


ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


BENCH_H4 = os.path.join(ROOT, 'benchmark_parallelizations', 'bench_h4.fcidump')


def test_miss_probabilities_by_hand():
    configurations = np.array([0, 0, 1, 2, 3])
    batches = [(np.array([0, 1, 2]), np.array([0.25, 0.25, 0.5]), 3),       # P = 0.5 on C0, 0.5 on C1
               (np.array([2, 3]), np.array([0.2, 0.8]), 2),                  # P = 0.2 on C1, 0.8 on C2
               (np.array([3]), np.array([1.0]), 0)]                          # funded with no shot: draws nothing
    log_miss = bound.configuration_miss_log_probabilities(batches, configurations, 4)
    assert np.allclose(np.exp(log_miss), [0.5 ** 3, 0.5 ** 3 * 0.8 ** 2, 0.2 ** 2, 1.0])
    assert log_miss[3] == 0                       # never drawable: exactly 0, the certain cost
    certain = bound.configuration_miss_log_probabilities([(np.array([4]), np.array([1.0]), 1)], np.arange(5), 5)
    assert certain[4] == -np.inf


def test_union_bound_by_hand():
    costs, misses = np.array([5.0, 3.0, 1.0]), np.array([0.01, 0.02, 0.5])
    out = bound.union_bound_quantile(costs, np.log(misses), 0.05)
    assert out['quantile'] == 1.0 and out['costly'] == 2 and np.isclose(out['smallest_log_exposure'], -np.log(0.02))
    assert bound.union_bound_quantile(costs, np.log(misses), 0.02)['quantile'] == 4.0
    assert bound.union_bound_quantile(costs, np.log(misses), 0.005)['quantile'] == 9.0       # nothing can be promised
    # one costly configuration that is often missed: the declared cost order ends K at it, the ratio order promises the rest
    costs, misses = np.array([5.0, 1.0, 1.0, 1.0]), np.array([0.5, 1e-6, 1e-6, 1e-6])
    assert bound.union_bound_quantile(costs, np.log(misses), 0.1, order='cost')['quantile'] == 8.0
    assert bound.union_bound_quantile(costs, np.log(misses), 0.1)['quantile'] == 5.0


def exact_quantile(costs: np.ndarray, misses: np.ndarray, gamma: float) -> float:
    """The (1 - gamma) quantile of sum e_C X_C, X_C independent Bernoulli(pi_C), every outcome enumerated."""
    values, probabilities = [], []
    for outcome in itertools.product((0, 1), repeat=len(costs)):
        x = np.array(outcome)
        values.append(float(costs @ x))
        probabilities.append(float(np.prod(np.where(x, misses, 1 - misses))))
    order = np.argsort(values)
    cumulative = np.cumsum(np.array(probabilities)[order])
    return float(np.array(values)[order][np.searchsorted(cumulative, 1 - gamma - 1e-12)])


@pytest.mark.parametrize('gamma', [0.35, 0.1, 0.01])
def test_bounds_cover_the_exact_quantile_of_independent_misses(gamma):
    rng = np.random.default_rng(7)
    for _ in range(20):
        costs = rng.exponential(size=10) ** 2
        misses = rng.uniform(0, 0.6, size=10) ** 2
        exact = exact_quantile(costs, misses, gamma)
        assert bound.union_bound_quantile(costs, np.log(misses), gamma)['quantile'] >= exact - 1e-12
        assert bound.bernstein_quantile(costs, np.log(misses), gamma) >= exact - 1e-12


def test_subspace_solver_reaches_fci_on_h4():
    if not os.path.exists(BENCH_H4):
        pytest.skip('H4 benchmark FCIDUMP not present')
    from pyscf import fci
    from pyscf.tools import fcidump
    from sqdlab.subspace_states import FullSpaceHamiltonian
    data = fcidump.read(BENCH_H4, verbose=False)
    energy = fci.direct_spin1.kernel(data['H1'], data['H2'], int(data['NORB']), (2, 2))[0] + data['ECORE']
    hamiltonian = FullSpaceHamiltonian.from_fcidump(BENCH_H4, (2, 2))
    out = bound.subspace_ground_energy(hamiltonian, np.arange(hamiltonian.size))
    assert abs(out['energy'] - energy) < 1e-9 and abs(out['s2']) < 1e-8


GRID_STUDY = os.path.join(ROOT, 'studies', 'n2_10o_rounds_and_shots_decided_during_the_run_grid.toml')


@pytest.mark.long
def test_states_built_at_admission_give_the_recorded_draws():
    """bug ledger O-41: a grid run's states, seed and admitted (rebuilt through SectorStatesAtAdmission from the caches), drawn again with the
    run's per-state streams, give every state's recorded seen_count in every round."""
    import pandas as pd
    from sqdlab.config import load_study
    from sqdlab.error_bound_runs import grid_runs, redraw_mismatches, run_files
    from sqdlab.ucsf_states import RunStates
    try:
        runs = grid_runs(load_study(GRID_STUDY))
    except (FileNotFoundError, OSError, ValueError):
        pytest.skip('the grid report is not present')
    row = runs[(runs.system == '2.50') & (runs.design == 'highest_scored_state_gets_b') & (runs.b == 1000)].iloc[0]
    try:
        files = run_files(row)
    except (FileNotFoundError, OSError):
        pytest.skip('the grid run files are not present')
    history = pd.read_csv(files['history'])
    with np.load(files['psi0']) as exported:
        exported = {k: exported[k] for k in exported.files}
    states_of_run = RunStates(files['config'])
    assert states_of_run.states_built_at_admission
    active = {int(r): g.loc[g['active'] == 1, 'uid'].astype(str).tolist() for r, g in history.groupby('round')}
    states, missing = states_of_run.round_preparations(active, history, exported)
    assert not any(missing.values())
    assert max(len(s) for s in states.values()) > 1          # admitted states, not the seed alone
    assert redraw_mismatches(states, history, int(files['config']['seed'])) == 0


# --- Power analysis


def test_paired_t_power_matches_statsmodels_where_that_is_finite():
    reference, worst = TTestPower(), 0.0
    for effect in (0.1, 0.3, 0.6, 1.0, 1.5, 2.3):
        for n in (2, 3, 5, 8, 12, 20, 40, 100, 200):
            expected = float(reference.power(effect, n, power.ALPHA, alternative="two-sided"))
            if np.isfinite(expected):        # scipy's noncentral t returns NaN at moderate noncentrality
                worst = max(worst, abs(expected - power.paired_t_power(effect, n)))
    assert worst < 1e-4


# --- Synthetic report data


def synthetic(rounds=(3, 9), replicates=6):
    """Errors that fall with shots and with rounds; dimension grows with shots."""
    rng = np.random.default_rng(3)
    rows = []
    for r in rounds:
        for shots in (10000, 100000):
            for rep in range(1, replicates + 1):
                row = dict.fromkeys(RUN_COLUMNS, np.nan)
                err = 1e-3 * (1e5 / shots) ** .5 / (1 + .5 * (r == 9)) * np.exp(.05 * rng.normal())
                row.update(condition='synthetic', group='fe2s2', system='fe2s2', frame='CASSCF', method='en', amp_access=True,
                           rounds=r, replicate=rep, seed=rep, shots=shots, pp_rot='none', senset='0-2-4-6-8-10', kind='full',
                           E_before=-10 + err, S2_before=0., dim=100 * np.log10(shots) + rep, t_total=1., t_sample_total=np.nan)
                rows.append(row)
    return attach_errors(pd.DataFrame(rows), {'fe2s2': SimpleNamespace(energy=-10.)})


# --- Paired replicates


SPEC = {'name': 'rounds', 'factor': 'rounds', 'reference': 3, 'levels': [3, 9], 'blocks': ['system'], 'description': 'Rounds 3 against 9.'}


def rounds_study():
    study = load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml')
    return replace(study, sections={'ablation': [SPEC]})


def unequal_replicates():
    """R = 9 lacks replicates 5 and 6 at 1e4 shots only."""
    runs = synthetic()
    return runs[~((runs.rounds == 9) & (runs.shots == 10000) & runs.replicate.isin([5, 6]))]


@pytest.mark.long
def test_a_paired_ablation_reads_the_replicates_present_at_every_level_of_each_cell():
    study = rounds_study()
    paired = contrast_rows(SPEC, prepare(unequal_replicates(), study), paired=True)
    assert sorted(paired[paired.shots == 10000].replicate.unique()) == [1, 2, 3, 4]
    assert sorted(paired[paired.shots == 100000].replicate.unique()) == [1, 2, 3, 4, 5, 6]        # another cell keeps all of its replicates


# --- Loading and validation


FCIDUMP = "hamiltonians/Fe2S2/fe2s2_10e10o_FCIDUMP"


OTHER_FRAME = "hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_20260827_reopt_FCIDUMP"


UTC = timezone.utc


def write_study(tmp_path: Path, body: str = "") -> Path:
    toml = tmp_path / "study.toml"
    toml.write_text(f"""
[study]
name = "t"
label = "test"
output_dir = "{tmp_path / 'out'}"
timezone = "UTC"
sweep_root = "{tmp_path / 'generated'}"
[systems.fe]
label = "Fe"
nelec = [5, 5]
frames = {{ canonical = "{FCIDUMP}", reopt = "{OTHER_FRAME}" }}
[[experiment]]
dir = "{tmp_path / 'sweep'}"
generate = false
label = "cond"
tags = {{ orbene_label = "X" }}
[[experiment]]
dir = "{tmp_path / 'ucj'}"
generate = false
driver = "ucj"
frame = "canonical"
label = "UCJ"
{body}
""")
    (tmp_path / "ucj").mkdir(exist_ok=True)
    (tmp_path / "sweep").mkdir(exist_ok=True)
    return toml


def cfg(**over: Any) -> dict[str, Any]:
    base = {"lowest_mo_csf": 0, "highest_mo_csf": 9, "lowest_mo_ucsf": 0, "highest_mo_ucsf": 9,
            "max_seniority": 10, "shots": 1000, "adaptive_sampling": True, "adaptive_sampling_scorer": "en",
            "adaptive_n_rounds": 3, "exploration": 0.0, "adaptation": 1.0, "seed": 7,
            "pair_amplitude_source": "mp2", "orbene_source": "sidecar", "input_molecule": f"/workspace/{FCIDUMP}"}
    return {**base, **over}


def record(config: dict[str, Any], energy: float | None = None, status: str = "success", **extra: Any) -> dict:
    rec = {"config": config, "status": status, "calculated_ground_state_energy": energy,
           "Total SDs (pre-split-spins)": "100", "Total SDs (post-split-spins)": "N/A",
           "stderr": "[TIMING] diagonalization: 1.5s\n[TIMING] adaptive_sampling: 2.0s\n",
           "execution_time": 3.0, "spin_info": {"S2": 0.0}, "rotation_info": None}
    return {**rec, **extra}


def write_jsonl(path: Path, records: list, last_append: datetime) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(r if isinstance(r, str) else json.dumps(r) for r in records) + "\n")
    os.utime(path, (last_append.timestamp(), last_append.timestamp()))


PP = dict(read_only=True, enrich_samples=True, split_spins=False, rotate_orbitals=False)


@pytest.fixture
def sweep(tmp_path: Path) -> Path:
    base = tmp_path / "sweep" / "all_sectors" / "replicate_1" / "en" / "Results_unknown_stretch"
    write_jsonl(base / "param_sweep_results_x_sampleonly_scoreren_2026090100.jsonl", [
        record(cfg(sample_only=True), **{"associated SDs file": "sampled_A.txt", "Total SDs (pre-enrichment)": "40"}),
        record(cfg(sample_only=True, shots=10000), **{"associated SDs file": "sampled_B.txt"}),
        record(cfg(sample_only=True, shots=99), status="failed"),
        "{not json",
        "[1, 2]",
    ], datetime(2026, 9, 1, 0, 40, tzinfo=UTC))
    pp_a = cfg(**PP, read_from=str(base / "sampled_A.txt"))
    # the original pass; a later checkout touched it, so its mtime is the newest of all
    write_jsonl(base / "Results_unknown_stretch" / "param_sweep_results_x_full_scoreren_2026090200.jsonl", [
        record(pp_a, energy=-116.5),
        record(cfg(**PP, read_from="/elsewhere/sampled_ORPHAN.txt", seed=9), energy=-116.4),   # in sampled_A's replicate it is refused
        record(cfg(**PP, read_from=str(base / "sampled_B.txt"), seed=8), energy=-116.3),   # seed disagrees
        record(cfg(**PP, read_from="x", input_molecule="hamiltonians/unknown_FCIDUMP"), energy=-1.0),
    ], datetime(2026, 9, 27, 0, 30, tzinfo=UTC))
    # a later re-processing of sampled_A (a pp_<label> regeneration): must win the dedupe
    write_jsonl(base / "pp_v2" / "Results_unknown_stretch" / "param_sweep_results_x_full_scoreren_2026092600.jsonl",
                [record(pp_a, energy=-116.51)], datetime(2026, 9, 26, 0, 30, tzinfo=UTC))
    return tmp_path


def test_load_runs_joins_dedupes_and_reports(sweep: Path) -> None:
    runs, samples, report = load_runs(load_study(write_study(sweep)))
    counts = {e: n for (_, e), n in report.counts.items()}
    assert counts["unparseable_line"] == 2 and counts["failed_sample"] == 1
    assert counts["unknown_hamiltonian"] == 1 and counts["orphan_pp"] == 1
    assert counts["pp_sample_mismatch"] == 1           # sampled_B.txt pp row claims another seed
    assert counts["duplicate_groups"] == 1 and counts["duplicate_groups_energy_differs"] == 1
    assert len(samples) == 2 and len(runs) == 3
    joined = runs[runs["sds_file"] == "sampled_A.txt"].iloc[0]
    assert joined["E_before"] == -116.51               # the later run (by start tag) wins despite the older mtime
    assert joined["dim_sampled"] == 40 and joined["t_sampling"] == 2.0 and joined["t_diag"] == 1.5
    assert joined["frame"] == "canonical" and joined["orbene_label"] == "X" and joined["condition"] == "sweep"
    assert joined["sample_jsonl"].endswith("_sampleonly_scoreren_2026090100.jsonl")
    mismatched = runs[runs["sds_file"] == "sampled_B.txt"].iloc[0]
    assert pd.isna(mismatched["sample_jsonl"]) and pd.isna(mismatched["dim_sampled"])   # nothing carried over
    extra = set(runs.columns) - set(RUN_COLUMNS) - {"orbene_label"}
    assert not extra, f"producers emit columns missing from columns.RUN_COLUMNS: {extra}"
    with pytest.raises(ConfigError, match="unknown QSENSE experiment"):
        load_runs(load_study(write_study(sweep)), ["nope"])
    twice, _, _ = load_runs(load_study(write_study(sweep)), ["sweep", "sweep"])     # a repeated name reads once
    assert len(twice) == len(runs)


GENERATED = """
[[experiment]]
system = "fe"
frame = "canonical"
methods = ["en"]
replicates = 2
cache_dir = "c"
knobs = {{ {knobs} }}
{post}
"""


def test_config_validation(tmp_path: Path) -> None:
    with pytest.raises(ConfigError, match="unknown key"):
        load_study(write_study(tmp_path, "[study_extra]\nx = 1"))
    for knobs, post, message in (("windw = 1", "", "unknown knob"), ('orbene = "diag_hl"', "", "not among"),
                                 ("shots = [1000], enrich = true", "post = { pp_rot = 'none' }", "belong in"),
                                 ("shots = [1000]", "post = { sen_gt = [0, 2] }", "legacy knob")):
        with pytest.raises(ConfigError, match=message):
            load_study(write_study(tmp_path, GENERATED.format(knobs=knobs, post=post)))
    knobs = 'csf_space = "0-9", senset = ["10-6-8", "8-10"], angles = "en-csf", shots = [1000, 10], rounds = 3'
    study = load_study(write_study(tmp_path, GENERATED.format(knobs=knobs, post="post = { enrich = true }")))
    exp = next(e for e in study.experiments.values() if e.generate)
    assert exp.name == "t_fe_canonical_csf0-9_angles-en-csf_rounds3_enrich" and exp.replicates == (1, 2)
    assert exp.path.endswith(f"generated/{exp.name}")
    assert [g.name for g in exp.groups] == ["fe_sen6-8-10", "fe_sen8-10"]          # senset split, shots swept
    assert exp.cell_knobs(exp.groups[0], "en")["senset"] == ("6-8-10",)
    assert exp.cell_knobs(exp.groups[0], "en")["enrich"] == (True,)
    assert study.experiment("angles-en-csf") is exp and study.experiment("sweep").label == "cond"
    with pytest.raises(ConfigError, match="matches 2 experiments"):
        study.experiment("e")
    with pytest.raises(ConfigError, match="declared twice"):
        load_study(write_study(tmp_path, 2 * GENERATED.format(knobs=knobs, post="")))
    toml = write_study(tmp_path)
    for old, new, message in (('orbene_label = "X"', 'method = "X"', "shadow"),
                              (FCIDUMP, "hamiltonians/nope_FCIDUMP", "does not exist"),
                              ('generate = false\nlabel = "cond"', 'label = "cond"', "missing key"),
                              ('timezone = "UTC"', 'timezone = "UTC"\nexclude_dirs = "x"', "exclude_dirs")):
        text = toml.read_text()
        toml.write_text(text.replace(old, new, 1))
        with pytest.raises(ConfigError, match=message):
            load_study(toml)
        toml.write_text(text)


def test_frame_disagreement_is_an_error(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    study = load_study(write_study(tmp_path))
    energies = {FCIDUMP: -116.5, OTHER_FRAME: -116.49}
    monkeypatch.setattr(references, "fci_reference",
                        lambda path, nelec, spin, cache: FciResult(energies[path], 0.0, "x", Path("x")))
    with pytest.raises(ReferenceEnergyError, match="not the same Hamiltonian"):
        system_reference(study.systems["fe"], tmp_path)
    energies[OTHER_FRAME] = -116.5 + 1e-11
    assert system_reference(study.systems["fe"], tmp_path).energy == -116.5


@pytest.mark.long
def test_fci_reference_reproduces_published_value(tmp_path: Path) -> None:
    """N2 1.10 A cc-pVDZ (10e,10o) FCI, as quoted in the manuscript and prior notebooks."""
    pytest.importorskip("pyci")
    path = ("hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes/"
            "n2_1_10_ccpvdz_10o10e_FCIDUMP")
    result = references.fci_reference(path, (5, 5), 0, tmp_path)
    assert result.energy == pytest.approx(-109.0482316439, abs=1e-9) and abs(result.s2) < 1e-8
    assert references.fci_reference(path, (5, 5), 0, tmp_path).cache_path == result.cache_path  # cached
    assert result.civec().shape == (252, 252)


def test_attach_errors_keeps_the_sign() -> None:
    runs = pd.DataFrame({"system": ["fe", "fe"], "E_before": [-116.4, -116.6], "E_after": [np.nan, -116.55]})
    ref = references.SystemReference("fe", -116.5, "fci", {})
    out = attach_errors(runs, {"fe": ref})
    assert np.allclose(out["err_before"], [0.1, 0.1]) and np.allclose(out["dE_before"], [0.1, -0.1])
    assert len(references.variational_violations(out)) == 1
    with pytest.raises(ReferenceEnergyError):
        attach_errors(runs.assign(system="nope"), {"fe": ref})


# --- Driver arguments


def _launcher_knobs(**extra: list) -> dict[str, list]:
    knobs = {"csf_space": ["0-9"], "ucsf_space": ["0-9"], "senset": ["6-8-10"],
             "shots": [10000, 100000], "angles": ["en-csf"], "orbene": ["diag_h1"],
             "rounds": [3, 9], "window": [1, 3], "skip_unfunded": [False, True], "beta": [0.0],
             "enrich": [True], "split_spins": [False], "pp_rot": ["none", "analytical_max20"]}
    knobs.update(extra)
    return knobs


def test_driver_args_reject_inapplicable_missing_and_unknown_knobs() -> None:
    with pytest.raises(SchemaError, match="does not apply"):
        driver_args(_launcher_knobs(window=[1]), "uniform", call="sample_only")
    knobs = _launcher_knobs()
    del knobs["shots"]
    with pytest.raises(SchemaError, match="must set knob 'shots'"):
        driver_args(knobs, "en_bandit_loo", call="sample_only")
    with pytest.raises(SchemaError, match="unknown knob"):
        driver_args({**knobs, "windw": [1]}, "en_bandit_loo", call="sample_only")


# --- Round-file names


@pytest.mark.parametrize("name, expected", [
    ("round_history_fe2s2_10e10o_casscf_FCIDUMP_20260827_csf0-9_ucsf0-9_sen6-8-10_shots10000000_uniform"
     "_adaptive_scoreren_bandit_loo_goodturing_expl0.0_adapt1.0_rounds9_window3_beta0.0_skipunfunded.csv",
     dict(method="en_bandit_loo_goodturing", window=3, skip_unfunded=True, amp_access=None, rounds=9, tol=None,
          sen_tag="6-8-10")),
    ("round_summary_n2_1_10_ccpvdz_10o10e_FCIDUMP_csf0-9_ucsf0-9_sen6_shots100000_uniform_adaptive_scoreren"
     "_expl0.0_adapt1.0_rounds3_noqsenseamp.csv",
     dict(method="en", window=None, skip_unfunded=None, amp_access=False, rounds=3, tol=None, sen_tag="6")),
    ("round_history_x_csf0-9_ucsf0-9_sen10_shots100000_uniform_adaptive_scoreren_bandit_block_expl0.0"
     "_adapt1.0_rounds3_tol1e-08_enrichrounds_window1_beta0.0.csv",
     dict(method="en_bandit_block", window=1, skip_unfunded=False, amp_access=None, rounds=3, tol=1e-8,
          enrich_between_rounds=True, sen_tag="10")),
    ("shot_allocation_x_csf0-9_ucsf0-9_sen6_shots10000_uniform.txt",
     dict(method="uniform", window=None, rounds=None, enrich_between_rounds=None, sen_tag="6", shots=10000)),
])
def test_parse_round_file(name, expected):
    parsed = parse_round_file(name)
    assert {k: parsed[k] for k in expected} == expected


@pytest.mark.long
def test_every_round_file_on_disk_parses():
    names = [p.name for root in ("experiments/N2_sweep", "experiments/Fe2S2_sweep")
             for kind in ("round_history", "round_summary", "shot_allocation")
             for p in (REPO_ROOT / root).rglob(f"{kind}_*")]
    if not names:
        pytest.skip("no sweep data checked out")
    unparsed = [n for n in names if parse_round_file(n) is None]
    assert not unparsed, unparsed[:5]


# --- Seniority weights


def test_fci_seniority_weights_known_superposition():
    # |alpha0 beta0> has seniority0; |alpha0 beta1> has seniority2.
    ci = np.array([[np.sqrt(.7), np.sqrt(.3)], [0., 0.]])
    result = sector_weights(ci, 2, (1, 1)).set_index('seniority')
    assert result.loc[0, 'weight'] == pytest.approx(.7)
    assert result.loc[2, 'weight'] == pytest.approx(.3)
    assert result.dimension.sum() == 4
    with pytest.raises(ValueError, match='normalized'):
        sector_weights(ci * 2, 2, (1, 1))


# --- Expected draws of a round


def test_inclusion_probabilities_by_hand():
    states = [(np.array([0, 2]), np.array([.3, .7]), 2)]
    alone = kernel.inclusion_probabilities(states, 6)
    assert alone == pytest.approx([1 - .7 ** 2, 0, 1 - .3 ** 2, 0, 0, 0])
    configurations = np.array([0, 0, 1, 1, 2, 2])
    whole = kernel.inclusion_probabilities(states, 6, configurations)
    assert whole == pytest.approx([1 - .7 ** 2] * 2 + [1 - .3 ** 2] * 2 + [0, 0])
    shared = kernel.inclusion_probabilities(states + [(np.array([1]), np.array([1.0]), 1)], 6, configurations)
    assert shared[:2] == pytest.approx([1.0, 1.0])            # a certain draw: no NaN from log(0)
    unfunded = kernel.inclusion_probabilities(states + [(np.array([4]), np.array([1.0]), 0)], 6, configurations)
    assert np.isfinite(unfunded).all() and unfunded[4:] == pytest.approx([0, 0])


@pytest.mark.parametrize('spin_completion', [False, True])
def test_expected_lowering_and_new_determinants_match_a_simulation_of_the_draws(spin_completion):
    rng = np.random.default_rng(3)
    size = 40
    configurations = np.repeat(np.arange(size // 2), 2) if spin_completion else None
    previous = np.zeros(size, dtype=bool)
    previous[[0, 1, 10, 11]] = True
    outside = ~previous
    lowering = kernel.first_order_lowering(rng.normal(size=size) * .1, rng.uniform(1, 3, size=size), 0.0, outside)
    assert (lowering[outside] < 0).all() and (lowering[previous] == 0).all()
    states = [(np.arange(0, 20), rng.dirichlet(np.ones(20)), 15), (np.arange(20, 40, 2), rng.dirichlet(np.ones(10)), 4)]
    inclusion = kernel.inclusion_probabilities(states, size, configurations)
    lowered, counts = [], []
    for _ in range(20000):
        new = np.zeros(size, dtype=bool)
        for addresses, probabilities, shots in states:
            new[addresses[rng.choice(len(addresses), size=shots, p=probabilities)]] = True
        if spin_completion:
            new = np.isin(configurations, configurations[new])
        new &= outside
        lowered.append(lowering[new].sum())
        counts.append(new.sum())
    result = kernel.expected_round_energy(energy_before=0.0, energy_after=-1.0, lowering=lowering, inclusion=inclusion,
                                          outside=outside, new=new, configurations=configurations)
    assert result['expected_first_order_lowering'] == pytest.approx(np.mean(lowered), abs=4 * np.std(lowered) / np.sqrt(len(lowered)))
    assert result['expected_new_determinants'] == pytest.approx(np.mean(counts), abs=4 * np.std(counts) / np.sqrt(len(counts)))
    assert result['first_order_sd'] >= .95 * np.std(lowered)       # independent configurations: never below the true spread
    assert result['expected_energy'] == pytest.approx(-1.0 + result['expected_first_order_lowering'] - lowering[new].sum())
    assert result['new_determinants_without_probability'] == 0
    with pytest.raises(ValueError, match='previous bag'):
        kernel.expected_round_energy(energy_before=0.0, energy_after=-1.0, lowering=lowering, inclusion=inclusion,
                                     outside=outside, new=previous, configurations=configurations)


RERUN_CELL = os.path.join(ROOT, 'experiments', 'N2_14o_sweep_final_improved_supercharged_end_to_end_2026-11-18',
                          'n2_14o_window0-13_final_improved_supercharged_end_to_end_HF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20_spin_'
                          'admission_Dres_1e-6_states_built_at_admission', '2.50', 'replicate_1', 'en', 'Results_2.50A_stretch')


ROUNDS = 5


@pytest.mark.long
def test_rebuilt_states_of_a_real_run_give_its_new_determinants():
    """N2 (10e,14o) 2.50 A, 1e7 shots, R = 5, psi_0 angles capped at pi/5: the states rebuilt from the caches reproduce the round's draws."""
    # the folder also holds other budgets' reruns (seed 1 at 1e8 since 2026-10-25): every file is picked by its shots
    files = glob.glob(os.path.join(RERUN_CELL, f'round_psi0_*_shots10000000_*rounds{ROUNDS}_*.npz'))
    records = [r for path in glob.glob(os.path.join(RERUN_CELL, 'param_sweep_results*sampleonly*.jsonl')) for r in map(json.loads, open(path))
               if r['config']['adaptive_n_rounds'] == ROUNDS and r['config']['shots'] == 10_000_000]
    if len(files) != 1 or len(records) != 1:
        pytest.skip('the 2026-11-18 N2 14o run is not on disk')
    from sqdlab.ucsf_states import RunStates
    config = records[0]['config']
    if not os.path.isdir(config['cache_dir']):
        pytest.skip('the run\'s UCSF cache is not on disk')
    exported = np.load(files[0])
    history = pd.read_csv(os.path.join(RERUN_CELL, os.path.basename(files[0]).replace('round_psi0_', 'round_history_', 1).replace('.npz', '.csv')))
    run_states = RunStates(config)
    states = run_states.round_states(exported, history)           # raises on any cache miss: the rebuild inputs are the run's bit for bit
    assert run_states.builder is not None and run_states.enrich_between_rounds
    hamiltonian = kernel.FullSpaceHamiltonian.from_fcidump(str(exported['fcidump']), (5, 5))
    addresses = kernel.string_addresses(exported['alpha_strings'], exported['beta_strings'], 14, (5, 5))
    configurations = kernel.configuration_index(14, (5, 5))
    for k, r in enumerate(exported['round'][1:], start=1):
        before, after = exported['bag_size'][k - 1], exported['bag_size'][k]
        shots = dict(zip(map(str, exported[f'active_uids_round{r}']), exported[f'active_shots_round{r}']))
        funded = []
        for uid, state in states[r].items():
            a, b = kernel.occupation_strings(np.array([np.asarray(o) for o in state[0]]))
            p = np.abs(np.asarray(state[2], dtype=float)) ** 2
            funded.append((kernel.string_addresses(a, b, 14, (5, 5)), p / p.sum(), int(shots[uid])))
        inclusion = kernel.inclusion_probabilities(funded, hamiltonian.size, configurations)
        outside = np.ones(hamiltonian.size, dtype=bool)
        outside[addresses[:before]] = False
        new = np.zeros(hamiltonian.size, dtype=bool)
        new[addresses[before:after]] = True
        result = kernel.expected_round_energy(energy_before=0.0, energy_after=0.0, lowering=np.zeros(hamiltonian.size), inclusion=inclusion,
                                              outside=outside, new=new, configurations=configurations)
        assert result['new_determinants_without_probability'] == 0
        assert abs(result['realized_new_determinants'] - result['expected_new_determinants']) < 3 * result['new_determinants_sd']


# --- Preparation fidelity


def test_two_equally_drawn_disjoint_halves_of_the_target():
    rng = np.random.default_rng(5)
    phi1, phi2 = rng.standard_normal(3), rng.standard_normal(4)
    phi1, phi2 = phi1 / np.linalg.norm(phi1), phi2 / np.linalg.norm(phi2)
    target = np.zeros(10)
    target[[0, 2, 4]], target[[5, 6, 8, 9]] = phi1 / np.sqrt(2), phi2 / np.sqrt(2)
    result = kernel.preparation_quality([(np.array([0, 2, 4]), phi1, 500), (np.array([5, 6, 8, 9]), -phi2, 500)], target)
    assert result['preparation_fidelity'] == pytest.approx(.5, abs=1e-14)
    assert result['distribution_fidelity'] == pytest.approx(1, abs=1e-14)
    assert (result['distribution_support'], result['fci_weight_on_support']) == (7, pytest.approx(1))


# --- No pooling across settings


def runs(methods=('en',), shots=(10000, 100000), replicates=5, **fixed):
    """One system, ``methods`` at ``shots``; the error falls with shots. ``fixed`` sets knob columns."""
    rows = []
    for method in methods:
        for shot in shots:
            for rep in range(1, replicates + 1):
                row = dict.fromkeys(RUN_COLUMNS, np.nan)
                row.update(condition='c', group='g', system='s', frame='F', method=method, rounds=3, replicate=rep, seed=rep, shots=shot,
                           pp_rot='none', senset='0-2', kind='full', E_before=-10 + np.exp(.1 * rep) / shot, S2_before=0., dim=100,
                           t_total=1., t_sample_total=np.nan)
                rows.append({**row, **fixed})
    return attach_errors(pd.DataFrame(rows), {'s': SimpleNamespace(energy=-10.)})


def test_summaries_refuse_to_pool_settings_that_vary_inside_a_cell():
    frame = pd.concat([runs(beta=0.), runs(beta=1.)], ignore_index=True)
    keys = ['system', 'shots']
    assert unpooled_knobs(frame, keys) == ['beta']
    with pytest.raises(ValueError, match="beta"):
        summarize_cells(frame, keys)
    assert len(summarize_cells(select(frame, {'beta': 0.}), keys)) == 2
    assert len(summarize_cells(frame, [*keys, 'beta'])) == 4


# --- Pairs need both seeds


def data():
    rows = []
    for method in ('uniform', 'en'):
        for rep in range(1, 6):
            for shots in (10000, 100000):
                row = dict.fromkeys(RUN_COLUMNS, np.nan)
                row.update(condition='synthetic', group='fe2s2', system='fe2s2', frame='CASSCF', method=method,
                           replicate=rep, seed=rep, shots=shots, pp_rot='none', senset='0-2-4-6-8-10', kind='full',
                           E_before=-10 + np.exp(.1 * rep) / shots * (2 if method == 'uniform' else 1),
                           S2_before=0., dim=100, t_total=rep + shots / 1000, t_sample_total=np.nan)
                rows.append(row)
    refs = {'fe2s2': SimpleNamespace(energy=-10.)}
    return attach_errors(pd.DataFrame(rows), refs), refs


@pytest.mark.long
def test_missing_seeds_do_not_establish_pairs(tmp_path):
    frame, _ = data()
    frame['seed'] = np.nan
    study = replace(load_study_or_skip('studies/old_adhoc_and_neg/fe2s2.toml'), sections={'ablation': [
        {'name': 'method', 'factor': 'method', 'reference': 'uniform', 'levels': ['uniform', 'en']}]})
    result = ablate.run(study, frame, output_dir=tmp_path)
    pair = result[result.test == 'paired_wilcoxon'].iloc[0]
    assert pair['n'] == 0 and pair.matched_cells == 0
    assert pair.rows_missing_pair_seed == len(frame)


# --- Baseline curves


_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


FIXTURE = os.path.join(_ROOT, "test_suite", "data", "baseline_runs_fixture.csv")


EXACT = {"1.10": -109.1, "fe2s2": -116.6}


def _study(curves, reps=(3,), systems=("1.10", "fe2s2")):
    return SimpleNamespace(sections={"rounds_decided_during_the_run": {"benchmark_curves": dict(curves)},
                                     "benchmark": {"ucj": {"curve": {"reps": list(reps), "split_spins": [True]}}}},
                           systems={s: None for s in systems})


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


# --- Factorial verdicts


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
