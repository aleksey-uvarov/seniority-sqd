"""sqdlab.config / load / references / inventory on synthetic experiment directories."""
import json
import os
import stat
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
from test_suite.study_data import load_study_or_skip
import pandas as pd
import pytest

from sqdlab import references
from sqdlab.columns import CELL, RUN_COLUMNS
from sqdlab.config import ConfigError, load_study
from sqdlab.inventory import md_table, publish, run as run_inventory, zero_variance_cells
from sqdlab.layout import REPO_ROOT
from sqdlab.load import LoadReport, load_runs, load_ucj
from sqdlab.references import FciResult, ReferenceEnergyError, attach_errors, system_reference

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
        record(cfg(**PP, read_from="/elsewhere/sampled_ORPHAN.txt"), energy=-116.4),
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


def test_unlisted_fcidump_is_placed_by_its_integrals(sweep: Path) -> None:
    """A record naming a copy of a frame's FCIDUMP under another path joins that frame."""
    base = sweep / "sweep" / "all_sectors" / "replicate_2" / "en" / "Results_unknown_stretch"
    copy = sweep / "copy_FCIDUMP"
    copy.write_bytes((REPO_ROOT / FCIDUMP).read_bytes())
    write_jsonl(base / "x_full_scoreren_2026090300.jsonl",
                [record(cfg(**PP, input_molecule=str(copy), read_from="z.txt"), energy=-116.5)],
                datetime(2026, 9, 3, 0, 30, tzinfo=UTC))
    runs, _, _ = load_runs(load_study(write_study(sweep)))
    row = runs[runs["replicate"] == 2].iloc[0]
    assert (row["system"], row["frame"]) == ("fe", "canonical")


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


ANALYSIS = """
[benchmark]
label = "x"
[benchmark.qsense]
condition = "cond"
method = "en"
[[ablation]]
name = "rounds_en"
factor = "rounds"
reference = 3
levels = [3, 9]
blocks = ["system"]
"""


def test_analysis_sections_are_validated(tmp_path: Path) -> None:
    assert load_study(write_study(tmp_path, ANALYSIS)).sections["benchmark"]["label"] == "x"
    for old, new, message in (('label = "x"', 'lable = "x"', "unknown key"),
                              ('method = "en"', 'methd = "en"', "unknown column"),
                              ('condition = "cond"', 'experiment = "nope"', "matches 0 experiments"),
                              ('factor = "rounds"', 'factor = "round"', "unknown column"),
                              ('blocks = ["system"]', 'blocks = ["sytem"]', "unknown column"),
                              ('levels = [3, 9]', 'levels = [9, 12]', "reference"),
                              ('name = "rounds_en"', 'name = "a/b"', "file-name safe"),
                              ('name = "rounds_en"', 'nme = "rounds_en"', "missing key")):
        with pytest.raises(ConfigError, match=message):
            load_study(write_study(tmp_path, ANALYSIS.replace(old, new)))
    hci = '[benchmark.hci]\nframes = ["canonical"]\neps = [0.1]\n'
    load_study(write_study(tmp_path, ANALYSIS + hci))
    for old, new, message in (('frames = ["canonical"]', 'frames = ["nope"]', "not frames of any system"),
                              ('eps = [0.1]', 'epss = [0.1]', "missing key"),
                              ('eps = [0.1]', 'eps = [0.1]\nseeds = ["xx"]', "seeds"),
                              ('eps = [0.1]', 'eps = { hf = [0.1], xx = [0.2] }', "one such list per seed"),
                              ('eps = [0.1]', 'eps = { hf = [] }', "one such list per seed"),
                              ('eps = [0.1]', 'eps = [0.1]\nlines = "no"', "lines")):
        with pytest.raises(ConfigError, match=message):
            load_study(write_study(tmp_path, ANALYSIS + hci.replace(old, new)))
    # 2026-10-27 (owner, the Fe2S2 dense grid): one threshold list per seed; a single list still serves every seed (same cache identity)
    from sqdlab.baselines import seed_thresholds
    per_seed = load_study(write_study(tmp_path, ANALYSIS + hci.replace('eps = [0.1]', 'lines = false\neps = { hf = [0.1, 0.05], af = [0.2] }')))
    settings = per_seed.sections["benchmark"]["hci"]
    assert seed_thresholds(settings, "hf") == [0.1, 0.05] and seed_thresholds(settings, "af") == [0.2]
    assert seed_thresholds({"eps": [0.1]}, "af") == [0.1] and seed_thresholds({"eps": {"hf": [0.1]}}, "af") == []


def test_power_section_is_validated(tmp_path: Path) -> None:
    good = ('[power]\nfilter = { system = "fe", window = 1, angles = ["en-csf", "mp2"] }\n'
            'pp_rot = ["analytical_max20", "none"]\nlevels = { scorer = 5, rounds = 2, angles = 3 }\n')
    assert load_study(write_study(tmp_path, good)).sections["power"]["levels"]["angles"] == 3
    for old, new, message in (("filter = {", "filtr = {", "missing key"),
                              ("pp_rot = [", "pp_rott = [", "unknown key"),
                              ("window = 1", "windw = 1", "unknown column"),
                              ('pp_rot = ["analytical_max20", "none"]', "pp_rot = []", "most preferred first"),
                              ("angles = 3", "angle = 3", "missing key"),
                              ("angles = 3", "angles = 0", "number of levels")):
        with pytest.raises(ConfigError, match=message):
            load_study(write_study(tmp_path, good.replace(old, new)))
    for path in ("studies/old_adhoc_and_neg/n2.toml", "studies/old_adhoc_and_neg/fe2s2.toml"):
        assert "power" in load_study_or_skip(path).sections


def test_generated_experiment_not_run_yet_is_reported(tmp_path: Path) -> None:
    study = load_study(write_study(tmp_path, GENERATED.format(knobs='shots = [10], angles = "mp2"', post="")))
    runs, _, report = load_runs(study)
    assert runs.empty and report.counts[("t_fe_canonical_angles-mp2_shots10", "not_run_yet")] == 1


def _ucj_csv(tmp_path: Path, rows: pd.DataFrame, tail: str = "") -> None:
    target = tmp_path / "ucj" / "replicate_4" / "Results_unknown_stretch"
    target.mkdir(parents=True, exist_ok=True)
    (target / "standard_sqd_results_fe2s2_10e10o_FCIDUMP.csv").write_text(rows.to_csv(index=False) + tail)


UCJ_ROWS = pd.DataFrame({
    "molecule": ["fe2s2_10e10o_FCIDUMP"] * 3 + ["other_FCIDUMP"], "stretch_distance": ["unknown"] * 4,
    "shots": [1000] * 4, "reps": [3] * 4, "split_spins": ["False", "True", "False", "False"],
    "seed": [1, 2, 3, 4], "replicate": [np.nan] * 4, "E": [-116.4, -116.45, np.nan, -1.0],
    "SDs_pre_split": [np.nan, 50, np.nan, 1], "SDs_final": [40, 900, 1, 1],
    "status": ["success"] * 4, "execution_time": [1.0, 1.0, np.nan, 1.0]})


def test_load_ucj_resolves_systems_and_drops_incomplete_rows(tmp_path: Path) -> None:
    study = load_study(write_study(tmp_path))
    _ucj_csv(tmp_path, UCJ_ROWS, tail="fe2s2_10e10o_FCIDUMP,unknown,1000,3,False,5,,-116.")   # torn last row
    ucj = load_ucj(study)
    assert list(ucj["E_before"]) == [-116.4, -116.45] and set(ucj["replicate"]) == {4}
    assert list(ucj["split_spins"]) == [False, True] and list(ucj["dim_sampled"]) == [40, 50]
    assert (ucj["system"] == "fe").all() and (ucj["pp_rot"] == "none").all() and (ucj["source"] == "ucj").all()
    assert ucj['tol'].isna().all()  # Old CSVs do not declare a solver tolerance.
    _ucj_csv(tmp_path, UCJ_ROWS.assign(eigensolver_tol=1e-8))
    assert (load_ucj(study)['tol'] == 1e-8).all()
    _ucj_csv(tmp_path, UCJ_ROWS.iloc[0:0])
    (tmp_path / "ucj" / "replicate_4" / "Results_unknown_stretch" / "standard_sqd_results_fe2s2_10e10o_FCIDUMP.csv").write_text("")
    assert load_ucj(study).empty                                   # empty file: reported, not a crash


def test_load_ucj_reads_pooled_strings_and_a_record_without_the_field_is_unpooled(tmp_path: Path) -> None:
    study = load_study(write_study(tmp_path))
    _ucj_csv(tmp_path, UCJ_ROWS)                                  # every record before 2026-11-25: no pool_alpha_and_beta_strings field
    assert list(load_ucj(study)["pool_alpha_and_beta_strings"]) == [False, False]
    _ucj_csv(tmp_path, UCJ_ROWS.assign(pool_alpha_and_beta_strings=["False", "True", "False", "False"]))
    assert list(load_ucj(study)["pool_alpha_and_beta_strings"]) == [False, True]
    report = LoadReport()                                         # pooled without split spins: not a record the driver writes
    _ucj_csv(tmp_path, UCJ_ROWS.assign(pool_alpha_and_beta_strings=["True", "True", "False", "False"]))
    assert list(load_ucj(study, report)["split_spins"]) == [True]


def test_ucj_separate_invocations_keep_study_replicates(tmp_path: Path) -> None:
    from sqdlab.diagnose import replicate_values
    study = load_study(write_study(tmp_path))
    one = UCJ_ROWS.iloc[:1].assign(replicate=1, seed=41)
    _ucj_csv(tmp_path, one)
    other = tmp_path / 'ucj' / 'replicate_5' / 'Results_unknown_stretch'
    other.mkdir(parents=True)
    one.assign(seed=51, E=-116.3).to_csv(other/'standard_sqd_results_fe2s2_10e10o_FCIDUMP.csv', index=False)
    rows = load_ucj(study)
    assert set(rows.replicate) == {4, 5}
    assert len(replicate_values(rows, 'E_before')) == 2


@pytest.mark.parametrize("cut", ["mid_field", "after_inner_newline"])
def test_ucj_torn_multiline_tail_keeps_earlier_rows(tmp_path: Path, cut: str) -> None:
    study = load_study(write_study(tmp_path))
    rows = UCJ_ROWS.iloc[:2].copy()
    rows.insert(list(rows.columns).index("E"), "stderr", ["line one\nline two", "a\nb\nc"])  # mid-row, as on disk
    text = rows.to_csv(index=False)
    last = text.rindex("fe2s2_10e10o_FCIDUMP")
    tail = text[last:]
    cut_at = tail.index("\n", tail.index('"')) + 1 if cut == "after_inner_newline" else tail.index('"') + 3
    target = tmp_path / "ucj" / "replicate_4" / "Results_unknown_stretch"
    target.mkdir(parents=True, exist_ok=True)
    (target / "standard_sqd_results_fe2s2_10e10o_FCIDUMP.csv").write_text(text[:last] + tail[:cut_at])
    report = LoadReport()
    ucj = load_ucj(study, report)
    assert list(ucj["E_before"]) == [-116.4] and ucj["line"].iloc[0] == 2
    assert report.counts[("ucj", "torn_tail")] >= 1


def test_ucj_names_shared_by_two_systems_are_a_config_error(tmp_path: Path) -> None:
    n2 = "hamiltonians/N2_at_different_stretch_distances/10o/{}/n2_1_10_ccpvdz_10o10e_FCIDUMP"
    (tmp_path / "ucj").mkdir()
    toml = tmp_path / "clash.toml"
    toml.write_text(f"""
[study]
name = "t"
label = "t"
[systems.a]
label = "a"
nelec = [5, 5]
frames = {{ hf = "{n2.format('minimal_examples')}" }}
[systems.b]
label = "b"
nelec = [5, 5]
frames = {{ hf = "{n2.format('minimal_examples_no_cheating_orbenes')}" }}
[[experiment]]
dir = "{tmp_path / 'ucj'}"
generate = false
driver = "ucj"
frame = "hf"
""")
    with pytest.raises(ConfigError, match="shared by several systems"):
        load_ucj(load_study(toml))


def test_inventory_publishes_a_complete_readable_report(sweep: Path) -> None:
    study = load_study(write_study(sweep))
    run_inventory(study, fci=False, legacy=False)
    text = run_inventory(study, fci=False, legacy=False)            # second run replaces the first
    out = sweep / "out" / "inventory"
    assert out.is_symlink() and (out / "runs.csv").exists() and "## Coverage" in text and "data loaded" in text
    assert "later fix changed" not in text                         # legacy tagging skipped
    assert len(list((sweep / "out").glob(".inventory.v*"))) == 1
    assert stat.S_IMODE(os.stat(out).st_mode) & 0o055, "report must be readable by others"
    issues = pd.read_csv(out / "issues.csv")
    assert {"orphan_pp", "unparseable_line"} <= set(issues["event"])
    plain = sweep / "out" / "plain"
    plain.mkdir()
    publish(plain, {"a.csv": pd.DataFrame({"x": [1]})}, snapshot_ns=1)   # an old real directory is migrated
    assert plain.is_symlink() and (plain / "a.csv").exists()


def test_publish_never_moves_back_in_time(tmp_path: Path) -> None:
    target = tmp_path / "report"
    assert publish(target, {"a.md": "new"}, snapshot_ns=200)
    assert not publish(target, {"a.md": "old"}, snapshot_ns=100)          # a slower, older load
    assert (target / "a.md").read_text() == "new"
    for ns in (300, 400, 500, 600):
        assert publish(target, {"a.md": str(ns)}, snapshot_ns=ns)
    kept = sorted(p.name for p in tmp_path.glob(".report.v*"))
    assert kept == [".report.v600"] and (target / "a.md").read_text() == "600"


def test_sample_only_experiments_still_publish_their_samples(sweep: Path) -> None:
    pp_dir = sweep / "sweep" / "all_sectors" / "replicate_1" / "en" / "Results_unknown_stretch"
    for jsonl in list(pp_dir.rglob("*_full_*.jsonl")):
        jsonl.unlink()
    run_inventory(load_study(write_study(sweep)), fci=False)
    assert len(pd.read_csv(sweep / "out" / "inventory" / "samples.csv")) == 2


def test_md_table_escapes_pipes_and_newlines() -> None:
    table = md_table(pd.DataFrame({"a": ["x | y\nz"], "b": [np.nan]}))
    assert "x \\| y z" in table and table.count("|") == 3 * 3 + 1


def test_zero_variance_tolerates_float_jitter_and_flags_spin() -> None:
    base = {"condition": "c", "system": "s", "frame": "f", "group": "g", "method": "en", "senset": "8-10",
            "shots": 10, "dim": 100.0}
    rows = [{**{c: None for c in CELL}, **base, "E_before": -116.5000000005 + d, "S2": s2}
            for d, s2 in ((0.0, 30.0), (1e-12, 30.0))]
    table = zero_variance_cells(pd.DataFrame(rows))
    assert len(table) == 1 and "high-spin" in table["diagnosis"].iloc[0]
    rows = [{**r, "S2": np.nan} for r in rows]
    assert "spin unknown" in zero_variance_cells(pd.DataFrame(rows))["diagnosis"].iloc[0]


def test_frame_disagreement_is_an_error(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    study = load_study(write_study(tmp_path))
    energies = {FCIDUMP: -116.5, OTHER_FRAME: -116.49}
    monkeypatch.setattr(references, "fci_reference",
                        lambda path, nelec, spin, cache: FciResult(energies[path], 0.0, "x", Path("x")))
    with pytest.raises(ReferenceEnergyError, match="not the same Hamiltonian"):
        system_reference(study.systems["fe"], tmp_path)
    energies[OTHER_FRAME] = -116.5 + 1e-11
    assert system_reference(study.systems["fe"], tmp_path).energy == -116.5


def test_files_of_one_frame_must_hold_the_same_integrals(tmp_path: Path) -> None:
    """The 20260805 CASSCF dump belongs to the CASSCF frame; the reopt basis does not."""
    casscf = "hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_FCIDUMP_20260827"
    same = "hamiltonians/Fe2S2/FFP/fe2s2_10e10o_casscf_FCIDUMP_20260805"
    assert references.integral_difference(casscf, same) < references.INTEGRAL_AGREEMENT
    system = references.System("fe", "Fe", (5, 5), 0, {"CASSCF": (casscf, OTHER_FRAME)}, None, "fe")
    with pytest.raises(ReferenceEnergyError, match="it is another frame"):
        references.check_frame_files(system)
    two = references.System("fe", "Fe", (5, 5), 0, {"a": (casscf,), "b": (same,), "c": (OTHER_FRAME,)}, None, "fe")
    assert references.duplicate_frames(two) == [("a", "b")]


def test_corrupt_fci_cache_is_recomputed(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    calls = []
    monkeypatch.setattr(references, "_solve",
                        lambda path, nelec, spin: calls.append(path) or (-1.0, 0.0, np.zeros((2, 2)), references.SOLVER_TAG))
    first = references.fci_reference(FCIDUMP, (5, 5), 0, tmp_path)
    first.cache_path.write_bytes(b"not a zip")
    second = references.fci_reference(FCIDUMP, (5, 5), 0, tmp_path)
    assert len(calls) == 2 and second.energy == -1.0 and second.civec().shape == (2, 2)
    assert stat.S_IMODE(os.stat(second.cache_path).st_mode) & 0o044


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


def test_h2o_legacy_layout_loads_and_every_experiment_gets_one_raw_table(tmp_path: Path) -> None:
    from sqdlab import raw
    study = load_study_or_skip('studies/old_adhoc_and_neg/h2o.toml')
    runs, samples, _ = load_runs(study)
    ucj = load_ucj(study)
    assert len(runs) == 7488 and set(runs.system) == {'0.96', '1.44', '1.92'} and set(runs.group) == {'0.96A', '1.44A', '1.92A'}
    written = raw.write(runs, samples, ucj, tmp_path)
    assert sorted(written) == sorted(['H2O_compare_all', 'SQD'])
    files = sorted((tmp_path / 'raw').glob('*.csv'))
    assert [f.stem for f in files] == ['H2O_compare_all', 'SQD']
    assert sum(len(pd.read_csv(f, low_memory=False)) for f in files) == len(runs) + len(samples) + len(ucj)


def test_large_spaces_use_the_matrix_free_solver_and_agree_with_pyci_where_both_run(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Above MATRIX_FREE_MIN_DETS the reference comes from PySCF's direct_spin1 (PyCI's explicit Hamiltonian needs >100 GB at 4M determinants); the
    two solvers must give the same energy, and the cache is read back under either solver tag."""
    pytest.importorskip("pyci")
    path = ("hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes/n2_1_10_ccpvdz_10o10e_FCIDUMP")
    pyci_result = references.fci_reference(path, (5, 5), 0, tmp_path / "pyci")
    monkeypatch.setattr(references, "MATRIX_FREE_MIN_DETS", 1000)          # 63,504 determinants now count as large
    free = references.fci_reference(path, (5, 5), 0, tmp_path / "free")
    assert free.energy == pytest.approx(pyci_result.energy, abs=1e-9) and abs(free.s2) < 1e-8
    assert free.civec().shape == (252, 252) and references.fci_reference(path, (5, 5), 0, tmp_path / "free").cache_path == free.cache_path
