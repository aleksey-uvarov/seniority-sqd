"""sqdlab.layout: path conventions shared by the loader and the orchestrator."""
from datetime import datetime, timezone
from pathlib import Path

import pytest

from sqdlab.layout import (REPO_ROOT, locate, parse_round_file, replicate_of, repo_relative, results_tag,
                           run_tag_start, walk_files)

FCIDUMP_NAMES = ["n2_1_10_ccpvdz_10o10e_FCIDUMP", "n2_2_50_ccpvdz_10o10e_FCIDUMP",
                 "fe2s2_10e10o_casscf_FCIDUMP_20260827",
                 "n2_1_50_10o10e_local_seniority_NC_dmrg_bd100_analytic_fixed_attempt5_rotated_FCIDUMP",
                 "fe2s2_10e10o_FCIDUMP"]


def test_results_tag_matches_driver():
    from experiments.parameter_sweep_naive_grid_search import extract_stretch_distance
    for name in FCIDUMP_NAMES:
        assert results_tag(Path(name)) == extract_stretch_distance(Path(name)), name


def test_angle_reference_determinant_does_not_claim_a_round_filename_token():
    from sqdlab.registry import KNOBS, in_round_stem
    assert not in_round_stem(KNOBS['theta_ref_determinant'], 'en')
    name = ('round_history_fe2s2_10e10o_casscf_FCIDUMP_csf0-9_ucsf0-9_sen10_shotsbmax1000'
            '_uniform_adaptive_scoreren_expl0.0_adapt1.0_roundsdE1e-12_tol1e-08_enrichrounds_spinS0_noqsenseamp.csv')
    parsed = parse_round_file(name)
    assert parsed is not None and parsed['method'] == 'en'


def test_locate_sample_pp_and_regenerated_pp(tmp_path):
    base = tmp_path / "n2_1_10" / "replicate_3" / "en" / "Results_1.10A_stretch"
    sample = locate(tmp_path, base / "a.jsonl")
    pp = locate(tmp_path, base / "Results_1.10A_stretch" / "b.jsonl")
    regen = locate(tmp_path, base / "pp_v2" / "Results_1.10A_stretch" / "c.jsonl")
    assert (sample.group, sample.replicate, sample.method_dir, sample.results_tag) == ("n2_1_10", 3, "en", "1.10A")
    assert pp.pp_label is None and regen.pp_label == "v2"
    assert locate(tmp_path, tmp_path / "n2_1_10" / "a.jsonl") is None
    assert locate(tmp_path, base / "stray_dir" / "d.jsonl") is None


UTC = timezone.utc
TAG = datetime(2026, 9, 14, 2, tzinfo=UTC)


def test_report_commands_cannot_publish_concurrently(tmp_path):
    from sqdlab.layout import report_lock
    with report_lock(tmp_path):
        with pytest.raises(RuntimeError,match='Another analysis command'):
            with report_lock(tmp_path):pass
    with report_lock(tmp_path):pass


def test_run_tag_start() -> None:
    assert run_tag_start(Path("x_full_scoreren_2026091402.jsonl"), UTC) == TAG
    assert run_tag_start(Path("results.jsonl"), UTC) is None
    assert run_tag_start(Path("x_2026139902.jsonl"), UTC) is None   # month 13


def test_repo_relative_handles_cluster_worktree_and_local_paths():
    assert repo_relative("/workspace/hamiltonians/Fe2S2/x_FCIDUMP") == "hamiltonians/Fe2S2/x_FCIDUMP"
    local = REPO_ROOT / "hamiltonians" / "Fe2S2" / "fe2s2_10e10o_FCIDUMP"
    assert repo_relative(local) == "hamiltonians/Fe2S2/fe2s2_10e10o_FCIDUMP"
    worktree = REPO_ROOT / ".claude" / "worktrees" / "wt-1" / "hamiltonians" / "Fe2S2" / "x_FCIDUMP"
    assert repo_relative(worktree) == "hamiltonians/Fe2S2/x_FCIDUMP"
    assert repo_relative("../hamiltonians/Fe2S2/x_FCIDUMP") == "hamiltonians/Fe2S2/x_FCIDUMP"
    assert repo_relative("/tmp/elsewhere/x") == "/tmp/elsewhere/x"
    sibling = "/Users/someone/repos/seniority-sqd-feature/experiments/N2_sweep/ucsf_cache"     # a sibling worktree whose data was moved here
    assert repo_relative(sibling) == "experiments/N2_sweep/ucsf_cache"
    assert repo_relative("experiments/N2_sweep/ucsf_cache") == "experiments/N2_sweep/ucsf_cache"
    assert replicate_of(Path("a/replicate_2/b/replicate_4/c.csv")) == 4 and replicate_of(Path("a/b.csv")) is None


def test_walk_files_excludes_and_reports(tmp_path):
    (tmp_path / "keep").mkdir()
    (tmp_path / "old_STALE_x").mkdir()
    for p in (tmp_path / "keep" / "a.jsonl", tmp_path / "old_STALE_x" / "b.jsonl", tmp_path / "c.txt"):
        p.write_text("")
    events = []
    found = list(walk_files(tmp_path, (".jsonl",), ("_STALE_",), lambda e, d: events.append(e)))
    assert found == [tmp_path / "keep" / "a.jsonl"] and events == ["excluded_dir"]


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


def test_every_stem_group_is_in_the_round_file_regex() -> None:
    from sqdlab.layout import ROUND_FILE
    from sqdlab.registry import KNOBS
    assert {k.stem.group for k in KNOBS.values() if k.stem} <= set(ROUND_FILE.groupindex)
    parsed = parse_round_file("shot_allocation_x_csf0-9_ucsf0-9_sen6_shots10000_exp_g-11.1.txt")
    assert parsed["prior"] == "exp" and parsed["tol"] is None


def test_every_round_file_on_disk_parses():
    names = [p.name for root in ("experiments/N2_sweep", "experiments/Fe2S2_sweep")
             for kind in ("round_history", "round_summary", "shot_allocation")
             for p in (REPO_ROOT / root).rglob(f"{kind}_*")]
    if not names:
        pytest.skip("no sweep data checked out")
    unparsed = [n for n in names if parse_round_file(n) is None]
    assert not unparsed, unparsed[:5]


def test_locate_infers_the_group_of_older_layouts_from_the_results_tag():
    root = Path('/x/experiments/H2O_compare_all')
    found = locate(root, root / 'replicate_2' / 'en_bandit_loo' / 'Results_1.44A_stretch' / 'param_sweep_results_h2o.jsonl')
    assert (found.group, found.replicate, found.method_dir, found.results_tag, found.pp_label) == ('1.44A', 2, 'en_bandit_loo', '1.44A', None)
    current = locate(root, root / 'n2_1_10' / 'replicate_1' / 'en' / 'Results_1.10A_stretch' / 'x.jsonl')
    assert current.group == 'n2_1_10' and current.replicate == 1
    assert locate(root, root / 'replicate_1' / 'Results_1.44A_stretch' / 'x.jsonl') is None       # no method level
