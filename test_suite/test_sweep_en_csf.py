"""
test_suite/test_sweep_en_csf.py
-------------------------------
First test coverage for experiments/parameter_sweep_naive_grid_search.py,
added alongside the "en-csf" pair-amplitude source.

Everything here is subprocess-free and molecule-free where possible: the goal
is to verify CONFIG PLUMBING, not chemistry. run_single_experiment is
exercised by monkeypatching subprocess.run to capture the argv it builds, so
main.py is never launched and no FCIDUMP is diagonalised.
"""

import os
import sys

import pytest

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_EXPERIMENTS = os.path.join(_ROOT, "experiments")
for _p in (_ROOT, _EXPERIMENTS):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import parameter_sweep_naive_grid_search as sw  # noqa: E402


# --------------------------------------------------------------------------
# Value acceptance
# --------------------------------------------------------------------------

def test_parse_str_list_accepts_en_csf():
    assert sw.parse_str_list("mp2,en,en-csf", choices=("mp2", "en", "en-csf")) == \
        ["mp2", "en", "en-csf"]


def test_parse_str_list_still_rejects_unknown_sources():
    with pytest.raises(ValueError):
        sw.parse_str_list("mp2,bogus", choices=("mp2", "en", "en-csf"))


# --------------------------------------------------------------------------
# Grid shaping
# --------------------------------------------------------------------------

class _Args:
    """Minimal stand-in for the parsed argparse namespace."""
    def __init__(self, **kw):
        defaults = dict(
            lowest_mo_ucsf="0", highest_mo_ucsf="5", lowest_mo_csf="0",
            highest_mo_csf="5", csf_active_spaces=None, seniorities_sets=None,
            max_seniority="6", shots="1000", mp2_ampld_thrsh="0.0",
            enrich_samples="false", split_spins="false", avo="false",
            pair_amplitude_source="mp2", theta_ref_seniority=None, seed=None,
            no_pairs=False, nparal=1, sample_only=False,
            adaptive_sampling="false", rotate_orbitals="false",
        )
        defaults.update(kw)
        for k, v in defaults.items():
            setattr(self, k, v)


@pytest.mark.parametrize("sample_only", [False, True])
def test_theta_ref_seniority_is_absent_from_mp2_grids(sample_only):
    """It must not become a grid dimension unless en-csf is actually swept, or
    every mp2/en config gets multiplied into byte-identical duplicates."""
    pr = sw.build_param_ranges_from_args(
        _Args(pair_amplitude_source="mp2", theta_ref_seniority="4,6",
              sample_only=sample_only), n_orbitals=6)
    assert "theta_ref_seniority" not in pr


@pytest.mark.parametrize("sample_only", [False, True])
def test_theta_ref_seniority_enters_the_grid_for_en_csf(sample_only):
    pr = sw.build_param_ranges_from_args(
        _Args(pair_amplitude_source="mp2,en-csf", theta_ref_seniority="4,6",
              sample_only=sample_only), n_orbitals=6)
    assert pr["theta_ref_seniority"] == [4, 6]


def test_auto_theta_ref_seniority_parses_to_none():
    pr = sw.build_param_ranges_from_args(
        _Args(pair_amplitude_source="en-csf", theta_ref_seniority="auto"),
        n_orbitals=6)
    assert pr["theta_ref_seniority"] == [None]


def _grid_ranges(source, trefs):
    return {
        "csf_active_space": [(0, 5)], "lowest_mo_ucsf": [0],
        "highest_mo_ucsf": [5], "max_seniority": [6], "shots": [1000],
        "mp2_ampld_thrsh": [0.0], "no_pairs": [False],
        "enrich_samples": [False], "avo": [False],
        "pair_amplitude_source": [source], "split_spins": [False],
        "seed": [None], "nparal": [1], "theta_ref_seniority": trefs,
    }


@pytest.fixture(scope="module")
def molecule(tmp_path_factory):
    """A real FCIDUMP, only so read_molecule_info/path resolution succeed."""
    from pyscf import gto, scf, ao2mo, tools
    mol = gto.M(atom="; ".join(f"H 0 0 {1.2 * k}" for k in range(6)),
                basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run()
    h1 = mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff
    h2 = ao2mo.kernel(mol, mf.mo_coeff)
    path = str(tmp_path_factory.mktemp("sweep") / "h6")
    tools.fcidump.from_integrals(path, h1, h2, mf.mo_coeff.shape[1],
                                 mol.nelectron, nuc=mf.energy_nuc(), ms=0)
    return path


def test_mp2_collapses_duplicate_theta_ref_variants(molecule):
    """_ENCSF_ONLY_PARAMS normalisation: three theta_ref values that main.py
    would never see must dedup to a single config."""
    from pathlib import Path
    grid = sw.generate_parameter_grid(Path(molecule), _grid_ranges("mp2", [None, 4, 6]))
    assert len(grid) == 1
    assert grid[0]["theta_ref_seniority"] is None


def test_en_csf_keeps_distinct_theta_ref_variants(molecule):
    from pathlib import Path
    grid = sw.generate_parameter_grid(Path(molecule), _grid_ranges("en-csf", [None, 4, 6]))
    assert len(grid) == 3
    assert sorted(c["theta_ref_seniority"] for c in grid if c["theta_ref_seniority"]) == [4, 6]


def test_mp2_grid_is_untouched_by_the_new_dimension(molecule):
    """Regression guard: an mp2 sweep that never mentions theta_ref_seniority
    must generate exactly what it generated before the feature existed."""
    from pathlib import Path
    ranges_without = _grid_ranges("mp2", [None])
    del ranges_without["theta_ref_seniority"]
    with_key = sw.generate_parameter_grid(Path(molecule), _grid_ranges("mp2", [None]))
    without = sw.generate_parameter_grid(Path(molecule), ranges_without)
    assert len(with_key) == len(without) == 1
    stripped = {k: v for k, v in with_key[0].items() if k != "theta_ref_seniority"}
    assert stripped == without[0]


# --------------------------------------------------------------------------
# Crash-resume correctness
# --------------------------------------------------------------------------

def test_config_to_key_distinguishes_theta_ref_seniority():
    """Without this, filter_pending_configs treats two en-csf runs that differ
    only in psi_ref's sector as the same run and silently skips the second."""
    base = {"input_molecule": "m", "pair_amplitude_source": "en-csf"}
    k8 = sw.config_to_key({**base, "theta_ref_seniority": 8})
    k10 = sw.config_to_key({**base, "theta_ref_seniority": 10})
    assert k8 != k10


def test_config_to_key_survives_a_json_round_trip():
    """Configs come back from the JSONL results file through json.loads, which
    has no tuple type -- theta_ref_seniority is a plain int, so unlike
    'seniorities' it needs no _hashable coercion. Pin that."""
    import json
    cfg = {"input_molecule": "m", "pair_amplitude_source": "en-csf",
           "theta_ref_seniority": 10, "seniorities": (0, 2, 10)}
    assert sw.config_to_key(cfg) == sw.config_to_key(json.loads(json.dumps(cfg)))


# --------------------------------------------------------------------------
# Pre-flight validation
# --------------------------------------------------------------------------

def _cfg(**kw):
    base = dict(lowest_mo_csf=0, highest_mo_csf=5, lowest_mo_ucsf=0,
                highest_mo_ucsf=5, max_seniority=6,
                pair_amplitude_source="en-csf", avo=False,
                theta_ref_seniority=None)
    base.update(kw)
    return base


def test_validate_config_accepts_a_sane_en_csf_config():
    assert sw.validate_config(_cfg(theta_ref_seniority=6), 6, 6)


def test_validate_config_rejects_avo_with_en_csf():
    assert not sw.validate_config(_cfg(avo=True), 6, 6)


def test_validate_config_rejects_odd_theta_ref_seniority():
    assert not sw.validate_config(_cfg(theta_ref_seniority=5), 6, 6)


def test_validate_config_rejects_theta_ref_beyond_max_unpaired():
    """max_unpaired here is 6; asking for 8 would make generate_CASCI_space
    sys.exit() deep inside main.py with a bare 'Bombing out!'."""
    assert not sw.validate_config(_cfg(theta_ref_seniority=8), 6, 6)


def test_validate_config_rejects_theta_ref_on_a_non_en_csf_source():
    assert not sw.validate_config(
        _cfg(pair_amplitude_source="mp2", theta_ref_seniority=6), 6, 6)


def test_validate_config_still_rejects_en_on_odd_electron_counts():
    """The pre-existing guard is scoped to 'en' and must stay that way --
    en-csf builds no closed-shell reference, so it has no parity requirement."""
    # 5 electrons in 6 orbitals -> max_unpaired = 5, so keep max_seniority
    # under that or the earlier seniority guard fires first and the test would
    # pass for the wrong reason.
    odd = dict(max_seniority=4)
    assert not sw.validate_config(_cfg(pair_amplitude_source="en", **odd), 6, 5)
    assert sw.validate_config(_cfg(pair_amplitude_source="en-csf", **odd), 6, 5)


# --------------------------------------------------------------------------
# Command construction (subprocess.run monkeypatched -- main.py never runs)
# --------------------------------------------------------------------------

@pytest.fixture
def captured_cmd(monkeypatch):
    box = {}

    class _Result:
        returncode = 0
        stdout = "Generated 1 CSFs\n1\n-1.0\n"
        stderr = ""

    def _fake_run(cmd, **kwargs):
        box["cmd"] = cmd
        return _Result()

    monkeypatch.setattr(sw.subprocess, "run", _fake_run)
    return box


def _run(molecule, captured_cmd, **kw):
    cfg = _cfg(shots=1000, mp2_ampld_thrsh=0.0, nparal=1,
               input_molecule=molecule, **kw)
    sw.run_single_experiment(cfg)
    return captured_cmd["cmd"]


def test_cmd_forwards_source_and_reference_sector(molecule, captured_cmd):
    cmd = _run(molecule, captured_cmd, theta_ref_seniority=6)
    assert cmd[cmd.index("--pair_amplitude_source") + 1] == "en-csf"
    assert cmd[cmd.index("--theta_ref_seniority") + 1] == "6"


def test_literal_angle_reference_reaches_command_and_has_a_distinct_resume_key(molecule, captured_cmd):
    cmd = _run(molecule, captured_cmd, theta_ref_determinant="aaabbb")
    assert cmd[cmd.index("--theta_ref_determinant") + 1] == "aaabbb"
    base = _cfg(theta_ref_determinant="aaabbb")
    assert sw.validate_config(base, 6, 6)
    assert sw.config_to_key(base) != sw.config_to_key(_cfg(theta_ref_seniority=6))
    assert not sw.validate_config({**base, "theta_ref_seniority": 6}, 6, 6)
    assert not sw.validate_config({**base, "theta_ref_determinant": "aaaabb"}, 6, 6)


def test_cmd_omits_reference_sector_when_auto(molecule, captured_cmd):
    """main.py resolves an omitted flag to the active space's maximum, so
    'auto' must be forwarded as absence, not as the string 'auto'."""
    cmd = _run(molecule, captured_cmd, theta_ref_seniority=None)
    assert cmd[cmd.index("--pair_amplitude_source") + 1] == "en-csf"
    assert "--theta_ref_seniority" not in cmd


def test_cmd_for_mp2_mentions_neither_flag(molecule, captured_cmd):
    cmd = _run(molecule, captured_cmd, pair_amplitude_source="mp2")
    assert "--pair_amplitude_source" not in cmd
    assert "--theta_ref_seniority" not in cmd


def test_run_id_separates_reference_sectors(molecule, captured_cmd):
    """Exported CSV/sample filenames embed the run id; without _tref two runs
    would differ only in the uuid8 suffix and be unmatchable to their config."""
    got = []
    for tref in (4, 6):
        _run(molecule, captured_cmd, theta_ref_seniority=tref,
             sample_only=True, export_pair_amplitudes=True)
        got.append([c for c in captured_cmd["cmd"] if "sampled_sds_" in c][0])
    assert "_tref4" in got[0] and "_tref6" in got[1]


# --------------------------------------------------------------------------
# [THETA] telemetry
# --------------------------------------------------------------------------

_THETA_LINE = ("[THETA] direct=885 donor=2635 pool=0 discarded=120 ref_sen=10 "
               "ref_ndets=252 E_ref=-116.4837291 source=computed")


def test_parse_theta_tiers_round_trip():
    got = sw.parse_theta_tiers_from_stderr("noise\n" + _THETA_LINE + "\ntail")
    assert got["direct"] == 885 and got["donor"] == 2635 and got["pool"] == 0
    assert got["discarded"] == 120
    assert got["total"] == 3640
    assert got["donor_fraction"] == pytest.approx(2635 / 3640)
    assert got["ref_sen"] == 10 and got["ref_ndets"] == 252
    assert got["E_ref"] == pytest.approx(-116.4837291)
    assert got["source"] == "computed"


def test_parse_theta_tiers_reads_the_cache_variant():
    line = _THETA_LINE.replace("source=computed", "source=cache")
    assert sw.parse_theta_tiers_from_stderr(line)["source"] == "cache"


@pytest.mark.parametrize("stderr", ["", "nothing to see", None])
def test_parse_theta_tiers_returns_none_without_the_line(stderr):
    """mp2/en runs emit no [THETA] line; the parser must not crash on them."""
    assert sw.parse_theta_tiers_from_stderr(stderr) is None


def test_result_dict_carries_theta_tiers(molecule, captured_cmd, monkeypatch):
    class _Result:
        returncode = 0
        stdout = "Generated 1 CSFs\n1\n-1.0\n"
        stderr = _THETA_LINE

    monkeypatch.setattr(sw.subprocess, "run", lambda cmd, **kw: _Result())
    out = sw.run_single_experiment(_cfg(shots=1000, mp2_ampld_thrsh=0.0, nparal=1,
                                        input_molecule=molecule))
    assert out["theta_tiers"]["donor"] == 2635


def test_resume_key_distinguishes_orbital_inputs_and_sample_files():
    base={'input_molecule':'h','seed':1}
    assert sw.config_to_key(base)!=sw.config_to_key({**base,'orbene_source':'diag_h1'})
    assert sw.config_to_key({**base,'orbene_input':'a.npy'})!=sw.config_to_key({**base,'orbene_input':'b.npy'})
    assert sw.config_to_key({**base,'read_from':'a.txt'})!=sw.config_to_key({**base,'read_from':'b.txt'})
    # a results directory moved between checkouts (worktree -> main folder) keeps its records' absolute paths
    assert sw.config_to_key({**base,'input_molecule':'/worktree/hamiltonians/n2_FCIDUMP'})==sw.config_to_key({**base,'input_molecule':'/main/hamiltonians/n2_FCIDUMP'})
    assert sw.config_to_key({**base,'input_molecule':'/main/hamiltonians/n2_FCIDUMP'})!=sw.config_to_key({**base,'input_molecule':'/main/hamiltonians/h2o_FCIDUMP'})
    assert sw.config_to_key(base)==sw.config_to_key({**base,'seed':2})  # legacy launchers
    assert sw.config_to_key(base,include_seed=True)!=sw.config_to_key({**base,'seed':2},include_seed=True)


@pytest.mark.parametrize("tail, expected", [("", (None, None)),
                                            (" intruders_direct=3 intruders_donor=7", (3, 7)),
                                            (" intruders_direct=unrecorded intruders_donor=unrecorded", (None, None))])
def test_parse_theta_tiers_reads_the_intruder_counts(tail, expected):
    got = sw.parse_theta_tiers_from_stderr(_THETA_LINE + tail)
    assert (got["intruders_direct"], got["intruders_donor"]) == expected and got["direct"] == 885
