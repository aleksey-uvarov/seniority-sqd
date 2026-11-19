"""--first_round_uniform_frac, and what is left of gradual sector growth (--gradual_sector_growth with --initial_sectors and
--sector_step; removed from main.py on 2026-11-18, bug ledger O-40): its records and round files, which still load.

Checked on H4 with 36 single-determinant states:
- first_round_uniform_frac puts that share of the budget in round 1 and splits the rest evenly; bad values are refused.
Plus the plumbing: the sweep driver keys the stored growth rows as before (the two TOML forms of an old growth row, settings
omitted or written out, key alike), no longer forwards the growth settings to main.py (a stored sample's config still holds
them when it is post-processed), and the round-file names of the growth runs still parse (old names with the retired
`_expand` too).
"""
import itertools
import os
import sys

import numpy as np
import pytest

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _p in (_ROOT, os.path.join(_ROOT, "experiments")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from pyscf import ao2mo, gto, scf, tools  # noqa: E402

from fcidump_orbene import fcidump_to_utilcsf  # noqa: E402
from utilcsf import obt_phys_spatial_to_spin, tbt_phys_spatial_to_spin  # noqa: E402
from utils_sample_reallocation_optimized import (  # noqa: E402
    ReoptScorerArgs, _split_budget, adaptive_sample, make_pyci_diagonalizer, make_uniform_scorer,
)

SHOTS = 1000


@pytest.fixture(scope="module")
def h4(tmp_path_factory):
    mol = gto.M(atom="H 0 0 0; H 0 0 1.0; H 0 0 2.1; H 0 0 3.3", basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run()
    norb = mf.mo_coeff.shape[1]
    h1 = mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff
    h2 = ao2mo.kernel(mol, mf.mo_coeff)
    path = str(tmp_path_factory.mktemp("h4") / "h4_sector_growth")
    tools.fcidump.from_integrals(path, h1, h2, norb, mol.nelectron, nuc=mf.energy_nuc(), ms=0)
    Enuc, obt_s, tbt_s, _, nelec = fcidump_to_utilcsf(
        tools.fcidump.read(path), mo_energy_file=None, verbose=False, source="diag_h1")
    return dict(path=path, norb=norb, nelec=nelec, Enuc=Enuc,
                obt=obt_phys_spatial_to_spin(obt_s), tbt=tbt_phys_spatial_to_spin(tbt_s))


@pytest.fixture(scope="module")
def states(h4):
    """One determinant per (alpha pair, beta pair); seniority = number of orbitals with exactly one electron (0, 2 or 4)."""
    out, sector_of = [], {}
    for i, (a, b) in enumerate(itertools.product(itertools.combinations(range(h4["norb"]), 2), repeat=2)):
        occ = np.zeros(2 * h4["norb"], dtype=int)
        occ[[2 * p for p in a]] = 1
        occ[[2 * p + 1 for p in b]] = 1
        out.append(([[occ], [int("".join(map(str, occ)), 2)], np.array([1.0])], f"s{i}"))
        sector_of[f"s{i}"] = len(set(a) ^ set(b))
    return out, sector_of


def _run(h4, states, *, rounds, scorer=None, **kwargs):
    tagged, _ = states
    args = ReoptScorerArgs(Enuc=h4["Enuc"], obt=h4["obt"], tbt=h4["tbt"], fcidump_path=h4["path"], nelec=h4["nelec"],
                           diagonalize_fn=make_pyci_diagonalizer(h4["path"], h4["nelec"]), eigensolver_tol=1e-10)
    _, used, history, summary = adaptive_sample(
        tagged_states=tagged, total_shots=SHOTS, wisdom={uid: 1.0 for _, uid in tagged},
        scorer=scorer or (lambda snap, ctx: 1.0 + int(snap.uid[1:])), rng=np.random.default_rng(0), scorer_args=args,
        n_rounds=rounds, per_state_seed=7, **{"adaptation": 1.0, **kwargs})
    assert sum(used.values()) == SHOTS
    return history, summary


def _round(history, r, column="shots_round_total"):
    return {row["uid"]: row[column] for row in history if row["round"] == r}


def test_the_states_span_the_three_sectors(states):
    assert {0, 2, 4} == set(states[1].values())


def test_every_round_spends_its_whole_slice_on_every_state(h4, states):
    history, _ = _run(h4, states, rounds=4)
    for r, slice_ in enumerate(_split_budget(SHOTS, 4), start=1):
        assert sum(_round(history, r).values()) == slice_ and all(v > 0 for v in _round(history, 1).values())


def test_the_uniform_scorer_spreads_a_round_evenly_over_the_states(h4, states):
    history, _ = _run(h4, states, rounds=3, scorer=make_uniform_scorer())
    for r in (1, 2, 3):
        funded = [v for v in _round(history, r).values() if v > 0]
        assert max(funded) - min(funded) <= 1


def test_the_growth_arguments_are_gone(h4, states):
    with pytest.raises(TypeError):
        _run(h4, states, rounds=3, gradual_sector_growth=True, initial_sectors=[0], sector_step=2)


def test_first_round_uniform_frac(h4, states):
    history, _ = _run(h4, states, rounds=4, first_round_uniform_frac="0.25")
    totals = [sum(_round(history, r).values()) for r in range(1, 5)]
    assert totals[0] == 250 and totals[1:] == _split_budget(750, 3)
    assert sum(_round(history, 1, "shots_explore").values()) == 250 and sum(_round(history, 1, "shots_adapt").values()) == 0


@pytest.mark.parametrize("kwargs", [dict(first_round_uniform_frac="1"), dict(first_round_uniform_frac="0"),
                                    dict(first_round_uniform_frac="0.25", adaptation=0.75)])
def test_bad_arguments_are_refused(h4, states, kwargs):
    with pytest.raises(ValueError):
        _run(h4, states, rounds=3, **kwargs)


def test_sweep_keys_the_stored_growth_rows_and_treats_absent_alike():
    """The rows of the growth runs (until 2026-11-17) keep their keys: a results directory that holds them resumes as before."""
    import parameter_sweep_naive_grid_search as sw
    base = {"input_molecule": "x", "shots": 10, "seed": 1}
    grown = {**base, "gradual_sector_growth": True, "initial_sectors": "0", "sector_step": 2}
    assert sw.config_to_key(base) == sw.config_to_key({**base, "initial_sectors": None, "gradual_sector_growth": False})
    assert sw.config_to_key(base) != sw.config_to_key(grown)
    assert sw.config_to_key(grown) != sw.config_to_key({**grown, "initial_sectors": "0-2"})
    assert sw.config_to_key(grown) != sw.config_to_key({**grown, "sector_step": 4})
    assert sw.config_to_key(base) != sw.config_to_key({**base, "first_round_uniform_frac": "0.25"})


@pytest.mark.parametrize("old", [dict(initial_sectors="0"),
                                 dict(initial_sectors="0", sector_step=2)])
def test_the_two_forms_of_an_old_growth_row_key_alike(old):
    """The old implicit mode: sector_expansions and sector_step omitted (main.py's default 2) or written out."""
    import parameter_sweep_naive_grid_search as sw
    base = {"input_molecule": "x", "shots": 10, "seed": 1}
    assert sw.config_to_key({**base, **old}) == sw.config_to_key({**base, "initial_sectors": "0"})
    assert sw.config_to_key({**base, **old}) != sw.config_to_key(base)


def test_sweep_refuses_the_seed_sectors_without_sector_admission_and_the_admission_without_them():
    import parameter_sweep_naive_grid_search as sw
    config = dict(lowest_mo_csf=0, highest_mo_csf=3, lowest_mo_ucsf=0, highest_mo_ucsf=3, max_seniority=2,
                  adaptive_sampling=True, adaptive_sampling_scorer="en", pair_amplitude_source="mp2")
    admission = dict(sector_admission_scorer="support_residual_norm", sector_admission_threshold=1e-6)
    assert sw.validate_config(dict(config), 4, 4)
    assert sw.validate_config(dict(config, initial_sectors="0", **admission), 4, 4)
    assert not sw.validate_config(dict(config, initial_sectors="0"), 4, 4)
    assert not sw.validate_config(dict(config, **admission), 4, 4)


def test_sweep_has_no_growth_options():
    import parameter_sweep_naive_grid_search as sw
    for removed in (["--gradual-sector-growth", "true"], ["--sector-step", "2"], ["--en-csf-angle-donor-source", "round_candidates"]):
        sys.argv = ["parameter_sweep_naive_grid_search.py", "--adaptive-sampling", "true", "--adaptive-sampling-scorer", "en", *removed]
        with pytest.raises(SystemExit):
            sw.parse_args()


def test_sweep_refuses_exploration():
    import parameter_sweep_naive_grid_search as sw
    sys.argv = ["parameter_sweep_naive_grid_search.py", "--adaptive-sampling", "true", "--adaptive-sampling-scorer", "en",
                "--exploration", "0.1"]
    with pytest.raises(ValueError, match="retired"):
        sw.build_param_ranges_from_args(sw.parse_args(), 4)


def test_sweep_forwards_the_knobs_only_when_set(h4, monkeypatch):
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
    config = dict(input_molecule=h4["path"], lowest_mo_csf=0, highest_mo_csf=3, lowest_mo_ucsf=0, highest_mo_ucsf=3,
                  max_seniority=2, shots=1000, mp2_ampld_thrsh=0.0, nparal=1, pair_amplitude_source="mp2", avo=False,
                  seed=5, adaptive_sampling=True, adaptive_sampling_scorer="en", exploration=0.0, adaptation=1.0,
                  adaptive_n_rounds=9)
    sw.run_single_experiment(dict(config))
    assert not {"--gradual_sector_growth", "--initial_sectors", "--sector_step", "--first_round_uniform_frac"} & set(box["cmd"])
    # the config of a sample drawn under a growth schedule (post-processing reads it): what main.py no longer has is not forwarded
    sw.run_single_experiment(dict(config, gradual_sector_growth=True, initial_sectors="0-2", sector_step=4,
                                  csf_span_weight_threshold=1e-12, en_csf_angle_donor_source="round_candidates",
                                  first_round_uniform_frac="1/3"))
    cmd = box["cmd"]
    assert not {"--gradual_sector_growth", "--sector_step", "--sector_expansions", "--en_csf_angle_donor_source"} & set(cmd)
    assert cmd[cmd.index("--csf_span_weight_threshold") + 1] == "1e-12"       # the CSF-span screen stays (runs over a fixed set of sectors)
    assert cmd[cmd.index("--initial_sectors") + 1] == "0-2"
    assert cmd[cmd.index("--first_round_uniform_frac") + 1] == "1/3"


def test_round_file_name_carries_the_knobs():
    from sqdlab.layout import parse_round_file
    stem = "round_history_mol_csf0-9_ucsf0-9_sen6_shots10000_uniform_adaptive_scoreren_expl0.0_adapt1.0_rounds9_tol1e-08"
    plain = parse_round_file(stem + "_noqsenseamp.csv")
    assert plain["gradual_sector_growth"] is False and plain["first_round_uniform_frac"] is None
    assert plain["initial_sectors"] is None and plain["sector_expansions"] is None and plain["sector_step"] is None
    grown = parse_round_file(stem + "_sectors0-2_step4_firstrounduniformfrac1-3_noqsenseamp.csv")
    assert grown["gradual_sector_growth"] is True and grown["first_round_uniform_frac"] == "1/3"
    assert (grown["initial_sectors"], grown["sector_expansions"], grown["sector_step"]) == ("0-2", None, 4)
    assert parse_round_file(stem + "_firstrounduniformfrac0.25_noqsenseamp.csv")["first_round_uniform_frac"] == "0.25"
    # old names: the retired `_expand`, the legacy share token, and the step omitted when it was 2 (read as 2)
    old = parse_round_file(stem + "_sectors0-2_expand2_firstshare0.25_noqsenseamp.csv")
    assert (old["initial_sectors"], old["sector_expansions"], old["sector_step"], old["first_round_share"]) == ("0-2", 2, 2, 0.25)
    uniform = parse_round_file(stem.replace("scoreren", "scoreruniform_sectors") + "_sectors0_step2.csv")
    assert uniform["method"] == "uniform_sectors" and uniform["initial_sectors"] == "0"
    # the name of a run of sector admission made since 2026-11-18: its seed sectors, no step
    seeded = parse_round_file(stem + "_sectors0_admitDres1e-06_anglerefpsi0_donorsadm_noqsenseamp.csv")
    assert (seeded["gradual_sector_growth"], seeded["initial_sectors"], seeded["sector_step"]) == (True, "0", None)
