"""Sector admission (--sector_admission_scorer, --sector_admission_threshold, --initial_sectors): from round 2 on, a sector joins
the active set only once H connects its open-shell pattern to psi_0 and its admission score D_res exceeds the threshold; its
state is built then. The run itself (which sectors are admitted, what is drawn) is checked in
test_sector_admission_without_a_pool.py.

Checked here:
- the residuals <d|H|psi_0> from the PyCI operator equal Helm sums (one state on H4, three on H6), and a determinant already in
  the bag is refused;
- H|psi_0> on the determinants generated from the bag is the signed sum over the bag, block size or not, and grouped by
  open-shell pattern it gives each sector's D_res;
- validation (missing settings, the removed score D_2state and growth schedule), the CSV fields, the sweep driver (validation,
  the resume key of the records made with a growth schedule, which a study without one still finds finished) and file names,
  and main.py end to end;
- alpha/beta bitstrings are exact beyond 53 orbitals.
"""
import glob
import itertools
import os
import subprocess
import sys

import numpy as np
import pytest

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from pyscf import ao2mo, gto, scf, tools  # noqa: E402

import utils_sample_reallocation_optimized as sampler  # noqa: E402
from csf_span_screen import ucsf_diagonal_energies  # noqa: E402
from fcidump_orbene import fcidump_to_utilcsf  # noqa: E402
from utilcsf import Helm_between_SDs, obt_phys_spatial_to_spin, tbt_phys_spatial_to_spin  # noqa: E402

SHOTS = 3000


def _chain(tmp_path_factory, n):
    mol = gto.M(atom="; ".join(f"H 0 0 {1.1 * i}" for i in range(n)), basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run()
    norb = mf.mo_coeff.shape[1]
    path = str(tmp_path_factory.mktemp(f"h{n}") / f"h{n}_sector_admission")
    tools.fcidump.from_integrals(path, mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff, ao2mo.kernel(mol, mf.mo_coeff), norb,
                                 mol.nelectron, nuc=mf.energy_nuc(), ms=0)
    Enuc, obt_s, tbt_s, _, nelec = fcidump_to_utilcsf(tools.fcidump.read(path), mo_energy_file=None, verbose=False, source="diag_h1")
    return dict(path=path, norb=norb, nelec=nelec, Enuc=Enuc, obt=obt_phys_spatial_to_spin(obt_s), tbt=tbt_phys_spatial_to_spin(tbt_s))


@pytest.fixture(scope="module")
def h4(tmp_path_factory):
    return _chain(tmp_path_factory, 4)


@pytest.fixture(scope="module")
def h6(tmp_path_factory):
    return _chain(tmp_path_factory, 6)


def _det(norb, alpha, beta):
    occ = np.zeros(2 * norb, dtype=int)
    occ[[2 * p for p in alpha]] = 1
    occ[[2 * p + 1 for p in beta]] = 1
    return occ


def _sd(occ):
    return [[occ], [int("".join(map(str, occ)), 2)], np.array([1.0])]


def _args(system):
    return sampler.ReoptScorerArgs(Enuc=system["Enuc"], obt=system["obt"], tbt=system["tbt"], fcidump_path=system["path"],
                                   nelec=system["nelec"], diagonalize_fn=sampler.make_pyci_diagonalizer(system["path"], system["nelec"]),
                                   eigensolver_tol=1e-12)


def _helm(system, bra, ket):
    return Helm_between_SDs(system["Enuc"], system["obt"], system["tbt"], bra, ket, lrdm=False)


def test_ucsf_diagonal_energies_are_helm_elements_and_are_cached(h6, tmp_path):
    norb, n = h6["norb"], h6["nelec"] // 2
    states = [_sd(_det(norb, a, b)) for a, b in itertools.islice(itertools.product(itertools.combinations(range(norb), n), repeat=2), 30)]
    energies = ucsf_diagonal_energies(states, h6["path"], h6["nelec"], str(tmp_path))
    assert (tmp_path / "ucsf_diagonal_energies.npy").exists()
    again = ucsf_diagonal_energies(states, h6["path"], h6["nelec"], str(tmp_path))
    assert np.array_equal(energies, again)
    assert all(energy == pytest.approx(_helm(h6, state[0][0], state[0][0]), abs=1e-10) for energy, state in zip(energies, states))


def _main_args(*extra):
    from main import make_parser
    return make_parser().parse_args(["x", "0", "9", "0", "9", "--adaptive_sampling", "--adaptive_sampling_scorer", "en", *extra])


# sector admission with everything it needs: the states of admitted sectors are built with en-csf angles referenced to psi_0
# (spin targeted) and a pair order from the sector alone
ADMISSION = ("--initial_sectors", "0", "--sector_admission_scorer", "support_residual_norm", "--sector_admission_threshold", "1e-6",
             "--pair_amplitude_source", "en-csf", "--en_csf_angle_reference", "previous_round_psi0",
             "--ucsf_pair_excitation_order", "fermi_level_distance",
             "--enforce_spin_symmetry", "--enrich_samples", "--enrich_between_rounds")


def _without(flags, flag, n_values=1):
    k = flags.index(flag)
    return flags[:k] + flags[k + 1 + n_values:]


def test_main_validates_the_admission_flags():
    from main import make_parser, validate_arguments
    validate_arguments(_main_args(*ADMISSION))
    with pytest.raises(ValueError, match="go together"):
        validate_arguments(_main_args(*_without(ADMISSION, "--sector_admission_threshold")))
    with pytest.raises(ValueError, match="needs --initial_sectors"):
        validate_arguments(_main_args(*_without(ADMISSION, "--initial_sectors")))
    with pytest.raises(ValueError, match="the only scorer is support_residual_norm"):
        validate_arguments(_main_args(*ADMISSION, "--sector_admission_scorer", "two_state_energy_lowering"))
    # a sample drawn with the removed score (until 2026-11-17) still post-processes: --read_only forwards its scorer
    validate_arguments(_main_args("--initial_sectors", "0", "--sector_admission_scorer", "two_state_energy_lowering",
                                  "--sector_admission_threshold", "1e-5", "--read_only", "--read_from", "x"))
    with pytest.raises(ValueError, match="needs --pair_amplitude_source en-csf"):
        validate_arguments(_main_args(*ADMISSION, "--pair_amplitude_source", "mp2"))
    with pytest.raises(ValueError, match="needs a pair order computed from the sector alone"):
        # the energy loop's order (main.py's default until 2026-11-19) needs every sector's CSF
        validate_arguments(_main_args(*ADMISSION, "--ucsf_pair_excitation_order", "global_energy_lowering"))
    validate_arguments(_main_args(*_without(ADMISSION, "--ucsf_pair_excitation_order")))      # the default, fermi_level_distance
    with pytest.raises(ValueError, match="needs --en_csf_angle_reference previous_round_psi0"):
        validate_arguments(_main_args(*_without(ADMISSION, "--en_csf_angle_reference")))
    with pytest.raises(ValueError, match="it is refused with --sector_admission_scorer"):
        validate_arguments(_main_args(*ADMISSION, "--adaptive_sampling_scorer", "en_bandit_loo"))
    with pytest.raises(ValueError, match="needs the pair window"):       # CSF window 0-9, pair window 0-7
        validate_arguments(make_parser().parse_args(["x", "0", "9", "0", "7", "--adaptive_sampling", "--adaptive_sampling_scorer",
                                                     "en", *ADMISSION]))


BENCH_H4 = os.path.join(_ROOT, "benchmark_parallelizations", "bench_h4.fcidump")


def test_main_runs_sector_admission_end_to_end(tmp_path):
    import pandas as pd
    if not os.path.exists(BENCH_H4):
        pytest.skip("H4 benchmark FCIDUMP not present")
    def run(out, *extra):
        return subprocess.run(
            [sys.executable, "main.py", BENCH_H4, "0", "3", "0", "3", "--max_seniority", "4", "--shots", "600", "--seed", "3",
             "--per_state_seeding", "--theta_ref_seniority", "0", "--orbene_source", "diag_h1", "--nparal", "1",
             "--adaptive_sampling", "--adaptive_sampling_scorer", "en", "--no_explicit_access_to_qsense_amplitudes",
             "--adaptive_n_rounds", "3", "--export_round_history", *ADMISSION, "--fermi_level_distance_in_any_frame",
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


def test_sweep_validates_keys_and_forwards_the_admission_knobs(h4, monkeypatch):
    sys.path.insert(0, os.path.join(_ROOT, "experiments"))
    import parameter_sweep_naive_grid_search as sw
    config = dict(input_molecule=h4["path"], lowest_mo_csf=0, highest_mo_csf=3, lowest_mo_ucsf=0, highest_mo_ucsf=3,
                  max_seniority=2, shots=1000, mp2_ampld_thrsh=0.0, nparal=1, pair_amplitude_source="mp2", avo=False,
                  seed=5, adaptive_sampling=True, adaptive_sampling_scorer="en", exploration=0.0, adaptation=1.0,
                  adaptive_n_rounds=3)
    admitted = dict(config, initial_sectors="0", sector_admission_scorer="support_residual_norm", sector_admission_threshold=1e-5)
    assert sw.validate_config(admitted, 4, 4)
    assert not sw.validate_config(dict(admitted, sector_admission_threshold=None), 4, 4)
    assert not sw.validate_config(dict(admitted, initial_sectors=None), 4, 4)
    assert sw.config_to_key(config) == sw.config_to_key(dict(config, sector_admission_scorer=None))
    assert sw.config_to_key(config) != sw.config_to_key(admitted)
    assert sw.config_to_key(admitted) != sw.config_to_key(dict(admitted, sector_admission_threshold=1e-6))
    assert sw.config_to_key(admitted) != sw.config_to_key(dict(admitted, initial_sectors="2"))
    box = {}

    class _Result:
        returncode = 0
        stdout = "Generated 1 CSFs\n1\n-1.0\n"
        stderr = ""

    monkeypatch.setattr(sw.subprocess, "run", lambda cmd, **kwargs: box.update(cmd=cmd) or _Result())
    sw.run_single_experiment(dict(config))
    assert "--sector_admission_scorer" not in box["cmd"] and "--initial_sectors" not in box["cmd"]
    sw.run_single_experiment(dict(admitted))
    cmd = box["cmd"]
    assert cmd[cmd.index("--sector_admission_scorer") + 1] == "support_residual_norm"
    assert float(cmd[cmd.index("--sector_admission_threshold") + 1]) == 1e-5 and cmd[cmd.index("--initial_sectors") + 1] == "0"


# The admission arm of the final studies as its records were made until 2026-11-18 (with the growth schedule that opened every
# sector at round 2 and the donor source as an option), and as the same study plans it since
STORED_ADMISSION_CONFIG = dict(
    input_molecule="/elsewhere/n2_2_50_ccpvdz_10o10e_FCIDUMP", lowest_mo_csf=0, highest_mo_csf=9, lowest_mo_ucsf=0, highest_mo_ucsf=9,
    max_seniority=10, shots=100000, mp2_ampld_thrsh=0.0, pair_amplitude_source="en-csf", theta_ref_seniority=0, avo=False, seed=5,
    adaptive_sampling=True, adaptive_sampling_scorer="en", exploration=0.0, adaptation=1.0, adaptive_n_rounds=5,
    enrich_between_rounds=True, enforce_spin_symmetry=True, per_state_seeding=True, en_csf_angle_cap="every_angle",
    en_csf_angle_cap_magnitude="fifth_pi", ucsf_pair_excitation_order="fermi_level_distance",
    gradual_sector_growth=True, initial_sectors="0", sector_step=10, sector_admission_scorer="support_residual_norm",
    sector_admission_threshold=1e-6, en_csf_angle_reference="previous_round_psi0",
    en_csf_angle_donor_source="round_admitted_candidates")
PLANNED_ADMISSION_CONFIG = {k: v for k, v in STORED_ADMISSION_CONFIG.items() if k not in ("gradual_sector_growth", "sector_step")}


def test_a_record_made_with_the_growth_schedule_counts_as_finished_for_the_same_run_planned_without_it():
    sys.path.insert(0, os.path.join(_ROOT, "experiments"))
    import parameter_sweep_naive_grid_search as sw
    stored, planned = STORED_ADMISSION_CONFIG, PLANNED_ADMISSION_CONFIG
    for include_seed in (False, True):
        assert sw.config_to_key(stored, include_seed=include_seed) == sw.config_to_key(planned, include_seed=include_seed)
    # any step that opened every seniority at round 2 was the same run; one that held sectors back was another
    assert sw.config_to_key(dict(stored, sector_step=12)) == sw.config_to_key(planned)
    assert sw.config_to_key(dict(stored, sector_step=4)) != sw.config_to_key(planned)
    assert sw.config_to_key(dict(stored, max_seniority=None, seniorities=[0, 2, 4, 6], sector_step=6)) == \
        sw.config_to_key(dict(planned, max_seniority=None, seniorities=[0, 2, 4, 6]))
    assert sw.config_to_key(dict(stored, initial_sectors="10")) == sw.config_to_key(dict(planned, initial_sectors="10"))
    assert sw.config_to_key(dict(stored, initial_sectors="10", sector_step=8)) != sw.config_to_key(dict(planned, initial_sectors="10"))
    # the donor source is part of the run: the rows of the pool of states with another one are not this run
    assert sw.config_to_key(dict(stored, en_csf_angle_donor_source="round_candidates")) != sw.config_to_key(planned)
    # the driver records the donor source of the code it runs for psi_0-referenced angles, as the stored rows hold it
    from pathlib import Path
    ranges = {k: [v] for k, v in PLANNED_ADMISSION_CONFIG.items() if k not in ("input_molecule", "en_csf_angle_donor_source",
                                                                                "en_csf_angle_cap", "max_seniority")}
    ranges.update(highest_mo_csf=[3], highest_mo_ucsf=[3], max_seniority=[4], enrich_samples=[True], split_spins=[False])
    [generated] = sw.generate_parameter_grid(Path(BENCH_H4), ranges)
    assert generated["en_csf_angle_donor_source"] == "round_admitted_candidates" and "gradual_sector_growth" not in generated
    fixed = sw.generate_parameter_grid(Path(BENCH_H4), {**{k: v for k, v in ranges.items() if k not in (
        "initial_sectors", "sector_admission_scorer", "sector_admission_threshold", "en_csf_angle_reference")}})
    assert "en_csf_angle_donor_source" not in fixed[0]


@pytest.mark.parametrize("seniorities, initial, step, admission, expected", [
    (range(0, 11, 2), "0", 10, "support_residual_norm", None), (range(0, 11, 2), "0", 12, "support_residual_norm", None),
    (range(0, 11, 2), "0", 8, "support_residual_norm", 8), (range(0, 11, 2), "10", 10, "support_residual_norm", None),
    (range(0, 11, 2), "0-2-4", 6, "two_state_energy_lowering", None), (range(0, 11, 2), "0-2-4", 4, "support_residual_norm", 4),
    ((0, 2, 4, 6), "0", 6, "support_residual_norm", None), ((0, 2, 4, 6), "0", 4, "support_residual_norm", 4),
    (range(0, 11, 2), "0", 10, None, 10), (range(0, 11, 2), "0", None, "support_residual_norm", None),
    (range(0, 11, 2), "0", None, None, None)])
def test_the_step_of_a_growth_schedule_reads_alike_in_the_runs_table_and_the_resume_key(seniorities, initial, step, admission, expected):
    sys.path.insert(0, os.path.join(_ROOT, "experiments"))
    import parameter_sweep_naive_grid_search as sw
    from sqdlab.registry import KNOBS, growth_step_beyond_sector_admission
    assert growth_step_beyond_sector_admission(step, initial, seniorities, admission) == expected
    config = dict(seniorities=list(seniorities), max_seniority=max(seniorities), initial_sectors=initial, adaptive_sampling=True,
                  adaptive_sampling_scorer="en", gradual_sector_growth=True, sector_admission_scorer=admission,
                  **({} if step is None else {"sector_step": step}))
    assert KNOBS["sector_step"].read(config) == expected
    if admission is not None:
        assert sw.growth_schedule_beyond_sector_admission(config) is (expected is not None)


def test_a_record_of_sector_admission_reads_into_the_same_cell_with_or_without_the_growth_schedule():
    from sqdlab.registry import normalize_config
    stored, planned = normalize_config(STORED_ADMISSION_CONFIG, kind="sample"), normalize_config(PLANNED_ADMISSION_CONFIG, kind="sample")
    assert stored == planned
    assert (stored["gradual_sector_growth"], stored["initial_sectors"], stored["sector_step"], stored["sector_expansions"]) == (True, "0", None, None)
    assert stored["en_csf_angle_donor_source"] == "round_admitted_candidates" and stored["csf_span_weight_threshold"] is None
    # a record of the pool of states whose schedule held sectors back keeps its step; a growth row from before the explicit
    # mode (no admission then) still reads the defaults of its time
    assert normalize_config(dict(STORED_ADMISSION_CONFIG, sector_step=4), kind="sample")["sector_step"] == 4
    old_growth = {k: v for k, v in STORED_ADMISSION_CONFIG.items() if k not in (
        "gradual_sector_growth", "sector_step", "sector_admission_scorer", "sector_admission_threshold", "en_csf_angle_reference",
        "en_csf_angle_donor_source")}
    read = normalize_config(old_growth, kind="sample")
    assert (read["gradual_sector_growth"], read["sector_step"], read["sector_expansions"]) == (True, 2, 2)


def test_a_stored_round_file_and_a_new_one_match_the_same_run():
    """The name of a stored round file carries the growth step (`_step10`), a new one does not; both belong to the run whose
    record reads no step (sqdlab.rounds.match_file)."""
    import pandas as pd
    from pathlib import Path
    from sqdlab.registry import normalize_config
    from sqdlab.rounds import match_file
    rows = pd.DataFrame([{**normalize_config(config, kind="sample"), "fcidump": "x/n2_2_50_ccpvdz_10o10e_FCIDUMP"}
                         for config in (STORED_ADMISSION_CONFIG, dict(STORED_ADMISSION_CONFIG, sector_step=4),
                                        {k: v for k, v in STORED_ADMISSION_CONFIG.items() if k not in (
                                            "gradual_sector_growth", "sector_step", "initial_sectors", "sector_admission_scorer",
                                            "sector_admission_threshold", "en_csf_angle_reference", "en_csf_angle_donor_source")})])
    name = ("round_history_n2_2_50_ccpvdz_10o10e_FCIDUMP_csf0-9_ucsf0-9_sen10_shots100000_uniform_adaptive_scoreren_expl0.0_adapt1.0"
            "_rounds5_enrichrounds_spinS0{growth}_admitDres1e-06_anglerefpsi0_donorsadm.csv")
    assert match_file(Path(name.format(growth="_sectors0_step10")), rows).index.tolist() == [0]
    assert match_file(Path(name.format(growth="_sectors0")), rows).index.tolist() == [0]
    assert match_file(Path(name.format(growth="_sectors0_step4")), rows).index.tolist() == [1]
    assert match_file(Path(name.format(growth="_sectors0_step8")), rows).empty


def test_round_file_names_carry_the_admission_knobs():
    from sqdlab.layout import parse_round_file
    stem = ("_mol_csf0-9_ucsf0-9_sen6_shots10000_uniform_adaptive_scoreren_expl0.0_adapt1.0_rounds3_tol1e-08_sectors0_step10"
            "_admitD2state1e-05_noqsenseamp.csv")
    for kind in ("round_history", "round_summary", "ucsf_states"):
        parsed = parse_round_file(kind + stem)
        assert parsed["sector_admission_scorer"] == "two_state_energy_lowering"
        assert parsed["sector_admission_threshold"] == 1e-5 and parsed["sector_step"] == 10
    plain = parse_round_file("round_history" + stem.split("_admit")[0] + "_noqsenseamp.csv")
    assert parse_round_file("round_history" + stem.replace("D2state1e-05", "Dres1e-08"))["sector_admission_scorer"] == "support_residual_norm"
    # the registry reads every stored name (D2state: the removed score); main.py writes the one scorer's token
    from sqdlab.registry import SECTOR_ADMISSION_SCORER_OF_FILE_TOKEN
    assert sampler.SECTOR_ADMISSION_FILE_TOKENS == {sampler.SECTOR_ADMISSION_SCORER: "Dres"}
    assert {v: k for k, v in SECTOR_ADMISSION_SCORER_OF_FILE_TOKEN.items()}.items() >= sampler.SECTOR_ADMISSION_FILE_TOKENS.items()
    assert plain["sector_admission_scorer"] is None and plain["sector_admission_threshold"] is None


def test_the_residuals_match_helm_and_a_candidate_in_the_bag_is_refused(h4):
    norb, n = h4["norb"], h4["nelec"] // 2
    dets = [_det(norb, a, b) for a, b in itertools.product(itertools.combinations(range(norb), n), repeat=2)]
    bag, support = dets[::2], dets[1::2][:6]
    args = _args(h4)
    E0, psi0 = args.diagonalize_fn([_sd(o) for o in bag], tol=1e-12)
    helm_psi0 = sampler.pyci_to_interleaved_phase(np.array(bag)) * psi0
    [residual] = sampler.ucsf_support_residuals([[support, None, None]], [_sd(o) for o in bag], psi0, h4["path"], h4["nelec"])
    expected = [sum(c * _helm(h4, d, b) for c, b in zip(helm_psi0, bag)) for d in support]
    assert np.allclose(residual, expected, atol=1e-12) and np.abs(expected).max() > 1e-3
    with pytest.raises(ValueError, match="shares a determinant with the bag"):
        sampler.ucsf_support_residuals([[support + bag[:1], None, None]], [_sd(o) for o in bag], psi0, h4["path"], h4["nelec"])


def test_a_zero_or_nan_threshold_is_refused():
    from main import validate_arguments
    seed = ("--initial_sectors", "0", "--sector_admission_scorer", "support_residual_norm")
    for bad in ("0", "nan"):
        with pytest.raises(ValueError, match="must be > 0"):
            validate_arguments(_main_args(*seed, "--sector_admission_threshold", bad))


def test_the_residuals_split_over_several_states_on_a_wider_system(h6, monkeypatch):
    import pyci

    norb, n = h6["norb"], h6["nelec"] // 2
    dets = [_det(norb, a, b) for a, b in itertools.product(itertools.combinations(range(norb), n), repeat=2)]
    args = _args(h6)
    operator_rows = []
    sparse_op = pyci.sparse_op

    def recording_sparse_op(*positional, **keywords):
        operator_rows.append(keywords.get("nrow"))
        return sparse_op(*positional, **keywords)

    monkeypatch.setattr(pyci, "sparse_op", recording_sparse_op)
    # a large bag with small supports, then a small bag with large supports: the rows are the smaller side either way
    for bag, rest in ((dets[::3], [d for i, d in enumerate(dets) if i % 3]), (dets[:6], dets[6:])):
        states = [[rest[:7], None, None], [rest[7:20], None, None], [rest[20:21], None, None]] if len(bag) > 21 else \
                 [[rest[:150], None, None], [rest[150:], None, None]]
        _, psi0 = args.diagonalize_fn([_sd(o) for o in bag], tol=1e-12)
        helm_psi0 = sampler.pyci_to_interleaved_phase(np.array(bag)) * psi0
        operator_rows.clear()
        residuals = sampler.ucsf_support_residuals(states, [_sd(o) for o in bag], psi0, h6["path"], h6["nelec"])
        assert operator_rows == [min(len(bag), sum(len(state[0]) for state in states))]
        for state, residual in zip(states, residuals):
            expected = [sum(c * _helm(h6, d, b) for c, b in zip(helm_psi0, bag)) for d in state[0]]
            assert residual.shape == (len(state[0]),) and np.allclose(residual, expected, atol=1e-12)
        assert np.abs(np.concatenate(residuals)).max() > 1e-3
    assert sampler.ucsf_support_residuals([], [_sd(o) for o in bag], psi0, h6["path"], h6["nelec"]) == []


def _decimal(occ):
    return int("".join(map(str, occ)), 2)


def test_the_residual_outside_the_bag_is_the_signed_sum_over_the_bag_on_every_determinant_h_connects(h6):
    """residual_outside_bag against explicit Helm sums over every determinant of H6 outside the bag: the listed ones match,
    the others have no coupling; grouped by open-shell pattern it gives each sector's D_res; ucsf_support_residuals gives the
    same numbers for the determinants it is asked for."""
    norb, n = h6["norb"], h6["nelec"] // 2
    dets = [_det(norb, a, b) for a, b in itertools.product(itertools.combinations(range(norb), n), repeat=2)]
    bag = dets[::7]
    rest = [d for d in dets if _decimal(d) not in {_decimal(b) for b in bag}]
    args = _args(h6)
    _, psi0 = args.diagonalize_fn([_sd(o) for o in bag], tol=1e-12)
    helm_psi0 = sampler.pyci_to_interleaved_phase(np.array(bag)) * psi0
    outside = sampler.residual_outside_bag([_sd(o) for o in bag], psi0, h6["path"], h6["nelec"])
    explicit = {_decimal(d): sum(c * _helm(h6, d, b) for c, b in zip(helm_psi0, bag)) for d in rest}
    assert outside.bag_decimals == {_decimal(b) for b in bag} and set(outside.residual_of) <= set(explicit)
    assert len(outside.residual_of) == len(outside.decimals) == len(outside.sectors) == len(outside.residual)
    assert all(outside.residual_of.get(d, 0.0) == pytest.approx(r, abs=1e-12) for d, r in explicit.items())
    assert max(map(abs, explicit.values())) > 1e-3
    # the operator built for a few bag determinants at a time (a memory bound) gives the same determinants in the same order
    # and the same residuals to the last bit as one operator over the whole bag, whatever the block (bug ledger O-43)
    one_operator = sampler.residual_outside_bag([_sd(o) for o in bag], psi0, h6["path"], h6["nelec"], rows_per_operator=None)
    assert len(bag) > sampler.RESIDUAL_ROWS_PER_OPERATOR or np.array_equal(outside.residual, one_operator.residual)
    for rows in (1, 3, len(bag) - 1, len(bag), len(bag) + 5):
        blocks = sampler.residual_outside_bag([_sd(o) for o in bag], psi0, h6["path"], h6["nelec"], rows_per_operator=rows)
        assert np.array_equal(blocks.decimals, one_operator.decimals) and np.array_equal(blocks.sectors, one_operator.sectors)
        assert blocks.residual.tobytes() == one_operator.residual.tobytes()
        assert sampler.sector_residual_norms(blocks) == sampler.sector_residual_norms(one_operator)
    # from one determinant H reaches its single and double excitations only: the others are not listed and have no coupling
    single = sampler.residual_outside_bag([_sd(dets[0])], np.array([1.0]), h6["path"], h6["nelec"])
    unlisted = [d for d in dets[1:] if _decimal(d) not in single.residual_of]
    assert unlisted and all(abs(_helm(h6, d, dets[0])) < 1e-12 for d in unlisted)

    by_sector = {}
    for d, mask in zip(rest, sampler.open_shell_masks(np.array(rest)).tolist()):
        by_sector[mask] = by_sector.get(mask, 0.0) + explicit[_decimal(d)] ** 2
    norms = sampler.sector_residual_norms(outside)
    assert set(norms) <= set(by_sector) and all(norms.get(m, 0.0) == pytest.approx(v, abs=1e-12) for m, v in by_sector.items())

    states = [[group, [_decimal(d) for d in group], None] for group in (rest[:7], rest[7:60], rest[60:61])]
    listed = sampler.ucsf_support_residuals(states, [_sd(o) for o in bag], psi0, h6["path"], h6["nelec"])
    read = [np.array([outside.residual_of.get(d, 0.0) for d in state[1]]) for state in states]
    assert all(a.shape == b.shape and np.allclose(a, b, atol=1e-12) for a, b in zip(read, listed))


def test_contributions_from_two_bag_determinants_cancel_in_the_residual(h6):
    """The residual of a determinant is the signed sum over the bag: with c_2 = -c_1 H_D1 / H_D2 it vanishes on D, while the
    sum of the squared contributions (which would admit D's sector on its own) does not."""
    norb, n = h6["norb"], h6["nelec"] // 2
    dets = [_det(norb, a, b) for a, b in itertools.product(itertools.combinations(range(norb), n), repeat=2)]
    first = dets[0]
    second, target, h1, h2 = next((s, d, _helm(h6, d, first), _helm(h6, d, s)) for s in dets[1:] for d in dets[1:]
                                  if d is not s and abs(_helm(h6, d, first)) > 1e-3 and abs(_helm(h6, d, s)) > 1e-3)
    in_bag = {_decimal(first), _decimal(second)}
    helm_psi0 = np.array([1.0, -h1 / h2]) / np.hypot(1.0, h1 / h2)
    bag = [first, second]
    psi0 = sampler.pyci_to_interleaved_phase(np.array(bag)) * helm_psi0
    outside = sampler.residual_outside_bag([_sd(o) for o in bag], psi0, h6["path"], h6["nelec"])
    assert (h1 * helm_psi0[0]) ** 2 + (h2 * helm_psi0[1]) ** 2 > 1e-7
    assert abs(outside.residual_of.get(_decimal(target), 0.0)) < 1e-12
    # the sector still gets the other determinants' residuals, each a signed sum too
    mask = int(sampler.open_shell_masks(np.array([target]))[0])
    expected = sum(sum(c * _helm(h6, d, b) for c, b in zip(helm_psi0, bag)) ** 2 for d in dets
                   if _decimal(d) not in in_bag and int(sampler.open_shell_masks(np.array([d]))[0]) == mask)
    assert sampler.sector_residual_norms(outside).get(mask, 0.0) == pytest.approx(expected, abs=1e-12)


def test_bitstrings_are_exact_beyond_53_orbitals_and_main_agrees():
    from main import spinorb_to_ab_bitstrings
    occ = np.zeros(120)
    occ[[0, 118]] = 1.0          # alpha in orbitals 0 and 59
    assert sampler._spinorb_to_ab(occ) == spinorb_to_ab_bitstrings(occ) == (1 + 2 ** 59, 0)
    with pytest.raises(ValueError, match="at most 64"):
        sampler._spinorb_to_ab(np.zeros(130))


def test_the_sector_selection_column_tells_the_arms_apart():
    import pandas as pd
    from types import SimpleNamespace
    from sqdlab.analysis import prepare
    rows = pd.DataFrame(dict(shots=[1e5] * 4, method=["en"] * 3 + ["uniform"], amp_access=[False] * 3 + [None],
                             pp_rot=["none"] * 4, S2_before=[0.0] * 4, S2_after=[0.0] * 4, rounds=[3, 3, 3, None],
                             exploration=[0.0] * 3 + [None], initial_sectors=[None, "0", "0", None],
                             gradual_sector_growth=[False, True, True, None],
                             sector_admission_scorer=[None, None, "support_residual_norm", None],
                             sector_admission_threshold=[None, None, 1e-6, None]))
    out = prepare(rows, SimpleNamespace(min_shots=1))
    assert out.sector_selection.tolist()[:3] == ["all_states", "growth", "support_residual_norm_1e-06"]
    assert pd.isna(out.sector_selection.iloc[3])


def test_fermi_distance_frame_check_does_not_depend_on_the_cache(tmp_path):
    """Without --fermi_level_distance_in_any_frame, the Fermi-distance order is refused where the orbital energies do not ascend,
    whether or not the UCSF cache holds the run's seed state. The check sat in compute_pair_selection, which a cache hit skips,
    and the flag is not in the cache key: on a warm cache the run sampled round 1 and failed at round 2 (bug ledger O-42)."""
    import shutil
    if not os.path.exists(BENCH_H4):
        pytest.skip("H4 benchmark FCIDUMP not present")
    fcidump = str(tmp_path / "h4.fcidump")
    shutil.copy(BENCH_H4, fcidump)
    np.save(fcidump + "_mo_energy.npy", np.array([0.3, -0.5, 0.1, 0.9]))        # not ascending: not an HF frame
    def run(out, *extra):
        return subprocess.run(
            [sys.executable, "main.py", fcidump, "0", "3", "0", "3", "--max_seniority", "4", "--shots", "600", "--seed", "3",
             "--per_state_seeding", "--theta_ref_seniority", "0", "--orbene_source", "sidecar", "--nparal", "1",
             "--adaptive_sampling", "--adaptive_sampling_scorer", "en", "--no_explicit_access_to_qsense_amplitudes",
             "--adaptive_n_rounds", "3", *ADMISSION, "--cache_dir", str(tmp_path / "cache"), "--output_dir", str(out), *extra],
            cwd=_ROOT, capture_output=True, text=True, timeout=300)

    cold = run(tmp_path / "cold")
    assert cold.returncode != 0 and "needs orbital energies that ascend" in cold.stderr
    with_flag = run(tmp_path / "with_flag", "--fermi_level_distance_in_any_frame")        # fills the cache
    assert with_flag.returncode == 0, with_flag.stderr[-3000:]
    warm = run(tmp_path / "warm")
    assert warm.returncode != 0 and "needs orbital energies that ascend" in warm.stderr and "Loaded" not in warm.stdout
