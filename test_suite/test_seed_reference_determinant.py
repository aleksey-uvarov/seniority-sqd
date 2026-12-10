"""Sector admission's seed given as one determinant: main.py --seed_reference_determinant (bug ledger O-56, 2026-12-06).

Checked:
- parsing: the characters, M_S = 0, the length (CSF window or FCIDUMP), core and above-window orbitals, the electrons, the seniority;
- the seed state before its pair rotations and the angle reference: for the HF string they are the arrays the sector seed "0"
  and its seniority-0 reference give, bit for bit; nothing is diagonalized;
- validate_arguments: the configuration wins over --initial_sectors and --theta_ref_* (one warning each, no refusal), and needs
  sector admission; the D1 warning when admission resolves the angle reference to the maximum attainable seniority;
- old command lines keep their cache keys and export names (the stored N2 headline cell's), and the new ones differ by design;
- main.py end to end on H4: the HF determinant reproduces the sector seed byte for byte; an open-shell determinant starts from
  one determinant that spin completion fills;
- the sweep driver's knob and [SEED] record, and sqdlab's round-file token, knob and seed-state check;
- the seed's name (--seed_reference_name, 2026-12-06, R-54): the file token _<name>, its rule against every parser, its
  requirement, the cache keys without it (one entry for one determinant under two names), the (22e,16o) names under 255
  bytes, the driver's pairing and sqdlab's study-level check.
"""
import os
import subprocess
import sys
from types import SimpleNamespace

import numpy as np
import pytest

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _path in (_ROOT, os.path.join(_ROOT, "experiments")):
    if _path not in sys.path:
        sys.path.insert(0, _path)

import per_csf_thetas  # noqa: E402
import seed_reference_determinant as seed_module  # noqa: E402

N2_2_50 = os.path.join(_ROOT, "hamiltonians", "N2_at_different_stretch_distances", "10o", "minimal_examples_no_cheating_orbenes",
                       "n2_2_50_ccpvdz_10o10e_FCIDUMP")
BENCH_H4 = os.path.join(_ROOT, "benchmark_parallelizations", "bench_h4.fcidump")
# the stored N2 (10e,10o) 2.50 A headline cell (replicate 1, exact PT, eps1 1e-12, b 1e4, D_res 1e-6): its sampling command
STORED_N2_HEADLINE = [
    N2_2_50, "0", "9", "0", "9", "--mp2_ampld_thrsh", "0.0", "--max_seniority", "10", "--nparal", "1", "--orbene_source", "sidecar",
    "--pair_amplitude_source", "en-csf", "--theta_ref_seniority", "0", "--eigensolver_tol", "1e-08", "--seed", "2036838584",
    "--export_allocation", "--export_round_history", "--export_subspace_ground_states", "--adaptive_sampling", "--per_state_seeding",
    "--enforce_spin_symmetry", "--en_csf_angle_cap_magnitude", "fifth_pi", "--ucsf_pair_excitation_order", "fermi_level_distance",
    "--adaptive_sampling_scorer", "en", "--exploration", "0.0", "--adaptation", "1.0", "--rounds_policy",
    "until_energy_lowering_below_threshold", "--rounds_policy_energy_lowering_threshold", "1e-12", "--shots_per_round_policy",
    "fixed_shots_to_highest_scored_state", "--shots_per_round_policy_fixed_shots", "10000", "--no_explicit_access_to_qsense_amplitudes",
    "--enrich_between_rounds", "--initial_sectors", "0", "--sector_admission_scorer", "support_residual_norm",
    "--sector_admission_threshold", "1e-06", "--en_csf_angle_reference", "previous_round_psi0", "--sample_only", "--sample_output", "x"]
STORED_N2_HEADLINE_STEM = ("_n2_2_50_ccpvdz_10o10e_FCIDUMP_csf0-9_ucsf0-9_sen10_shotsbmax10000_uniform_adaptive_scoreren_expl0.0_adapt1.0"
                           "_roundsdE1e-12_tol1e-08_enrichrounds_spinS0_sectors0_admitDres1e-06_anglerefpsi0_donorsadm_noqsenseamp")


def _with(arguments, flag, value=None):
    """``arguments`` with ``flag`` (and its value) replaced, or removed when ``value`` is None."""
    k = arguments.index(flag)
    return arguments[:k] + ([] if value is None else [flag, value]) + arguments[k + 2:]


# ── parsing ───────────────────────────────────────────────────────────────────

def test_a_window_string_gets_its_core_and_empty_orbitals_and_a_full_one_is_checked():
    seed = seed_module.parse("ab2ba000", 10, 8, 1, 8, [0, 2, 4, 6])
    assert seed.text_as_given == "ab2ba000" and seed.text_over_every_orbital == "2ab2ba0000"
    full = seed_module.parse("2ab2ba0000", 10, 8, 1, 8, [0, 2, 4, 6])
    assert full.text_over_every_orbital == seed.text_over_every_orbital and np.array_equal(full.occupation, seed.occupation)
    assert seed.open_shells == full.open_shells == (1, 2, 4, 5) and seed.doubly_occupied_in_window == (3,) and seed.seniority == 4
    assert seed.open_shell_mask == 0b110110
    assert seed_module.open_shell_mask_of_text("2ab2ba0000", 10, 1) == seed.open_shell_mask
    assert seed_module.open_shell_mask_of_text("ab2ba000", 10, 1) == seed.open_shell_mask
    np.testing.assert_array_equal(seed.occupation[:6], [1, 1, 1, 0, 0, 1])


@pytest.mark.parametrize("text, message", [
    ("22222x0000", "characters ['x']"),
    ("aaa2200000", "M_S"),
    ("222220000", "9 characters"),
    ("2222220000", "12 electrons"),
    ("a2222b0000", "seniority 2, not one of the run's [0, 4]"),
])
def test_parsing_names_what_is_wrong(text, message):
    with pytest.raises(ValueError, match=message.replace("[", r"\[").replace("]", r"\]")):
        seed_module.parse(text, 10, 10, 0, 9, [0, 4])


def test_a_full_string_keeps_the_core_doubly_occupied_and_the_orbitals_above_the_window_empty():
    with pytest.raises(ValueError, match="core orbital"):
        seed_module.parse("a2b2220000", 10, 10, 1, 8, [0, 2])
    with pytest.raises(ValueError, match="above the window"):
        seed_module.parse("2222200002", 10, 10, 0, 8, [0, 2])


def test_the_seed_state_of_the_hf_string_is_the_sector_seed_and_its_reference_bit_for_bit():
    import main
    _, Enuc, obt, tbt, _, nelec, obt_spatial = main.load_molecular_data(N2_2_50, orbene_source="sidecar")
    seed = seed_module.parse("2222200000", obt_spatial.shape[0], nelec, 0, 9, [0, 2, 4, 6, 8, 10])
    csfs, somo_dmo = main.CSFs(obt_spatial.shape[0], nelec, 0, 9, 10, l_pair_ex=False, l_single_spin_coupling=True, seniorities=[0])
    [csf] = csfs
    mine = seed.csf()
    assert np.array_equal(mine[0][0], csf[0][0]) and mine[0][0].dtype == csf[0][0].dtype and mine[1] == csf[1]
    assert np.array_equal(mine[2], csf[2]) and mine[2].dtype == csf[2].dtype
    assert [seed.somo_dmo()] == somo_dmo
    old_psi, old_info = per_csf_thetas.build_seniority_reference_state(obt_spatial.shape[0], nelec, 0, 9, 0, Enuc, obt, tbt,
                                                                       nparal=1, verbose=False)
    psi, info = seed_module.reference_state(seed, Enuc, obt, tbt)
    assert info == old_info and psi[1] == old_psi[1]
    assert all(np.array_equal(x, y) for x, y in zip(psi[0], old_psi[0])) and np.array_equal(psi[2], old_psi[2])


def test_an_open_shell_reference_is_the_determinant_itself_and_nothing_is_diagonalized(monkeypatch):
    import main
    _, Enuc, obt, tbt, _, nelec, obt_spatial = main.load_molecular_data(BENCH_H4, orbene_source="diag_h1")
    monkeypatch.setattr(per_csf_thetas, "build_seniority_reference_state",
                        lambda *a, **k: (_ for _ in ()).throw(AssertionError("dense reference built")))
    seed = seed_module.parse("ab20", obt_spatial.shape[0], nelec, 0, 3, [0, 2, 4])
    psi, info = seed_module.reference_state(seed, Enuc, obt, tbt)
    assert info["ref_sen"] == 2 and info["ref_ndets"] == 1 and info["ref_ncsf"] == 1
    import utilcsf
    assert info["E_ref"] == float(utilcsf.Helm_between_CSFs(Enuc, obt, tbt, seed.csf(), seed.csf()))
    assert len(psi[0]) == 1 and np.array_equal(psi[0][0], seed.occupation)


def test_a_seed_state_outside_the_determinants_sector_is_refused():
    seed = seed_module.parse("ab20", 4, 4, 0, 3, [0, 2, 4])
    assert seed_module.seed_state_errors([seed.csf()], seed) == []
    other = seed_module.parse("2ab0", 4, 4, 0, 3, [0, 2, 4])
    assert "outside" in seed_module.seed_state_errors([other.csf()], seed)[0]
    assert "2 seed states" in seed_module.seed_state_errors([seed.csf(), seed.csf()], seed)[0]


# ── validate_arguments ────────────────────────────────────────────────────────

def _parsed(arguments):
    from main import make_parser
    return make_parser().parse_args(arguments)


def test_the_configuration_wins_over_the_seed_sectors_and_the_angle_reference_with_one_warning_each(capsys):
    from main import validate_arguments
    args = _parsed(STORED_N2_HEADLINE + ["--seed_reference_determinant", "2222200000", "--seed_reference_name", "HF_seed"])
    validate_arguments(args)
    warnings = [line for line in capsys.readouterr().err.splitlines() if line.startswith("WARNING")]
    assert warnings == [
        "WARNING: --initial_sectors 0 is ignored: --seed_reference_determinant sets the seed sector and the en-csf angle reference",
        "WARNING: --theta_ref_seniority 0 is ignored: --seed_reference_determinant sets the seed sector and the en-csf angle reference"]
    assert args.initial_sectors is None and args.theta_ref_seniority is None and not args.theta_ref_hf
    args = _parsed(_with(_with(STORED_N2_HEADLINE, "--theta_ref_seniority"), "--initial_sectors")
                   + ["--theta_ref_hf", "--seed_reference_determinant", "2222200000", "--seed_reference_name", "HF_seed"])
    validate_arguments(args)
    assert [line for line in capsys.readouterr().err.splitlines() if line.startswith("WARNING")] == [
        "WARNING: --theta_ref_hf is ignored: --seed_reference_determinant sets the seed sector and the en-csf angle reference"]
    args = _parsed(_with(STORED_N2_HEADLINE, "--initial_sectors") + ["--seed_reference_determinant", "2222200000",
                                                                      "--seed_reference_name", "HF_seed"])
    validate_arguments(args)       # no --initial_sectors needed
    assert validate_and_stem(args) == STORED_N2_HEADLINE_STEM.replace("_sectors0_", "_HF_seed_")


def validate_and_stem(args):
    from main import export_file_stem
    return export_file_stem(args)


def test_the_seed_determinant_needs_sector_admission_and_a_valid_string():
    from main import validate_arguments
    without_admission = _with(_with(_with(STORED_N2_HEADLINE, "--sector_admission_scorer"), "--sector_admission_threshold"),
                              "--initial_sectors")
    with pytest.raises(ValueError, match="needs --sector_admission_scorer"):
        validate_arguments(_parsed(without_admission + ["--seed_reference_determinant", "2222200000",
                                                        "--seed_reference_name", "HF_seed"]))
    with pytest.raises(ValueError, match="M_S"):
        validate_arguments(_parsed(STORED_N2_HEADLINE + ["--seed_reference_determinant", "a222200000",
                                                         "--seed_reference_name", "HF_seed"]))
    with pytest.raises(ValueError, match="needs --initial_sectors"):
        validate_arguments(_parsed(_with(STORED_N2_HEADLINE, "--initial_sectors")))


def test_the_seed_seniorities_come_from_the_determinant_or_the_sectors():
    from main import seed_sector_seniorities
    assert seed_sector_seniorities(SimpleNamespace(seed_reference_determinant=None, initial_sectors="0-2-4")) == [0, 2, 4]
    assert seed_sector_seniorities(SimpleNamespace(seed_reference_determinant="aaaaabbbbb", initial_sectors="0")) == [10]


# ── old command lines keep their keys and names ─────────────────────────────

def test_the_stored_headline_cell_keeps_its_export_names_and_cache_keys():
    import main
    from csf_ucsf_cache import csf_cache_key, file_fingerprint, ucsf_cache_key
    args = _parsed(STORED_N2_HEADLINE)
    main.validate_arguments(args)
    assert main.export_file_stem(args) == STORED_N2_HEADLINE_STEM
    fingerprint = file_fingerprint(N2_2_50)
    csf_key, csf_fields = csf_cache_key(fingerprint, 10, 10, 0, 9, [0], 10, mol_stem="n2_2_50_ccpvdz_10o10e_FCIDUMP")
    assert csf_key == "csf__n2_2_50_ccpvdz_10o10e_FCIDUMP__csf0-9__sen0__5de5730b" and "seed_reference" not in csf_fields
    ucsf_key, _ = ucsf_cache_key(csf_fields, "sidecar", None, 0, 9, 0.0, False, mol_stem="n2_2_50_ccpvdz_10o10e_FCIDUMP",
                                 pair_amplitude_source="en-csf", theta_ref_seniority=0, en_csf_angle_cap_magnitude="fifth_pi",
                                 ucsf_pair_excitation_order="fermi_level_distance")
    assert ucsf_key == ("ucsf__n2_2_50_ccpvdz_10o10e_FCIDUMP__csf0-9__ucsf0-9__sen0__mp20.0__avoFalse__ampen-csf__"
                        "pairorder-fermi_level_distance__8c46d975")
    seed_key, seed_fields = csf_cache_key(fingerprint, 10, 10, 0, 9, [0], 10, mol_stem="n2_2_50_ccpvdz_10o10e_FCIDUMP",
                                          seed_reference="2222200000")
    assert seed_fields["seed_reference"] == "2222200000" and seed_key.startswith(
        "csf__n2_2_50_ccpvdz_10o10e_FCIDUMP__csf0-9__sen0__seeddet2222200000__") and seed_key != csf_key


# ── main.py end to end ────────────────────────────────────────────────────────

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


@pytest.mark.skipif(not os.path.exists(BENCH_H4), reason="H4 benchmark FCIDUMP not present")
def test_main_an_open_shell_determinant_is_one_determinant_that_spin_completion_fills(tmp_path):
    run = _h4(tmp_path, "--seed_reference_determinant", "abab", "--seed_reference_name", "seed_full_open_shell")
    assert run.returncode == 0, run.stderr[-3000:]
    assert "ref=not_built_no_seed_pair" in run.stderr
    assert ("[SEED] reference_determinant=abab name=seed_full_open_shell seniority=4 sector=ucsf_7|ndets=6|lead_sen=4 "
            "seed_state_ndets=1") in run.stderr
    assert "+1 new determinants +5 spin partners (6 total)" in run.stdout
    assert "WARNING" not in run.stderr.replace("DeprecationWarning", "")


@pytest.mark.skipif(not os.path.exists(BENCH_H4), reason="H4 benchmark FCIDUMP not present")
def test_main_warns_once_when_admission_resolves_the_angle_reference_to_the_maximum_seniority(tmp_path):
    omitted = _h4(tmp_path / "omitted", "--initial_sectors", "0")
    assert omitted.returncode == 0, omitted.stderr[-3000:]
    warnings = [line for line in omitted.stderr.splitlines() if line.startswith("WARNING")]
    assert len(warnings) == 1 and "maximum attainable seniority 4" in warnings[0] and "D1" in warnings[0]
    explicit = _h4(tmp_path / "explicit", "--initial_sectors", "0", "--theta_ref_seniority", "0")
    assert explicit.returncode == 0 and not [line for line in explicit.stderr.splitlines() if line.startswith("WARNING")]


# ── sweep driver and sqdlab ───────────────────────────────────────────────────

def test_the_driver_forwards_the_seed_determinant_and_records_its_line():
    import parameter_sweep_naive_grid_search as driver
    config = dict(input_molecule=N2_2_50, lowest_mo_csf=0, highest_mo_csf=9, lowest_mo_ucsf=0, highest_mo_ucsf=9, max_seniority=10,
                  adaptive_sampling=True, adaptive_sampling_scorer="en", pair_amplitude_source="en-csf",
                  sector_admission_scorer="support_residual_norm", sector_admission_threshold=1e-6,
                  seed_reference_determinant="2222200000", seed_reference_name="HF_seed")
    command, _ = driver.main_command(config)
    assert command[command.index("--seed_reference_determinant") + 1] == "2222200000" and "--initial_sectors" not in command
    assert command[command.index("--seed_reference_name") + 1] == "HF_seed"
    assert driver.config_to_key(config) != driver.config_to_key({**config, "seed_reference_determinant": "2222020000"})
    assert driver.config_to_key(config) != driver.config_to_key({**config, "seed_reference_name": "other_seed"})
    line = ("[SEED] reference_determinant=aaaaabbbbb name=AF_seed seniority=10 sector=ucsf_511|ndets=252|lead_sen=10 "
            "seed_state_ndets=1 selected_pairs=0")
    assert driver.parse_seed_info_from_stderr("x\n" + line + "\ny") == dict(
        reference_determinant="aaaaabbbbb", name="AF_seed", seniority=10, sector="ucsf_511|ndets=252|lead_sen=10",
        seed_state_ndets=1, selected_pairs=0)
    record = driver.record_of_run(config, 0, "-1.0\n", line, 1.0, None)
    assert record["seed_info"]["seed_state_ndets"] == 1
    assert "seed_info" not in driver.record_of_run(config, 0, "-1.0\n", "", 1.0, None)


def test_sqdlab_reads_the_token_of_a_seed_determinant_and_accepts_its_smaller_seed_state():
    from sqdlab.layout import parse_round_file
    from sqdlab.registry import KNOBS
    from sqdlab.setting_diagnostics import states_ndets_match
    name = "round_history" + STORED_N2_HEADLINE_STEM.replace("_sectors0_", "_AF_seed_") + ".csv"
    parsed = parse_round_file(name)
    assert parsed["seed_reference_name"] == "AF_seed" and parsed["initial_sectors"] is None
    assert parsed["sector_admission_threshold"] == 1e-6 and parsed["en_csf_angle_reference"] == "previous_round_psi0"
    assert "seed_reference_determinant" not in parsed or parsed["seed_reference_determinant"] is None
    old = parse_round_file("round_history" + STORED_N2_HEADLINE_STEM + ".csv")
    assert old["initial_sectors"] == "0" and old["seed_reference_name"] is None
    assert KNOBS["seed_reference_determinant"].flag == "--seed-reference-determinant"
    space = SimpleNamespace(norb=10, pattern_size=np.zeros(1 << 10, dtype=int))
    space.pattern_size[0b1111111111] = 252
    space.pattern_size[0b0111111111] = 0
    masks, ndets = np.array([0b1111111111]), np.array([1])
    assert states_ndets_match(space, masks, ndets, {}) is False
    assert states_ndets_match(space, masks, ndets, {"seed_reference_determinant": "aaaaabbbbb", "csf_space": "0-9"}) is True
    # several states give one answer for the run (review 2026-12-07, F2: bool() of the per-state array raised)
    space.pattern_size[0b0000011111] = 10
    masks, ndets = np.array([0b1111111111, 0b0000011111, 0b0000011111]), np.array([1, 10, 9])
    seed = {"seed_reference_determinant": "aaaaabbbbb", "csf_space": "0-9"}
    assert states_ndets_match(space, masks, ndets, seed) is False
    assert states_ndets_match(space, masks[:2], ndets[:2], seed) is True


# ── the seed's name (--seed_reference_name, R-54) ─────────────────────────────

@pytest.mark.parametrize("name", ["AF_seed", "seed_full_open_shell", "HF_seed", "x", "AF2_seed", "seed", "Step2", "seeds42"])
def test_the_owners_names_and_other_word_names_pass_the_rule(name):
    from seed_reference_name import name_errors
    assert name_errors(name) == []


@pytest.mark.parametrize("name, message", [
    ("", "empty"), ("AF-seed", "letters and digits"), ("AF__seed", "letters and digits"), ("_AF", "letters and digits"),
    ("AF_", "letters and digits"), ("AF.seed", "letters and digits"), ("AF_step2", "'step'"), ("sectors0", "'sectors'"),
    ("admitted", "'admit'"), ("AF_noqsenseamp", "'noqsenseamp'"), ("spinS0", "'spinS'"), ("tol1e", "'tol'"),
    ("seed42", "random seed"), ("AF_seed7", "random seed"),
])
def test_a_name_that_a_file_name_parser_could_misread_is_refused(name, message):
    from seed_reference_name import name_errors
    errors = name_errors(name)
    assert errors and message in "; ".join(errors)


def test_every_name_the_rule_accepts_parses_back_from_main_pys_file_names_and_old_names_are_unchanged():
    from seed_reference_name import name_errors
    from sqdlab.layout import parse_round_file
    stems = [STORED_N2_HEADLINE_STEM, STORED_N2_HEADLINE_STEM.replace("_admitDres1e-06", "_firstrounduniformfrac0.25_admitDres1e-06"),
             STORED_N2_HEADLINE_STEM.replace("_spinS0", "").replace("_noqsenseamp", "")]
    for stem in stems:
        old = parse_round_file("round_history" + stem + ".csv")
        for name in ("AF_seed", "seed_full_open_shell", "HF_seed", "x", "A_b_c_d", "seed", "noqsense"):
            assert not name_errors(name)
            parsed = parse_round_file("round_history" + stem.replace("_sectors0_", f"_{name}_") + ".csv")
            assert parsed["seed_reference_name"] == name and parsed["initial_sectors"] is None
            # the seed knobs differ, and the legacy growth flag, read from the presence of _sectors (False for a seed run's record too)
            seed_knobs = ("seed_reference_name", "initial_sectors", "gradual_sector_growth")
            assert parsed["gradual_sector_growth"] is False
            assert ({k: v for k, v in parsed.items() if k not in seed_knobs} == {k: v for k, v in old.items() if k not in seed_knobs})
        assert old["seed_reference_name"] is None
    # a token the rule refuses is never read as a name: the name rule keeps the parse of such a file None
    assert parse_round_file("round_history" + STORED_N2_HEADLINE_STEM.replace("_sectors0_", "_sectors0_step6_proposeX_") + ".csv") is None


def test_main_needs_a_valid_name_with_the_determinant_and_refuses_one_without_it():
    from main import validate_arguments
    with pytest.raises(ValueError, match="needs --seed_reference_name"):
        validate_arguments(_parsed(STORED_N2_HEADLINE + ["--seed_reference_determinant", "2222200000"]))
    with pytest.raises(ValueError, match="random seed"):
        validate_arguments(_parsed(STORED_N2_HEADLINE + ["--seed_reference_determinant", "2222200000",
                                                         "--seed_reference_name", "seed42"]))
    with pytest.raises(ValueError, match="names a --seed_reference_determinant, which is not given"):
        validate_arguments(_parsed(STORED_N2_HEADLINE + ["--seed_reference_name", "HF_seed"]))


def test_the_canonical_22e16o_fcidump_name_with_the_af_seed_fits_in_255_bytes():
    import main
    arguments = ["hamiltonians/Fe2S2/FFP/fe2s2_22e16o_casscf_FCIDUMP_20261009", "0", "15", "0", "15", "--max_seniority", "10",
                 "--orbene_source", "diag_h1", "--pair_amplitude_source", "en-csf", "--eigensolver_tol", "1e-08", "--per_state_seeding",
                 "--enforce_spin_symmetry", "--en_csf_angle_cap_magnitude", "fifth_pi", "--ucsf_pair_excitation_order",
                 "fermi_level_distance", "--adaptive_sampling", "--adaptive_sampling_scorer", "en", "--rounds_policy",
                 "until_energy_lowering_below_threshold", "--rounds_policy_energy_lowering_threshold", "1e-12",
                 "--shots_per_round_policy", "fixed_shots_to_highest_scored_state", "--shots_per_round_policy_fixed_shots", "1000",
                 "--no_explicit_access_to_qsense_amplitudes", "--enrich_between_rounds", "--seed_reference_determinant",
                 "aaaaa222222bbbbb", "--sector_admission_scorer", "support_residual_norm", "--sector_admission_threshold", "1e-06",
                 "--en_csf_angle_reference", "previous_round_psi0", "--export_round_history", "--export_allocation",
                 "--export_subspace_ground_states", "--seed", "1", "--sample_only", "--sample_output", "x"]
    for name in ("AF_seed", "seed_full_open_shell"):
        args = _parsed(arguments + ["--seed_reference_name", name])
        main.validate_arguments(args)       # the guard of R-54 passes
        assert main.export_file_names_over_the_limit(args) == []
        assert f"_spinS0_{name}_admitDres1e-06_" in main.export_file_stem(args)


@pytest.mark.skipif(not os.path.exists(BENCH_H4), reason="H4 benchmark FCIDUMP not present")
def test_main_one_determinant_under_two_names_shares_one_cache_entry_and_writes_the_same_bytes(tmp_path):
    shared = str(tmp_path / "shared_cache")
    first = _h4(tmp_path / "first", "--seed_reference_determinant", "2200", "--seed_reference_name", "HF_seed",
                "--theta_ref_seniority", "0", "--cache_dir", shared)
    second = _h4(tmp_path / "second", "--seed_reference_determinant", "2200", "--seed_reference_name", "closed_shell_seed",
                 "--theta_ref_seniority", "0", "--cache_dir", shared)
    assert first.returncode == 0 and second.returncode == 0, second.stderr[-3000:]
    assert "Loaded 1 CSFs from cache" in second.stdout and "Loaded 1 UCSFs from cache" in second.stdout
    assert "Generated" not in second.stdout and "cache=miss" not in second.stderr
    from pathlib import Path
    assert len(list(Path(shared).glob("csf__*"))) == 1 and len(list(Path(shared).glob("ucsf__*"))) == 1
    for kind in ("round_history", "round_summary", "scorer_diagnostics", "ucsf_states"):
        [a] = (tmp_path / "first" / "files").glob(f"{kind}_*_HF_seed_*")
        [b] = (tmp_path / "second" / "files").glob(f"{kind}_*_closed_shell_seed_*")
        assert a.name.replace("_HF_seed_", "_closed_shell_seed_") == b.name
        if kind == "round_summary":      # its rebuild columns time the build, or say "hit"
            import pandas as pd
            x, y = pd.read_csv(a), pd.read_csv(b)
            timing = [c for c in x.columns if "seconds" in c or c == "rebuild_cache"]
            assert x.drop(columns=timing).equals(y.drop(columns=timing))
        else:
            assert a.read_bytes() == b.read_bytes(), kind


def test_the_driver_pairs_names_with_determinants_by_position_and_refuses_a_missing_or_shared_name():
    import parameter_sweep_naive_grid_search as driver
    driver.seed_reference_pairing_errors(None, None)
    driver.seed_reference_pairing_errors(["2222200000", "aaaaabbbbb"], ["HF_seed", "AF_seed"])
    for determinants, names, message in ((["2222200000"], None, "one name per"), (None, ["HF_seed"], "one name per"),
                                         (["2222200000", "aaaaabbbbb"], ["HF_seed"], "one name per"),
                                         (["2222200000", "aaaaabbbbb"], ["s", "s"], "each listed once"),
                                         (["2222200000"], ["seed42"], "random seed")):
        with pytest.raises(ValueError, match=message):
            driver.seed_reference_pairing_errors(determinants, names)
    ranges = {"seed_reference_determinant": ["2222200000", "aaaaabbbbb"], "seed_reference_name": ["HF_seed", "AF_seed"]}
    kept = [(d, n) for d in ranges["seed_reference_determinant"] for n in ranges["seed_reference_name"]
            if driver.seed_reference_name_pairs_with_its_determinant(dict(seed_reference_determinant=d, seed_reference_name=n), ranges)]
    assert kept == [("2222200000", "HF_seed"), ("aaaaabbbbb", "AF_seed")]
    config = dict(lowest_mo_csf=0, highest_mo_csf=9, lowest_mo_ucsf=0, highest_mo_ucsf=9, max_seniority=10, adaptive_sampling=True,
                  adaptive_sampling_scorer="en", pair_amplitude_source="en-csf", sector_admission_scorer="support_residual_norm",
                  sector_admission_threshold=1e-6, en_csf_angle_reference="previous_round_psi0", enforce_spin_symmetry=True,
                  enrich_between_rounds=True, seed_reference_determinant="2222200000")
    assert not driver.validate_config(config, 10, 10)
    assert driver.validate_config({**config, "seed_reference_name": "HF_seed"}, 10, 10)
    assert not driver.validate_config({**config, "seed_reference_name": "AF_step2"}, 10, 10)


def test_sqdlab_refuses_one_name_for_two_determinants_and_two_names_for_one_within_a_study():
    from sqdlab.config import seed_reference_pairing_errors_of_the_study

    def experiment(name, *cells):
        groups = [SimpleNamespace(name=f"g{i}", knobs=knobs) for i, knobs in enumerate(cells)]
        return SimpleNamespace(name=name, driver="qsense", generate=True, groups=groups, methods=("en",),
                               cell_knobs=lambda group, method: dict(group.knobs))

    hf = {"seed_reference_determinant": ("2222200000",), "seed_reference_name": ("HF_seed",)}
    af = {"seed_reference_determinant": ("aaaaabbbbb",), "seed_reference_name": ("AF_seed",)}
    assert seed_reference_pairing_errors_of_the_study([experiment("a", hf, af), experiment("b", hf, {})]) == []
    errors = seed_reference_pairing_errors_of_the_study([experiment("a", hf), experiment("b", {**af, "seed_reference_name": ("HF_seed",)})])
    assert any("the name HF_seed names two determinants" in e for e in errors)
    errors = seed_reference_pairing_errors_of_the_study([experiment("a", hf), experiment("b", {**hf, "seed_reference_name": ("other",)})])
    assert any("the determinant 2222200000 has two names" in e for e in errors)
    errors = seed_reference_pairing_errors_of_the_study([experiment("a", {"seed_reference_determinant": ("2222200000",)})])
    assert any("go together" in e for e in errors)


def test_sqdlab_names_the_seed_warm_up_after_the_seed_and_passes_the_determinant_with_it(tmp_path):
    from sqdlab.registry import KNOBS
    from sqdlab.sweep import seed_stage_warmups
    knobs = {"csf_space": ("0-9",), "ucsf_space": ("0-9",), "senset": ("0-2-4-6-8-10",), "angles": ("en-csf",),
             "orbene": ("diag_h1",), "pair_order": ("fermi_level_distance",), "sector_admission_scorer": ("support_residual_norm",),
             "sector_admission_threshold": (1e-6,), "en_csf_angle_reference": ("previous_round_psi0",),
             "enforce_spin_symmetry": (True,), "enrich_between_rounds": (True,), "shots": (1000,), "rounds": (3,),
             "seed_reference_determinant": ("aaaaabbbbb",), "seed_reference_name": ("AF_seed",)}
    [warm] = seed_stage_warmups(N2_2_50, knobs, "en", tmp_path, tmp_path / "cache")
    assert "seedname-AF_seed" in warm.output.name and "aaaaabbbbb" not in warm.output.name
    assert warm.argv[warm.argv.index("--seed-reference-determinant") + 1] == "aaaaabbbbb"
    assert warm.argv[warm.argv.index("--seed-reference-name") + 1] == "AF_seed"
    assert KNOBS["seed_reference_name"].flag == "--seed-reference-name" and KNOBS["seed_reference_determinant"].stem is None
