"""The review's fixes D3, D4, D9, the pair-order warning (D5) and D1's explicit-reference warning (review 2026-12-04).

Checked:
- D3: make_Uvec_full builds no full-space matrices unless asked, and its states are the same arrays either way;
- D4: <S^2> of a subspace state equals the dense FCI embedding's (PySCF spin_square) to 1e-12, and 2S+1 is PySCF's formula;
- D1: an explicit --theta_ref_seniority at the maximum attainable seniority warns once when a paired seed builds its reference;
- D5: the driver and sqdlab warn when a study declares no pair order, and pass the same fallback as before;
- D9: the UCSF key carries the seed-donor rule under sector admission only, an entry made before it is read where it is, a run
  without admission refuses an admission seed's entry; sqdlab fails loudly when the CSF-span weights are not cached;
  pyci_coupling_to_bag gives the same bits whatever its row blocks; --build_the_ucsf_cache_entry_only and the seed-stage warm-up.
"""
import os
import subprocess
import sys
from dataclasses import replace

import numpy as np
import pytest
from pyscf import ao2mo, gto, scf, tools

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _path in (_ROOT, os.path.join(_ROOT, "experiments")):
    if _path not in sys.path:
        sys.path.insert(0, _path)

import csf_ucsf_cache  # noqa: E402
import main  # noqa: E402
import per_csf_thetas  # noqa: E402
import utilcsf  # noqa: E402

BENCH_H4 = os.path.join(_ROOT, "benchmark_parallelizations", "bench_h4.fcidump")
N2_2_50 = os.path.join(_ROOT, "hamiltonians", "N2_at_different_stretch_distances", "10o", "minimal_examples_no_cheating_orbenes",
                       "n2_2_50_ccpvdz_10o10e_FCIDUMP")


@pytest.fixture(scope="module")
def h6(tmp_path_factory):
    mol = gto.M(atom="; ".join(f"H 0 0 {1.8 * k}" for k in range(6)), basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run()
    path = str(tmp_path_factory.mktemp("h6") / "h6")
    tools.fcidump.from_integrals(path, mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff, ao2mo.kernel(mol, mf.mo_coeff),
                                 mf.mo_coeff.shape[1], mol.nelectron, nuc=mf.energy_nuc(), ms=0)
    np.save(path + "_mo_energy.npy", mf.mo_energy)
    _, Enuc, obt, tbt, orbene, nelec, obt_spatial = main.load_molecular_data(
        path, mo_energy_file=path + "_mo_energy.npy", orbene_source="sidecar")
    norb = obt_spatial.shape[0]
    list_CSF, list_SOMO_DMO = main.CSFs(norb, nelec, 0, norb - 1, 2, l_pair_ex=False, l_single_spin_coupling=True)
    selection = main.compute_pair_selection(list_CSF, list_SOMO_DMO, 0, norb - 1, Enuc, obt, tbt, orbene, 0.0, 1, excluded_mo=[],
                                            pair_amplitude_source="mp2", ucsf_pair_excitation_order="fermi_level_distance",
                                            fcidump_path=path, nelec=nelec)
    return dict(path=path, nelec=nelec, norb=norb, selection=selection)


# ── D3 ────────────────────────────────────────────────────────────────────────

def test_make_uvec_full_builds_no_full_space_matrices_and_the_same_states(h6):
    selection = h6["selection"]
    rng = np.random.default_rng(1)
    thetas = [[float(rng.uniform(-0.7, 0.7)) for _ in groups] for groups in selection["list_list_ia"]]
    arguments = (selection["list_list_ia"], thetas, False, selection["list_list_genmat"], selection["start_end"],
                 [[v] for v in selection["sym_CSF_vec"]], selection["pair_ex_space"])
    assert sum(len(t) for t in thetas) > 10
    lean = utilcsf.make_Uvec_full(*arguments)
    full = utilcsf.make_Uvec_full(*arguments, build_full_space_matrices=True)
    assert lean[0] is None and lean[1] is None
    for lean_states, full_states in ((lean[2], full[2]), (lean[3], full[3])):
        assert len(lean_states) == len(full_states)
        for a_list, b_list in zip(lean_states, full_states):
            for a, b in zip(a_list, b_list):
                assert all(np.array_equal(np.asarray(x), np.asarray(y)) for x, y in zip(a, b))
    # the full-space matrices hold each state's rotated and unrotated vectors at its subspace's rows
    columns = sum(len(states) for states in full[3])
    assert full[0].shape == full[1].shape == (selection["start_end"][-1][-1], columns)


# ── D4 ────────────────────────────────────────────────────────────────────────

def _dense_spin_square(sds, coeffs, norb, neleca, nelecb):
    """<S^2> and 2S+1 by the FCI-length embedding and PySCF's spin_square (what main.py's [SPIN] line used before)."""
    import pyscf.fci
    civec = np.zeros((pyscf.fci.cistring.num_strings(norb, neleca), pyscf.fci.cistring.num_strings(norb, nelecb)))
    for sd, c in zip(sds, coeffs):
        a_str, b_str = main.spinorb_to_ab_bitstrings(sd)
        civec[pyscf.fci.cistring.str2addr(norb, neleca, a_str), pyscf.fci.cistring.str2addr(norb, nelecb, b_str)] = c
    ss, multiplicity = pyscf.fci.spin_op.spin_square(civec, norb, (neleca, nelecb))
    return float(ss), float(multiplicity)


@pytest.mark.parametrize("norb,nalpha,size", [(6, 3, 120), (8, 4, 900), (8, 3, 400)])
def test_the_subspace_spin_square_is_the_dense_embeddings(norb, nalpha, size):
    import pyscf.fci
    rng = np.random.default_rng(norb * 100 + size)
    strings = pyscf.fci.cistring.make_strings(range(norb), nalpha)
    pairs = rng.choice(len(strings) ** 2, size=size, replace=False)
    sds = [main.ab_bitstrings_to_spinorb(int(strings[p // len(strings)]), int(strings[p % len(strings)]), norb) for p in pairs]
    for trial in range(3):
        coeffs = rng.normal(size=size)
        coeffs /= np.linalg.norm(coeffs)
        new = main.compute_spin_expectation(sds, coeffs, norb, nalpha, nalpha)
        old = _dense_spin_square(sds, coeffs, norb, nalpha, nalpha)
        assert abs(new[0] - old[0]) <= 1e-12 and abs(new[1] - old[1]) <= 1e-12


def test_the_spin_of_a_pyci_state_needs_distinct_determinants():
    sd = main.ab_bitstrings_to_spinorb(0b011, 0b101, 4)
    with pytest.raises(ValueError, match="distinct"):
        main.compute_spin_expectation([sd, sd], np.array([0.6, 0.8]), 4, 2, 2)


# ── D1: an explicit maximum-seniority reference ───────────────────────────────

def _h4(out, *extra):
    return subprocess.run(
        [sys.executable, "main.py", BENCH_H4, "0", "3", "0", "3", "--max_seniority", "4", "--shots", "600", "--seed", "3",
         "--per_state_seeding", "--pair_amplitude_source", "en-csf", "--orbene_source", "diag_h1", "--nparal", "1",
         "--adaptive_sampling", "--adaptive_sampling_scorer", "en", "--adaptive_n_rounds", "3", "--export_round_history",
         "--cache_dir", str(out / "cache"), "--output_dir", str(out / "files"), "--sector_admission_scorer",
         "support_residual_norm", "--sector_admission_threshold", "1e-8", "--enforce_spin_symmetry", "--enrich_samples",
         "--enrich_between_rounds", "--en_csf_angle_reference", "previous_round_psi0", "--ucsf_pair_excitation_order",
         "two_state_lowering_vs_own_csf", *extra], cwd=_ROOT, capture_output=True, text=True, timeout=600)


@pytest.mark.skipif(not os.path.exists(BENCH_H4), reason="H4 benchmark FCIDUMP not present")
def test_an_explicit_maximum_seniority_reference_warns_once_when_a_paired_seed_builds_it(tmp_path):
    run = _h4(tmp_path / "explicit", "--initial_sectors", "0", "--theta_ref_seniority", "4")
    assert run.returncode == 0, run.stderr[-3000:]
    warnings = [line for line in run.stderr.splitlines() if line.startswith("WARNING")]
    assert len(warnings) == 1 and "--theta_ref_seniority 4, the maximum attainable seniority" in warnings[0]
    assert "D1" in warnings[0]
    # the seed sector at the maximum seniority has no pair: no reference is built and nothing is said
    unpaired = _h4(tmp_path / "unpaired", "--initial_sectors", "4", "--theta_ref_seniority", "4")
    assert unpaired.returncode == 0, unpaired.stderr[-3000:]
    assert not [line for line in unpaired.stderr.splitlines() if line.startswith("WARNING")]


# ── D9: the cache key's donor rule, cache-entry warm-up ───────────────────────

@pytest.mark.skipif(not os.path.exists(BENCH_H4), reason="H4 benchmark FCIDUMP not present")
def test_admission_keys_its_seed_by_the_donor_rule_and_stops_at_the_entry_when_asked(tmp_path):
    run = _h4(tmp_path, "--initial_sectors", "0", "--theta_ref_seniority", "0", "--build_the_ucsf_cache_entry_only",
              "--sample_only", "--sample_output", str(tmp_path / "samples.txt"))
    assert run.returncode == 0, run.stderr[-3000:]
    [entry] = (tmp_path / "cache").glob("ucsf__*")
    assert "__donors-seed_states__" in entry.name and f"UCSF cache entry {entry.name} built; stopping" in run.stderr
    assert not (tmp_path / "samples.txt").exists() and not (tmp_path / "files").exists()
    again = _h4(tmp_path, "--initial_sectors", "0", "--theta_ref_seniority", "0", "--build_the_ucsf_cache_entry_only",
                "--sample_only", "--sample_output", str(tmp_path / "samples.txt"))
    assert again.returncode == 0 and f"UCSF cache entry {entry.name} found; stopping" in again.stderr


def test_the_donor_rule_is_a_key_field_of_en_csf_only_and_changes_no_other_key():
    fields = {"seniority_spec": [0], "lowest_mo_csf": 0, "highest_mo_csf": 9}
    common = dict(csf_fields=fields, orbene_source="sidecar", mo_energy_fingerprint=None, lowest_mo_ucsf=0, highest_mo_ucsf=9,
                  mp2_ampld_thrsh=0.0, avo=False, mol_stem="m", theta_ref_seniority=0,
                  ucsf_pair_excitation_order="fermi_level_distance")
    plain, _ = csf_ucsf_cache.ucsf_cache_key(**common, pair_amplitude_source="en-csf")
    seed, seed_fields = csf_ucsf_cache.ucsf_cache_key(**common, pair_amplitude_source="en-csf",
                                                     en_csf_angle_donors=csf_ucsf_cache.SEED_STATES_AS_DONORS)
    assert seed != plain and "__donors-seed_states__" in seed and seed_fields["en_csf_angle_donors"] == "seed_states"
    assert csf_ucsf_cache.ucsf_cache_key(**common, pair_amplitude_source="mp2", en_csf_angle_donors="seed_states") == \
        csf_ucsf_cache.ucsf_cache_key(**common, pair_amplitude_source="mp2")
    assert csf_ucsf_cache.SEED_STATES_AS_DONORS == per_csf_thetas.SEED_STATES_AS_DONORS
    assert main.seed_donor_rule("en-csf", True) == "seed_states"
    assert main.seed_donor_rule("en-csf", False) is None and main.seed_donor_rule("mp2", True) is None


def test_an_entry_made_before_the_key_had_the_donor_rule_is_read_where_it_is(tmp_path):
    arguments = dict(csf_fields={"seniority_spec": [0], "lowest_mo_csf": 0, "highest_mo_csf": 3}, orbene_source="diag_h1",
                     mo_energy_fingerprint=None, lowest_mo_ucsf=0, highest_mo_ucsf=3, mp2_ampld_thrsh=0.0, avo=False,
                     pair_amplitude_source="en-csf", theta_ref_seniority=0, mol_stem="h4")
    state = [[np.array([1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0])], [15], np.array([1.0])]
    earlier_key, earlier_fields = csf_ucsf_cache.ucsf_cache_key(**arguments)
    # nothing cached: the key with the rule
    key, _, loaded = main.load_the_ucsf_cache_entry(str(tmp_path), arguments, "seed_states")
    assert loaded is None and "__donors-seed_states__" in key
    csf_ucsf_cache.save_entries(str(tmp_path), earlier_key, earlier_fields, [state])
    key, fields, loaded = main.load_the_ucsf_cache_entry(str(tmp_path), arguments, "seed_states")
    assert key == earlier_key and fields == earlier_fields and loaded is not None
    # without the rule the earlier key is the key, as before
    assert main.load_the_ucsf_cache_entry(str(tmp_path), arguments, None)[0] == earlier_key
    # once an entry under the rule's key exists, it is the one read
    new_key, new_fields = csf_ucsf_cache.ucsf_cache_key(**arguments, en_csf_angle_donors="seed_states")
    csf_ucsf_cache.save_entries(str(tmp_path), new_key, new_fields, [state])
    assert main.load_the_ucsf_cache_entry(str(tmp_path), arguments, "seed_states")[0] == new_key


def test_a_run_without_admission_refuses_an_admission_seeds_entry():
    with pytest.raises(RuntimeError, match="sector-admission seed"):
        main.refuse_a_cached_entry_of_an_admission_seed({"direct": 3, "donors": "seed_states"}, "entry")
    main.refuse_a_cached_entry_of_an_admission_seed({"direct": 3}, "entry")
    main.refuse_a_cached_entry_of_an_admission_seed(None, "entry")


def test_pyci_coupling_to_bag_gives_the_same_bits_whatever_its_row_blocks():
    from utils_sample_reallocation_optimized import pyci_coupling_to_bag
    if not os.path.exists(N2_2_50):
        pytest.skip("N2 FCIDUMP not present")
    import pyscf.fci
    rng = np.random.default_rng(7)
    strings = pyscf.fci.cistring.make_strings(range(10), 5)
    chosen = rng.choice(len(strings) ** 2, size=700, replace=False)
    sds = [main.ab_bitstrings_to_spinorb(int(strings[p // len(strings)]), int(strings[p % len(strings)]), 10) for p in chosen]
    for n_bag in (90, 500):                 # rows: the bag, then the requested determinants
        bag, requested = sds[:n_bag], sds[n_bag:]
        psi0 = rng.normal(size=n_bag)
        whole = pyci_coupling_to_bag(requested, bag, psi0, N2_2_50, 10, rows_per_operator=None)
        assert np.count_nonzero(whole) > 10
        for rows in (1, 7, 64, 4096):
            assert np.array_equal(pyci_coupling_to_bag(requested, bag, psi0, N2_2_50, 10, rows_per_operator=rows), whole)


def test_sqdlab_refuses_to_solve_the_csf_span_of_a_run_that_did_not_cache_it(tmp_path):
    from sqdlab.ucsf_states import RunStates, StateCacheMiss
    from csf_span_screen import span_weights_path
    if not os.path.exists(BENCH_H4):
        pytest.skip("H4 benchmark FCIDUMP not present")
    _, Enuc, obt, tbt, orbene, nelec, obt_spatial = main.load_molecular_data(BENCH_H4, orbene_source="diag_h1")
    csfs, somo_dmo = main.CSFs(4, nelec, 0, 3, 4, l_pair_ex=False, l_single_spin_coupling=True)
    key, fields = main.csf_cache_key(molecule_fingerprint=main.cache_file_fingerprint(BENCH_H4), nelec=nelec, n_spatialmo=4,
                                     lowest_mo_csf=0, highest_mo_csf=3, seniorities=None, max_seniority=4,
                                     mol_stem="bench_h4")
    csf_ucsf_cache.save_entries(str(tmp_path), key, fields, csfs, somo_dmo=somo_dmo)
    config = dict(input_molecule=BENCH_H4, lowest_mo_csf=0, highest_mo_csf=3, lowest_mo_ucsf=0, highest_mo_ucsf=3,
                  max_seniority=4, cache_dir=str(tmp_path), pair_amplitude_source="en-csf", theta_ref_seniority=0,
                  orbene_source="diag_h1", csf_span_weight_threshold=1e-3, ucsf_pair_excitation_order="fermi_level_distance")
    with pytest.raises(StateCacheMiss, match="CSF-span weights"):
        RunStates(config)
    np.save(span_weights_path(str(tmp_path / key)), np.ones(len(csfs)))
    with pytest.raises(StateCacheMiss, match="no UCSF cache entry"):        # past the screen, which read the cached weights
        RunStates(config)


# ── D5's warning and the warm-ups ─────────────────────────────────────────────

def test_the_driver_warns_once_about_an_undeclared_pair_order_and_passes_the_same_fallback(capsys):
    import parameter_sweep_naive_grid_search as driver
    config = dict(input_molecule=N2_2_50, lowest_mo_csf=0, highest_mo_csf=9, lowest_mo_ucsf=0, highest_mo_ucsf=9,
                  max_seniority=10, shots=1000, pair_amplitude_source="en-csf")
    driver._UNDECLARED_PAIR_ORDER_WARNED.clear()
    first, _ = driver.main_command(config, "results_without_an_order")
    second, _ = driver.main_command(config, "results_without_an_order")
    err = capsys.readouterr().err
    assert err.count("WARNING: results_without_an_order: no --ucsf-pair-excitation-order declared") == 1
    assert "global_energy_lowering" in err
    assert first[first.index("--ucsf_pair_excitation_order") + 1] == "global_energy_lowering" and first == second
    driver.main_command({**config, "ucsf_pair_excitation_order": "fermi_level_distance"}, "results_with_an_order")
    driver.main_command({**config, "read_only": True, "read_from": "x.txt"}, "processing_without_an_order")
    assert "WARNING" not in capsys.readouterr().err


def test_the_driver_forwards_the_cache_entry_warm_up_and_keys_it_apart():
    import parameter_sweep_naive_grid_search as driver
    config = dict(input_molecule=N2_2_50, lowest_mo_csf=0, highest_mo_csf=9, lowest_mo_ucsf=0, highest_mo_ucsf=9,
                  max_seniority=10, shots=1000, pair_amplitude_source="en-csf", ucsf_pair_excitation_order="fermi_level_distance",
                  sample_only=True, cache_dir="cache")
    warm = {**config, "build_the_ucsf_cache_entry_only": True}
    assert "--build_the_ucsf_cache_entry_only" in driver.main_command(warm)[0]
    assert "--build_the_ucsf_cache_entry_only" not in driver.main_command(config)[0]
    assert driver.config_to_key(warm) != driver.config_to_key(config)
    assert driver.config_to_key({**config, "build_the_ucsf_cache_entry_only": False}) == driver.config_to_key(config)


def _study(tmp_path, knobs):
    """A one-experiment study over the [2Fe-2S] (10e,10o) FCIDUMP that needs no stored sweep data."""
    from sqdlab.config import load_study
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
frames = {{ canonical = "hamiltonians/Fe2S2/fe2s2_10e10o_FCIDUMP" }}
[[experiment]]
system = "fe"
frame = "canonical"
methods = ["en"]
replicates = 2
cache_dir = "{tmp_path / 'cache'}"
knobs = {{ {knobs} }}
""")
    study = load_study(toml)
    return study, next(e for e in study.experiments.values() if e.generate)


FIXED_SECTORS = ('csf_space = "0-9", ucsf_space = "0-9", senset = "0-2-4-6-8-10", angles = "en-csf", orbene = "diag_h1", '
                 'shots = [1000], rounds = 3')
ADMISSION = ('csf_space = "0-9", ucsf_space = "0-9", senset = "0-2-4-6-8-10", angles = "en-csf", orbene = "diag_h1", '
             'theta_ref = "10", pair_order = "fermi_level_distance", sector_admission_scorer = ["support_residual_norm"], '
             'sector_admission_threshold = [1e-6], en_csf_angle_reference = "previous_round_psi0", enforce_spin_symmetry = true, '
             'enrich_between_rounds = true, shots = [1000, 10000], rounds = 3, initial_sectors = ')


def test_sqdlab_warns_about_an_experiment_without_a_pair_order(tmp_path, capsys):
    from sqdlab.sweep import plan
    study, exp = _study(tmp_path, FIXED_SECTORS)
    calls = plan(study, exp)
    assert f"WARNING: {study.name}/{exp.name} declares no pair_order" in capsys.readouterr().err
    assert not any("--ucsf-pair-excitation-order" in c.argv for c in calls)          # the driver's fallback, as before
    plan(study, replace(exp, knobs={**exp.knobs, "pair_order": ("fermi_level_distance",)}))
    assert "declares no pair_order" not in capsys.readouterr().err


@pytest.mark.parametrize("seed", ['"10"', '"0"'])
def test_sqdlab_warms_up_the_seed_stage_once_per_seed_entry_with_the_cells_own_call(tmp_path, seed):
    from sqdlab.sweep import plan
    study, exp = _study(tmp_path, ADMISSION + seed)
    calls = plan(study, exp)
    [warm] = [c for c in calls if c.stage == "warmup"]               # two replicates (two budgets each): one seed entry
    samples = [c for c in calls if c.stage != "warmup"]
    assert len(samples) == 2 and warm.cache_key.startswith("seed_entry:") and "_seed_" in warm.output.name
    assert "--build-the-ucsf-cache-entry-only" in warm.argv and "--sample-only" in warm.argv
    assert warm.argv[warm.argv.index("--nparal") + 1] == "1" and warm.argv[warm.argv.index("--shots") + 1] == "1000"
    for flag in ("--initial-sectors", "--theta-ref-seniority", "--sector-admission-scorer", "--ucsf-pair-excitation-order",
                 "--en-csf-angle-reference", "--csf-active-spaces"):
        assert warm.argv[warm.argv.index(flag) + 1] == samples[0].argv[samples[0].argv.index(flag) + 1]
    other_seed = plan(study, replace(exp, knobs={**exp.knobs, "initial_sectors": ("8",)}))
    assert [c.cache_key for c in other_seed if c.stage == "warmup"] != [warm.cache_key]
