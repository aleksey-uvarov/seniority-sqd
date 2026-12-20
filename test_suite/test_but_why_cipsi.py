"""notebooks/but_why/cipsi.py on H2O (6o, 8e, 225 determinants): FCI limit, growth factor, whole configurations, save/load, cache lookup."""
import itertools
import math
import os
import sys
from collections import defaultdict

import numpy as np
import pyci
import pytest

REPO = os.path.join(os.path.dirname(__file__), "..")
sys.path[:0] = [REPO, os.path.join(REPO, "notebooks")]
from but_why import cipsi  # noqa: E402
from but_why import systems  # noqa: E402

H2O = os.path.join(REPO, "hamiltonians", "H2O_Symmetric_stretches", "h2o_0_96_ccpvdz_6o8e_FCIDUMP")
FULL_SPACE = math.comb(6, 4) ** 2
N_UP = 4


@pytest.fixture(scope="module")
def hamiltonian_and_fci_energy():
    ham = pyci.hamiltonian(H2O)
    wfn = pyci.fullci_wfn(ham.nbasis, N_UP, N_UP)
    wfn.add_all_dets()
    return ham, float(pyci.sparse_op(ham, wfn).solve(n=1, tol=1e-12)[0][0])


def run_h2o(seed_texts, *, growth, complete, singlet):
    alpha, beta = cipsi.strings_of_occupation_texts(seed_texts)
    return cipsi.run_cipsi(H2O, alpha, beta, growth_factor_per_iteration=growth, maximum_determinants=FULL_SPACE, en_pt2_stop_threshold_hartree=0.0,
                           en_pt2_of_the_last_state=True, eigensolver_tolerance=1e-12, complete_spatial_configurations=complete,
                           enforce_spin_symmetry=singlet)


@pytest.mark.parametrize("complete, singlet", [(False, False), (False, True), (True, True)])
def test_cipsi_grown_to_the_whole_space_reaches_the_fci_energy(hamiltonian_and_fci_energy, complete, singlet):
    _, fci_energy = hamiltonian_and_fci_energy
    result = run_h2o(["222200"], growth=2.0, complete=complete, singlet=singlet)
    assert result.stop_reason in ("maximum_determinants", "no_connected_outside_determinant")
    assert result.iterations[-1].determinants >= 0.9 * FULL_SPACE                 # a few determinants H does not connect may stay out
    assert abs(result.iterations[-1].variational_energy_hartree - fci_energy) < 1e-9
    energies = [i.variational_energy_hartree for i in result.iterations]
    if complete or not singlet:                                                   # the soft penalty's root is not the lowest root of H
        assert all(later <= earlier + 1e-10 for earlier, later in zip(energies, energies[1:]))      # variational principle on nested sets


def test_each_step_adds_the_growth_factor_except_the_one_the_cap_limits():
    result = run_h2o(["222200"], growth=1.5, complete=False, singlet=False)
    sizes = [i.determinants for i in result.iterations]
    for before, after in zip(sizes[:-2], sizes[1:-1]):
        assert after == before + math.ceil(0.5 * before)
    assert sizes[-1] <= FULL_SPACE and sizes[-1] <= sizes[-2] + math.ceil(0.5 * sizes[-2])
    for k, size in enumerate(sizes):                                              # nested: iteration k's set is the first `size` strings
        assert len(result.determinants_of_iteration(k)[0]) == size


def test_completed_configurations_hold_every_ms_zero_assignment_of_their_open_shells():
    result = run_h2o(["222200", "222ab0", "2aabb2"], growth=2.0, complete=True, singlet=True)
    for k, iteration in enumerate(result.iterations):
        alpha, beta = (strings.tolist() for strings in result.determinants_of_iteration(k))
        members = defaultdict(set)
        for a, b in zip(alpha, beta):
            members[(a & b, a ^ b)].add(a)
        assert len(alpha) == len(set(zip(alpha, beta)))
        for (closed, open_shells), alphas in members.items():
            open_orbitals = [p for p in range(6) if open_shells >> p & 1]
            every_assignment = {closed | sum(1 << p for p in chosen) for chosen in itertools.combinations(open_orbitals, N_UP - closed.bit_count())}
            assert alphas == every_assignment
        assert abs(iteration.spin_squared) < 1e-8                                 # S^2-closed sets: the singlet solve succeeds
    assert result.iterations[0].determinants == 1 + 2 + 6                         # 222200 (1), 222ab0 -> ab+ba (2), 2aabb2 -> C(4, 2) (6)


def test_a_completed_step_stays_within_the_growth_budget_unless_it_is_one_configuration_that_does_not_fit():
    result = run_h2o(["222200"], growth=2.0, complete=True, singlet=True)
    sizes = [i.determinants for i in result.iterations]
    assert any(after - before > before for before, after in zip(sizes, sizes[1:]))      # the case exists in this run (2 -> 8)
    for k, (before, after) in enumerate(zip(sizes, sizes[1:])):
        alpha, beta = result.determinants_of_iteration(k + 1)
        added_configurations = {(a & b, a ^ b) for a, b in zip(alpha[before:].tolist(), beta[before:].tolist())}
        assert after - before <= math.ceil(1.0 * before) or len(added_configurations) == 1


def test_the_save_and_load_round_trip_keeps_settings_iterations_strings_and_coefficients(tmp_path):
    result = run_h2o(["222200"], growth=2.0, complete=True, singlet=True)
    path = tmp_path / "run.npz"
    result.save_npz(path)
    loaded = cipsi.CipsiResult.load_npz(path)
    assert loaded.settings == result.settings and loaded.stop_reason == result.stop_reason
    assert loaded.iterations == result.iterations                                 # dataclass equality: every field of every iteration
    assert (loaded.alpha_strings == result.alpha_strings).all() and (loaded.beta_strings == result.beta_strings).all()
    assert np.array_equal(loaded.coefficients, result.coefficients)
    assert result.settings["singlet_penalty_hartree"] > 0 and result.settings["soft_singlet_penalty_hartree"] is None


def test_the_diagonal_energies_are_the_diagonal_of_the_pyci_operator(hamiltonian_and_fci_energy):
    ham, _ = hamiltonian_and_fci_energy
    wfn = pyci.fullci_wfn(ham.nbasis, N_UP, N_UP)
    wfn.add_all_dets()
    determinants = wfn.to_det_array()
    op = pyci.sparse_op(ham, wfn)
    expected = np.array([op.get_element(i, i) for i in range(op.shape[0])])
    assert np.allclose(cipsi.diagonal_energies(ham, determinants[:, 0, 0], determinants[:, 1, 0]), expected, atol=1e-10)


def test_hci_from_a_seed_reaches_the_fci_energy_with_the_dimension_and_spin_of_every_iteration(hamiltonian_and_fci_energy):
    _, fci_energy = hamiltonian_and_fci_energy
    alpha, beta = cipsi.strings_of_occupation_texts(["222200"])
    table = cipsi.run_hci(H2O, alpha, beta, threshold_hartree=0.0, eigensolver_tolerance=1e-12)
    assert list(table["iteration"]) == list(range(len(table))) and table["dim"].iloc[0] == 1
    assert (table["dim"].diff().dropna() > 0).all() and abs(table["E"].iloc[-1] - fci_energy) < 1e-9
    assert abs(table["spin_squared"].iloc[-1]) < 1e-8


def test_the_seeds_are_the_af_pair_and_the_252_determinants_with_every_orbital_singly_occupied():
    alpha, beta = cipsi.seed_determinants("af_pair")
    assert alpha.tolist() == [0b0000011111, 0b1111100000] and beta.tolist() == [0b1111100000, 0b0000011111]
    alpha, beta = cipsi.seed_determinants("seniority10")
    assert len(alpha) == 252 and (alpha & beta == 0).all() and (alpha | beta == 1023).all() and len(set(alpha.tolist())) == 252
    assert (np.bitwise_count(alpha) == 5).all() and alpha[0] == 31
    with pytest.raises(KeyError):
        cipsi.seed_determinants("hf")


def test_a_cached_trajectory_is_read_back_and_an_unknown_name_is_refused(tmp_path, monkeypatch):
    monkeypatch.setattr(systems, "CACHE", tmp_path)
    name = "af_pair_seed_whole_configurations_singlet"
    result = run_h2o(["222200"], growth=2.0, complete=True, singlet=True)
    (tmp_path / "cipsi").mkdir()
    result.save_npz(tmp_path / "cipsi" / f"{cipsi.RECORDED_RUNS[name].file_stem}.npz")
    loaded = cipsi.cipsi_trajectory(name)                                         # a hit: nothing is computed
    assert loaded.iterations == result.iterations
    with pytest.raises(KeyError):
        cipsi.cipsi_trajectory("hf_seed")


RECORDED = {name: systems.CACHE / "cipsi" / f"{run.file_stem}.npz" for name, run in cipsi.RECORDED_RUNS.items()}


@pytest.mark.skipif(not all(path.exists() for path in RECORDED.values()), reason="the six recorded CIPSI runs are not in the cache")
def test_the_six_recorded_runs_have_the_settings_and_first_dimensions_of_their_specification():
    for name, run in cipsi.RECORDED_RUNS.items():
        result = cipsi.cipsi_trajectory(name)
        settings, seed = result.settings, cipsi.seed_determinants(run.seed)
        assert settings["seed_alpha_strings"] == seed[0].tolist() and settings["seed_beta_strings"] == seed[1].tolist()
        assert settings["maximum_determinants"] == run.maximum_determinants and settings["eigensolver_tolerance"] == run.eigensolver_tolerance
        assert settings["complete_spatial_configurations"] == run.complete_spatial_configurations
        assert settings["enforce_spin_symmetry"] == run.enforce_spin_symmetry
        sizes = [i.determinants for i in result.iterations]
        assert sizes == sorted(set(sizes)) and sizes[-1] <= run.maximum_determinants and result.stop_reason == "maximum_determinants"
        assert sizes[0] == (252 if run.complete_spatial_configurations or run.seed == "seniority10" else 2)


def test_the_figure_box_names_the_singlet_penalty_a_run_recorded_and_1_ha_for_runs_that_did_not():
    result = run_h2o(["222200"], growth=2.0, complete=True, singlet=True)
    assert "$H + 0.2$ Ha" in cipsi.cipsi_spin_text(result, "AF seed")             # today's core penalty, stored in the settings
    del result.settings["singlet_penalty_hartree"]                                # the six recorded files lack the key: they used 1 Ha
    assert "$H + 1$ Ha" in cipsi.cipsi_spin_text(result, "AF seed")


@pytest.mark.skipif(not all(path.exists() for path in RECORDED.values()) or not (systems.CACHE / "cipsi" / f"{cipsi.HCI_FILE_STEM}.csv").exists()
                    or not systems.SYSTEMS["fe2s2"].report_dir.exists(), reason="the recorded CIPSI runs or the grid report are not available")
def test_every_registered_figure_is_drawn_by_name_with_its_curves():
    import matplotlib.pyplot as plt
    expected_lines = {"seniority10_seed": 4, "af_seed": 4, "spin_targeted_single_determinants": 5, "soft_penalty_against_spin_completed": 2,
                      "af_and_seniority10_seeds": 5}                              # SQuAD, report HCI (AF), HCI from the seed, and the CIPSI curves
    assert set(expected_lines) == set(cipsi.FIGURE_NAMES)
    for name, count in expected_lines.items():
        figure = cipsi.figure_error_against_dimension(name)
        labels = [line.get_label() for line in figure.axes[0].get_lines() if not line.get_label().startswith("_")]
        assert len(labels) == count and sum(label.startswith("CIPSI") for label in labels) == 2
        plt.close(figure)
    with pytest.raises(KeyError):
        cipsi.figure_error_against_dimension("no_such_figure")
