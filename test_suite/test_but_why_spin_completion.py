"""notebooks/but_why/spin_completion.py: completion is complete, idempotent and closed under S^2 (synthetic, water FCIDUMP); recorded N2 numbers when run data exist."""
import os
import sys

import numpy as np
import pandas as pd
import pytest

REPO = os.path.join(os.path.dirname(__file__), "..")
sys.path[:0] = [REPO, os.path.join(REPO, "notebooks")]
from but_why import determinant_sets as ds  # noqa: E402
from but_why import spin_completion as sc  # noqa: E402
from but_why import systems  # noqa: E402

WATER = os.path.join(REPO, "hamiltonians", "H2O_Symmetric_stretches", "h2o_0_96_ccpvdz_6o8e_FCIDUMP")
NORB_WATER, NELEC_WATER = 6, (4, 4)


def random_keys(count: int, norb: int, nelec: tuple[int, int], seed: int) -> np.ndarray:
    """Keys of ``count`` random determinants (repeats collapse)."""
    generator = np.random.default_rng(seed)
    pick = lambda n: sum(1 << int(p) for p in generator.choice(norb, n, replace=False))      # noqa: E731
    return systems.to_keys([pick(nelec[0]) for _ in range(count)], [pick(nelec[1]) for _ in range(count)])


def test_a_completed_set_is_fully_spin_complete_and_keeps_the_original_determinants():
    keys = random_keys(12, 8, (4, 4), seed=1)
    completed = ds.spin_completion(keys)
    assert ds.spin_completeness(completed)[0] == 1.0
    assert np.isin(keys, completed).all() and len(completed) >= len(keys)


def test_completion_is_idempotent_and_adds_only_m_s_zero_determinants_of_the_same_patterns():
    keys = random_keys(20, 8, (4, 4), seed=2)
    completed = ds.spin_completion(keys)
    assert np.array_equal(ds.spin_completion(completed), completed)
    assert set(ds.spatial_patterns(completed)[0].tolist()) == set(ds.spatial_patterns(keys)[0].tolist())
    alpha, beta = systems.from_keys(completed)
    assert (np.bitwise_count(alpha) == 4).all() and (np.bitwise_count(beta) == 4).all()


def test_a_single_open_shell_determinant_is_incomplete_and_a_closed_shell_one_is_complete():
    open_shell = systems.to_keys([0b0111], [0b1011])        # open orbitals 2 and 3: two assignments, one present
    closed_shell = systems.to_keys([0b0011], [0b0011])
    assert ds.spin_completeness(open_shell)[0] == 0.0 and ds.spin_completeness(closed_shell)[0] == 1.0
    assert len(ds.spin_completion(open_shell)) == 2 and len(ds.spin_completion(closed_shell)) == 1


def test_the_number_of_completed_determinants_is_a_binomial_per_pattern():
    keys = systems.to_keys([0b000111], [0b111000])          # six open shells: C(6,3) = 20 assignments
    assert len(ds.spin_completion(keys)) == 20


# ── S^2 on determinants, signs included ──────────────────────────────────────────────────────────────────────────────────────────


def raise_spin(alpha: int, beta: int) -> list[tuple[tuple[int, int], int]]:
    """S_+ = sum_p a+_{p alpha} a_{p beta} on |alpha string, beta string>: (determinant, sign) pairs."""
    result = []
    for p in range(32):
        if beta >> p & 1 and not alpha >> p & 1:
            below = (1 << p) - 1
            parity = bin(alpha).count("1") + bin(beta & below).count("1") + bin(alpha & below).count("1")
            result.append((((alpha | 1 << p), beta & ~(1 << p)), -1 if parity % 2 else 1))
    return result


def lower_spin(alpha: int, beta: int) -> list[tuple[tuple[int, int], int]]:
    """S_- = sum_p a+_{p beta} a_{p alpha}: (determinant, sign) pairs."""
    result = []
    for p in range(32):
        if alpha >> p & 1 and not beta >> p & 1:
            below = (1 << p) - 1
            parity = bin(alpha & below).count("1") + bin(alpha).count("1") - 1 + bin(beta & below).count("1")
            result.append(((alpha & ~(1 << p), beta | 1 << p), -1 if parity % 2 else 1))
    return result


def s_squared_images(alpha: int, beta: int) -> dict[tuple[int, int], float]:
    """S^2 |alpha, beta> = (S_- S_+ + S_z^2 + S_z) |alpha, beta> as {determinant: coefficient}."""
    sz = (bin(alpha).count("1") - bin(beta).count("1")) / 2
    images: dict[tuple[int, int], float] = {(alpha, beta): sz * sz + sz}
    for up, sign_up in raise_spin(alpha, beta):
        for down, sign_down in lower_spin(*up):
            images[down] = images.get(down, 0.0) + sign_up * sign_down
    return images


def s_squared_matrix(dets: list[tuple[int, int]]) -> np.ndarray:
    """Dense S^2 over ``dets``; raises if an image leaves the list (the set is not closed under S^2)."""
    index = {det: i for i, det in enumerate(dets)}
    matrix = np.zeros((len(dets), len(dets)))
    for j, (alpha, beta) in enumerate(dets):
        for det, coefficient in s_squared_images(alpha, beta).items():
            if coefficient != 0.0:
                matrix[index[det], j] += coefficient
    return matrix


def all_determinants(norb: int, nelec: tuple[int, int]) -> list[tuple[int, int]]:
    from itertools import combinations
    strings = lambda n: [sum(1 << p for p in c) for c in combinations(range(norb), n)]      # noqa: E731
    return [(a, b) for a in strings(nelec[0]) for b in strings(nelec[1])]


def test_the_s_squared_helper_has_the_eigenvalues_s_times_s_plus_one_on_the_whole_space():
    eigenvalues = np.linalg.eigvalsh(s_squared_matrix(all_determinants(4, (2, 2))))
    assert set(np.round(eigenvalues, 8).tolist()) <= {0.0, 2.0, 6.0}
    assert np.isclose(eigenvalues, np.round(eigenvalues)).all()


def test_a_completed_space_is_closed_under_s_squared_and_an_incomplete_one_is_not():
    keys = random_keys(15, NORB_WATER, NELEC_WATER, seed=3)
    alpha, beta = systems.from_keys(ds.spin_completion(keys))
    s_squared_matrix(list(zip(alpha.tolist(), beta.tolist())))               # KeyError if an image leaves the space
    open_shell = [(0b001111, 0b011101)]                                       # two open shells, one of two assignments
    with pytest.raises(KeyError):
        s_squared_matrix(open_shell)


def test_the_lowest_state_of_h_in_a_completed_water_space_has_a_definite_spin():
    pyci = pytest.importorskip("pyci")
    keys = ds.spin_completion(random_keys(30, NORB_WATER, NELEC_WATER, seed=4))
    hamiltonian = pyci.hamiltonian(WATER)
    wfn = pyci.fullci_wfn(hamiltonian.nbasis, *NELEC_WATER)
    alpha, beta = systems.from_keys(keys)
    for a, b in zip(alpha.tolist(), beta.tolist()):
        wfn.add_det([a, b])
    vector = pyci.sparse_op(hamiltonian, wfn).solve(n=1, tol=1e-10)[1][0]
    dets = wfn.to_det_array()
    s_squared = s_squared_matrix([(int(a), int(b)) for a, b in zip(dets[:, 0, 0], dets[:, 1, 0])])
    spin_value = vector @ s_squared @ vector
    assert np.linalg.norm(s_squared @ vector - spin_value * vector) < 1e-6 and abs(spin_value - round(spin_value)) < 1e-6


# ── the tables' arithmetic ───────────────────────────────────────────────────────────────────────────────────────────────────────


def test_error_at_fixed_dimension_interpolates_a_power_law_exactly_and_is_nan_outside():
    dimensions = np.array([100.0, 1000.0, 10000.0, 50000.0])
    table = pd.DataFrame({"plain_dimension": dimensions, "post_hoc_dimension": dimensions})
    for prefix in ("plain", "post_hoc", "in_loop", "singlet"):
        table[f"{prefix}_dimension"] = dimensions
        table[f"{prefix}_error_mHa"] = 5.0 * (dimensions / 100.0) ** -2.0
    at = sc.error_at_fixed_dimension(table)
    assert list(at.dimension) == [300, 1000, 3000, 6000, 10000, 20000, 30000, 45000]
    assert np.allclose(at.plain, 5.0 * (at.dimension / 100.0) ** -2.0) and np.allclose(at.singlet, at.plain)
    assert sc.error_at_fixed_dimension(table.assign(plain_dimension=dimensions * 4, post_hoc_dimension=dimensions * 4, in_loop_dimension=dimensions * 4)
                                       ).in_loop.isna().iloc[0]


def test_error_at_interpolates_between_unsorted_points_and_is_nan_outside():
    assert np.isclose(sc.error_at([1000.0, 100.0], [0.05, 5.0], 10 ** 2.5), 0.5)                 # log-log midpoint of (100, 5) and (1000, 0.05)
    assert np.isnan(sc.error_at([1000.0, 100.0], [0.05, 5.0], 99.0)) and np.isnan(sc.error_at([1000.0, 100.0], [0.05, 5.0], 1001.0))


def test_power_of_ten_writes_mathtext():
    assert sc.power_of_ten(1e-12) == "10$^{-12}$" and sc.power_of_ten(5e-5) == "5×10$^{-5}$" and sc.power_of_ten(1e4) == "10$^{4}$"


def test_the_thresholds_of_the_drawn_seed_are_loosest_first_and_fe2s2_adds_the_extra_ones():
    fe2s2, n2 = systems.SYSTEMS["fe2s2"], systems.SYSTEMS["n2_1.10"]
    thresholds = sc.comparison_thresholds(fe2s2)
    assert sc.comparison_seed(fe2s2) == "af" and sc.comparison_seed(n2) == "hf"
    assert thresholds == sorted(thresholds, reverse=True) and thresholds[0] == 1e-3 and thresholds[-1] == 1e-5 and 6e-5 in thresholds
    assert sc.comparison_thresholds(n2)[0] == 1e-2 and sc.comparison_thresholds(n2)[-1] == 1e-5


def test_an_unknown_growth_variant_is_refused():
    with pytest.raises(AssertionError):
        sc.grown_with_completion(systems.SYSTEMS["n2_1.50"], "hf", 1e-2, "unknown")


# ── recorded numbers (need the N2 report and PyCI) ───────────────────────────────────────────────────────────────────────────────


def n2_report_present() -> bool:
    folder = systems.SYSTEMS["n2_1.50"].report_dir / "csv"
    return folder.exists() and any(folder.glob("*round_runs.csv")) and systems.SYSTEMS["n2_1.50"].fcidump.exists()


@pytest.mark.skipif(not n2_report_present(), reason="the N2 10o grid report (csv/*round_runs.csv) or its FCIDUMP is absent")
def test_the_loosest_n2_threshold_gives_the_recorded_plain_completed_and_in_loop_numbers(tmp_path, monkeypatch):
    pytest.importorskip("pyci")
    monkeypatch.setattr(systems, "CACHE", tmp_path)
    system, energy_exact = systems.SYSTEMS["n2_1.50"], sc.reference_energy(systems.SYSTEMS["n2_1.50"])
    plain = systems.hci_set(system, "hf", 1e-2)
    completed = ds.spin_completion(plain["keys"])
    error = lambda keys: (systems.span_energy(system, keys) - energy_exact) * 1e3      # noqa: E731
    assert (plain["dim"], len(completed)) == (176, 236)                                  # in_loop_spin_completion_check.log, n2_10o 1.50 eps 0.01
    assert abs(error(plain["keys"]) - 13.41) < 5e-3 and abs(error(completed) - 11.59) < 5e-3
    in_loop = sc.grown_with_completion(system, "hf", 1e-2, "in_loop")
    assert in_loop["dimension"] == 236 and np.array_equal(in_loop["keys"], completed)
    assert abs((in_loop["energy"] - energy_exact) * 1e3 - 11.59) < 5e-3


def fe2s2_report_present() -> bool:
    folder = systems.SYSTEMS["fe2s2"].report_dir / "csv"
    return folder.exists() and any(folder.glob("*round_runs.csv")) and systems.SYSTEMS["fe2s2"].fcidump.exists()


@pytest.mark.skipif(not fe2s2_report_present(), reason="the [2Fe-2S] grid report (csv/*round_runs.csv) or its FCIDUMP is absent")
def test_singlet_hci_at_7e_5_gives_the_recorded_numbers_for_both_scores(tmp_path, monkeypatch):
    pytest.importorskip("pyci")
    monkeypatch.setattr(systems, "CACHE", tmp_path)
    system = systems.SYSTEMS["fe2s2"]
    error = lambda grown: (grown["energy"] - sc.reference_energy(system)) * 1e3      # noqa: E731
    largest_term, summed = sc.singlet_growth_by_score(system, 7e-5, "largest_term"), sc.singlet_growth_by_score(system, 7e-5, "summed_coupling")
    assert largest_term["dimension"] == 24668 and abs(error(largest_term) - 0.057108) < 1e-5      # in_loop_check_table, singlet column
    assert summed["dimension"] == 27066 and abs(error(summed) - 0.014098) < 1e-5                  # score test, 2026-12-20
    assert ds.spin_completeness(summed["keys"])[0] == 1.0


@pytest.mark.skipif(not n2_report_present(), reason="the N2 10o grid report (csv/*round_runs.csv) or its FCIDUMP is absent")
def test_a_squad_bag_is_made_spin_complete_by_completion_and_the_report_has_no_in_loop_curve_for_n2(tmp_path, monkeypatch):
    monkeypatch.setattr(systems, "CACHE", tmp_path)
    system = systems.SYSTEMS["n2_1.50"]
    run = systems.squad_headline_runs(system).dropna(subset=["round_psi0_file"]).iloc[0]
    bag = systems.squad_bag(run.round_psi0_file)[0]
    completed = ds.spin_completion(bag)
    assert 0.0 < ds.spin_completeness(bag)[0] <= 1.0 and ds.spin_completeness(completed)[0] == 1.0 and np.isin(bag, completed).all()
    assert sc.sqdlab_in_loop_curve(system).empty
    assert len(sc.squad_error_by_round(system)) >= 3
