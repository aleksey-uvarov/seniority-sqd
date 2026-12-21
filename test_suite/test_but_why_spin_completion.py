"""notebooks/but_why/spin_completion.py: completion is closed under S^2 and gives a definite spin (synthetic, water FCIDUMP); log-log interpolation."""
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
