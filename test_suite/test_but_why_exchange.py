"""Tests of notebooks/but_why/exchange.py on small systems: seniority and ionic-class spaces, spin ladders against dense PySCF, block sums of <S_i.S_j>."""
from __future__ import annotations

import sys
from pathlib import Path
from typing import Callable

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / 'notebooks'))

from but_why import exchange, systems  # noqa: E402
from utils_sample_reallocation_optimized import spin_squared_matrix  # noqa: E402

pyscf = pytest.importorskip('pyscf')
from pyscf import ao2mo, fci  # noqa: E402
from pyscf.fci import cistring  # noqa: E402
from pyscf.tools import fcidump as pyscf_fcidump  # noqa: E402

H2_FCIDUMP = REPO / 'hamiltonians/h2_sto3g_0.7414_FCIDUMP'
ORBITALS = 4
NELEC = (2, 2)
IRONS = ((0, 1), (2, 3))        # the model's two 'irons'
PENALTY = 10.0         # the model's spin gaps reach 4 Ha, so the module's 1 Ha is too small here


@pytest.fixture(scope='module')
def model_fcidump(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """A random 4-orbital, 4-electron model with 8-fold symmetric two-electron integrals and no symmetry."""
    rng = np.random.default_rng(7)
    one_body = rng.standard_normal((ORBITALS, ORBITALS))
    one_body = one_body + one_body.T
    factors = rng.standard_normal((6, ORBITALS, ORBITALS))
    factors = factors + factors.transpose(0, 2, 1)
    two_body = np.einsum('kpq,krs->pqrs', factors, factors) * 0.2
    path = tmp_path_factory.mktemp('model') / 'FCIDUMP'
    pyscf_fcidump.from_integrals(str(path), one_body, two_body, ORBITALS, sum(NELEC), nuc=1.5, ms=0)
    return path


def loop_ionic_class(alpha: int, beta: int, orbital_count: int, irons: tuple[tuple[int, ...], tuple[int, ...]]) -> str:
    """'charge_transfer', 'within_one_iron' or '' for one determinant, by looping over orbitals (independent of the module)."""
    doubly = [p for p in range(orbital_count) if alpha >> p & 1 and beta >> p & 1]
    empty = [p for p in range(orbital_count) if not (alpha >> p & 1 or beta >> p & 1)]
    if len(doubly) != 1 or len(empty) != 1:
        return ''
    return 'within_one_iron' if (doubly[0] in irons[0]) == (empty[0] in irons[0]) else 'charge_transfer'


def seniority_rule(minimum_seniority: int) -> Callable[[np.ndarray, np.ndarray], np.ndarray]:
    """Keep rule of V_k for ``dense_ladder_reference``."""
    return lambda alpha, beta: systems.seniority((alpha << systems.KEY_SHIFT) | beta) >= minimum_seniority


def ionic_rule(ionic_class: str) -> Callable[[np.ndarray, np.ndarray], np.ndarray]:
    """Keep rule of V_4 plus the one-double-one-empty determinants of ``ionic_class``, by loops."""
    return lambda alpha, beta: np.array([np.bitwise_count(a ^ b) == ORBITALS or loop_ionic_class(int(a), int(b), ORBITALS, IRONS) == ionic_class for a, b in zip(alpha, beta)])


def dense_ladder_reference(fcidump: Path, nelec: tuple[int, int], keep_rule: Callable[[np.ndarray, np.ndarray], np.ndarray]) -> dict[int, float]:
    """Lowest energy of each spin S in a space: dense P H P of PySCF in the block M_S = S, eigenvectors told apart by <S^2>."""
    data = pyscf_fcidump.read(str(fcidump))
    orbital_count, one_body, two_body = data['NORB'], data['H1'], ao2mo.restore(1, data['H2'], data['NORB'])
    solver = fci.direct_spin1.FCI()
    lowest = {}
    for spin in exchange.spin_values(orbital_count, nelec):
        block = (nelec[0] + spin, nelec[1] - spin)
        shape = (cistring.num_strings(orbital_count, block[0]), cistring.num_strings(orbital_count, block[1]))
        effective = solver.absorb_h1e(one_body, two_body, orbital_count, block, 0.5)
        columns, squares = [], []
        for index in range(shape[0] * shape[1]):
            unit = np.zeros(shape)
            unit.flat[index] = 1.0
            columns.append((solver.contract_2e(effective, unit, orbital_count, block) + data['ECORE'] * unit).ravel())
            squares.append(fci.spin_op.contract_ss(unit, orbital_count, block).ravel())
        hamiltonian, spin_squared = np.array(columns).T, np.array(squares).T
        alpha = np.repeat(cistring.make_strings(range(orbital_count), block[0]), shape[1]).astype(np.uint64)
        beta = np.tile(cistring.make_strings(range(orbital_count), block[1]), shape[0]).astype(np.uint64)
        keep = keep_rule(alpha, beta)
        hamiltonian, spin_squared = hamiltonian[np.ix_(keep, keep)], spin_squared[np.ix_(keep, keep)]
        values, vectors = np.linalg.eigh(0.5 * (hamiltonian + hamiltonian.T))
        spins_squared = np.einsum('ij,jk,ki->i', vectors.T, spin_squared, vectors)
        match = np.abs(spins_squared - spin * (spin + 1)) < 1e-6
        if match.any():
            lowest[spin] = float(values[match][0])
    return lowest


def ladder_of(fcidump: Path, nelec: tuple[int, int], spaces: tuple[exchange.Space, ...], penalty: float = PENALTY):
    """The spin ladder of a small FCIDUMP through the module's own solver, uncached."""
    orbital_count = exchange.pyci_hamiltonian(fcidump).nbasis
    return exchange.build_spin_ladder(lambda space, spin: exchange.solve_lowest_state(fcidump, nelec, space, spin, penalty, IRONS), exchange.spin_values(orbital_count, nelec),
                                      penalty, spaces)


def test_seniority_filter_on_synthetic_keys() -> None:
    keys = systems.to_keys([0b0011, 0b0011, 0b0001, 0b1111, 0b0101], [0b0011, 0b0101, 0b0010, 0b0000, 0b1010])
    assert sorted(systems.seniority(keys)) == [0, 2, 2, 4, 4]
    assert len(exchange.keys_with_minimum_seniority(keys, 0)) == 5
    assert len(exchange.keys_with_minimum_seniority(keys, 2)) == 4
    assert len(exchange.keys_with_minimum_seniority(keys, 4)) == 2
    assert len(exchange.keys_with_minimum_seniority(keys, 6)) == 0
    assert set(systems.seniority(exchange.keys_with_minimum_seniority(keys, 2))) == {2, 4}


def test_determinant_blocks_have_the_counted_sizes() -> None:
    sizes = {k: len(exchange.determinant_block(ORBITALS, 2, 2, exchange.seniority_space(k))[0]) for k in (0, 2, 4)}
    assert sizes == {0: 36, 2: 30, 4: 6}                       # alpha = beta: 6; one shared orbital: 24; none: 6
    alpha, beta = exchange.determinant_block(ORBITALS, 3, 1, exchange.seniority_space(2))
    assert len(alpha) == 16 and np.all(np.bitwise_count(alpha) == 3) and np.all(np.bitwise_count(beta) == 1)
    assert exchange.determinant_block(ORBITALS, 4, 0, exchange.seniority_space(4))[0].tolist() == [15]


def test_spin_ladder_of_h2_equals_dense_pyscf() -> None:
    ladder = ladder_of(H2_FCIDUMP, (1, 1), (exchange.seniority_space(0),))
    reference = dense_ladder_reference(H2_FCIDUMP, (1, 1), seniority_rule(0))
    assert sorted(ladder.spin) == sorted(reference) == [0, 1]
    for row in ladder.itertuples():
        assert row.energy_hartree == pytest.approx(reference[row.spin], abs=1e-9)
    assert ladder.spin_squared_error.max() < 1e-6
    assert ladder.energy_hartree[0] < ladder.energy_hartree[1]


@pytest.mark.parametrize('minimum_seniority', [0, 2, 4])
def test_spin_ladder_of_the_model_equals_dense_pyscf(model_fcidump: Path, minimum_seniority: int) -> None:
    ladder = ladder_of(model_fcidump, NELEC, (exchange.seniority_space(minimum_seniority),))
    reference = dense_ladder_reference(model_fcidump, NELEC, seniority_rule(minimum_seniority))
    assert list(ladder.spin) == sorted(reference) == [0, 1, 2]
    for row in ladder.itertuples():
        assert row.energy_hartree == pytest.approx(reference[row.spin], abs=1e-9)
    assert ladder.spin_squared_error.max() < 1e-6


@pytest.mark.parametrize('ionic_class', exchange.IONIC_CLASSES)
def test_spin_ladder_of_an_ionic_class_space_equals_dense_pyscf(model_fcidump: Path, ionic_class: str) -> None:
    ladder = ladder_of(model_fcidump, NELEC, (exchange.ionic_space(ionic_class, ORBITALS),))
    reference = dense_ladder_reference(model_fcidump, NELEC, ionic_rule(ionic_class))
    assert list(ladder.spin) == sorted(reference) == [0, 1, 2]
    for row in ladder.itertuples():
        assert row.energy_hartree == pytest.approx(reference[row.spin], abs=1e-9)
    assert ladder.spin_squared_error.max() < 1e-6
    assert set(ladder.ionic_class) == {ionic_class}


def test_a_penalty_below_the_spin_gaps_is_caught_by_the_spin_squared_check(model_fcidump: Path) -> None:
    state = exchange.solve_lowest_state(model_fcidump, NELEC, exchange.seniority_space(2), 0, 1.0)
    assert abs(float(state['spin_squared'])) > 1e-6


def test_the_penalty_does_not_change_the_ladder(model_fcidump: Path) -> None:
    spaces = (exchange.seniority_space(0), exchange.seniority_space(2), exchange.ionic_space('charge_transfer', ORBITALS))
    first = ladder_of(model_fcidump, NELEC, spaces)
    doubled = ladder_of(model_fcidump, NELEC, spaces, 2 * PENALTY)
    assert np.abs(first.energy_hartree - doubled.energy_hartree).max() < 1e-9


def test_lande_intervals_and_summary_on_a_synthetic_ladder() -> None:
    import pandas as pd
    spins = np.arange(4)
    ladder = pd.DataFrame(dict(space='V_0', spin=spins, energy_hartree=-1.0 + 0.002 * spins * (spins + 1) / 2))      # J = 2 mHa exactly
    assert exchange.lande_intervals(ladder).coupling_millihartree.tolist() == pytest.approx([2.0, 2.0, 2.0])
    summary = exchange.ladder_summary(ladder)
    assert summary.ground_state_spin.iloc[0] == 0 and summary.coupling_spread_percent.iloc[0] == pytest.approx(0.0, abs=1e-9)
    ferromagnet = ladder.assign(energy_hartree=-1.0 - 0.002 * spins * (spins + 1) / 2)
    assert exchange.ladder_summary(ferromagnet).ground_state_spin.iloc[0] == 3
    assert exchange.ladder_gaps(ladder).energy_above_singlet_millihartree.tolist() == pytest.approx([0.0, 2.0, 6.0, 12.0])


def test_block_sums_of_the_spin_correlations_add_up_to_spin_squared() -> None:
    """A random state of V_2 (not an eigenstate): sum of <S_i.S_j> over all pairs equals <S^2> of the S^2 matrix."""
    alpha, beta = exchange.determinant_block(ORBITALS, 2, 2, exchange.seniority_space(2))
    keys = systems.to_keys(alpha, beta)
    coefficients = np.random.default_rng(3).standard_normal(len(keys))
    coefficients /= np.linalg.norm(coefficients)
    spin_squared = spin_squared_matrix(alpha, beta, ORBITALS)
    expected = float(coefficients @ (spin_squared @ coefficients))
    correlation = exchange.spin_correlation_matrix(systems.to_keys(alpha, beta), coefficients, ORBITALS, NELEC)
    sums = exchange.block_correlation_sums(correlation, ((0, 1), (2, 3)))
    assert correlation.sum() == pytest.approx(expected, abs=1e-10)
    assert sums['spin_squared_of_blocks'] == pytest.approx(expected, abs=1e-10)
    np.testing.assert_allclose(correlation, correlation.T, atol=1e-12)


def test_the_lowest_singlet_has_balanced_blocks(model_fcidump: Path) -> None:
    state = exchange.solve_lowest_state(model_fcidump, NELEC, exchange.seniority_space(0), 0, PENALTY)
    correlation = exchange.spin_correlation_matrix(state['keys'], state['coefficients'], ORBITALS, NELEC)
    sums = exchange.block_correlation_sums(correlation, ((0, 1), (2, 3)))
    assert sums['spin_squared_of_blocks'] == pytest.approx(0.0, abs=1e-8)
    assert sums['spin_squared_block_a'] == pytest.approx(sums['spin_squared_block_b'], abs=1e-8)       # S_A = -S_B on a singlet
    assert sums['spin_squared_block_a'] >= -1e-9 and sums['spin_squared_block_b'] >= -1e-9
    assert sums['spin_block_a_dot_block_b'] == pytest.approx(-0.5 * (sums['spin_squared_block_a'] + sums['spin_squared_block_b']), abs=1e-8)


def test_determinant_from_text_and_diagonal_energy_of_h2() -> None:
    assert exchange.determinant_from_text('aaaaabbbbb') == (0b0000011111, 0b1111100000)
    assert exchange.determinant_from_text('2a0b') == (0b0011, 0b1001)
    data = pyscf_fcidump.read(str(H2_FCIDUMP))
    energy = exchange.determinant_energy(H2_FCIDUMP, '20')
    assert energy == pytest.approx(2 * data['H1'][0, 0] + ao2mo.restore(1, data['H2'], 2)[0, 0, 0, 0] + data['ECORE'], abs=1e-10)


def test_the_two_ionic_classes_partition_the_one_double_one_empty_determinants() -> None:
    """On the 4-orbital model (seniority 2) and on the 10 orbitals of [2Fe-2S] (seniority 8), with the loop in the test as reference."""
    for orbital_count, irons, expected in ((4, IRONS, (16, 8)), (10, (tuple(range(5)), tuple(range(5, 10))), (3500, 2800))):
        keys = systems.product(exchange.strings_with_electrons(orbital_count, orbital_count // 2), exchange.strings_with_electrons(orbital_count, orbital_count // 2))
        charge_transfer, within = exchange.single_ionic_masks(keys, orbital_count, irons)
        assert not np.any(charge_transfer & within)
        np.testing.assert_array_equal(charge_transfer | within, systems.seniority(keys) == orbital_count - 2)
        assert (int(charge_transfer.sum()), int(within.sum())) == expected
        alpha, beta = systems.from_keys(keys)
        loop = [loop_ionic_class(int(a), int(b), orbital_count, irons) for a, b in zip(alpha, beta)]
        assert [bool(x) for x in charge_transfer] == [c == 'charge_transfer' for c in loop]
        assert [bool(x) for x in within] == [c == 'within_one_iron' for c in loop]


@pytest.mark.parametrize('spin', [0, 1])
def test_every_space_is_closed_under_spin_squared(spin: int) -> None:
    """spin_squared_matrix refuses a set with a missing spin flip; it accepts all eight spaces and refuses a broken one."""
    for space in exchange.all_spaces(ORBITALS):
        alpha, beta = exchange.determinant_block(ORBITALS, 2 + spin, 2 - spin, space, IRONS)
        if len(alpha):
            matrix = spin_squared_matrix(alpha, beta, ORBITALS)
            assert abs(matrix - matrix.T).max() < 1e-12
    alpha, beta = exchange.determinant_block(ORBITALS, 2, 2, exchange.seniority_space(2))
    with pytest.raises(ValueError):
        spin_squared_matrix(alpha[1:], beta[1:], ORBITALS)           # drop one determinant: no longer closed


def test_the_ionic_spaces_are_nested_between_v_10_and_v_8() -> None:
    sizes = {space.name: len(exchange.determinant_block(10, 5, 5, space, (tuple(range(5)), tuple(range(5, 10))))[0]) for space in exchange.all_spaces(10)}
    assert sizes['V_10'] == 252 and sizes['V_8'] == 252 + 6300
    assert sizes['V_10 + charge transfer'] == 252 + 3500 and sizes['V_10 + within one iron'] == 252 + 2800
