"""Exchange coupling of [2Fe-2S] (10e,10o): spin ladders of seniority-restricted spaces and spin correlations between the irons.

V_k holds every determinant of seniority k or more (seniority: singly occupied orbitals); it is closed under S^2.
Two more spaces split the seniority-8 determinants (one doubly occupied orbital d, one empty orbital e) by iron:
V_10 plus those with d and e on different irons (charge transfer), or on the same iron. Both are closed under S^2.
The lowest state of spin S is the lowest root of H + mu S^2 among the M_S = S determinants of the space.
Energies are total, in Ha. Keys and phases follow systems.py (PyCI's convention, which PySCF shares).
"""
from __future__ import annotations

import itertools
import time
from functools import lru_cache
from math import comb
from pathlib import Path
from typing import Callable, Iterable, NamedTuple

import numpy as np
import pandas as pd
import pyci
import scipy.sparse.linalg as sparse_linalg
from matplotlib.figure import Figure

from but_why import systems
from utils_sample_reallocation_optimized import spin_squared_matrix

MINIMUM_SENIORITIES = (10, 8, 6, 4, 2, 0)
IONIC_CLASSES = ('charge_transfer', 'within_one_iron')
IronBlocks = tuple[tuple[int, ...], tuple[int, ...]]
SPIN_PENALTY_HARTREE = 1.0
HARTREE_TO_MILLIHARTREE = 1e3
HARTREE_TO_WAVENUMBER = 219474.63
DENSE_DIMENSION_LIMIT = 600                 # blocks up to this size are diagonalized densely
EIGENSOLVER_TOLERANCE = 1e-11
PRINTED_ENERGIES = {                        # (value, tolerance) of numbers recorded in the repository, in Ha
    'diagonal energy of aaaaabbbbb': (-116.481183, 5e-7),      # seed_without_fci.log, six decimals
    'lowest singlet of V_10': (-116.47719, 5e-6),               # observation of 2026-12-15, five decimals
}


# ── determinant spaces ───────────────────────────────────────────────────────────────────────────────────────────────────────────


def strings_with_electrons(orbital_count: int, electron_count: int) -> np.ndarray:
    """Every bit string of ``orbital_count`` orbitals holding ``electron_count`` electrons."""
    return np.array([sum(1 << orbital for orbital in occupied) for occupied in itertools.combinations(range(orbital_count), electron_count)], dtype=np.uint64)


def keys_with_minimum_seniority(keys: np.ndarray, minimum_seniority: int) -> np.ndarray:
    """The keys with at least ``minimum_seniority`` singly occupied orbitals."""
    return keys[systems.seniority(keys) >= minimum_seniority]


class Space(NamedTuple):
    """Determinants of seniority >= ``minimum_seniority``, plus those of ``ionic_class`` ('none', 'charge_transfer' or 'within_one_iron')."""
    name: str
    minimum_seniority: int
    ionic_class: str = 'none'

    def label(self) -> str:
        """Name for legends."""
        if self.ionic_class == 'none':
            return f'seniority ≥ {self.minimum_seniority}'
        return f'seniority {self.minimum_seniority} + seniority-{self.minimum_seniority - 2} ' + {'charge_transfer': 'charge transfer', 'within_one_iron': 'within one iron'}[self.ionic_class]

    def slug(self) -> str:
        """File-name part of the space."""
        return f'seniority{self.minimum_seniority}' + ('' if self.ionic_class == 'none' else f'_{self.ionic_class}')


def seniority_space(minimum_seniority: int) -> Space:
    """V_k: every determinant of seniority ``minimum_seniority`` or more."""
    return Space(f'V_{minimum_seniority}', minimum_seniority)


def ionic_space(ionic_class: str, orbital_count: int) -> Space:
    """V_n (all singly occupied) plus the one-double-one-empty determinants of ``ionic_class``, n = ``orbital_count``."""
    return Space(f'V_{orbital_count} + {ionic_class.replace("_", " ")}', orbital_count, ionic_class)


SENIORITY_SPACES = tuple(seniority_space(k) for k in MINIMUM_SENIORITIES)


def all_spaces(orbital_count: int) -> tuple[Space, ...]:
    """The six V_k, then the two spaces that split the seniority-8 determinants by iron."""
    return SENIORITY_SPACES + tuple(ionic_space(ionic_class, orbital_count) for ionic_class in IONIC_CLASSES)


def single_ionic_masks(keys: np.ndarray, orbital_count: int, blocks: IronBlocks) -> tuple[np.ndarray, np.ndarray]:
    """Masks of the keys with one doubly occupied and one empty orbital on different irons, and on the same iron."""
    alpha, beta = systems.from_keys(keys)
    doubly, empty = alpha & beta, np.uint64((1 << orbital_count) - 1) & ~(alpha | beta)
    first_iron = np.uint64(sum(1 << orbital for orbital in blocks[0]))
    one_each = (np.bitwise_count(doubly) == 1) & (np.bitwise_count(empty) == 1)
    same_iron = ((doubly & first_iron) != 0) == ((empty & first_iron) != 0)
    return one_each & ~same_iron, one_each & same_iron


def keys_in_space(keys: np.ndarray, space: Space, orbital_count: int, blocks: IronBlocks | None = None) -> np.ndarray:
    """Mask of the keys that belong to ``space``; ``blocks`` (the two irons' orbitals) is needed for an ionic class."""
    inside = systems.seniority(keys) >= space.minimum_seniority
    if space.ionic_class != 'none':
        if blocks is None:
            raise ValueError("an ionic class needs the irons' orbitals")
        inside |= dict(zip(IONIC_CLASSES, single_ionic_masks(keys, orbital_count, blocks)))[space.ionic_class]
    return inside


def determinant_block(orbital_count: int, alpha_electrons: int, beta_electrons: int, space: Space, blocks: IronBlocks | None = None) -> tuple[np.ndarray, np.ndarray]:
    """(alpha strings, beta strings) of ``space`` in one M_S block, sorted by key."""
    keys = systems.product(strings_with_electrons(orbital_count, alpha_electrons), strings_with_electrons(orbital_count, beta_electrons))
    return systems.from_keys(keys[keys_in_space(keys, space, orbital_count, blocks)])


def spin_values(orbital_count: int, nelec: tuple[int, int]) -> range:
    """The spins 0..S_max of the (equal alpha and beta) electron count in ``orbital_count`` orbitals."""
    if nelec[0] != nelec[1]:
        raise ValueError('the spin ladder starts from a closed-shell electron count')
    return range(min(nelec[0], orbital_count - nelec[0]) + 1)


# ── lowest state of one spin in one space ────────────────────────────────────────────────────────────────────────────────────────


@lru_cache(maxsize=None)
def pyci_hamiltonian(fcidump: Path) -> pyci.hamiltonian:
    """PyCI's Hamiltonian of an FCIDUMP file, loaded once."""
    return pyci.hamiltonian(str(fcidump))


def solve_lowest_state(fcidump: Path, nelec: tuple[int, int], space: Space, spin: int, penalty: float, blocks: IronBlocks | None = None) -> dict[str, np.ndarray]:
    """Lowest root of H + penalty S^2 among the M_S = ``spin`` determinants of ``space``: keys, coefficients, eigenvalue, <S^2>, seconds."""
    started = time.perf_counter()
    hamiltonian = pyci_hamiltonian(fcidump)
    orbital_count = hamiltonian.nbasis
    alpha_strings, beta_strings = determinant_block(orbital_count, nelec[0] + spin, nelec[1] - spin, space, blocks)
    wfn = pyci.fullci_wfn(orbital_count, nelec[0] + spin, nelec[1] - spin)
    for alpha, beta in zip(alpha_strings, beta_strings):
        wfn.add_det(np.array([alpha, beta], dtype=np.uint64))
    operator = pyci.sparse_op(hamiltonian, wfn)
    determinants = wfn.to_det_array()
    alpha_strings, beta_strings = determinants[:, 0, 0], determinants[:, 1, 0]       # PyCI's order, shared by H and S^2
    spin_squared = spin_squared_matrix(alpha_strings, beta_strings, orbital_count)
    dimension = len(wfn)

    def penalized(vector: np.ndarray) -> np.ndarray:
        return operator.matvec(np.ascontiguousarray(vector, dtype=np.float64)) + penalty * (spin_squared @ vector)

    if dimension <= DENSE_DIMENSION_LIMIT:
        dense = np.column_stack([penalized(column) for column in np.eye(dimension)])
        values, vectors = np.linalg.eigh(0.5 * (dense + dense.T))
        eigenvalue, vector = values[0], vectors[:, 0]
    else:
        start = np.random.default_rng(0).standard_normal(dimension)
        values, vectors = sparse_linalg.eigsh(sparse_linalg.LinearOperator((dimension, dimension), matvec=penalized, dtype=np.float64), k=1, which='SA',
                                              tol=EIGENSOLVER_TOLERANCE, ncv=min(30, dimension - 1), v0=start)
        eigenvalue, vector = values[0], vectors[:, 0]
    keys = (alpha_strings.astype(np.uint64) << systems.KEY_SHIFT) | beta_strings.astype(np.uint64)
    order = np.argsort(keys)
    return dict(keys=keys[order], coefficients=vector[order], eigenvalue=np.float64(eigenvalue + operator.ecore),
                spin_squared=np.float64(vector @ (spin_squared @ vector)), seconds=np.float64(time.perf_counter() - started))


def iron_blocks(system_key: str) -> IronBlocks:
    """The study's two iron blocks (antiferromagnetic blocks) of a system."""
    return systems.study_system(systems.SYSTEMS[system_key]).af_blocks


def lowest_state(system_key: str, space: Space, spin: int, penalty: float = SPIN_PENALTY_HARTREE) -> dict[str, np.ndarray]:
    """``solve_lowest_state`` for a system of systems.py, cached; the eigenvalue includes the penalty."""
    system = systems.SYSTEMS[system_key]
    name = f'exchange/state_{system_key}_{space.slug()}_spin{spin}_penalty{penalty:g}'
    return systems.cached_arrays(name, lambda: solve_lowest_state(system.fcidump, system.nelec, space, spin, penalty, iron_blocks(system_key)))


# ── spin ladders ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────


def build_spin_ladder(solve: Callable[[Space, int], dict[str, np.ndarray]], spins: Iterable[int], penalty: float,
                      spaces: Iterable[Space] = SENIORITY_SPACES) -> pd.DataFrame:
    """One row per (space, spin): E(S) = eigenvalue - penalty S(S+1) in Ha, <S^2> and its distance from S(S+1), seconds."""
    rows = []
    for space in spaces:
        for spin in spins:
            state = solve(space, spin)
            expected = spin * (spin + 1)
            rows.append(dict(space=space.name, minimum_seniority=space.minimum_seniority, ionic_class=space.ionic_class, spin=spin, determinants=len(state['keys']),
                             energy_hartree=float(state['eigenvalue']) - penalty * expected, spin_squared=float(state['spin_squared']),
                             spin_squared_error=abs(float(state['spin_squared']) - expected), seconds=float(state['seconds'])))
    return pd.DataFrame(rows)


def spin_ladder(system_key: str = 'fe2s2', penalty: float = SPIN_PENALTY_HARTREE) -> pd.DataFrame:
    """Spin ladder of every space of a system, cached: one row per (space, spin 0..S_max)."""
    system = systems.SYSTEMS[system_key]
    return systems.cached_frame(f'exchange/spin_ladder_by_space_{system_key}_penalty{penalty:g}',
                                lambda: build_spin_ladder(lambda space, spin: lowest_state(system_key, space, spin, penalty), spin_values(system.norb, system.nelec), penalty,
                                                          all_spaces(system.norb)), string_columns=('space', 'ionic_class'))


def penalty_robustness(system_key: str = 'fe2s2', penalty: float = SPIN_PENALTY_HARTREE) -> pd.DataFrame:
    """Energy change (Ha) of every ladder entry when the penalty doubles: one row per (space, spin)."""
    first, second = spin_ladder(system_key, penalty), spin_ladder(system_key, 2 * penalty)
    return first[['space', 'spin']].assign(energy_change_hartree=second.energy_hartree - first.energy_hartree)


def seconds_per_space(ladder: pd.DataFrame) -> pd.Series:
    """Wall time (s) of the solves of each space, indexed by space."""
    return ladder.groupby('space', sort=False).seconds.sum()


def ladder_gaps(ladder: pd.DataFrame) -> pd.DataFrame:
    """Per space, E(S) - E(0) (mHa) for every spin."""
    singlet = ladder[ladder.spin == 0].set_index('space').energy_hartree
    return ladder[['space', 'spin']].assign(energy_above_singlet_millihartree=HARTREE_TO_MILLIHARTREE * (ladder.energy_hartree - ladder.space.map(singlet)))


def lande_intervals(ladder: pd.DataFrame) -> pd.DataFrame:
    """J_S = [E(S) - E(S-1)] / S per space and spin, in mHa and cm^-1; J > 0 is antiferromagnetic, constant J is Lande's rule."""
    rows = []
    for space, group in ladder.groupby('space', sort=False):
        energies = group.set_index('spin').energy_hartree
        for spin in energies.index[1:]:
            coupling = (energies[spin] - energies[spin - 1]) / spin
            rows.append(dict(space=space, spin=spin, coupling_millihartree=HARTREE_TO_MILLIHARTREE * coupling,
                             coupling_wavenumbers=HARTREE_TO_WAVENUMBER * coupling))
    return pd.DataFrame(rows)


def ladder_summary(ladder: pd.DataFrame) -> pd.DataFrame:
    """Per space: ground-state spin, mean, minimum and maximum J_S (mHa), and their spread (max - min) in per cent of |mean|."""
    intervals = lande_intervals(ladder)
    rows = []
    for space, group in ladder.groupby('space', sort=False):
        couplings = intervals[intervals.space == space].coupling_millihartree
        rows.append(dict(space=space, ground_state_spin=int(group.spin[group.energy_hartree.idxmin()]),
                         coupling_mean_millihartree=couplings.mean(), coupling_min_millihartree=couplings.min(), coupling_max_millihartree=couplings.max(),
                         coupling_spread_percent=100 * (couplings.max() - couplings.min()) / abs(couplings.mean())))
    return pd.DataFrame(rows)


# ── spin correlations between orbitals ───────────────────────────────────────────────────────────────────────────────────────────


def spin_correlation_matrix(keys: np.ndarray, coefficients: np.ndarray, orbital_count: int, nelec: tuple[int, int]) -> np.ndarray:
    """<S_i.S_j> of a state on determinants (zero elsewhere), from spin-free RDMs; the diagonal is the local <S_i^2>."""
    from pyscf import fci
    from pyscf.fci import cistring
    alpha, beta = systems.from_keys(keys)
    vector = np.zeros((comb(orbital_count, nelec[0]), comb(orbital_count, nelec[1])))
    vector[cistring.strs2addr(orbital_count, nelec[0], alpha.astype(np.int64)), cistring.strs2addr(orbital_count, nelec[1], beta.astype(np.int64))] = coefficients
    vector /= np.linalg.norm(vector)
    one_body, two_body = fci.direct_spin1.make_rdm12(vector, orbital_count, nelec)           # two_body[p,q,r,s] = <E_pq E_rs> - delta_qr <E_ps>
    correlation = -0.5 * (np.einsum('ijji->ij', two_body) + 0.5 * np.einsum('iijj->ij', two_body))
    correlation[np.diag_indices(orbital_count)] = 0.75 * (np.diag(one_body) - np.einsum('iiii->i', two_body))
    return correlation


def block_correlation_sums(correlation: np.ndarray, blocks: tuple[tuple[int, ...], tuple[int, ...]]) -> dict[str, float]:
    """<S_A^2>, <S_B^2>, <S_A.S_B> and <S_A^2> + <S_B^2> + 2<S_A.S_B> (= <S^2> when A and B cover all orbitals)."""
    first, second = (list(block) for block in blocks)
    block_a, block_b = correlation[np.ix_(first, first)].sum(), correlation[np.ix_(second, second)].sum()
    between = correlation[np.ix_(first, second)].sum()
    return dict(spin_squared_block_a=block_a, spin_squared_block_b=block_b, spin_block_a_dot_block_b=between, spin_squared_of_blocks=block_a + block_b + 2 * between)


def orbital_spin_correlations(system_key: str = 'fe2s2', space: Space = seniority_space(0), penalty: float = SPIN_PENALTY_HARTREE) -> pd.DataFrame:
    """<S_i.S_j> of the lowest singlet of ``space``, cached: an ``orbital`` column and one column per orbital."""
    system = systems.SYSTEMS[system_key]

    def compute() -> pd.DataFrame:
        state = lowest_state(system_key, space, 0, penalty)
        matrix = spin_correlation_matrix(state['keys'], state['coefficients'], system.norb, system.nelec)
        return pd.DataFrame(matrix, columns=[f'orbital_{j}' for j in range(system.norb)]).assign(orbital=range(system.norb))[['orbital'] + [f'orbital_{j}' for j in range(system.norb)]]

    return systems.cached_frame(f'exchange/orbital_spin_correlations_{system_key}_{space.slug()}_penalty{penalty:g}', compute)


def iron_block_spin_correlations(system_key: str = 'fe2s2', penalty: float = SPIN_PENALTY_HARTREE) -> pd.DataFrame:
    """Per space, the lowest singlet's <S_A^2>, <S_B^2>, <S_A.S_B> of the two iron blocks and the closure error against <S^2>."""
    blocks = iron_blocks(system_key)
    rows = []
    for space in all_spaces(systems.SYSTEMS[system_key].norb):
        matrix = orbital_spin_correlations(system_key, space, penalty).drop(columns='orbital').to_numpy()
        state = lowest_state(system_key, space, 0, penalty)
        sums = block_correlation_sums(matrix, blocks)
        rows.append(dict(space=space.name, energy_hartree=float(state['eigenvalue']), spin_squared=float(state['spin_squared']), **sums,
                         closure_error=abs(sums['spin_squared_of_blocks'] - float(state['spin_squared']))))
    return pd.DataFrame(rows)


# ── weight of the exact state in each class ──────────────────────────────────────────────────────────────────────────────────────

README_WEIGHT_BY_ELECTRONS_MOVED = {0: 0.924, 1: 0.076, 2: 1.8e-4}      # determinant_set_comparison_2026-12-10/README.md, [2Fe-2S] exact state


def exact_state_class_weights(system_key: str = 'fe2s2') -> pd.DataFrame:
    """Weight (sum of c^2) of the exact ground state by seniority-8 class and by electrons moved between the irons, with the README's values."""
    system = systems.SYSTEMS[system_key]
    blocks = iron_blocks(system_key)
    state = systems.exact_state(system)
    keys, weights = state['keys'], state['coefficients'] ** 2
    charge_transfer, within_one_iron = single_ionic_masks(keys, system.norb, blocks)
    alpha, beta = systems.from_keys(keys)
    first_iron = np.uint64(sum(1 << orbital for orbital in blocks[0]))
    moved = np.abs(np.bitwise_count(alpha & first_iron).astype(int) + np.bitwise_count(beta & first_iron) - sum(system.nelec) // 2)
    seniority = systems.seniority(keys)
    rows = [('seniority class', 'seniority 10', weights[seniority == system.norb].sum(), np.nan),
            ('seniority class', 'seniority 8, charge transfer between the irons', weights[charge_transfer].sum(), np.nan),
            ('seniority class', 'seniority 8, within one iron', weights[within_one_iron].sum(), np.nan),
            ('seniority class', 'seniority 6 or lower', weights[seniority <= system.norb - 4].sum(), np.nan)]
    rows += [('electrons moved between the irons', str(count), weights[moved == count].sum(), README_WEIGHT_BY_ELECTRONS_MOVED[count]) for count in (0, 1, 2)]
    rows.append(('electrons moved between the irons', '3 or more', weights[moved >= 3].sum(), np.nan))
    return pd.DataFrame(rows, columns=['grouping', 'class', 'weight', 'readme_weight'])


# ── diagonal energies of single determinants ─────────────────────────────────────────────────────────────────────────────────────


def determinant_from_text(text: str) -> tuple[int, int]:
    """(alpha string, beta string) of a determinant written one character per orbital: '2' both, 'a' alpha, 'b' beta, '0' empty."""
    alpha = sum(1 << orbital for orbital, character in enumerate(text) if character in '2a')
    beta = sum(1 << orbital for orbital, character in enumerate(text) if character in '2b')
    return alpha, beta


def determinant_energy(fcidump: Path, text: str) -> float:
    """Diagonal energy <D|H|D> (Ha, core energy included) of the determinant ``text``."""
    hamiltonian = pyci_hamiltonian(fcidump)
    alpha, beta = determinant_from_text(text)
    wfn = pyci.fullci_wfn(hamiltonian.nbasis, alpha.bit_count(), beta.bit_count())
    wfn.add_det(np.array([alpha, beta], dtype=np.uint64))
    operator = pyci.sparse_op(hamiltonian, wfn)
    return float(operator.matvec(np.ones(1))[0] + operator.ecore)


def antiferromagnetic_determinant_energies(system_key: str = 'fe2s2') -> pd.DataFrame:
    """Diagonal energy (Ha) of iron A all alpha with iron B all beta, and of the flipped determinant."""
    system = systems.SYSTEMS[system_key]
    first, second = systems.study_system(system).af_blocks
    texts = [''.join('a' if orbital in first else 'b' for orbital in range(system.norb)), ''.join('b' if orbital in first else 'a' for orbital in range(system.norb))]
    return pd.DataFrame(dict(determinant=texts, energy_hartree=[determinant_energy(system.fcidump, text) for text in texts]))


# ── checks against numbers recorded elsewhere ────────────────────────────────────────────────────────────────────────────────────


def checks(system_key: str = 'fe2s2', penalty: float = SPIN_PENALTY_HARTREE) -> pd.DataFrame:
    """Named checks (value, reference, tolerance, difference, passed): FCI energy, recorded energies, spin purity, penalty, closure."""
    ladder = spin_ladder(system_key, penalty)

    def energy(space: str, spin: int) -> float:
        return float(ladder[(ladder.space == space) & (ladder.spin == spin)].energy_hartree.iloc[0])

    diagonal = antiferromagnetic_determinant_energies(system_key)
    sums = iron_block_spin_correlations(system_key, penalty)
    weights = exact_state_class_weights(system_key)
    rows = [('E(V_0, S = 0) against the FCI energy of systems.exact_state', energy('V_0', 0), systems.exact_state(systems.SYSTEMS[system_key])['energy'], 1e-8),
            ('diagonal energy of aaaaabbbbb', diagonal.energy_hartree.iloc[0], *PRINTED_ENERGIES['diagonal energy of aaaaabbbbb']),
            ('diagonal energy of bbbbbaaaaa equals aaaaabbbbb', diagonal.energy_hartree.iloc[1], diagonal.energy_hartree.iloc[0], 1e-10),
            ('lowest singlet of V_10', energy('V_10', 0), *PRINTED_ENERGIES['lowest singlet of V_10']),
            ('largest |<S^2> - S(S+1)| of the ladder', ladder.spin_squared_error.max(), 0.0, 1e-6),
            ('largest energy change when the penalty doubles', penalty_robustness(system_key, penalty).energy_change_hartree.abs().max(), 0.0, 1e-8),
            ('largest |<S_A^2> + <S_B^2> + 2<S_A.S_B> - <S^2>|', sums.closure_error.max(), 0.0, 1e-8),
            ('exact-state weights by seniority class sum to one', weights[weights.grouping == 'seniority class'].weight.sum(), 1.0, 1e-10)]
    moved = weights[weights.grouping == 'electrons moved between the irons'].set_index('class')
    rows += [(f'exact-state weight with {count} electrons moved against the README', moved.weight[str(count)], reference, 5e-4 if reference > 0.01 else 5e-6)
             for count, reference in README_WEIGHT_BY_ELECTRONS_MOVED.items()]
    frame = pd.DataFrame(rows, columns=['check', 'value', 'reference', 'tolerance'])
    frame['difference'] = frame.value - frame.reference
    frame['passed'] = frame.difference.abs() <= frame.tolerance
    return frame


# ── figure ───────────────────────────────────────────────────────────────────────────────────────────────────────────────────────


def figure_energy_against_spin(ladder: pd.DataFrame) -> Figure:
    """E(S) - E(0) (mHa) against S(S+1)/2 for every V_k; Lande's rule makes each line straight with slope J."""
    from sqdlab import plots
    fig, axes = plots.grid(1, 1, panel=(5.0, 4.0))
    ax = axes[0, 0]
    gaps = ladder_gaps(ladder)
    spaces = {space.name: space for space in all_spaces(int(ladder.minimum_seniority.max()))}
    for (name, group), color, marker in zip(gaps.groupby('space', sort=False), plots.CYCLE, ('o', 's', '^', 'v', 'D', 'P', '<', '>')):
        ax.plot(group.spin * (group.spin + 1) / 2, group.energy_above_singlet_millihartree, color=color, marker=marker, markersize=plots.MARKER_SIZE,
                ls='--' if spaces[name].ionic_class != 'none' else '-', label=spaces[name].label())
    ax.axhline(0, color='dimgray', ls=':', lw=.9)
    ax.set_xlabel('S(S + 1) / 2')
    ax.set_ylabel('Energy above the singlet (mHa)')
    ax.legend(frameon=False, fontsize=plots.REFERENCE_SIZE)
    return fig
