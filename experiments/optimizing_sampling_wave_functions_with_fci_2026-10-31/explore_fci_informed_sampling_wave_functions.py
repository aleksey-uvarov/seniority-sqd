"""Given the FCI state, which sampling wave functions give the lowest energy with the fewest SDs? (owner, 2026-10-31; N2 and Fe2S2 (10e,10o), no seniority cap)
Supporting study of ../sampling_from_fci_and_sector_projected_fci_2026-10-30, whose README is the report of both and whose module this one builds on.

A UCSF state is a fixed spin pattern times a pair state, and spin completion brings a drawn SD's whole spatial configuration, so what a sampling wave function decides is
the law over configurations C. Everything after the draw is the pipeline's: spin completion, then the lowest singlet (main.final_solve), FCIDUMP orbitals, before rotation.

Importance of a configuration, its first-order removal penalty from the FCI state (Ha): e_C = c_C^T (H_CC - E_FCI) c_C >= 0. A set of configurations misses about the sum of
e_C of those left out; it is additive only at first order, so the arms report the missing energy they predict beside the error they get.

Proposal 1, sharpened FCI amplitudes: q_d proportional to |c_d|^(2 alpha).
  sharpened_fci_global         One law over every SD, one batch.
  sharpened_fci_adaptive       The same amplitudes inside each sector, in the headline pipeline (D_res admission, exact PT without amplitude access, R = 3).
Proposal 2, the law that minimizes expected missing energy plus a price per SD:
  minimize sum_C e_C exp(-x_C) + lambda |C| (1 - exp(-x_C)) over expected draws x_C >= 0 with sum_C x_C = N. The optimum is x_C = max(0, ln((e_C - lambda |C|) / mu)): log water-filling,
  nearly flat over what it keeps and exactly zero on the rest. lambda is set by a target expected size D, mu by N. Inside a sector the wave function is x_C / n_s, and n_s = sum of its x_C.
  water_filling_global         That law, for each (N, D).
  energy_per_sd_global         The N-independent simple form, q_C proportional to e_C / |C|.
  energy_per_sd_adaptive       That form inside each sector, in the headline pipeline: the wave function alone, allocation left to exact PT.
Proposal 3, the same pair-rotation circuits, angles trained on FCI (no pi/4 cap, nothing else changes; the only arm a circuit could implement):
  circuit_fit_to_fci_adaptive  Angles that maximize the classical fidelity of the sector's configuration law with FCI's, in the headline pipeline.
  circuit_energy_per_sd        Angles and shots per sector chosen together for proposal 2's objective at price lambda: min over theta, n of sum_C (e_C - lambda |C|) exp(-n u_C(theta)^2). Total shots are an
                               output. A sector whose objective never improves gets no shots.
Reference, no sampling:
  deterministic_ranking        Whole configurations in the order of e_C / |C|, cut at a size D.
  backward_elimination         From every configuration with FCI weight: remove the lowest e_C / |C| (e_C from the set's own ground state), re-solve, repeat.

Run from the repo root with .venv/bin/python (never `uv run`). Stages, in order: prepare (caches of this folder and the circuit fits to FCI), cells (one set of
--arms at a time, see the README for the order), elimination, circuit_prices (before the circuit_energy_per_sd cells), audit (every water-filling and
circuit-and-shots cell again against PyCI's own lowest root: tables/final_solve_audit.csv). A finished cell is kept in cells/ and never recomputed.
"""
import argparse
import contextlib
import json
import sys
import time
import zlib
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'sampling_from_fci_and_sector_projected_fci_2026-10-30'))
import simulate_sampling_from_fci_and_sector_projected_fci as main      # sets one thread per process and the working directory, as this script needs

import numpy as np
import pandas as pd
import scipy.sparse as sparse
from scipy.optimize import minimize

from simulate_sampling_from_fci_and_sector_projected_fci import (L, MAIN_CASES, RunStates, case_name, final_solve, json_value, kernel, pipeline_row, run_config,
                                                                 run_in_pool, run_pipeline, state_row, system_of)
from sqdlab.round_states import file_hash

CELLS, LOGS, CACHE = HERE / 'cells', HERE / 'logs', HERE / 'cache'
STUDY_CASES = MAIN_CASES
REPLICATES = (1, 2, 3)
ROUNDS = 3
TEMPLATE_SHOTS = 10**7
GLOBAL_SHOTS = (10**3, 3 * 10**3, 10**4, 3 * 10**4, 10**5, 3 * 10**5, 10**6, 3 * 10**6, 10**7, 3 * 10**7, 10**8)
PIPELINE_SHOTS = (10**4, 10**5, 10**6, 10**7)
WATER_FILLING_SHOTS = (10**3, 3 * 10**3, 10**4, 10**5, 10**6, 10**7)
GLOBAL_EXPONENTS = (0.5, 0.75, 1.5, 2.0, 3.0)
FLATTENED_SHOTS_LIMIT = 10**7       # exponents below 1 head for the whole space: not run above this
PIPELINE_EXPONENTS = (1.5, 2.0, 3.0)
TARGET_SIZES = {'N2 1.50 A, no seniority cap': (500, 750, 1000, 1500, 2000, 3000, 4000, 5000, 7000, 10000),
                'N2 2.50 A, no seniority cap': (500, 750, 1000, 1500, 2000, 3000, 4000, 5000, 7000, 10000),
                'Fe2S2': (2000, 3000, 4000, 5000, 6000, 8000, 10000, 13000, 16000, 20000)}
RANKINGS = ('energy_per_sd',)       # W_C / |C| and the largest |c_d| were tried on 2026-10-31 and dropped from the report on 2026-11-02 (their cells are still in cells/)
RANKING_SIZES = (300, 500, 750, 1000, 1500, 2000, 3000, 4000, 5000, 6000, 8000, 10000, 13000, 16000, 20000, 25000)
ELIMINATION_STEP = 0.08             # the share of SDs one backward-elimination step removes
ELIMINATION_SMALLEST_SIZE = 250
CIRCUIT_STARTS = 6
SHOT_GRID = np.concatenate([[0.0], np.round(np.logspace(0, 7, 71))])       # candidate shots of one sector
SHOT_TOLERANCE_HA = 1e-7            # the fewest shots whose sector objective is within this of the grid's minimum
FIDELITY_SMOOTHING = 1e-16          # |u| -> sqrt(u^2 + this): keeps the fidelity's gradient finite at a zero amplitude


def within_configuration_hamiltonian(case: str) -> sparse.csr_matrix:
    """H restricted to pairs of SDs of one configuration, without the core energy, flat addresses, PySCF's phases (PyCI's are the same), for configurations with FCI weight."""
    import pyci
    from pyscf.fci import cistring
    system = system_of(case)
    path = CACHE / f'within_configuration_hamiltonian_{file_hash(L.REPO / system.fcidump)}.npz'
    if path.exists():
        return sparse.load_npz(path)
    hamiltonian = system.fci.hamiltonian
    norb, nelec, index = hamiltonian.norb, hamiltonian.nelec, system.fci.configurations
    amplitudes = np.where(np.abs(system.fci_coefficients) > L.FCI_NUMERICAL_ZERO, system.fci_coefficients, 0.0)
    weights = np.bincount(index, weights=amplitudes ** 2)
    n_beta = cistring.num_strings(norb, nelec[1])
    alpha, beta = cistring.make_strings(range(norb), nelec[0]), cistring.make_strings(range(norb), nelec[1])
    pyci_hamiltonian = pyci.hamiltonian(str(L.REPO / system.fcidump))
    order = np.argsort(index, kind='stable')
    rows, columns, values = [], [], []
    for configuration, addresses in enumerate(np.split(order, np.cumsum(np.bincount(index))[:-1])):
        if weights[configuration] == 0:
            continue
        wfn = pyci.fullci_wfn(norb, *nelec)
        for address in addresses:
            wfn.add_det([int(alpha[address // n_beta]), int(beta[address % n_beta])])
        operator = pyci.sparse_op(pyci_hamiltonian, wfn)
        block = np.column_stack([operator.matvec(column) for column in np.eye(len(addresses))])
        rows.append(np.repeat(addresses, len(addresses)))
        columns.append(np.tile(addresses, len(addresses)))
        values.append(block.ravel())
    matrix = sparse.csr_matrix((np.concatenate(values), (np.concatenate(rows), np.concatenate(columns))), shape=(hamiltonian.size, hamiltonian.size))
    CACHE.mkdir(exist_ok=True)
    sparse.save_npz(path, matrix)
    return matrix


@dataclass
class Configurations:
    index: np.ndarray               # the configuration of every SD (flat)
    sizes: np.ndarray               # |C|, SDs
    coefficients: np.ndarray        # c_d, with |c_d| at or below FCI_NUMERICAL_ZERO set to 0
    weights: np.ndarray             # W_C = sum of c_d^2 on C
    importance: np.ndarray          # e_C, Ha
    sector: np.ndarray              # each configuration's sector label (open-shell pattern)
    addresses: list                 # the SDs of each configuration


def energy_importance(within: sparse.csr_matrix, index: np.ndarray, coefficients: np.ndarray, energy: float, ecore: float) -> np.ndarray:
    """e_C = c_C^T (H_CC - E) c_C of every configuration, for a vector c normalized on the full space and an energy with the core energy. Zero within roundoff if the set's root is exact on C."""
    return np.maximum(np.bincount(index, weights=coefficients * (within @ coefficients)) + (ecore - energy) * np.bincount(index, weights=coefficients ** 2), 0.0)


@lru_cache(maxsize=None)
def configurations_of(case: str) -> Configurations:
    system = system_of(case)
    index = system.fci.configurations
    coefficients = np.where(np.abs(system.fci_coefficients) > L.FCI_NUMERICAL_ZERO, system.fci_coefficients, 0.0)
    order = np.argsort(index, kind='stable')
    addresses = np.split(order, np.cumsum(np.bincount(index))[:-1])
    return Configurations(index, np.bincount(index), coefficients, np.bincount(index, weights=coefficients ** 2),
                          energy_importance(within_configuration_hamiltonian(case), index, coefficients, system.fci.energy, system.fci.hamiltonian.ecore),
                          np.array([int(system.open_shell_patterns[a[0]]) for a in addresses]), addresses)


def check_energy_importance(case: str) -> dict:
    """e_C through the within-configuration matrix against the full-space Hamiltonian, the 30 heaviest configurations, and the normalization of the law's inputs."""
    system, data = system_of(case), configurations_of(case)
    hamiltonian, worst = system.fci.hamiltonian, 0.0
    for configuration in np.argsort(-data.weights)[:30]:
        addresses = data.addresses[configuration]
        vector = kernel.embed(data.coefficients[addresses], addresses, hamiltonian.size)
        direct = vector @ hamiltonian.apply(vector) + (hamiltonian.ecore - system.fci.energy) * (vector @ vector)
        worst = max(worst, abs(direct - data.importance[configuration]))
    if worst > 1e-9:
        raise ValueError(f'{case}: e_C differs from the full-space value by {worst:.2e} Ha')
    return dict(case=case, configurations=len(data.sizes), configurations_with_weight=int((data.weights > 0).sum()), sds_with_weight=int(data.sizes[data.weights > 0].sum()),
                sum_of_importance_mha=1e3 * float(data.importance.sum()), worst_difference_from_full_space_ha=worst)


# ── laws over configurations ──────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def sharpened_law(case: str, exponent: float) -> np.ndarray:
    data = configurations_of(case)
    nonzero = data.coefficients != 0
    powers = np.zeros(len(data.coefficients))
    powers[nonzero] = np.abs(data.coefficients[nonzero]) ** (2 * exponent)
    law = np.bincount(data.index, weights=powers)
    return law / law.sum()


def energy_per_sd_law(case: str) -> np.ndarray:
    data = configurations_of(case)
    law = data.importance / data.sizes
    return law / law.sum()


def water_filling_at_price(importance: np.ndarray, sizes: np.ndarray, shots: float, price: float) -> tuple[np.ndarray, float]:
    """(x_C, ln mu): the optimum at this price. Kept: the largest m of the decreasing a_C = e_C - price |C| for which the level (sum of ln a_C - shots) / m stays below ln a_m."""
    excess = importance - price * sizes
    candidates = np.flatnonzero(excess > 0)
    order = candidates[np.argsort(-excess[candidates])]
    log_excess = np.log(excess[order])
    levels = (np.cumsum(log_excess) - shots) / np.arange(1, len(order) + 1)
    kept = int(np.flatnonzero(log_excess > levels).max()) + 1
    draws = np.zeros(len(importance))
    draws[order[:kept]] = log_excess[:kept] - levels[kept - 1]
    return draws, float(levels[kept - 1])


def expected_size(draws: np.ndarray, sizes: np.ndarray) -> float:
    return float((sizes * -np.expm1(-draws)).sum())


def water_filling_law(importance: np.ndarray, sizes: np.ndarray, shots: float, target_size: float) -> dict:
    """x_C for a target expected size; price 0 if the shots cannot reach that size (then ``reached`` is False and the law is the one that only minimizes missing energy at these shots)."""
    free, _ = water_filling_at_price(importance, sizes, shots, 0.0)
    if expected_size(free, sizes) <= target_size:
        return dict(draws=free, price=0.0, reached=expected_size(free, sizes) >= 0.98 * target_size)
    low, high = 1e-16, 0.999999 * float((importance / sizes).max())       # at the very maximum nothing would be kept
    for _ in range(200):       # the size falls as the price rises
        price = np.sqrt(low * high)
        if expected_size(water_filling_at_price(importance, sizes, shots, price)[0], sizes) > target_size:
            low = price
        else:
            high = price
        if high / low < 1 + 1e-10:
            break
    return dict(draws=water_filling_at_price(importance, sizes, shots, high)[0], price=high, reached=True)


def law_prediction(case: str, draws: np.ndarray) -> dict:
    """What the first-order model predicts of a law with these expected draws, against which the cell's error and size can be read."""
    data = configurations_of(case)
    return dict(predicted_missing_first_order_energy_mha=1e3 * float((data.importance * np.exp(-draws)).sum()), predicted_size_sds=expected_size(draws, data.sizes))


def seniority_of_solve(system: L.System, addresses: np.ndarray) -> str:
    patterns = system.open_shell_patterns[addresses]
    seniority = np.bitwise_count(patterns.astype(np.int64))
    values, counts = np.unique(seniority, return_counts=True)
    return json.dumps({int(v): int(c) for v, c in zip(values, counts)})


def solved_row(case: str, drawn_configurations: np.ndarray) -> dict:
    """The final solve on these whole configurations, and its numbers. ``draws`` here counts configurations."""
    system, data = system_of(case), configurations_of(case)
    addresses = np.sort(np.concatenate([data.addresses[c] for c in drawn_configurations]))
    state = final_solve(system, addresses)
    return dict(**state_row(system, state, len(drawn_configurations)), sds_by_seniority=seniority_of_solve(system, addresses))


def run_configuration_law(case: str, law: np.ndarray, shots: int, seed: int) -> dict:
    counts = np.random.default_rng(seed).multinomial(shots, law / law.sum())
    return dict(**solved_row(case, np.flatnonzero(counts)), **law_prediction(case, shots * law), largest_share_of_shots=float(law.max()), shots_used=shots,
                sectors_funded=len(np.unique(configurations_of(case).sector[law > 0])))


# ── the same laws as sector wave functions, in the pipeline ───────────────────────────────────────────────────────────────────────────────────

def sector_states(case: str, amplitude: np.ndarray) -> tuple[list, list[str]]:
    """The UCSF family's sectors with these flat amplitudes (PySCF's phases) put in the interleaved convention and normalized; a sector with none leaves the pool."""
    from utils_sample_reallocation_optimized import pyci_to_interleaved_phase
    system = system_of(case)
    family = RunStates(run_config(case, ROUNDS, TEMPLATE_SHOTS, 1, 0))
    tagged, without = [], []
    for ucsf, uid in zip(family.ucsfs, family.uids):
        occupations = np.asarray(ucsf[0])
        addresses = system.addresses(*kernel.occupation_strings(occupations))
        values = amplitude[addresses]
        if not values.any():
            without.append(uid)
            continue
        tagged.append(([ucsf[0], ucsf[1], pyci_to_interleaved_phase(occupations) * values / np.linalg.norm(values)], uid))
    return tagged, without


def run_states_in_pipeline(case: str, tagged: list, shots: int, seed: int) -> dict:
    from csf_span_screen import ucsf_diagonal_energies
    system = system_of(case)
    energies = ucsf_diagonal_energies([state for state, _ in tagged], str(L.REPO / system.fcidump), sum(system.fci.hamiltonian.nelec))
    bag, _, history, summary = run_pipeline(case, run_config(case, ROUNDS, shots, 1, seed), tagged, energies, None, False)
    row, state, _ = pipeline_row(system, bag, history, summary)
    return dict(**row, sds_by_seniority=seniority_of_solve(system, state.addresses), shots_used=shots)


def sharpened_amplitude(case: str, exponent: float) -> np.ndarray:
    coefficients = configurations_of(case).coefficients
    return np.sign(coefficients) * np.abs(coefficients) ** exponent


def energy_per_sd_amplitude(case: str) -> np.ndarray:
    """Each configuration carries probability proportional to e_C / |C|, spread over its SDs as FCI spreads them."""
    data = configurations_of(case)
    with np.errstate(divide='ignore', invalid='ignore'):
        scale = np.where(data.weights > 0, np.sqrt((data.importance / data.sizes) / data.weights), 0.0)
    return data.coefficients * scale[data.index]


# ── the circuits ──────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

@dataclass
class SectorCircuit:
    position: int                   # in the UCSF family
    uid: str
    generators: list                # antisymmetric sparse matrices over the sector's pair states, applied first to last: exp(theta G) = 1 + sin(theta) G + (1 - cos(theta)) G^2
    squares: list                   # G^2
    initial: np.ndarray             # the reference CSF in the pair-state basis
    configuration: np.ndarray       # the configuration of each pair state


@lru_cache(maxsize=None)
def sector_circuits(case: str) -> tuple[list, RunStates]:
    system, data = system_of(case), configurations_of(case)
    family = RunStates(run_config(case, ROUNDS, TEMPLATE_SHOTS, 1, 0))
    selection = family.builder.pair_selection
    circuits = []
    for position, uid in enumerate(family.uids):
        generators = list(selection['list_list_genmat'][position])
        pair_states = selection['pair_ex_space'][position]
        first = np.array([np.asarray(state[0])[0] for state in pair_states])
        configuration = data.index[system.addresses(*kernel.occupation_strings(first))]
        if len(np.unique(configuration)) != len(configuration):
            raise ValueError(f'{case}: {uid} has two pair states on one configuration')
        circuits.append(SectorCircuit(position, uid, generators, [g @ g for g in generators], np.asarray(selection['sym_CSF_vec'][position], dtype=float), configuration))
    return circuits, family


def pair_state(circuit: SectorCircuit, angles: np.ndarray) -> np.ndarray:
    vector = circuit.initial
    for generator, square, angle in zip(circuit.generators, circuit.squares, angles):
        vector = vector + np.sin(angle) * (generator @ vector) + (1 - np.cos(angle)) * (square @ vector)
    return vector


def angles_value_and_gradient(angles: np.ndarray, circuit: SectorCircuit, objective) -> tuple[float, np.ndarray]:
    """objective(u) -> (value, d value / d u); the gradient over the angles by one backward sweep. Arguments in the order scipy.optimize.minimize passes them."""
    vectors = [circuit.initial]
    for generator, square, angle in zip(circuit.generators, circuit.squares, angles):
        vector = vectors[-1]
        vectors.append(vector + np.sin(angle) * (generator @ vector) + (1 - np.cos(angle)) * (square @ vector))
    value, backward = objective(vectors[-1])
    gradient = np.zeros(len(angles))
    for j in range(len(angles) - 1, -1, -1):
        generator, square, angle, vector = circuit.generators[j], circuit.squares[j], angles[j], vectors[j]
        gradient[j] = backward @ (np.cos(angle) * (generator @ vector) + np.sin(angle) * (square @ vector))
        backward = backward - np.sin(angle) * (generator @ backward) + (1 - np.cos(angle)) * (square @ backward)
    return float(value), gradient


def classical_fidelity(target: np.ndarray, vector: np.ndarray) -> float:
    return float(np.sum(np.sqrt(target) * np.abs(vector)) ** 2)


def check_circuits(case: str, samples: int = 25) -> dict:
    """pair_state against the repo's own builder (make_Uvec_full, through Psi0ReferencedUcsfBuilder._states) at random angles: the configuration law must match."""
    system, data = system_of(case), configurations_of(case)
    circuits, family = sector_circuits(case)
    rng, worst = np.random.default_rng(20261031), 0.0
    for circuit in rng.choice(np.array(circuits, dtype=object), size=samples, replace=False):
        if not circuit.generators:
            continue
        angles = rng.uniform(-np.pi, np.pi, len(circuit.generators))
        built = family.builder._states([circuit.position], [list(angles)])[0]
        addresses = system.addresses(*kernel.occupation_strings(np.asarray(built[0])))
        law = np.bincount(data.index[addresses], weights=np.asarray(built[2], dtype=float) ** 2, minlength=len(data.sizes))
        worst = max(worst, float(np.abs(law[circuit.configuration] - pair_state(circuit, angles) ** 2).max()))
    if worst > 1e-10:
        raise ValueError(f'{case}: pair_state differs from the repo\'s circuit by {worst:.2e}')
    return dict(case=case, sectors_checked=samples, worst_probability_difference=worst)


def fit_sector_to_fci(case: str, position: int) -> dict:
    """The angles that maximize the sector's classical fidelity with FCI's configuration law. CIRCUIT_STARTS random starts: an exact zero at the start has no gradient."""
    circuits, family = sector_circuits(case)
    circuit, data = circuits[position], configurations_of(case)
    weights = data.weights[circuit.configuration]
    addresses = system_of(case).addresses(*kernel.occupation_strings(np.asarray(family.ucsfs[position][0])))
    fixed = np.bincount(data.index[addresses], weights=np.asarray(family.ucsfs[position][2], dtype=float) ** 2, minlength=len(data.sizes))[circuit.configuration]
    result = dict(position=position, uid=circuit.uid, rotations=len(circuit.generators), pair_states=len(weights), fci_weight=float(weights.sum()), angles=[])
    if weights.sum() == 0:
        return dict(result, fidelity_fit=np.nan, fidelity_fixed_reference=np.nan, unreachable_configurations_fit=0, unreachable_configurations_fixed_reference=0, seconds=0.0)
    start_time = time.perf_counter()
    target = weights / weights.sum()
    root = np.sqrt(target)

    def objective(vector):
        smooth = np.sqrt(vector ** 2 + FIDELITY_SMOOTHING)
        return -float(root @ smooth), -root * vector / smooth

    best_angles, best = np.zeros(len(circuit.generators)), np.inf
    rng = np.random.default_rng([zlib.crc32(case.encode()), position])
    if circuit.generators:
        for _ in range(CIRCUIT_STARTS):
            fitted = minimize(angles_value_and_gradient, rng.uniform(-np.pi / 2, np.pi / 2, len(circuit.generators)), args=(circuit, objective), method='L-BFGS-B', jac=True,
                              options=dict(maxiter=500, ftol=1e-12, gtol=1e-8))
            if fitted.fun < best:
                best, best_angles = fitted.fun, fitted.x
    best_angles = np.asarray(best_angles, dtype=float)
    fit = pair_state(circuit, best_angles)
    return dict(result, angles=[float(a) for a in best_angles], fidelity_fit=classical_fidelity(target, fit), fidelity_fixed_reference=classical_fidelity(target, np.sqrt(fixed)),
                unreachable_configurations_fit=int(((fit ** 2 < L.TINY_PROBABILITY) & (target > 0)).sum()), unreachable_configurations_fixed_reference=int(((fixed < L.TINY_PROBABILITY) & (target > 0)).sum()),
                seconds=time.perf_counter() - start_time)


def fitted_angles_path(case: str) -> Path:
    return CACHE / f'circuit_fit_to_fci__{case_name(case)}.json'


@lru_cache(maxsize=None)
def fitted_angles(case: str) -> dict:
    return {row['position']: np.asarray(row['angles'], dtype=float) for row in json.loads(fitted_angles_path(case).read_text())}


def fitted_circuit_states(case: str) -> list:
    """The family's states rebuilt by the repo's own builder at the angles fitted to FCI; a sector without FCI weight leaves the pool, as in the projected arms."""
    circuits, family = sector_circuits(case)
    fitted = json.loads(fitted_angles_path(case).read_text())
    tagged = []
    for row in fitted:
        if row['fci_weight'] == 0:
            continue
        position = row['position']
        state = family.builder._states([position], [list(row['angles'])])[0]
        if not np.array_equal(np.asarray(state[0]), np.asarray(family.ucsfs[position][0])):
            raise ValueError(f'{case}: {row["uid"]} rebuilt on another support or order')
        tagged.append((state, family.uids[position]))
    return tagged


def shots_for_angles(excess: np.ndarray, vector: np.ndarray) -> float:
    """The fewest grid shots whose sector objective sum_C a_C exp(-n u_C^2) is within SHOT_TOLERANCE_HA of the grid's minimum: 0 if drawing never pays."""
    values = (excess * np.exp(-np.outer(SHOT_GRID, vector ** 2))).sum(axis=1)
    return float(SHOT_GRID[np.flatnonzero(values <= values.min() + SHOT_TOLERANCE_HA)[0]])


def price_of_target_size(case: str, target_size: int) -> float:
    """The price per SD (Ha) at which the ideal law at TEMPLATE_SHOTS has this expected size: one scale for the ideal and the circuit arms."""
    data = configurations_of(case)
    return water_filling_law(data.importance, data.sizes, TEMPLATE_SHOTS, target_size)['price']


def fit_circuits_for_price(case: str, target_size: int) -> Path:
    """For every sector, alternate angles at fixed shots and shots at fixed angles, from the FCI-fit angles. Kept in cache/: its angles, shots and predicted missing energy."""
    path = CACHE / f'circuit_energy_per_sd__{case_name(case)}__size{target_size}.json'
    if path.exists():
        return path
    circuits, _ = sector_circuits(case)
    data, starting = configurations_of(case), fitted_angles(case)
    price = price_of_target_size(case, target_size)
    rows = []
    for circuit in circuits:
        weights = data.weights[circuit.configuration]
        excess = data.importance[circuit.configuration] - price * data.sizes[circuit.configuration]
        if weights.sum() == 0 or not (excess > 0).any():
            continue
        angles = starting[circuit.position] if circuit.generators else np.zeros(0)
        magnitude = float(np.abs(excess).sum())
        shots = shots_for_angles(excess, pair_state(circuit, angles))
        if circuit.generators:
            rng = np.random.default_rng([zlib.crc32(case.encode()), circuit.position, target_size])
            for _ in range(3):
                scale = max(shots, 1.0)

                def objective(vector):      # per unit of the sector's |a_C|: the objective is far below 1 Ha and the optimizer's tolerances are absolute
                    decay = excess * np.exp(-scale * vector ** 2) / magnitude
                    return float(decay.sum()), -2 * scale * vector * decay

                candidates = [angles] + [angles + rng.normal(0, 0.2, len(angles)) for _ in range(2)]
                results = [minimize(angles_value_and_gradient, start, args=(circuit, objective), method='L-BFGS-B', jac=True, options=dict(maxiter=200, ftol=1e-12, gtol=1e-8)) for start in candidates]
                angles = min(results, key=lambda fitted: fitted.fun).x
                shots = shots_for_angles(excess, pair_state(circuit, angles))
        if shots > 0:
            rows.append(dict(position=circuit.position, uid=circuit.uid, angles=[float(a) for a in angles], shots=shots))
    CACHE.mkdir(exist_ok=True)
    path.write_text(json.dumps(dict(price=price, target_size=target_size, sectors=rows)))
    return path


def run_circuit_for_price(case: str, target_size: int, seed: int) -> dict:
    circuits, _ = sector_circuits(case)
    data = configurations_of(case)
    fit = json.loads(fit_circuits_for_price(case, target_size).read_text())
    rng, drawn, expected = np.random.default_rng(seed), [], np.zeros(len(data.sizes))
    for row in fit['sectors']:
        circuit = circuits[row['position']]
        vector = pair_state(circuit, np.asarray(row['angles'], dtype=float))
        probability = vector ** 2 / (vector @ vector)
        counts = rng.multinomial(int(row['shots']), probability)
        drawn.append(circuit.configuration[counts > 0])
        expected[circuit.configuration] = row['shots'] * probability
    return dict(**solved_row(case, np.unique(np.concatenate(drawn))), **law_prediction(case, expected), price_ha_per_sd=fit['price'], shots_used=int(sum(row['shots'] for row in fit['sectors'])),
                sectors_funded=len(fit['sectors']))


# ── references without sampling ───────────────────────────────────────────────────────────────────────────────────────────────────────────────

def run_ranking(case: str, ranking: str, size: int) -> dict:
    """Whole configurations by decreasing e_C / |C|, up to the first one that reaches ``size`` SDs."""
    if ranking != 'energy_per_sd':
        raise ValueError(ranking)
    data = configurations_of(case)
    key = data.importance / data.sizes
    order = np.argsort(-key, kind='stable')
    order = order[key[order] > 0]
    kept = order[:int(np.searchsorted(np.cumsum(data.sizes[order]), size, side='right')) + 1]
    return dict(**solved_row(case, kept), ranking=ranking, target_size=size, shots_used=0)


def run_backward_elimination(case: str) -> list[dict]:
    """One row per step, from the whole set with FCI weight down to ELIMINATION_SMALLEST_SIZE SDs. Each step removes the lowest e_C / |C| from its own ground state, ELIMINATION_STEP of the SDs at most."""
    system, data = system_of(case), configurations_of(case)
    within = within_configuration_hamiltonian(case)
    kept = np.flatnonzero(data.weights > 0)
    rows = []
    while True:
        addresses = np.sort(np.concatenate([data.addresses[c] for c in kept]))
        state = final_solve(system, addresses)
        vector = kernel.embed(state.coefficients, addresses, system.fci.hamiltonian.size)
        rows.append(dict(**state_row(system, state, len(kept)), sds_by_seniority=seniority_of_solve(system, addresses)))
        print(f'{len(addresses)} SDs, {rows[-1]["error_mha"]:.4f} mHa', flush=True)
        if len(addresses) <= ELIMINATION_SMALLEST_SIZE:
            return rows
        # a configuration the bag lacks is not in kept; PyCI's phases are PySCF's, so the importances use the state as it stands
        importance = energy_importance(within, data.index, vector, state.energy, system.fci.hamiltonian.ecore)
        order = kept[np.argsort(importance[kept] / data.sizes[kept], kind='stable')]
        removed = int(np.searchsorted(np.cumsum(data.sizes[order]), ELIMINATION_STEP * len(addresses), side='right'))
        kept = np.sort(order[max(removed, 1):])


# ── cells ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def cell_name(cell: dict) -> str:
    return '__'.join((cell['arm'], case_name(cell['case']), *(f'{key}{cell[key]}' for key in sorted(cell) if key not in ('arm', 'case'))))


def run_cell(cell: dict) -> str:
    name = cell_name(cell)
    seed = zlib.crc32(name.encode())
    start = time.perf_counter()
    arm, case, shots = cell['arm'], cell['case'], cell.get('shots')
    with open(LOGS / f'{name}.log', 'w') as log, contextlib.redirect_stdout(log):
        if arm == 'sharpened_fci_global':
            row = run_configuration_law(case, sharpened_law(case, cell['exponent']), shots, seed)
        elif arm == 'energy_per_sd_global':
            row = run_configuration_law(case, energy_per_sd_law(case), shots, seed)
        elif arm == 'water_filling_global':
            data = configurations_of(case)
            law = water_filling_law(data.importance, data.sizes, shots, cell['target_size'])
            row = dict(**run_configuration_law(case, law['draws'] / law['draws'].sum(), shots, seed), price_ha_per_sd=law['price'], target_reached=law['reached'])
        elif arm == 'sharpened_fci_adaptive':
            row = run_states_in_pipeline(case, sector_states(case, sharpened_amplitude(case, cell['exponent']))[0], shots, seed)
        elif arm == 'energy_per_sd_adaptive':
            row = run_states_in_pipeline(case, sector_states(case, energy_per_sd_amplitude(case))[0], shots, seed)
        elif arm == 'circuit_fit_to_fci_adaptive':
            row = run_states_in_pipeline(case, fitted_circuit_states(case), shots, seed)
        elif arm == 'circuit_energy_per_sd':
            row = run_circuit_for_price(case, cell['target_size'], seed)
        elif arm == 'deterministic_ranking':
            row = run_ranking(case, cell['ranking'], cell['target_size'])
        else:
            raise ValueError(arm)
    if abs(row['energy_check_ha']) > 1e-7:
        raise ValueError(f'{name}: the energy through the full-space Hamiltonian differs by {row["energy_check_ha"]:.2e} Ha')
    (CELLS / f'{name}.json').write_text(json.dumps(dict(cell, seed=seed, seconds=time.perf_counter() - start, **row), default=json_value))
    return name


def run_elimination_stage(case: str) -> str:
    path = CELLS / f'backward_elimination__{case_name(case)}.json'
    start = time.perf_counter()
    with open(LOGS / f'backward_elimination__{case_name(case)}.log', 'w') as log, contextlib.redirect_stdout(log):
        rows = run_backward_elimination(case)
    path.write_text(json.dumps([dict(arm='backward_elimination', case=case, step=i, shots_used=0, seconds=time.perf_counter() - start, **row) for i, row in enumerate(rows)],
                               default=json_value))
    return path.name


def planned_cells(arms: list[str], cases: list[str]) -> list[dict]:
    cells = []
    for case in cases:
        data = configurations_of(case)
        for replicate in REPLICATES:
            if 'sharpened_fci_global' in arms:
                cells += [dict(arm='sharpened_fci_global', case=case, exponent=exponent, shots=shots, replicate=replicate) for exponent in GLOBAL_EXPONENTS for shots in GLOBAL_SHOTS
                          if exponent >= 1 or shots <= FLATTENED_SHOTS_LIMIT]
            if 'energy_per_sd_global' in arms:
                cells += [dict(arm='energy_per_sd_global', case=case, shots=shots, replicate=replicate) for shots in GLOBAL_SHOTS]
            if 'water_filling_global' in arms:
                for shots in WATER_FILLING_SHOTS:
                    seen_unreachable = False       # above what these shots can reach every target is one and the same law
                    for target_size in TARGET_SIZES[case]:
                        reached = water_filling_law(data.importance, data.sizes, shots, target_size)['reached']
                        if reached or not seen_unreachable:
                            cells.append(dict(arm='water_filling_global', case=case, shots=shots, target_size=target_size, replicate=replicate))
                        seen_unreachable = seen_unreachable or not reached
            if 'sharpened_fci_adaptive' in arms:
                cells += [dict(arm='sharpened_fci_adaptive', case=case, exponent=exponent, shots=shots, replicate=replicate) for exponent in PIPELINE_EXPONENTS for shots in PIPELINE_SHOTS]
            if 'energy_per_sd_adaptive' in arms:
                cells += [dict(arm='energy_per_sd_adaptive', case=case, shots=shots, replicate=replicate) for shots in PIPELINE_SHOTS]
            if 'circuit_fit_to_fci_adaptive' in arms:
                cells += [dict(arm='circuit_fit_to_fci_adaptive', case=case, shots=shots, replicate=replicate) for shots in PIPELINE_SHOTS]
            if 'circuit_energy_per_sd' in arms:
                cells += [dict(arm='circuit_energy_per_sd', case=case, target_size=target_size, replicate=replicate) for target_size in TARGET_SIZES[case]]
        if 'deterministic_ranking' in arms:
            cells += [dict(arm='deterministic_ranking', case=case, ranking=ranking, target_size=size) for ranking in RANKINGS for size in RANKING_SIZES
                      if size <= int(data.sizes[data.weights > 0].sum())]
    return cells


def drawn_configurations(cell: dict) -> np.ndarray:
    """The configurations a water-filling or circuit-and-shots cell drew: the same law and the same seed again."""
    data, seed = configurations_of(cell['case']), zlib.crc32(cell_name(cell).encode())
    if cell['arm'] == 'water_filling_global':
        draws = water_filling_law(data.importance, data.sizes, cell['shots'], cell['target_size'])['draws']
        return np.flatnonzero(np.random.default_rng(seed).multinomial(cell['shots'], draws / draws.sum()))
    circuits, _ = sector_circuits(cell['case'])
    fit = json.loads(fit_circuits_for_price(cell['case'], cell['target_size']).read_text())
    rng, drawn = np.random.default_rng(seed), []
    for row in fit['sectors']:
        circuit = circuits[row['position']]
        vector = pair_state(circuit, np.asarray(row['angles'], dtype=float))
        drawn.append(circuit.configuration[rng.multinomial(int(row['shots']), vector ** 2 / (vector @ vector)) > 0])
    return np.unique(np.concatenate(drawn))


def audit_final_solve(path: Path) -> dict:
    """A cell's set rebuilt from its seed, against PyCI's own lowest root (any spin, tol 1e-10): an independent path from main.py's singlet solve (ARPACK on
    H + S^2 above 200 SDs). On a spin-complete set whose ground state is a singlet the two agree; a singlet solve above the lowest root by more than solver
    noise stopped early or on an excited root."""
    row = json.loads(path.read_text())
    cell = {key: row[key] for key in ('arm', 'case', 'replicate', 'shots', 'target_size') if key in row and row[key] is not None}
    system, data = system_of(row['case']), configurations_of(row['case'])
    addresses = np.sort(np.concatenate([data.addresses[c] for c in drawn_configurations(cell)]))
    if len(addresses) != row['dim']:
        raise ValueError(f'{path.name}: {len(addresses)} SDs rebuilt, {row["dim"]} recorded')
    error = 1e3 * (float(L.pyci_subspace_wavefunction(system, addresses)[1].solve(n=1, tol=1e-10)[0][0]) - system.fci.energy)
    return dict(arm=row['arm'], case=row['case'], replicate=row['replicate'], shots=row.get('shots'), target_size=row.get('target_size'), dim=row['dim'],
                error_recorded_mha=row['error_mha'], error_lowest_root_mha=error, recorded_above_lowest_mha=row['error_mha'] - error)


def prepare(cases: list[str], jobs: int) -> list[dict]:
    """The within-configuration matrices, the checks, and the circuit fits to FCI, all in cache/. Returns the checks."""
    checks = []
    for case in cases:
        checks.append({**check_energy_importance(case), **check_circuits(case)})
        print(checks[-1], flush=True)
        if not fitted_angles_path(case).exists():
            rows = run_in_pool(fit_sector_to_fci, [(case, position) for position in range(len(sector_circuits(case)[0]))], jobs)
            fitted_angles_path(case).write_text(json.dumps(sorted(rows, key=lambda row: row['position'])))
    return checks


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--stage', choices=('prepare', 'cells', 'elimination', 'circuit_prices', 'audit'), required=True)
    parser.add_argument('--arms', nargs='+', default=['deterministic_ranking', 'energy_per_sd_global', 'water_filling_global', 'sharpened_fci_global', 'sharpened_fci_adaptive', 'energy_per_sd_adaptive',
                                                      'circuit_fit_to_fci_adaptive', 'circuit_energy_per_sd'])
    parser.add_argument('--cases', nargs='+', choices=STUDY_CASES, default=list(STUDY_CASES))
    parser.add_argument('--jobs', type=int, default=3)
    arguments = parser.parse_args()
    for folder in (CELLS, LOGS, CACHE):
        folder.mkdir(exist_ok=True)
    record = lambda stage, **extra: main.provenance(stage, folder=HERE, scripts=(Path(__file__), Path(main.__file__)), **extra)
    if arguments.stage == 'prepare':
        checks = prepare(arguments.cases, arguments.jobs)
        record('prepare', fcidumps={case: dict(path=system_of(case).fcidump, sha256_16=file_hash(L.REPO / system_of(case).fcidump)) for case in arguments.cases},
               circuit_starts=CIRCUIT_STARTS, shot_tolerance_ha=SHOT_TOLERANCE_HA, checks=checks)
    elif arguments.stage == 'elimination':
        record('elimination')
        run_in_pool(run_elimination_stage, [(case,) for case in arguments.cases], arguments.jobs)
    elif arguments.stage == 'circuit_prices':
        record('circuit_prices')
        run_in_pool(fit_circuits_for_price, [(case, size) for case in arguments.cases for size in TARGET_SIZES[case]], arguments.jobs)
    elif arguments.stage == 'audit':
        record('audit')
        paths = [path for pattern in ('water_filling_global__*.json', 'circuit_energy_per_sd__*.json') for path in sorted(CELLS.glob(pattern))]
        table = pd.DataFrame(run_in_pool(audit_final_solve, [(path,) for path in paths], arguments.jobs)).sort_values('recorded_above_lowest_mha', ascending=False)
        (HERE / 'tables').mkdir(exist_ok=True)
        table.to_csv(HERE / 'tables/final_solve_audit.csv', index=False)
        print(table.recorded_above_lowest_mha.describe().to_string())
    else:
        todo = [cell for cell in planned_cells(arguments.arms, arguments.cases) if not (CELLS / f'{cell_name(cell)}.json').exists()]
        print(f'{len(todo)} cells to run', flush=True)
        if todo:
            record(f'cells {" ".join(arguments.arms)}')
            run_in_pool(run_cell, [(cell,) for cell in todo], arguments.jobs)
