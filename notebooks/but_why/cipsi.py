"""CIPSI on PyCI: EN-PT2 selection, optionally of whole spatial configurations with a singlet-targeted solve; [2Fe-2S] (10e,10o) runs.

One iteration: solve H on the set (E, psi); r_a = <a|H|psi> for every outside determinant a that H connects to psi;
e_a = r_a^2 / (E - H_aa); rank by |e_a| and add until the set has grown by growth_factor_per_iteration. No threshold on
e_a: the count sets the step. With complete_spatial_configurations, configurations are ranked by their best member and
added whole. enforce_spin_symmetry: with completion, the exact singlet (H + lambda S^2, SQuAD's solve); without, the lowest
root of H + 0.2 Ha (P S^2 P)^2, the UCJ-SQD baselines' soft penalty (standard_sqd). E is <H> either way.
Neither PyCI 0.6 nor PySCF ships CIPSI, so the connected space comes from pyci.add_hci at eps 0. No FCI matrix is built.

    alpha, beta = strings_of_occupation_texts(["aaaaabbbbb", "bbbbbaaaaa"])
    result = run_cipsi(fcidump, alpha, beta, growth_factor_per_iteration=2.0, maximum_determinants=40_000,
                       en_pt2_stop_threshold_hartree=1e-5, en_pt2_of_the_last_state=True, eigensolver_tolerance=1e-10,
                       complete_spatial_configurations=True, enforce_spin_symmetry=True)
    result.iterations[k].variational_energy_hartree, result.determinants_of_iteration(k)

The six recorded runs and their figures: ``cipsi_trajectory(name)``, ``hci_from_seed_determinants()``, ``figure_error_against_dimension(name)``.
"""
from __future__ import annotations

import itertools
import json
import math
import os
import subprocess
import time
from contextlib import contextmanager
from dataclasses import dataclass, fields
from functools import lru_cache
from pathlib import Path
from typing import Any, Iterator, NamedTuple

import numpy as np
import pandas as pd
import pyci
from matplotlib.axes import Axes
from matplotlib.figure import Figure

from but_why import systems
from but_why.systems import REPO

from seed_reference_determinant import OCCUPATIONS_OF_CHARACTER, text_errors
from sqdlab import benchmark_after_every_round, plots, stats
from sqdlab import rounds_decided_during_the_run as decided
from sqdlab.config import Study
from sqdlab.figures_benchmark_after_every_round import AFTER_EVERY_ROUND_BARS, QSENSE_LINE_WIDTH, SQUAD, b_text
from sqdlab.figures_shared import CAPTION_REFERENCE_NAME_SHARE, DIMENSION, ERROR, figure_hci
from sqdlab.store import read
from standard_sqd import DEFAULT_SOFT_SINGLET_PENALTY, lowest_root_with_soft_singlet_penalty
from utils_sample_reallocation_optimized import (RESIDUAL_ROWS_PER_OPERATOR, SPIN_PENALTY_HA,
                                                 add_bag_rows_to_residual, ground_state, spin_squared_matrix)

DETERMINANTS_PER_DIAGONAL_PASS = 1 << 18       # occupation matrices of at most this many determinants at once
SOFT_PENALTY_DAVIDSON_MAX_CYCLE = 20_000       # the baselines' 1,000 does not converge for the AF seed at 1,024 SDs
RECORDED_SINGLET_PENALTY_HARTREE = 1.0         # lambda of the recorded whole-configuration runs; their settings do not store it


@dataclass
class CipsiIteration:
    """One variational state and the EN-PT2 terms of the outside determinants H connects to it."""
    determinants: int
    variational_energy_hartree: float                   # <H> of the lowest root, singlet or spin-penalized root, core energy included
    lowest_eigenvalue_hartree: float                    # of the operator solved: H, H + lambda S^2, or H + 0.2 Ha (PS^2P)^2
    en_pt2_correction_hartree: float                    # sum of e_a; nan when not computed
    spin_squared: float                                 # <S^2> of the variational state
    connected_outside_determinants: int                 # some H_ai c_i != 0 (cancellations included); -1 when not computed
    outside_determinants_below_variational_energy: int  # H_aa < E, so e_a > 0; -1 when not computed
    seconds: float                                      # solve and connected-space analysis


@dataclass
class CipsiResult:
    """Strings in selection order: iteration k's set is their first iterations[k].determinants."""
    settings: dict[str, Any]
    iterations: list[CipsiIteration]
    alpha_strings: np.ndarray
    beta_strings: np.ndarray
    coefficients: np.ndarray        # the last state's, PyCI phase convention
    stop_reason: str

    def determinants_of_iteration(self, k: int) -> tuple[np.ndarray, np.ndarray]:
        """(alpha, beta) strings of iteration k's set."""
        n = self.iterations[k].determinants
        return self.alpha_strings[:n], self.beta_strings[:n]

    def save_npz(self, path: Path) -> None:
        """Write the result to ``path`` (.npz)."""
        columns = {f.name: np.array([getattr(i, f.name) for i in self.iterations]) for f in fields(CipsiIteration)}
        np.savez(path, alpha_strings=self.alpha_strings, beta_strings=self.beta_strings, coefficients=self.coefficients,
                 stop_reason=np.array(self.stop_reason), settings_json=np.array(json.dumps(self.settings)), **columns)

    @classmethod
    def load_npz(cls, path: Path) -> CipsiResult:
        """The result ``save_npz`` wrote."""
        with np.load(path) as data:
            rows = zip(*(data[f.name].tolist() for f in fields(CipsiIteration)))
            return cls(settings=json.loads(str(data['settings_json'])), iterations=[CipsiIteration(*row) for row in rows],
                       alpha_strings=data['alpha_strings'], beta_strings=data['beta_strings'],
                       coefficients=data['coefficients'], stop_reason=str(data['stop_reason']))


def strings_of_occupation_texts(texts: list[str]) -> tuple[np.ndarray, np.ndarray]:
    """(alpha, beta) bit strings of determinants written one character per orbital (2, a, b, 0), orbital 0 first."""
    for text in texts:
        errors = text_errors(text)
        if errors:
            raise ValueError(f'seed determinant {text!r} ' + '; '.join(errors))
    alpha = [sum(OCCUPATIONS_OF_CHARACTER[c][0] << p for p, c in enumerate(text)) for text in texts]
    beta = [sum(OCCUPATIONS_OF_CHARACTER[c][1] << p for p, c in enumerate(text)) for text in texts]
    return np.array(alpha, dtype=np.uint64), np.array(beta, dtype=np.uint64)


def diagonal_energies(ham: pyci.hamiltonian, alpha: np.ndarray, beta: np.ndarray) -> np.ndarray:
    """<D|H|D> without the core energy for each (alpha, beta) string pair; PyCI's two_mo[p, q, r, s] is <pq|rs>."""
    one_body = np.diag(ham.one_mo)
    coulomb = np.einsum('pqpq->pq', ham.two_mo)
    exchange = np.einsum('pqqp->pq', ham.two_mo)
    orbitals = np.arange(ham.nbasis, dtype=np.uint64)
    energies = np.empty(len(alpha))
    for first in range(0, len(alpha), DETERMINANTS_PER_DIAGONAL_PASS):
        part = slice(first, first + DETERMINANTS_PER_DIAGONAL_PASS)
        up = ((alpha[part, None] >> orbitals) & np.uint64(1)).astype(float)
        down = ((beta[part, None] >> orbitals) & np.uint64(1)).astype(float)
        both = up + down
        # same-orbital terms cancel between Coulomb and exchange, since J_pp = K_pp
        energies[part] = both @ one_body + 0.5 * (((both @ coulomb) * both).sum(axis=1)
                                                  - ((up @ exchange) * up).sum(axis=1)
                                                  - ((down @ exchange) * down).sum(axis=1))
    return energies


@lru_cache(maxsize=None)
def open_shell_alpha_masks(open_shells: int, open_alpha: int) -> tuple[int, ...]:
    """Every choice of ``open_alpha`` alpha electrons among the open shells, as bit masks (lexicographic in orbitals)."""
    orbitals = [p for p in range(open_shells.bit_length()) if open_shells >> p & 1]
    return tuple(sum(1 << p for p in chosen) for chosen in itertools.combinations(orbitals, open_alpha))


def configuration_keys(determinants: np.ndarray) -> np.ndarray:
    """(closed shells, open shells) bit masks per determinant of a PyCI (n, 2, 1) det array."""
    alpha, beta = determinants[:, 0, 0], determinants[:, 1, 0]
    return np.stack([alpha & beta, alpha ^ beta], axis=1)


def configurations_in_order(determinants: np.ndarray) -> np.ndarray:
    """The distinct (closed, open) configurations of the determinants, in order of first appearance."""
    keys = configuration_keys(determinants)
    _, first = np.unique(keys, axis=0, return_index=True)
    return keys[np.sort(first)]


def configuration_sizes(configurations: np.ndarray, n_up: int) -> np.ndarray:
    """M_s-preserving determinants per (closed, open) configuration: C(open shells, open alpha electrons)."""
    open_count = np.bitwise_count(configurations[:, 1]).astype(int)
    open_alpha = n_up - np.bitwise_count(configurations[:, 0]).astype(int)
    return np.array([math.comb(n, k) for n, k in zip(open_count, open_alpha)], dtype=np.int64)


def configuration_members(configurations: np.ndarray, n_up: int) -> np.ndarray:
    """Every member of each (closed, open) configuration, configurations in the given order: a PyCI (n, 2, 1) det array."""
    rows = []
    for closed, open_shells in configurations.tolist():
        for up in open_shell_alpha_masks(open_shells, n_up - closed.bit_count()):
            rows.append((closed | up, closed | (open_shells ^ up)))
    return np.array(rows, dtype=np.uint64).reshape(-1, 2, 1)


def lowest_root(ham: pyci.hamiltonian, n_up: int, n_dn: int, determinants: np.ndarray, previous_vector: np.ndarray | None,
                eigensolver_tolerance: float, complete_spatial_configurations: bool,
                enforce_spin_symmetry: bool) -> tuple[float, float, np.ndarray, float]:
    """(<H>, lowest eigenvalue of the operator solved, both with core energy; normalized vector; <S^2>) on the set."""
    wfn = pyci.fullci_wfn(ham.nbasis, n_up, n_dn, determinants)
    if len(wfn) != len(determinants):
        raise ValueError('a determinant appears twice')
    op = pyci.sparse_op(ham, wfn)
    s2 = spin_squared_matrix(determinants[:, 0, 0], determinants[:, 1, 0], ham.nbasis, restricted_to_the_set=True)
    if enforce_spin_symmetry and not complete_spatial_configurations:
        # the baselines' span solve (standard_sqd.lowest_root_in_the_span_of_determinants) with more Davidson cycles
        hdiag = np.array([op.get_element(i, i) for i in range(op.shape[0])])
        vector, spin = lowest_root_with_soft_singlet_penalty(lambda x: op.matvec(np.ascontiguousarray(x, dtype=float)), hdiag,
                                                             determinants[:, 0, 0], determinants[:, 1, 0], ham.nbasis,
                                                             DEFAULT_SOFT_SINGLET_PENALTY, tol=eigensolver_tolerance,
                                                             max_cycle=SOFT_PENALTY_DAVIDSON_MAX_CYCLE)
        energy = float(vector @ op.matvec(vector)) + ham.ecore
        projected = s2 @ vector
        return energy, energy + DEFAULT_SOFT_SINGLET_PENALTY * float(projected @ projected), vector, spin
    start = None if previous_vector is None else np.concatenate(
        [previous_vector, np.zeros(len(determinants) - len(previous_vector))])
    energy, vector = ground_state(op, wfn, ham.ecore, tol=eigensolver_tolerance,
                                  total_spin=0 if enforce_spin_symmetry else None, c0=start)
    vector = vector / np.linalg.norm(vector)
    spin = float(vector @ (s2 @ vector))
    return energy, energy + (SPIN_PENALTY_HA * spin if enforce_spin_symmetry else 0.0), vector, spin


def connected_outside_determinants(ham: pyci.hamiltonian, n_up: int, n_dn: int, determinants: np.ndarray,
                                   vector: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Outside determinants with some H_ai c_i != 0 (PyCI det array) and r_a = <a|H|psi>, PyCI phase convention."""
    wfn = pyci.fullci_wfn(ham.nbasis, n_up, n_dn, determinants)
    pyci.add_hci(ham, wfn, np.ascontiguousarray(vector, dtype=float), eps=0.0)
    outside = wfn.to_det_array()[len(determinants):]
    del wfn
    residual = np.zeros(len(outside))
    add_bag_rows_to_residual(ham, n_up, n_dn, determinants, outside, vector, residual, RESIDUAL_ROWS_PER_OPERATOR)
    return outside, residual


def selected_determinants(ranked: np.ndarray, n_up: int, budget: int, room: int,
                          complete_spatial_configurations: bool) -> np.ndarray:
    """The first ``budget`` ranked determinants; or whole configurations, best first, within ``budget`` (the first alone if it fits ``room``)."""
    if not complete_spatial_configurations:
        return ranked[:budget]
    configurations = configurations_in_order(ranked)
    cumulative = np.cumsum(configuration_sizes(configurations, n_up))
    count = int(np.searchsorted(cumulative, budget, side='right'))
    if count == 0 and cumulative[0] <= room:
        count = 1
    return configuration_members(configurations[:count], n_up)


def run_cipsi(fcidump_path: str, seed_alpha_strings: np.ndarray, seed_beta_strings: np.ndarray, *,
              growth_factor_per_iteration: float, maximum_determinants: int, en_pt2_stop_threshold_hartree: float,
              en_pt2_of_the_last_state: bool, eigensolver_tolerance: float, complete_spatial_configurations: bool,
              enforce_spin_symmetry: bool) -> CipsiResult:
    """CIPSI from the seed until maximum_determinants, |E_PT2| < threshold, or no outside determinant is connected."""
    alpha = np.asarray(seed_alpha_strings, dtype=np.uint64)
    beta = np.asarray(seed_beta_strings, dtype=np.uint64)
    n_up, n_dn = int(np.bitwise_count(alpha[0])), int(np.bitwise_count(beta[0]))
    if (np.bitwise_count(alpha) != n_up).any() or (np.bitwise_count(beta) != n_dn).any():
        raise ValueError('the seed determinants differ in their alpha or beta electron counts')
    if growth_factor_per_iteration <= 1.0:
        raise ValueError(f'growth_factor_per_iteration must exceed 1, got {growth_factor_per_iteration}')
    determinants = np.stack([alpha, beta], axis=1)[:, :, None]      # PyCI's (n, 2, 1) det array: one word per spin
    if complete_spatial_configurations:
        determinants = configuration_members(configurations_in_order(determinants), n_up)
    if maximum_determinants < len(determinants):
        raise ValueError(f"maximum_determinants ({maximum_determinants}) is below the seed's {len(determinants)}")
    ham = pyci.hamiltonian(fcidump_path)
    git = subprocess.run(['git', '-C', str(REPO), 'describe', '--always', '--dirty'], capture_output=True, text=True)
    settings = {'fcidump_path': str(fcidump_path), 'seed_alpha_strings': alpha.tolist(), 'seed_beta_strings': beta.tolist(),
                'growth_factor_per_iteration': growth_factor_per_iteration, 'maximum_determinants': maximum_determinants,
                'en_pt2_stop_threshold_hartree': en_pt2_stop_threshold_hartree,
                'en_pt2_of_the_last_state': en_pt2_of_the_last_state, 'eigensolver_tolerance': eigensolver_tolerance,
                'complete_spatial_configurations': complete_spatial_configurations,
                'enforce_spin_symmetry': enforce_spin_symmetry,
                'soft_singlet_penalty_hartree': (DEFAULT_SOFT_SINGLET_PENALTY if enforce_spin_symmetry and not complete_spatial_configurations
                                                 else None),
                'singlet_penalty_hartree': SPIN_PENALTY_HA if enforce_spin_symmetry and complete_spatial_configurations else None,
                'selection_order': 'largest |e_a| first; ties by alpha string, then beta string; '
                                   'configurations by their first member in that order',
                'pyci_version': pyci.__version__, 'pyci_threads': pyci.get_num_threads(), 'git': git.stdout.strip()}
    iterations: list[CipsiIteration] = []
    vector: np.ndarray | None = None
    capped = False          # a step the cap limited is the last: small configurations would otherwise fill the remainder
    while True:
        start = time.perf_counter()
        energy, eigenvalue, vector, spin = lowest_root(ham, n_up, n_dn, determinants, vector, eigensolver_tolerance,
                                                       complete_spatial_configurations, enforce_spin_symmetry)
        last = capped or len(determinants) >= maximum_determinants
        if last and not en_pt2_of_the_last_state:
            iterations.append(CipsiIteration(len(determinants), energy, eigenvalue, math.nan, spin, -1, -1, time.perf_counter() - start))
            log(iterations[-1])
            stop_reason = 'maximum_determinants'
            break
        outside, residual = connected_outside_determinants(ham, n_up, n_dn, determinants, vector)
        denominator = (energy - ham.ecore) - diagonal_energies(ham, outside[:, 0, 0], outside[:, 1, 0])
        en_pt2 = residual ** 2 / denominator
        iterations.append(CipsiIteration(len(determinants), energy, eigenvalue, float(en_pt2.sum()), spin, len(outside),
                                         int((denominator > 0).sum()), time.perf_counter() - start))
        log(iterations[-1])
        added = np.empty((0, 2, 1), dtype=np.uint64)
        if not last and len(outside) and abs(en_pt2.sum()) >= en_pt2_stop_threshold_hartree:
            growth = math.ceil((growth_factor_per_iteration - 1.0) * len(determinants))
            room = maximum_determinants - len(determinants)
            capped = room < growth
            ranked = outside[np.lexsort((outside[:, 1, 0], outside[:, 0, 0], -np.abs(en_pt2)))]
            added = selected_determinants(ranked, n_up, min(growth, room), room, complete_spatial_configurations)
        if len(added):
            determinants = np.concatenate([determinants, added])
            continue
        stop_reason = ('no_connected_outside_determinant' if not len(outside) else
                       'en_pt2_below_threshold' if abs(en_pt2.sum()) < en_pt2_stop_threshold_hartree else 'maximum_determinants')
        break
    return CipsiResult(settings=settings, iterations=iterations, alpha_strings=determinants[:, 0, 0].copy(),
                       beta_strings=determinants[:, 1, 0].copy(), coefficients=vector, stop_reason=stop_reason)


def log(iteration: CipsiIteration) -> None:
    """Print one line per iteration."""
    print(f"[{time.strftime('%H:%M:%S')}] CIPSI {iteration.determinants} dets: E {iteration.variational_energy_hartree:.10f} Ha, "
          f'lowest eigenvalue {iteration.lowest_eigenvalue_hartree:.10f} Ha, '
          f'E_PT2 {iteration.en_pt2_correction_hartree:.3e} Ha, <S^2> {iteration.spin_squared:.2e}, '
          f'{iteration.connected_outside_determinants} connected outside, {iteration.seconds:.1f} s', flush=True)


# ── the six recorded [2Fe-2S] runs ───────────────────────────────────────────────────────────────────────────────────────────────


def seed_determinants(seed: str) -> tuple[np.ndarray, np.ndarray]:
    """(alpha, beta) strings of a seed: 'af_pair' (aaaaabbbbb, bbbbbaaaaa) or 'seniority10' (its 252 determinants)."""
    if seed == 'af_pair':
        return strings_of_occupation_texts(['aaaaabbbbb', 'bbbbbaaaaa'])
    if seed == 'seniority10':
        alpha = np.array([sum(1 << p for p in chosen) for chosen in itertools.combinations(range(10), 5)], dtype=np.uint64)
        return alpha, np.uint64(1023) ^ alpha
    raise KeyError(f"unknown seed {seed!r}; use 'af_pair' or 'seniority10'")


class CipsiRunSpecification(NamedTuple):
    seed: str                                   # 'af_pair' or 'seniority10'
    complete_spatial_configurations: bool
    enforce_spin_symmetry: bool
    eigensolver_tolerance: float
    maximum_determinants: int
    file_stem: str                              # of CACHE/cipsi/<stem>.npz


RECORDED_RUNS: dict[str, CipsiRunSpecification] = {
    'af_pair_seed_single_determinants_lowest_root': CipsiRunSpecification(
        'af_pair', False, False, 1e-10, 32768, 'fe2s2_10o_cipsi_af_pair_seed_growth2_single_determinants_lowest_root_max32768'),
    'af_pair_seed_single_determinants_soft_singlet_penalty': CipsiRunSpecification(
        'af_pair', False, True, 1e-9, 32768, 'fe2s2_10o_cipsi_af_pair_seed_growth2_single_determinants_soft_singlet_penalty_max32768'),
    'af_pair_seed_whole_configurations_singlet': CipsiRunSpecification(
        'af_pair', True, True, 1e-10, 32768, 'fe2s2_10o_cipsi_af_pair_seed_growth2_whole_configurations_singlet_max32768'),
    'seniority10_seed_single_determinants_lowest_root': CipsiRunSpecification(
        'seniority10', False, False, 1e-10, 32256, 'fe2s2_10o_cipsi_seniority10_seed_growth2_single_determinants_lowest_root_max32256'),
    'seniority10_seed_single_determinants_soft_singlet_penalty': CipsiRunSpecification(
        'seniority10', False, True, 1e-10, 32256, 'fe2s2_10o_cipsi_seniority10_seed_growth2_single_determinants_soft_singlet_penalty_max32256'),
    'seniority10_seed_whole_configurations_singlet': CipsiRunSpecification(
        'seniority10', True, True, 1e-10, 32256, 'fe2s2_10o_cipsi_seniority10_seed_growth2_whole_configurations_singlet_max32256'),
}


def run_recorded_cipsi(name: str) -> CipsiResult:
    """Compute the recorded run ``name`` (seconds to a minute); nothing is read or written in the cache."""
    run = RECORDED_RUNS[name]
    return run_cipsi(str(systems.SYSTEMS['fe2s2'].fcidump), *seed_determinants(run.seed), growth_factor_per_iteration=2.0,
                     maximum_determinants=run.maximum_determinants, en_pt2_stop_threshold_hartree=0.0, en_pt2_of_the_last_state=True,
                     eigensolver_tolerance=run.eigensolver_tolerance, complete_spatial_configurations=run.complete_spatial_configurations,
                     enforce_spin_symmetry=run.enforce_spin_symmetry)


def cipsi_trajectory(name: str) -> CipsiResult:
    """One of the six recorded runs (keys of RECORDED_RUNS), read from CACHE/cipsi and computed there on a miss."""
    if name not in RECORDED_RUNS:
        raise KeyError(f'unknown CIPSI run {name!r}; use one of {sorted(RECORDED_RUNS)}')
    target = systems.CACHE / 'cipsi' / f'{RECORDED_RUNS[name].file_stem}.npz'
    if not target.exists():
        target.parent.mkdir(parents=True, exist_ok=True)
        temporary = target.with_name(f'{target.stem}.{os.getpid()}.tmp.npz')
        run_recorded_cipsi(name).save_npz(temporary)
        os.replace(temporary, target)
    return CipsiResult.load_npz(target)


# ── HCI from the seniority-10 seed ───────────────────────────────────────────────────────────────────────────────────────────────

HCI_THRESHOLDS_HARTREE = (0.001, 0.0007, 0.0005, 0.0003, 0.0002, 0.00015, 0.00012, 0.0001, 9e-05, 8.069768403005823e-05,
                          8.069719410696352e-05, 7e-05, 5e-05)      # as recorded, including the two near 8.07e-5
HCI_EIGENSOLVER_TOLERANCE = 1e-8
HCI_FILE_STEM = 'fe2s2_10o_hci_seniority10_seed_lowest_root'


def run_hci(fcidump_path: str, seed_alpha_strings: np.ndarray, seed_beta_strings: np.ndarray, *, threshold_hartree: float,
            eigensolver_tolerance: float) -> pd.DataFrame:
    """sqdlab's HCI loop from any seed: a row per iteration (0 = the seed set) with dimension, lowest root of H (core included) and its <S^2>."""
    ham = pyci.hamiltonian(fcidump_path)
    n_up, n_dn = int(np.bitwise_count(seed_alpha_strings[0])), int(np.bitwise_count(seed_beta_strings[0]))
    wfn = pyci.fullci_wfn(ham.nbasis, n_up, n_dn)
    for alpha, beta in zip(seed_alpha_strings, seed_beta_strings):
        wfn.add_det(np.array([alpha, beta], dtype=np.uint64))
    if len(wfn) != len(seed_alpha_strings):
        raise ValueError('a seed determinant appears twice')
    op = pyci.sparse_op(ham, wfn)
    rows = []
    added = 1
    while added:
        energies, vectors = op.solve(n=1, tol=eigensolver_tolerance)
        determinants = wfn.to_det_array()
        s2 = spin_squared_matrix(determinants[:, 0, 0], determinants[:, 1, 0], ham.nbasis, restricted_to_the_set=True)
        vector = vectors[0] / np.linalg.norm(vectors[0])
        rows.append({'iteration': len(rows), 'dim': len(wfn), 'E': float(energies[0]), 'spin_squared': float(vector @ (s2 @ vector))})
        added = pyci.add_hci(ham, wfn, vectors[0], eps=threshold_hartree)
        op.update(ham, wfn)
    return pd.DataFrame(rows)


def run_hci_thresholds() -> pd.DataFrame:
    """run_hci from the seniority-10 seed at every threshold of HCI_THRESHOLDS_HARTREE, stacked, with the column ``eps``."""
    alpha, beta = seed_determinants('seniority10')
    parts = [run_hci(str(systems.SYSTEMS['fe2s2'].fcidump), alpha, beta, threshold_hartree=threshold,
                     eigensolver_tolerance=HCI_EIGENSOLVER_TOLERANCE).assign(eps=threshold) for threshold in HCI_THRESHOLDS_HARTREE]
    return pd.concat(parts, ignore_index=True)


def hci_from_seed_determinants() -> pd.DataFrame:
    """HCI from the seniority-10 seed (lowest root of any spin), a row per threshold and iteration, cached."""
    return systems.cached_frame(f'cipsi/{HCI_FILE_STEM}', run_hci_thresholds)


# ── figures: error against dimension ─────────────────────────────────────────────────────────────────────────────────────────────

SYSTEM = 'fe2s2'
SINGLE_DETERMINANTS_STYLE = ('#D55E00', 'd')      # vermilion thin diamond: no other benchmark curve uses it
CSF_COMPLETION_STYLE = ('#00838F', 's')           # teal square
SPIN_TARGETED_AF_SEED_STYLE = ('#7B2CBF', '^')    # purple triangle up
SPIN_TARGETED_SENIORITY10_SEED_STYLE = ('#E6A100', 'v')      # amber triangle down
HCI_SENIORITY10_SEED_STYLE = (plots.style.CB_PURPLE, plots.HCI_MARKERS[0])      # HCI pink, free here: no HF-seed curve
FCI_DIMENSION = 63_504                # C(10, 5)^2 determinants at M_s = 0
SQUAD_STYLE = ('#1F51FF', 'o')        # electric blue, the headline's
HCI_SEEDS = {'af': ('gray', plots.HCI_MARKERS[1])}      # the HF seed is left out
ZERO_EN_PT2_HA = 1e-12                # a first state with |E_PT2| below this is an eigenstate of H: nothing to select
ROUND_OFF_SPIN_SQUARED = 1e-10        # |<S^2>| below this is written 0
LARGER_TEXT = 1.15                    # axis titles and panel title +15 %


class CipsiCurve(NamedTuple):
    run: str                    # key of RECORDED_RUNS
    seed_name: str
    style: tuple[str, str]      # colour, marker
    box_note: str               # appended to the curve's line in the box; "" for none


class CipsiFigure(NamedTuple):
    file_stem: str              # recorded file name, without suffix
    seed_note: str              # the box's words on the CIPSI seed
    cipsi_note: str             # box line on what every CIPSI curve shares; when set, legends keep seed and cap only
    curves: tuple[CipsiCurve, ...]
    seeded_hci_curves: bool     # HCI from the seniority-10 seed, beside the report's AF seed


FIGURES = {
    'seniority10_seed': CipsiFigure(
        'fe2s2_10o10e_error_against_dimension_squad_hci_cipsi',
        "seniority-10 seed: its 252 SDs, SQuAD's first set", '',
        (CipsiCurve('seniority10_seed_single_determinants_lowest_root', 'seniority-10 seed', SINGLE_DETERMINANTS_STYLE, ''),
         CipsiCurve('seniority10_seed_whole_configurations_singlet', 'seniority-10 seed', CSF_COMPLETION_STYLE, '')), False),
    'af_seed': CipsiFigure(
        'fe2s2_10o10e_error_against_dimension_squad_hci_cipsi_af_seed',
        "AF seed: aaaaabbbbb and bbbbbaaaaa, as HCI's\n"
        "CSF completion turns the AF seed into the seniority-10 configuration (252 SDs, SQuAD's first set)", '',
        (CipsiCurve('af_pair_seed_single_determinants_lowest_root', 'AF seed', SINGLE_DETERMINANTS_STYLE, ''),
         CipsiCurve('af_pair_seed_whole_configurations_singlet', 'AF seed', CSF_COMPLETION_STYLE, '')), False),
    'spin_targeted_single_determinants': CipsiFigure(
        'fe2s2_10o10e_error_against_dimension_squad_hci_cipsi_spin_targeted_single_determinants',
        "\nAF seed: aaaaabbbbb and bbbbbaaaaa; seniority-10 seed: its 252 SDs, SQuAD's first set",
        'CIPSI: $\\times 2$ per iteration, single determinants (no CSF completion), the UCJ-SQD baselines\' soft singlet penalty',
        (CipsiCurve('af_pair_seed_single_determinants_soft_singlet_penalty', 'AF seed', SPIN_TARGETED_AF_SEED_STYLE, ''),
         CipsiCurve('seniority10_seed_single_determinants_soft_singlet_penalty', 'seniority-10 seed', SPIN_TARGETED_SENIORITY10_SEED_STYLE, '')),
        True),
}


class FigureWithoutBox(NamedTuple):
    file_stem: str              # recorded file name, without suffix
    with_squad: bool            # SQuAD's headline curve
    report_hci_seeds: tuple[str, ...]           # the grid report's HCI curves, by seed
    seeded_hci_curves: bool                     # HCI from the seniority-10 seed
    cipsi_curves: tuple[CipsiCurve, ...]        # their box_note is not used


# no box: the legend carries each curve's seed, spin targeting (CIPSI) and stopping parameters
FIGURES_WITHOUT_BOX = {
    'soft_penalty_against_spin_completed': FigureWithoutBox(
        'fe2s2_10o10e_error_against_dimension_cipsi_soft_penalty_against_spin_completed', False, (), False,
        (CipsiCurve('seniority10_seed_single_determinants_soft_singlet_penalty', 'seniority-10 seed', SPIN_TARGETED_SENIORITY10_SEED_STYLE, ''),
         CipsiCurve('seniority10_seed_whole_configurations_singlet', 'seniority-10 seed', CSF_COMPLETION_STYLE, ''))),
    'af_and_seniority10_seeds': FigureWithoutBox(
        'fe2s2_10o10e_error_against_dimension_squad_hci_cipsi_af_and_seniority10_seeds', True, ('af',), True,
        (CipsiCurve('af_pair_seed_single_determinants_lowest_root', 'AF seed', SINGLE_DETERMINANTS_STYLE, ''),
         CipsiCurve('seniority10_seed_whole_configurations_singlet', 'seniority-10 seed', CSF_COMPLETION_STYLE, ''))),
}
FIGURE_NAMES = tuple(FIGURES) + tuple(FIGURES_WITHOUT_BOX)


@contextmanager
def study_font_scale(study: Study) -> Iterator[None]:
    """The study's figure font scale inside the block; the previous one is restored after."""
    previous = plots.FONT_SCALE
    plots.set_font_scale(float(study.sections['benchmark']['figures']['font_scale']))
    try:
        yield
    finally:
        plots.set_font_scale(previous)


def squad_round_means(study: Study, report: Path) -> tuple[pd.DataFrame, str, float]:
    """(round means over the seeds, legend label, E_ref in Ha) of the study's headline block after every round."""
    runs = pd.concat([read(report, 'factorial_runs'), read(report, 'factorial_extension_runs')], ignore_index=True)
    (block,) = benchmark_after_every_round.blocks(study)
    chosen = benchmark_after_every_round.selected_runs(runs, block, study)
    round_runs = read(report, 'round_runs')
    values = benchmark_after_every_round.round_values(chosen, read(report, 'round_run_links'), round_runs, read(report, 'round_metrics'))
    means = benchmark_after_every_round.round_means(values)
    (b,) = block['b_levels']
    held = benchmark_after_every_round.held_levels(block, study)
    label = (f"{SQUAD}, {b_text(b)}, $\\epsilon_1 = {decided.power_of_ten(float(held['epsilon_1_ha']))}$ Ha, "
             f"{decided.admission_text(study, float(held['epsilon_2_ha2']))}")
    references = round_runs.loc[round_runs['system'].astype(str) == SYSTEM, 'E_ref'].astype(float)
    if references.max() - references.min() > 1e-9:
        raise ValueError(f"the report's {SYSTEM} runs disagree on E_ref: {sorted(references.unique())}")
    return means[means['system'].astype(str) == SYSTEM].sort_values('round'), label, float(references.iloc[0])


def cipsi_kind(result: CipsiResult) -> str:
    """'CSF completion' or 'single determinants'."""
    return 'CSF completion' if result.settings['complete_spatial_configurations'] else 'single determinants'


def cipsi_label(result: CipsiResult, seed_name: str, compact: bool) -> str:
    """Seed, growth, selection unit, spin and both stopping parameters (|E_PT2| threshold, cap); ``compact``: seed and stops only."""
    s = result.settings
    parts = [f'CIPSI, {seed_name}']
    if not compact:
        parts += [f"$\\times {s['growth_factor_per_iteration']:g}$ per iteration\n", cipsi_kind(result)]
        parts += [('singlet' if s['complete_spatial_configurations'] else 'soft singlet penalty')] if s['enforce_spin_symmetry'] else []
    if s['en_pt2_stop_threshold_hartree'] > 0:
        parts += [f"stop at $|E_\\mathrm{{PT2}}| < {decided.power_of_ten(s['en_pt2_stop_threshold_hartree'])}$ Ha"]
    if s['maximum_determinants'] < FCI_DIMENSION:
        parts += [f"at most {s['maximum_determinants']:,} SDs"]
    return ', '.join(parts).replace('\n, ', ',\n')


def rounded_spin_text(value: float) -> str:
    """<S^2> to two significant digits; round-off is written 0."""
    return '0' if abs(value) < ROUND_OFF_SPIN_SQUARED else f'{value:.2g}'


def cipsi_spin_text(result: CipsiResult, seed_name: str) -> str:
    """The box's words on a CIPSI run's spin: singlet, spin penalty on single determinants, or lowest root; <S^2> first to last."""
    first, last = result.iterations[0], result.iterations[-1]
    if result.settings['enforce_spin_symmetry'] and result.settings['complete_spatial_configurations']:
        penalty = result.settings.get('singlet_penalty_hartree') or RECORDED_SINGLET_PENALTY_HARTREE
        return f'CIPSI, CSF completion: whole spatial configurations, singlet ($H + {penalty:g}$ Ha $S^2$)'
    if result.settings['enforce_spin_symmetry']:
        return (f"CIPSI, {seed_name}: lowest eigenvalue of $H + {result.settings['soft_singlet_penalty_hartree']:g}$ Ha "
                f'$(S^2)^2$ (penalty included), $S^2$ projected onto the set; $\\langle S^2 \\rangle$ from {rounded_spin_text(first.spin_squared)} '
                f'to {rounded_spin_text(last.spin_squared)}')
    spin = (np.sqrt(1 + 4 * first.spin_squared) - 1) / 2
    start = (f"\nit starts on the $S = {spin:.0f}$ root of the seed, an eigenstate of $H$ ($E_\\mathrm{{PT2}} = 0$): round-off chooses its first step"
             if abs(first.en_pt2_correction_hartree) < ZERO_EN_PT2_HA else '')
    return (f'CIPSI, {cipsi_kind(result)}: lowest root of any spin, $\\langle S^2 \\rangle$ from {first.spin_squared:.0f} '
            f"to {last.spin_squared:.3f}; {start}").replace('; \n', ';\n').rstrip('; ')


def threshold_interval(thresholds: pd.Series) -> str:
    """The smallest and largest HCI threshold as an interval in Ha."""
    return f'$\\epsilon \\in [{decided.power_of_ten(thresholds.min())}, {decided.power_of_ten(thresholds.max())}]$ Ha'


def hci_spin_text(run: pd.DataFrame, seed_name: str) -> str:
    """The box's words on an HCI run from a seed: <S^2> of the seed's root and of the smallest threshold's last state."""
    first, last = run['spin_squared'].iloc[0], run[run['eps'] == run['eps'].min()]['spin_squared'].iloc[-1]
    spin = (np.sqrt(1 + 4 * first) - 1) / 2
    return (f"HCI, {seed_name}: $\\langle S^2 \\rangle$ from {first:.0f} (the seed's $S = {spin:.0f}$ root) "
            f'to {last:.2g} at the smallest $\\epsilon$')


def draw_squad(ax: Axes, squad: pd.DataFrame, label: str) -> None:
    """SQuAD's headline curve: round means with error bars."""
    color, marker = SQUAD_STYLE
    ax.plot(squad['dimension'], squad['error_mean'], color=color, lw=QSENSE_LINE_WIDTH, marker=marker, markersize=plots.MARKER_SIZE,
            markeredgewidth=0, zorder=4, label=label)
    plots.error_bars(ax, squad['dimension'], squad['error_mean'], ylow=squad['error_low'], yhigh=squad['error_high'],
                     xerr=squad['dimension_sd'], color=color, style=AFTER_EVERY_ROUND_BARS)


def report_hci_points(report: Path, seed: str) -> pd.DataFrame:
    """The grid report's HCI points of ``seed`` (lowest root of any spin), by dimension."""
    hci = figure_hci(report)
    hci = hci[(hci['system'].astype(str) == SYSTEM) & (hci['spin'] == 'any')]
    return hci[hci['seed'] == seed].sort_values('dim')


def seeded_hci_points(run: pd.DataFrame, e_ref: float) -> pd.DataFrame:
    """Each threshold's converged set of an HCI-from-seed run, with its error ``err`` (Ha), by dimension."""
    points = run.groupby('eps', sort=False).tail(1).sort_values('dim')
    return points.assign(err=(points['E'] - e_ref).abs())


def draw_cipsi(ax: Axes, cipsi: CipsiResult, e_ref: float, label: str, style: tuple[str, str]) -> None:
    """Error of the lowest eigenvalue of the operator each run solved: <H> for H and the exact singlet, with the soft penalty its term too."""
    color, marker = style
    plots.curve(ax, [i.determinants for i in cipsi.iterations], [abs(i.lowest_eigenvalue_hartree - e_ref) for i in cipsi.iterations],
                label=label, color=color, ls='-', marker=marker)


def finish_panel(fig: Figure, ax: Axes, study: Study) -> None:
    """Reference lines, log axes, labels, title and the legend inside, where it covers nothing."""
    plots.reference_line(ax, study.chem_acc_ha, plots.CHEMICAL_ACCURACY, vertical=False)
    plots.reference_line(ax, FCI_DIMENSION, 'FCI dimension', vertical=True, color='black', ls=':', lw=1.3, zorder=1.5)
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlabel(DIMENSION)
    ax.set_ylabel(ERROR)
    ax.set_title(plots.system_title(study, SYSTEM))
    for text in (ax.xaxis.label, ax.yaxis.label, ax.title):
        text.set_fontsize(LARGER_TEXT * text.get_fontsize())
    ax.legend(loc='lower left', frameon=False, fontsize=plots.REFERENCE_SIZE)
    plots.move_legend_to_a_free_place(ax)
    plots.legends_no_larger_than_the_axis_labels(fig)
    plots.name_reference_lines(fig, fontsize=CAPTION_REFERENCE_NAME_SHARE * plots.REFERENCE_SIZE)      # the legend's size is REFERENCE_SIZE


def draw_boxed_figure(study: Study, report: Path, figure: CipsiFigure) -> Figure:
    """A figure of FIGURES: the settings in a box above the panel."""
    fig, axes = plots.grid(1, 1, panel=(7.0, 5.0))
    ax = axes[0, 0]
    squad, squad_label, e_ref = squad_round_means(study, report)
    draw_squad(ax, squad, squad_label)

    # with seeded HCI curves, every HCI curve shares one threshold interval: the box gives it, legends keep the seed
    intervals = set()
    for seed, (color, marker) in HCI_SEEDS.items():
        points = report_hci_points(report, seed)
        intervals.add(threshold_interval(points['eps']))
        label = f'HCI, {seed.upper()} seed' if figure.seeded_hci_curves else f"HCI, {threshold_interval(points['eps'])}, {seed.upper()} seed"
        plots.curve(ax, points['dim'], points['err'], label=label, color=color, ls=':', marker=marker)
    seeded_hci_runs = []
    if figure.seeded_hci_curves:
        run = hci_from_seed_determinants()
        seeded_hci_runs.append(run)
        points = seeded_hci_points(run, e_ref)
        intervals.add(threshold_interval(points['eps']))
        color, marker = HCI_SENIORITY10_SEED_STYLE
        plots.curve(ax, points['dim'], points['err'], label='HCI, seniority-10 seed', color=color, ls=':', marker=marker)
    if figure.seeded_hci_curves and len(intervals) > 1:
        raise ValueError(f"the HCI curves' threshold intervals differ: {sorted(intervals)}")
    hci_box = f'HCI: lowest root of any spin, {intervals.pop()}' if figure.seeded_hci_curves else 'HCI: lowest root of any spin'

    cipsi_runs = []
    for curve in figure.curves:
        cipsi = cipsi_trajectory(curve.run)
        cipsi_runs.append(cipsi)
        draw_cipsi(ax, cipsi, e_ref, cipsi_label(cipsi, curve.seed_name, bool(figure.cipsi_note)), curve.style)

    finish_panel(fig, ax, study)
    seeds = int(squad['seeds'].max())
    fig.suptitle(f'(10e,10o) CASSCF active space; error against the singlet FCI energy; no orbital rotation in any curve\n'
                 f'SQuAD: PT, energies after every round, {seeds} seeds ({stats.figure_error_mean_text()} $\\pm$ 1 SD); '
                 f'{hci_box}; {figure.seed_note}\n'.replace('; \n', ';\n') + (f'{figure.cipsi_note}\n' if figure.cipsi_note else '')
                 + '\n'.join([cipsi_spin_text(c, curve.seed_name) + curve.box_note for c, curve in zip(cipsi_runs, figure.curves)]
                             + [hci_spin_text(run, 'seniority-10 seed') for run in seeded_hci_runs]),
                 fontsize=plots.text_size(7))
    return fig


def plain_cipsi_label(result: CipsiResult, seed_name: str) -> str:
    """Seed, spin targeting in parentheses (none: the lowest root of H) and the cap."""
    s = result.settings
    spin = (' (spin completed)' if s['complete_spatial_configurations'] else ' (soft singlet penalty)') if s['enforce_spin_symmetry'] else ''
    return f"CIPSI, {seed_name}{spin}, at most {s['maximum_determinants']:,} SDs"


def draw_figure_without_box(study: Study, report: Path, figure: FigureWithoutBox) -> Figure:
    """A figure of FIGURES_WITHOUT_BOX: legend only."""
    fig, axes = plots.grid(1, 1, panel=(7.0, 5.0))
    ax = axes[0, 0]
    squad, squad_label, e_ref = squad_round_means(study, report)
    if figure.with_squad:
        draw_squad(ax, squad, squad_label)
    for seed in figure.report_hci_seeds:
        points = report_hci_points(report, seed)
        color, marker = HCI_SEEDS[seed]
        plots.curve(ax, points['dim'], points['err'], label=f"HCI, {seed.upper()} seed, {threshold_interval(points['eps'])}", color=color,
                    ls=':', marker=marker)
    if figure.seeded_hci_curves:
        run = hci_from_seed_determinants()
        points = seeded_hci_points(run, e_ref)
        color, marker = HCI_SENIORITY10_SEED_STYLE
        plots.curve(ax, points['dim'], points['err'], label=f"HCI, seniority-10 seed, {threshold_interval(points['eps'])}", color=color,
                    ls=':', marker=marker)
    for curve in figure.cipsi_curves:
        cipsi = cipsi_trajectory(curve.run)
        draw_cipsi(ax, cipsi, e_ref, plain_cipsi_label(cipsi, curve.seed_name), curve.style)
    finish_panel(fig, ax, study)
    return fig


def figure_error_against_dimension(name: str) -> Figure:
    """The [2Fe-2S] error-against-dimension figure ``name`` (a key of FIGURES or FIGURES_WITHOUT_BOX), drawn from the grid report and the cache."""
    if name not in FIGURE_NAMES:
        raise KeyError(f'unknown figure {name!r}; use one of {FIGURE_NAMES}')
    system = systems.SYSTEMS[SYSTEM]
    study = systems.study_of(system.study_path)
    with study_font_scale(study):
        if name in FIGURES:
            return draw_boxed_figure(study, system.report_dir, FIGURES[name])
        return draw_figure_without_box(study, system.report_dir, FIGURES_WITHOUT_BOX[name])


def figure_file_stem(name: str) -> str:
    """The recorded file name (no suffix) of figure ``name``."""
    return (FIGURES | FIGURES_WITHOUT_BOX)[name].file_stem


def save_figure(figure: Figure, name: str) -> Path:
    """Write ``figure`` as png (300 dpi) and pdf under CACHE/figures with the recorded file name; return the png path."""
    folder = systems.CACHE / 'figures'
    folder.mkdir(parents=True, exist_ok=True)
    for suffix in ('.png', '.pdf'):
        figure.savefig(folder / f'{figure_file_stem(name)}{suffix}', dpi=300)
    return folder / f'{figure_file_stem(name)}.png'
