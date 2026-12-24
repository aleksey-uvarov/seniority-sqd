"""Direct EN-PT2 selection against SQuAD at matched dimension, from SQuAD's own states; 10-orbital systems, replicate 1.

Direct selection keeps the determinants of largest EN-PT2 term r_a^2 / (H_aa - E_0), whole spatial configurations at a time.
Arms: direct anywhere, direct inside SQuAD's active sectors, CIPSI, [2Fe-2S] sector enumeration, seniority 4 against HCI.
Part 1 is the numerics, part 2 the arms, part 3 the cached results, part 4 the tables, part 5 the figure.
Results live in CACHE/direct_selection/<system>_rep<k>*.json; every arm takes seconds to minutes.
"""
from __future__ import annotations

import json
import os
import platform
import re
import shutil
import subprocess
import sys
import time
from contextlib import contextmanager
from functools import lru_cache
from pathlib import Path
from typing import Any, Callable, Iterator, Mapping

import matplotlib
import numpy as np
import pandas as pd
import pyci
import scipy
from matplotlib.figure import Figure

from but_why import cipsi, systems
from but_why.selection_scores import (STUDY_SYSTEM_NAMES, FciSpace, build_fci_space, complete_configurations, fci_indices, grow,
                                      hci_chooser, log, recorded_folder, save_figure, solve_lowest)
from but_why.systems import REPO, System
from sqdlab.figures_shared import CAPTION_REFERENCE_NAME_SHARE, DIMENSION
from sqdlab.plots import CHEMICAL_ACCURACY

sys.path.insert(0, str(REPO / 'experiments'))
from fe2s2_hci_seed_comparison import open_shell_seed_determinants    # noqa: E402
from open_shell_sectors import sector_at_rank         # noqa: E402

DIRECTORY = 'direct_selection'
RECORDED_STUDY = REPO / 'experiments/direct_selection_against_squad_at_matched_dimension_2026-12-03'
RECORDED_RESULT_NAMES = tuple(f'{folder}_rep1{suffix}.json' for folder in ('n2_1_10', 'n2_2_50', 'fe2s2') for suffix in ('', '_more_arms')) + (
    'fe2s2_rep1_sector_enumeration.json', 'fe2s2_rep1_seniority_against_hci.json')
RESIDUAL_ZERO_HA = 1e-12          # |r_a| at or below this counts as zero
COEFFICIENT_ZERO = 1e-12          # |c_i| at or below this: a parent with zero coefficient
DENOMINATOR_GUARD_HA = 1e-12      # candidates need H_aa - E_0 above this
ENERGY_CHECK_HA = 1e-7            # stored round energies are recomputed to this accuracy
CIPSI_GROWTH_FACTOR = 2.0         # each CIPSI iteration doubles the determinant count
CIPSI_STOP_FACTOR = 1.5           # CIPSI stops at the first iteration of this multiple of SQuAD's final size
CIPSI_EIGENSOLVER_TOLERANCE = 1e-10
CIPSI_SEED = {'n2_1.10': 'hf', 'n2_2.50': 'hf', 'fe2s2': 'af'}      # the [2Fe-2S] aufbau determinant is 11.2 Ha above FCI
SENIORITY_HCI_THRESHOLDS_HARTREE = (7e-5, 6e-5)
DRAWN_CLASSES = ('nonzero_residual', 'no_hamiltonian_connection', 'zero_coefficient_parents_only', 'cancellation')
MHA = 1e3


# ── part 1: numerics ─────────────────────────────────────────────────────────────────────────────────────────────────────────────


def solve_singlet(space: FciSpace, indices: np.ndarray) -> tuple[float, float]:
    """(energy with ecore, wall seconds) of the lowest singlet of H + lambda S^2 on the set."""
    start = time.perf_counter()
    energy = solve_lowest(space, np.sort(indices), singlet=True)[0]
    return energy, time.perf_counter() - start


def residual_terms(space: FciSpace, indices: np.ndarray, vector: np.ndarray) -> dict[str, np.ndarray]:
    """Per FCI determinant: r_a, count of H_ai != 0 with i in the set, count of those with |c_i| above COEFFICIENT_ZERO."""
    rows = space.hamiltonian[indices].tocsr()
    rows.eliminate_zeros()
    coupling = np.asarray(rows.T @ vector).ravel()
    connected = np.asarray((rows != 0).sum(axis=0)).ravel()
    live_rows = rows[abs(vector) > COEFFICIENT_ZERO]
    connected_live = np.asarray((live_rows != 0).sum(axis=0)).ravel()
    return {'coupling': coupling, 'connected': connected, 'connected_live': connected_live}


def classify_residuals(terms: dict[str, np.ndarray], dets: np.ndarray) -> np.ndarray:
    """Per determinant: 0 nonzero r_a; 1 no H connection to the set; 2 only zero-coefficient parents; 3 cancellation."""
    r = np.abs(terms['coupling'][dets])
    kind = np.full(len(dets), 3)
    kind[r > RESIDUAL_ZERO_HA] = 0
    zero = r <= RESIDUAL_ZERO_HA
    kind[zero & (terms['connected'][dets] == 0)] = 1
    kind[zero & (terms['connected'][dets] > 0) & (terms['connected_live'][dets] == 0)] = 2
    return kind


def en_pt2_order(space: FciSpace, indices: np.ndarray, energy: float, coupling: np.ndarray) -> tuple[np.ndarray, np.ndarray, int]:
    """(candidates best first, EN-PT2 per FCI determinant, candidate count): outside, r_a != 0, H_aa - E_0 above the guard."""
    outside = np.ones(len(space.diagonal), bool)
    outside[indices] = False
    denominator = space.diagonal - (energy - space.ecore)
    trusted = outside & (np.abs(coupling) > RESIDUAL_ZERO_HA) & (denominator > DENOMINATOR_GUARD_HA)
    en_pt2 = np.zeros(len(coupling))
    en_pt2[trusted] = coupling[trusted] ** 2 / denominator[trusted]
    candidates = np.flatnonzero(trusted)
    return candidates[np.argsort(-en_pt2[candidates], kind='stable')], en_pt2, int(trusted.sum())


def configurations_by_best_member(space: FciSpace, ranked: np.ndarray, present: np.ndarray) -> list[np.ndarray]:
    """New members of each spatial configuration, the configurations ordered by their best-ranked determinant."""
    configurations = space.configuration[ranked]
    _, first = np.unique(configurations, return_index=True)
    return [np.setdiff1d(space.configuration_members[c], present) for c in configurations[np.sort(first)]]


def whole_configuration_bracket(groups: list[np.ndarray], count: int) -> tuple[np.ndarray, np.ndarray]:
    """Additions of whole configurations in order: the largest total <= count and the smallest total >= count."""
    sizes = np.cumsum([len(g) for g in groups])
    under = int(np.searchsorted(sizes, count, side='right'))
    over = min(int(np.searchsorted(sizes, count, side='left')) + 1, len(groups))
    pick = lambda k: np.concatenate(groups[:k]) if k else np.array([], dtype=np.int64)
    return pick(under), pick(over)


def ranked_candidates(space: FciSpace, indices: np.ndarray, energy: float, vector: np.ndarray,
                      open_shell_masks: set[int] | None = None) -> np.ndarray:
    """Candidates of the state (indices, vector) best EN-PT2 first; with ``open_shell_masks``, only those sectors."""
    coupling = np.asarray(space.hamiltonian[indices].T @ vector).ravel()
    order = en_pt2_order(space, indices, energy, coupling)[0]
    if open_shell_masks is None:
        return order
    open_shell = (space.alpha ^ space.beta)[order].astype(np.int64)
    return order[np.isin(open_shell, np.fromiter(open_shell_masks, dtype=np.int64))]


def direct_selection_step(space: FciSpace, indices: np.ndarray, energy: float, vector: np.ndarray, count: int,
                          open_shell_masks: set[int] | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Whole configurations in EN-PT2 order: (largest addition <= count, smallest addition >= count), FCI indices."""
    order = ranked_candidates(space, indices, energy, vector, open_shell_masks)
    return whole_configuration_bracket(configurations_by_best_member(space, order, indices), count)


def study_round(space: FciSpace, bag: np.ndarray, first_drawn: np.ndarray, size: int, next_size: int, vector: np.ndarray,
                energy: float, next_energy: float, round_number: int) -> dict:
    """SQuAD's addition after round r against direct steps of the same count, residual classes of the draws, and the work."""
    indices = bag[:size]
    added = bag[size:next_size]
    drawn = added[first_drawn[size:next_size] == round_number + 1]
    completion_only = np.setdiff1d(added, drawn)
    t0 = time.perf_counter()
    terms = residual_terms(space, indices, vector / np.linalg.norm(vector))
    t_score = time.perf_counter() - t0
    t0 = time.perf_counter()
    order, en_pt2, n_candidates = en_pt2_order(space, indices, energy, terms['coupling'])
    groups = configurations_by_best_member(space, order, indices)
    t_sort = time.perf_counter() - t0
    outside = np.setdiff1d(np.arange(len(space.diagonal)), indices)
    n_terms = int(terms['connected_live'][outside].sum())

    squad_energy, t_squad_solve = solve_singlet(space, np.concatenate([indices, added]))
    under, over = whole_configuration_bracket(groups, len(added))
    e_under, _ = solve_singlet(space, np.concatenate([indices, under]))
    e_over, t_direct_solve = solve_singlet(space, np.concatenate([indices, over]))

    kind_drawn = classify_residuals(terms, drawn)
    kind_completion = classify_residuals(terms, completion_only)
    record_groups = {}
    for name, members in (('nonzero_residual', drawn[kind_drawn == 0]), ('zero_residual', drawn[kind_drawn > 0]), ('both', drawn)):
        completed = np.union1d(members, complete_configurations(space, members, indices)) if len(members) else members
        group_energy = solve_singlet(space, np.concatenate([indices, completed]))[0] if len(completed) else energy
        k = classify_residuals(terms, completed)
        record_groups[name] = {'drawn': int(len(members)), 'after_completion': int(len(completed)),
                               'after_completion_nonzero_residual': int((k == 0).sum()),
                               'en_pt2_sum_ha': float(en_pt2[completed].sum()), 'energy_change_ha': float(group_energy - energy)}
    nonzero_r = np.abs(terms['coupling'][drawn[kind_drawn == 0]])
    zero_r = np.abs(terms['coupling'][drawn[kind_drawn > 0]])
    return {
        'round': round_number, 'reference_dets': int(size), 'squad_added': int(len(added)),
        'squad_drawn_new': int(len(drawn)), 'squad_completion_only': int(len(completion_only)),
        'reference_energy': energy, 'squad_next_energy_stored': next_energy, 'squad_next_energy': squad_energy,
        'direct_added_under': int(len(under)), 'direct_energy_under': e_under,
        'direct_added_over': int(len(over)), 'direct_energy_over': e_over,
        'squad_added_en_pt2_sum_ha': float(en_pt2[added].sum()), 'direct_over_en_pt2_sum_ha': float(en_pt2[over].sum()),
        'total_en_pt2_ha': float(en_pt2.sum()),
        'drawn_classes': {c: int((kind_drawn == i).sum()) for i, c in enumerate(DRAWN_CLASSES)},
        'completion_only_classes': {c: int((kind_completion == i).sum()) for i, c in enumerate(DRAWN_CLASSES)},
        'smallest_nonzero_residual_ha': float(nonzero_r.min()) if len(nonzero_r) else None,
        'largest_zero_residual_ha': float(zero_r.max()) if len(zero_r) else None,
        'groups': record_groups,
        'classical_work': {'candidates_scored': n_candidates, 'nonzero_terms_H_ai_c_i': n_terms, 'seconds_residual': t_score,
                           'seconds_rank_and_group': t_sort, 'seconds_solve_squad_set': t_squad_solve,
                           'seconds_solve_direct_set': t_direct_solve},
    }


def direct_trajectory(space: FciSpace, seed_indices: np.ndarray, target_sizes: list[int]) -> list[dict]:
    """From SQuAD's round-1 set: per target, whole configurations in EN-PT2 order keeping the total <= target; slack is lost."""
    indices = np.sort(np.asarray(seed_indices))
    energy, vector, _ = solve_lowest(space, indices, singlet=True)
    steps = []
    for target in target_sizes:
        under, _ = direct_selection_step(space, indices, energy, vector, target - len(indices))
        if len(under):
            indices = np.sort(np.concatenate([indices, under]))
            energy, vector, _ = solve_lowest(space, indices, singlet=True)
        steps.append({'target_dets': int(target), 'added': int(len(under)), 'dets': int(len(indices)), 'energy': energy})
    return steps


# ── part 2: the arms ─────────────────────────────────────────────────────────────────────────────────────────────────────────────


def squad_round_state_file(system: System, replicate: int = 1) -> Path:
    """The round_psi0 file of the headline replicate (before rotation, FCIDUMP orbitals)."""
    runs = systems.squad_headline_runs(system)
    paths = runs.loc[runs.replicate == replicate, 'round_psi0_file']
    if paths.empty or paths.iloc[0] is None:
        raise FileNotFoundError(f'{system.name}: no round_psi0 file for headline replicate {replicate}')
    return Path(paths.iloc[0])


@lru_cache(maxsize=1)
def fci_space_of(system_name: str) -> FciSpace:
    """FCI space of a system, the last one kept; ``fci_space_of.cache_clear()`` frees it."""
    return build_fci_space(str(systems.SYSTEMS[system_name].fcidump))


def admitted_masks(squad: Mapping[str, Any], round_number: int, path: Path, norb: int) -> set[int]:
    """Open-shell masks of the sectors SQuAD had active in that round (uid ucsf_<rank> to mask via open_shell_sectors)."""
    low, high = map(int, re.search(r'_csf(\d+)-(\d+)_', path.name).groups())
    seniorities = [int(s) for s in re.search(r'_sen([0-9-]+)_angles', str(path)).group(1).split('-')]
    ranks = [int(u.split('|')[0].removeprefix('ucsf_')) for u in squad[f'active_uids_round{round_number}']]
    return {sector_at_rank(k, norb, 10, low, high, seniorities) for k in ranks}


def run_direct_selection(space: FciSpace, squad: Mapping[str, Any]) -> dict:
    """Direct selection against every round of SQuAD's stored run, and the trajectory from SQuAD's round-1 set."""
    bag = fci_indices(space, squad['alpha_strings'], squad['beta_strings'])
    rounds, sizes, energies, first_drawn = squad['round'], squad['bag_size'], squad['energy'], squad['first_drawn_round']
    records = []
    for position in range(len(rounds) - 1):
        if sizes[position + 1] == sizes[position]:
            continue
        vector = squad[f'coefficients_round{rounds[position]}']
        indices = bag[:sizes[position]]
        recomputed = vector @ (space.hamiltonian[indices][:, indices] @ vector) / (vector @ vector) + space.ecore
        assert abs(recomputed - energies[position]) < ENERGY_CHECK_HA, (recomputed, energies[position])
        record = study_round(space, bag, first_drawn, int(sizes[position]), int(sizes[position + 1]), vector, float(energies[position]),
                             float(energies[position + 1]), int(rounds[position]))
        records.append(record)
        log(f"round {record['round']}: SQuAD +{record['squad_added']} -> {MHA * (record['squad_next_energy'] - space.fci_energy):.4f} mHa; "
            f"direct +{record['direct_added_under']}/{record['direct_added_over']} -> "
            f"{MHA * (record['direct_energy_under'] - space.fci_energy):.4f}/{MHA * (record['direct_energy_over'] - space.fci_energy):.4f} mHa")
    targets = [int(sizes[p + 1]) for p in range(len(rounds) - 1) if sizes[p + 1] > sizes[p]]
    trajectory = direct_trajectory(space, bag[:sizes[0]], targets)
    squad_path_energies = [float(e) for p, e in enumerate(energies[1:]) if sizes[p + 1] > sizes[p]]
    return {'fci_energy': space.fci_energy, 'fci_dets': int(len(space.diagonal)), 'residual_zero_ha': RESIDUAL_ZERO_HA,
            'coefficient_zero': COEFFICIENT_ZERO, 'rounds': records,
            'trajectory': {'squad_sizes': [int(s) for s in sizes], 'squad_energies_after_each_addition': squad_path_energies,
                           'direct': trajectory}}


def run_sector_restricted(space: FciSpace, squad: Mapping[str, Any], open_shell_masks_of_round: Callable[[int], set[int]]) -> dict:
    """Direct selection inside SQuAD's active sectors: one step from each SQuAD state and a trajectory from its round-1 set."""
    bag = fci_indices(space, squad['alpha_strings'], squad['beta_strings'])
    rounds, sizes, energies = squad['round'], squad['bag_size'], squad['energy']
    open_shell = (space.alpha ^ space.beta).astype(np.int64)
    one_step, trajectory = [], []
    indices = np.sort(bag[:sizes[0]])
    trajectory_energy, trajectory_vector, _ = solve_lowest(space, indices, singlet=True)
    for p in range(len(rounds) - 1):
        if sizes[p + 1] == sizes[p]:
            continue
        masks = open_shell_masks_of_round(int(rounds[p + 1]))
        added = bag[sizes[p]:sizes[p + 1]]
        assert np.isin(open_shell[added], list(masks)).all(), 'SQuAD added a determinant outside its active sectors'
        reference = bag[:sizes[p]]
        vector = squad[f'coefficients_round{rounds[p]}']
        vector = vector / np.linalg.norm(vector)
        order = ranked_candidates(space, reference, float(energies[p]), vector, masks)
        under, _ = whole_configuration_bracket(configurations_by_best_member(space, order, reference), len(added))
        energy_under = solve_singlet(space, np.concatenate([reference, under]))[0]
        one_step.append({'round': int(rounds[p]), 'active_sectors': len(masks), 'squad_added': int(len(added)),
                         'restricted_added_under': int(len(under)), 'restricted_energy_under': energy_under,
                         'restricted_candidates': int(len(order))})
        under, _ = direct_selection_step(space, indices, trajectory_energy, trajectory_vector, int(sizes[p + 1]) - len(indices), masks)
        if len(under):
            indices = np.sort(np.concatenate([indices, under]))
            trajectory_energy, trajectory_vector, _ = solve_lowest(space, indices, singlet=True)
        trajectory.append({'target_dets': int(sizes[p + 1]), 'dets': int(len(indices)), 'energy': trajectory_energy})
        log(f'round {rounds[p]}: {len(masks)} active sectors; one step {MHA * (energy_under - space.fci_energy):.4f} mHa; '
            f'trajectory {len(indices)} dets {MHA * (trajectory_energy - space.fci_energy):.4f} mHa')
    return {'sector_restricted_one_step': one_step, 'sector_restricted_trajectory': trajectory}


def seed_strings(seed: str) -> tuple[np.ndarray, np.ndarray]:
    """(alpha, beta) strings of the seed: 'hf' orbitals 0-4 doubly occupied; 'af' the Neel determinant aaaaabbbbb (two before 2026-12-23)."""
    if seed == 'hf':
        return np.array([31], dtype=np.uint64), np.array([31], dtype=np.uint64)
    alpha, beta = zip(*open_shell_seed_determinants(seed))
    return np.array(alpha, dtype=np.uint64), np.array(beta, dtype=np.uint64)


def run_cipsi_arm(fcidump: str, seed_alpha_strings: np.ndarray, seed_beta_strings: np.ndarray, stop_size: int) -> list[dict]:
    """CIPSI by doubling, whole configurations and singlet solve, until a set reaches ``stop_size``: [{dets, energy}]."""
    alpha, beta = seed_alpha_strings, seed_beta_strings
    result = cipsi.run_cipsi(fcidump, alpha, beta, growth_factor_per_iteration=CIPSI_GROWTH_FACTOR, maximum_determinants=2 * stop_size,
                             en_pt2_stop_threshold_hartree=0.0, en_pt2_of_the_last_state=False,
                             eigensolver_tolerance=CIPSI_EIGENSOLVER_TOLERANCE, complete_spatial_configurations=True,
                             enforce_spin_symmetry=True)
    steps = []
    for iteration in result.iterations:
        steps.append({'dets': int(iteration.determinants), 'energy': float(iteration.variational_energy_hartree)})
        if iteration.determinants >= stop_size:
            break
    return steps


def profile_by_seniority(indices: np.ndarray, seniority: np.ndarray, open_shell: np.ndarray) -> dict[int, dict]:
    """Per seniority 0..10: determinants held, open-shell patterns touched, mean fill of those patterns."""
    out = {}
    for s in range(0, 11, 2):
        selected = indices[seniority[indices] == s]
        patterns = np.unique(open_shell[selected])
        size = (seniority == s) & np.isin(open_shell, patterns)
        out[s] = {'dets': int(len(selected)), 'sectors': int(len(patterns)), 'mean_fill': float(len(selected) / max(size.sum(), 1))}
    return out


def run_sector_enumeration(space: FciSpace, squad: Mapping[str, Any], open_shell_masks_of_round: Callable[[int], set[int]]) -> dict:
    """After each round: SQuAD's set against every determinant of every sector SQuAD had active, lowest singlet of each."""
    fci = space.fci_energy
    bag = fci_indices(space, squad['alpha_strings'], squad['beta_strings'])
    rounds, sizes, energies = [int(r) for r in squad['round']], squad['bag_size'], squad['energy']
    open_shell = (space.alpha ^ space.beta).astype(np.int64)
    seniority = np.bitwise_count(open_shell).astype(int)
    steps = []
    for p, r in enumerate(rounds):
        masks = np.fromiter(open_shell_masks_of_round(r), dtype=np.int64)
        in_admitted = np.isin(open_shell, masks)
        current = bag[:sizes[p]]
        enumeration = np.union1d(np.flatnonzero(in_admitted), current)
        e_enum = solve_singlet(space, enumeration)[0]
        e_squad = solve_singlet(space, current)[0]
        assert abs(e_squad - energies[p]) < ENERGY_CHECK_HA, (r, e_squad, energies[p])
        by_seniority = {}
        mask_seniority = np.bitwise_count(masks).astype(int)
        in_current = np.zeros(len(open_shell), bool)
        in_current[current] = True
        for s in np.unique(mask_seniority):
            sector_dets = in_admitted & (seniority == s)
            by_seniority[int(s)] = {'sectors': int((mask_seniority == s).sum()), 'sector_dets': int(sector_dets.sum()),
                                    'squad_dets': int((sector_dets & in_current).sum())}
        steps.append({'round': r, 'admitted_sectors': int(len(masks)), 'squad_dets': int(len(current)),
                      'squad_error_mha': MHA * (float(energies[p]) - fci), 'enumeration_dets': int(len(enumeration)),
                      'enumeration_error_mha': MHA * (e_enum - fci), 'squad_dets_outside_these_sectors': int((~in_admitted[current]).sum()),
                      'by_seniority': by_seniority})
        log(f"round {r}: {len(masks)} sectors; SQuAD {len(current)} dets {steps[-1]['squad_error_mha']:.4f} mHa; "
            f"enumeration {len(enumeration)} dets {steps[-1]['enumeration_error_mha']:.4f} mHa")
    return {'fci_energy': fci, 'steps': steps,
            'note': 'active sectors of round r = the sectors SQuAD sampled from to build its set after round r'}


def run_seniority_against_hci(space: FciSpace, squad: Mapping[str, Any], final_masks: set[int], thresholds_hartree: tuple[float, ...],
                              seed_alpha_strings: np.ndarray, seed_beta_strings: np.ndarray) -> dict:
    """SQuAD's final set against HCI from the seed, plain (any spin) and completed + singlet, per seniority."""
    open_shell = (space.alpha ^ space.beta).astype(np.int64)
    seniority = np.bitwise_count(open_shell).astype(int)
    squad_set = fci_indices(space, squad['alpha_strings'], squad['beta_strings'])
    masks = np.fromiter(final_masks, dtype=np.int64)
    seed = fci_indices(space, seed_alpha_strings, seed_beta_strings)
    result = {'squad': {'dets': int(len(squad_set)), 'error_mha': MHA * (float(squad['energy'][-1]) - space.fci_energy),
                        'profile': profile_by_seniority(squad_set, seniority, open_shell)}}
    for eps in thresholds_hartree:
        for complete in (False, True):
            trajectory = grow(space, f'HCI {eps}', seed, hci_chooser(eps), complete)
            held = trajectory.states[-1].indices
            name = f"hci_{eps:g}_{'completed_singlet' if complete else 'plain'}"
            sen4 = held[seniority[held] == 4]
            result[name] = {'dets': int(len(held)), 'error_mha': MHA * (trajectory.states[-1].energy - space.fci_energy),
                            'profile': profile_by_seniority(held, seniority, open_shell),
                            'overlap_with_squad': int(np.isin(held, squad_set).sum()),
                            'sen4_in_squad_admitted_sectors': int(np.isin(open_shell[sen4], masks).sum()),
                            'sen4_in_squad_set': int(np.isin(sen4, squad_set).sum())}
            log(f"{name}: {result[name]['dets']} dets, {result[name]['error_mha']:.4f} mHa")
    return result


# ── part 3: cached results ───────────────────────────────────────────────────────────────────────────────────────────────────────


def install_recorded_results(source: Path = RECORDED_STUDY / 'results') -> list[Path]:
    """Copy the recorded 10-orbital results into CACHE/direct_selection (never overwriting a file there); the copies made."""
    copied = []
    for name in RECORDED_RESULT_NAMES:
        target = systems.CACHE / DIRECTORY / name
        if (source / name).exists() and not target.exists():
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(source / name, target)
            copied.append(target)
    return copied


def cached_json(name: str, compute: Callable[[], dict]) -> dict:
    """The result of ``compute()``, written once (atomically) to CACHE/direct_selection/<name>.json and read from there."""
    target = systems.CACHE / DIRECTORY / f'{name}.json'
    if not target.exists():
        target.parent.mkdir(parents=True, exist_ok=True)
        temporary = target.with_name(f'{target.name}.{os.getpid()}.tmp')
        temporary.write_text(json.dumps(compute(), indent=1))
        os.replace(temporary, target)
    return json.loads(target.read_text())


def provenance(wall_start: float, cpu_start: float) -> dict:
    """Wall and CPU seconds since the starts, library versions and the git description of the working tree."""
    git = subprocess.run(['git', '-C', str(REPO), 'describe', '--always', '--dirty'], capture_output=True, text=True)
    return {'wall_seconds': time.perf_counter() - wall_start, 'cpu_seconds': time.process_time() - cpu_start,
            'python': platform.python_version(), 'numpy': np.__version__, 'scipy': scipy.__version__,
            'pyci': getattr(pyci, '__version__', '?'), 'git': git.stdout.strip()}


def result_stem(system: System, replicate: int) -> str:
    """Cache name of a system's replicate, as the recorded files: 'n2_1_10_rep1'."""
    return f'{recorded_folder(system)}_rep{replicate}'


def squad_state_and_space(system: System, replicate: int) -> tuple[Path, np.lib.npyio.NpzFile, FciSpace]:
    """(round_psi0 file, opened state, FCI space); the state's FCIDUMP must be the system's."""
    path = squad_round_state_file(system, replicate)
    squad = np.load(path, allow_pickle=True)
    assert Path(str(squad['fcidump'])).resolve() == system.fcidump.resolve(), 'the SQuAD run used another FCIDUMP'
    return path, squad, fci_space_of(system.name)


def compute_direct_selection(system: System, replicate: int) -> dict:
    """Matched-step comparison, residual classes and direct trajectory of one system."""
    wall, cpu = time.perf_counter(), time.process_time()
    path, squad, space = squad_state_and_space(system, replicate)
    log(f'{system.name} rep {replicate}: FCI {len(space.diagonal)} dets, E_FCI {space.fci_energy:.10f}')
    with squad:
        result = run_direct_selection(space, squad)
    return {'system': recorded_folder(system), 'replicate': replicate, 'squad_round_states': str(path), **result,
            'provenance': provenance(wall, cpu)}


def compute_more_arms(system: System, replicate: int) -> dict:
    """Direct selection inside SQuAD's sectors, and CIPSI from the system's seed."""
    wall, cpu = time.perf_counter(), time.process_time()
    path, squad, space = squad_state_and_space(system, replicate)
    with squad:
        norb = int(squad['norb'])
        result = run_sector_restricted(space, squad, lambda r: admitted_masks(squad, r, path, norb))
        stop_size = int(CIPSI_STOP_FACTOR * squad['bag_size'][-1])
    cipsi_steps = run_cipsi_arm(str(system.fcidump), *seed_strings(CIPSI_SEED[system.name]), stop_size)
    return {'system': recorded_folder(system), 'replicate': replicate, 'squad_round_states': str(path), 'fci_energy': space.fci_energy,
            'growth_factor': CIPSI_GROWTH_FACTOR, 'cipsi_seed': CIPSI_SEED[system.name], **result, 'cipsi': cipsi_steps,
            'provenance': provenance(wall, cpu)}


def compute_sector_enumeration(replicate: int) -> dict:
    """[2Fe-2S]: SQuAD's set against the enumeration of its admitted sectors after every round."""
    wall, cpu = time.perf_counter(), time.process_time()
    system = systems.SYSTEMS['fe2s2']
    path, squad, space = squad_state_and_space(system, replicate)
    with squad:
        norb = int(squad['norb'])
        result = run_sector_enumeration(space, squad, lambda r: admitted_masks(squad, r, path, norb))
    return {'squad_round_states': str(path), 'replicate': replicate, **result, 'provenance': provenance(wall, cpu)}


def compute_seniority_against_hci(thresholds_hartree: tuple[float, ...] = SENIORITY_HCI_THRESHOLDS_HARTREE) -> dict:
    """[2Fe-2S] replicate 1: SQuAD's final set against HCI from the AF seed at the given thresholds."""
    wall, cpu = time.perf_counter(), time.process_time()
    system = systems.SYSTEMS['fe2s2']
    path, squad, space = squad_state_and_space(system, 1)
    with squad:
        final_masks = admitted_masks(squad, int(squad['round'][-1]), path, int(squad['norb']))
        result = run_seniority_against_hci(space, squad, final_masks, thresholds_hartree, *seed_strings('af'))
    return {**result, 'provenance': provenance(wall, cpu)}


def direct_selection_result(system_name: str, replicate: int = 1) -> dict:
    """The matched-step arm of ``system_name`` (recorded or computed on a miss, 1.5 to 4 minutes)."""
    system = systems.SYSTEMS[system_name]
    return cached_json(result_stem(system, replicate), lambda: compute_direct_selection(system, replicate))


def more_arms_result(system_name: str, replicate: int = 1) -> dict:
    """The sector-restricted and CIPSI arms of ``system_name`` (recorded or computed on a miss, under a minute)."""
    system = systems.SYSTEMS[system_name]
    return cached_json(f'{result_stem(system, replicate)}_more_arms', lambda: compute_more_arms(system, replicate))


def sector_enumeration_result(replicate: int = 1) -> dict:
    """The [2Fe-2S] sector-enumeration control (recorded or computed on a miss, about 30 s)."""
    return cached_json(f'fe2s2_rep{replicate}_sector_enumeration', lambda: compute_sector_enumeration(replicate))


def seniority_against_hci_result() -> dict:
    """The [2Fe-2S] seniority-4 comparison with HCI (recorded or computed on a miss)."""
    return cached_json('fe2s2_rep1_seniority_against_hci', compute_seniority_against_hci)


# ── part 4: tables ───────────────────────────────────────────────────────────────────────────────────────────────────────────────


def error_mha(energy: float, fci_energy: float) -> float:
    """Error to the FCI singlet energy in mHa."""
    return MHA * (energy - fci_energy)


def matched_step_table(system_names: tuple[str, ...] = STUDY_SYSTEM_NAMES, replicate: int = 1, first_rounds: int = 3) -> pd.DataFrame:
    """Error (mHa) after one step from SQuAD's own psi_0, in each system's first rounds; direct = whole configurations in EN-PT2 order."""
    rows = []
    for name in system_names:
        data = direct_selection_result(name, replicate)
        for r in data['rounds'][:first_rounds]:
            squad, at_most, at_least = (error_mha(r[key], data['fci_energy']) for key in ('squad_next_energy', 'direct_energy_under', 'direct_energy_over'))
            rows.append({'system': name, 'replicate': replicate, 'round': r['round'], 'reference_dets': r['reference_dets'],
                         'squad_added': r['squad_added'], 'squad_mha': squad, 'direct_added_at_most': r['direct_added_under'],
                         'direct_added_at_least': r['direct_added_over'], 'direct_at_most_mha': at_most, 'direct_at_least_mha': at_least,
                         'squad_over_direct_at_least': squad / at_least})
    return pd.DataFrame(rows)


def every_round_table(system_names: tuple[str, ...] = STUDY_SYSTEM_NAMES, replicate: int = 1) -> pd.DataFrame:
    """Per system: rounds in which the direct step (<= SQuAD's count) ends lower, and the end points of SQuAD and the direct trajectory."""
    rows = []
    for name in system_names:
        data = direct_selection_result(name, replicate)
        fci, trajectory = data['fci_energy'], data['trajectory']
        rows.append({'system': name, 'replicate': replicate, 'rounds': len(data['rounds']),
                     'rounds_direct_lower': sum(r['direct_energy_under'] < r['squad_next_energy'] - 1e-12 for r in data['rounds']),
                     'squad_final_dets': trajectory['squad_sizes'][-1],
                     'squad_final_mha': error_mha(trajectory['squad_energies_after_each_addition'][-1], fci),
                     'direct_trajectory_dets': trajectory['direct'][-1]['dets'],
                     'direct_trajectory_mha': error_mha(trajectory['direct'][-1]['energy'], fci)})
    return pd.DataFrame(rows)


def drawn_residual_table(system_names: tuple[str, ...] = STUDY_SYSTEM_NAMES, replicate: int = 1) -> pd.DataFrame:
    """SQuAD's newly drawn determinants by initial residual r_a, summed over rounds; completion-only determinants split by r_a."""
    rows = []
    for name in system_names:
        rounds = direct_selection_result(name, replicate)['rounds']
        total = {c: sum(r['drawn_classes'][c] for r in rounds) for c in DRAWN_CLASSES}
        rows.append({'system': name, 'replicate': replicate, 'drawn_new': sum(total.values()), **total,
                     'completion_only_nonzero': sum(r['completion_only_classes']['nonzero_residual'] for r in rounds),
                     'completion_only_zero': sum(sum(r['completion_only_classes'][c] for c in DRAWN_CLASSES[1:]) for r in rounds),
                     'largest_zero_residual_ha': max((r['largest_zero_residual_ha'] or 0) for r in rounds),
                     'smallest_nonzero_residual_ha': min(r['smallest_nonzero_residual_ha'] for r in rounds if r['smallest_nonzero_residual_ha'])})
    return pd.DataFrame(rows)


def group_energy_table(system_names: tuple[str, ...] = STUDY_SYSTEM_NAMES, replicate: int = 1) -> pd.DataFrame:
    """Energy change (mHa) of the nonzero-r_a, zero-r_a and all drawn determinants, each completed, in rounds with a zero-r_a draw."""
    rows = []
    for name in system_names:
        for r in direct_selection_result(name, replicate)['rounds']:
            groups = r['groups']
            if groups['zero_residual']['drawn'] == 0:
                continue
            change = {key: MHA * groups[key]['energy_change_ha'] for key in groups}
            rows.append({'system': name, 'replicate': replicate, 'round': r['round'],
                         'nonzero_group_dets': groups['nonzero_residual']['after_completion'], 'nonzero_group_mha': change['nonzero_residual'],
                         'zero_group_dets': groups['zero_residual']['after_completion'], 'zero_group_mha': change['zero_residual'],
                         'together_dets': groups['both']['after_completion'], 'together_mha': change['both'],
                         'together_minus_sum_mha': change['both'] - change['nonzero_residual'] - change['zero_residual']})
    return pd.DataFrame(rows)


def classical_work_table(system_names: tuple[str, ...] = STUDY_SYSTEM_NAMES, replicate: int = 1) -> pd.DataFrame:
    """Classical work per round, median and maximum over rounds: candidates scored, terms H_ai c_i, seconds to score and to rank."""
    rows = []
    for name in system_names:
        rounds = direct_selection_result(name, replicate)['rounds']
        row: dict = {'system': name, 'replicate': replicate}
        for key, column in (('candidates_scored', 'candidates_scored'), ('nonzero_terms_H_ai_c_i', 'nonzero_terms'),
                            ('seconds_residual', 'residual_seconds'), ('seconds_rank_and_group', 'rank_and_group_seconds')):
            values = np.array([r['classical_work'][key] for r in rounds])
            row[f'{column}_median'], row[f'{column}_max'] = float(np.median(values)), float(values.max())
        rows.append(row)
    return pd.DataFrame(rows)


ARMS = {  # arm -> label, colour, marker, line style
    'squad': ('SQuAD', '#1f6fff', 'o', '-'),
    'direct_any_sector': ('direct EN-PT2, any sector', '#e8590c', 's', '-'),
    'direct_squad_sectors_only': ("direct EN-PT2, SQuAD's sectors only", '#7b2cbf', 'D', '--'),
    'cipsi': ('CIPSI', '#2b8a3e', '^', '-'),
}


def trajectory_table(system_name: str, replicate: int = 1) -> pd.DataFrame:
    """Every curve of the figure but HCI: arm, state (0 = SQuAD's round-1 set, shared start), determinants, error (mHa)."""
    data, more = direct_selection_result(system_name, replicate), more_arms_result(system_name, replicate)
    fci, trajectory = data['fci_energy'], data['trajectory']
    start = (trajectory['squad_sizes'][0], error_mha(data['rounds'][0]['reference_energy'], fci))
    curves = {'squad': ([r['reference_dets'] + r['squad_added'] for r in data['rounds']], [r['squad_next_energy'] for r in data['rounds']]),
              'direct_any_sector': ([s['dets'] for s in trajectory['direct']], [s['energy'] for s in trajectory['direct']]),
              'direct_squad_sectors_only': ([s['dets'] for s in more['sector_restricted_trajectory']],
                                            [s['energy'] for s in more['sector_restricted_trajectory']])}
    rows = []
    for arm, (dets, energies) in curves.items():
        points = [start] + [(d, error_mha(e, fci)) for d, e in zip(dets, energies)]
        rows += [{'system': system_name, 'replicate': replicate, 'arm': arm, 'state': k, 'determinants': d, 'error_mha': e}
                 for k, (d, e) in enumerate(points)]
    rows += [{'system': system_name, 'replicate': replicate, 'arm': 'cipsi', 'state': k, 'determinants': s['dets'],
              'error_mha': error_mha(s['energy'], fci)} for k, s in enumerate(more['cipsi'])]
    return pd.DataFrame(rows)


def final_points_table(system_names: tuple[str, ...] = STUDY_SYSTEM_NAMES, replicate: int = 1) -> pd.DataFrame:
    """Last point of SQuAD, direct anywhere and direct inside SQuAD's sectors: determinants and error (mHa)."""
    rows = []
    for name in system_names:
        table = trajectory_table(name, replicate)
        for arm in ('squad', 'direct_any_sector', 'direct_squad_sectors_only'):
            last = table[table.arm == arm].iloc[-1]
            rows.append({'system': name, 'replicate': replicate, 'arm': arm, 'determinants': int(last.determinants), 'error_mha': float(last.error_mha)})
    return pd.DataFrame(rows)


def sector_enumeration_table(replicate: int = 1) -> pd.DataFrame:
    """Per round: admitted sectors, SQuAD's set and the enumeration of those sectors (determinants, mHa); fill per seniority."""
    rows = []
    for step in sector_enumeration_result(replicate)['steps']:
        row = {key: step[key] for key in ('round', 'admitted_sectors', 'squad_dets', 'squad_error_mha', 'enumeration_dets',
                                          'enumeration_error_mha', 'squad_dets_outside_these_sectors')}
        for seniority, counts in step['by_seniority'].items():
            row.update({f'sectors_sen{seniority}': counts['sectors'], f'sector_dets_sen{seniority}': counts['sector_dets'],
                        f'squad_dets_sen{seniority}': counts['squad_dets']})
        rows.append(row)
    return pd.DataFrame(rows)


def seniority_against_hci_table() -> pd.DataFrame:
    """SQuAD and each HCI set: determinants, error (mHa), per seniority determinants / sectors / mean fill, overlaps with SQuAD."""
    rows = []
    for name, entry in seniority_against_hci_result().items():
        if name == 'provenance':
            continue
        row = {'set': name, 'determinants': entry['dets'], 'error_mha': entry['error_mha']}
        for seniority, counts in entry['profile'].items():
            row.update({f'dets_sen{seniority}': counts['dets'], f'sectors_sen{seniority}': counts['sectors'], f'mean_fill_sen{seniority}': counts['mean_fill']})
        row.update({key: entry.get(key, np.nan) for key in ('overlap_with_squad', 'sen4_in_squad_admitted_sectors', 'sen4_in_squad_set')})
        rows.append(row)
    return pd.DataFrame(rows)


# ── part 5: the figure ───────────────────────────────────────────────────────────────────────────────────────────────────────────

PANEL_TITLES = {'n2_1.10': 'N$_2$ 1.10 Å (10e,10o)', 'n2_2.50': 'N$_2$ 2.50 Å (10e,10o)', 'fe2s2': '[2Fe-2S] (10e,10o)'}
HCI_STYLE = {'hf': ('HCI, HF seed', '#ff4fa3', '+'), 'af': ('HCI, AF seed', '0.45', 'x')}
CHEMICAL_ACCURACY_MHA = 1.6
LEGEND_SIZE = 7.5                 # pt, below the 10 pt axis labels
SMALLEST_SHOWN_MHA = 1e-4         # CIPSI converges to FCI; errors below this are not drawn
X_LIMIT_FACTOR = 1.6              # the x axis ends at this multiple of SQuAD's final size
FIGURE_DPI = 200
FIGURE_STEM = 'trajectories_error_against_dimension_rep{replicate}'


@contextmanager
def matplotlib_defaults() -> Iterator[None]:
    """Matplotlib's own defaults, restored on exit (sqdlab.plots changes the global parameters)."""
    with matplotlib.rc_context():
        matplotlib.rcdefaults()
        yield


def report_hci_points(system: System) -> dict[str, list[tuple[int, float]]]:
    """The grid report's HCI points per seed, seeds in the file's order: (determinants, error in mHa), by dimension."""
    path = next((system.report_dir / 'csv').glob('*_expandingsectors_hci.csv'))
    frame = pd.read_csv(path, dtype={'system': str})
    frame = frame[frame.system.map(systems.geometry_label) == systems.geometry_label(system.geometry)]
    return {seed: sorted((int(d), MHA * float(e)) for d, e in zip(group.dim, group.err)) for seed, group in frame.groupby('seed', sort=False)}


def shown_points(dets: list[float], errors: list[float], limit: float) -> tuple[list[float], list[float]]:
    """The points above SMALLEST_SHOWN_MHA and up to ``limit`` determinants."""
    kept = [(d, e) for d, e in zip(dets, errors) if e > SMALLEST_SHOWN_MHA and d <= limit]
    return [d for d, _ in kept], [e for _, e in kept]


def figure_trajectories(replicate: int = 1) -> Figure:
    """Error against dimension: SQuAD, direct selection (anywhere, SQuAD's sectors), CIPSI and the report's HCI points."""
    with matplotlib_defaults():
        figure = Figure(figsize=(14, 4.6), layout='constrained')
        for axis, name in zip(figure.subplots(1, len(STUDY_SYSTEM_NAMES)), STUDY_SYSTEM_NAMES):
            system = systems.SYSTEMS[name]
            table = trajectory_table(name, replicate)
            limit = X_LIMIT_FACTOR * direct_selection_result(name, replicate)['trajectory']['squad_sizes'][-1]
            for arm, (label, color, marker, line_style) in ARMS.items():
                curve = table[table.arm == arm]
                if arm == 'cipsi':
                    label = f"CIPSI, {more_arms_result(name, replicate)['cipsi_seed'].upper()} seed (x2 per iteration)"
                x, y = shown_points(curve.determinants.tolist(), curve.error_mha.tolist(), limit)
                axis.plot(x, y, marker=marker, ls=line_style, color=color, ms=5 if arm == 'cipsi' else 3.5, lw=1.3, label=label)
            for seed, points in report_hci_points(system).items():
                label, color, marker = HCI_STYLE[seed]
                x, y = shown_points([p[0] for p in points], [p[1] for p in points], limit)
                axis.plot(x, y, marker=marker, ls='none', color=color, ms=7, mew=1.5, label=label)
            axis.axhline(CHEMICAL_ACCURACY_MHA, color='0.5', ls=':', lw=1)
            axis.text(0.02, CHEMICAL_ACCURACY_MHA * 1.15, CHEMICAL_ACCURACY, color='0.4', fontsize=CAPTION_REFERENCE_NAME_SHARE * LEGEND_SIZE,
                      transform=axis.get_yaxis_transform())
            axis.set(xscale='log', yscale='log', title=PANEL_TITLES[name], xlabel=DIMENSION,
                     ylabel='Energy error relative to FCI (mHa)')
            axis.legend(loc='lower left', fontsize=LEGEND_SIZE, frameon=False)
    return figure


def save_trajectories_figure(figure: Figure, replicate: int = 1) -> Path:
    """Write the figure to CACHE/figures under the recorded file name (200 dpi); return the path."""
    return save_figure(figure, FIGURE_STEM.format(replicate=replicate))
