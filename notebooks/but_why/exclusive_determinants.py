"""Determinants only HCI or only SQuAD holds: what they add, which are useful, what they are made of, what every replicate agrees on.

S: SQuAD's last-round bag before the orbital rotation; H: the nearest-in-size HCI set (AF seed for [2Fe-2S], HF for N2).
Useful: among the N largest |c_i| of the exact state, N the size of the set holding it (ties count). Energies in mHa.
"""
from __future__ import annotations

import zipfile
from functools import lru_cache, reduce
from math import comb
from pathlib import Path
from typing import Iterable, NamedTuple
from xml.sax.saxutils import escape

import numpy as np
import pandas as pd
from matplotlib.figure import Figure

from but_why import determinant_sets, systems
from but_why.systems import System

MILLIHARTREE = 1e3
USEFUL_TIE_TOLERANCE = 1e-9              # relative: |c| within this of the N-th largest counts as tied
ZERO_COEFFICIENT = 1e-8                  # |c| below this: the exact state leaves the determinant empty
GROUPS = ['common useful', 'common useless', 'HCI-only useful', 'HCI-only useless', 'SQuAD-only useful', 'SQuAD-only useless', 'ideal set of HCI size']
CONSISTENT_SET_NAMES = ['common useful', 'HCI-only', 'HCI-only useful', 'HCI-only useless', 'SQuAD-only', 'SQuAD-only useful', 'SQuAD-only useless', 'common useless']
DEADWOOD_FRACTIONS = (0.1, 0.2, 0.33, 0.5, 0.75, 1.0)
DEADWOOD_WEIGHT_DEFICITS = (1e-4, 1e-6, 1e-8)
DEADWOOD_COEFFICIENT_CUTS = (1e-3, 1e-4, 1e-5)
DESCRIPTOR_LEVELS = {'seniority': list(range(11)), 'excitation': list(range(11)), 'moved': list(range(6)), 'abs_ms_iron_a': [m / 2 for m in range(6)]}


# ── bit counters ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────


def popcount(values: np.ndarray) -> np.ndarray:
    """Number of set bits of each integer."""
    return np.bitwise_count(values).astype(int)


def electrons_in_orbitals(keys: np.ndarray, orbital_mask: int) -> np.ndarray:
    """Electrons (alpha and beta) each determinant holds in the orbitals whose bits are set in ``orbital_mask``."""
    alpha, beta = systems.from_keys(keys)
    mask = np.uint64(orbital_mask)
    return popcount(alpha & mask) + popcount(beta & mask)


def electrons_moved_between_blocks(keys: np.ndarray, block_mask: int, electrons_without_transfer: int) -> np.ndarray:
    """|electrons in the block - electrons it holds when none moved from the other block|."""
    return np.abs(electrons_in_orbitals(keys, block_mask) - electrons_without_transfer)


def absolute_spin_projection(keys: np.ndarray, block_mask: int) -> np.ndarray:
    """|M_S| of the electrons in the block: |alpha - beta| / 2."""
    alpha, beta = systems.from_keys(keys)
    mask = np.uint64(block_mask)
    return np.abs(popcount(alpha & mask) - popcount(beta & mask)) / 2


def orbital_mask(orbitals: Iterable[int]) -> int:
    """Integer whose bit p is set for each orbital p."""
    return sum(1 << int(p) for p in orbitals)


def iron_blocks(system: System) -> tuple[int, int] | None:
    """Bit masks of the two iron blocks (the study's af_blocks), or None for a system without them."""
    blocks = systems.study_system(system).af_blocks
    return None if blocks is None else (orbital_mask(blocks[0]), orbital_mask(blocks[1]))


def virtual_orbital_mask(system: System) -> int:
    """Bit mask of the orbitals empty in the HF determinant (those from the alpha electron count upward)."""
    return ((1 << system.norb) - 1) ^ ((1 << system.nelec[0]) - 1)


def make_up(keys: np.ndarray, system: System) -> dict[str, np.ndarray]:
    """Per determinant: seniority, and the excitation rank from HF (N2) or the electrons moved between irons and |M_S| of iron A."""
    columns = dict(seniority=systems.seniority(keys))
    blocks = iron_blocks(system)
    if blocks is None:
        columns['excitation'] = electrons_in_orbitals(keys, virtual_orbital_mask(system))
    else:
        columns['moved'] = electrons_moved_between_blocks(keys, blocks[0], sum(system.nelec) // 2)
        columns['abs_ms_iron_a'] = absolute_spin_projection(keys, blocks[0])
    return columns


def level_shares(values: np.ndarray, levels: list) -> dict:
    """Share of ``values`` equal to each level (nan for an empty array)."""
    return {level: float(np.mean(values == level)) if len(values) else float('nan') for level in levels}


# ── useful determinants and the exclusive split ──────────────────────────────────────────────────────────────────────────────────


def useful_mask(keys: np.ndarray, exact: dict, size: int) -> np.ndarray:
    """True where the determinant is among the ``size`` largest |c_i| of the exact state (ties included)."""
    magnitude = np.abs(exact['coefficients'])
    cut = np.sort(magnitude)[::-1][size - 1] * (1 - USEFUL_TIE_TOLERANCE)
    return magnitude[np.searchsorted(exact['keys'], keys)] >= cut


def exact_weight(keys: np.ndarray, exact: dict) -> float:
    """Sum of c_i^2 of the exact state over the determinants ``keys``."""
    return systems.captured_weight(keys, exact['keys'], exact['coefficients'])


class ExclusiveSplit(NamedTuple):
    """Sorted key arrays: held by both sets, only by HCI, only by SQuAD."""
    common: np.ndarray
    hci_only: np.ndarray
    squad_only: np.ndarray


def exclusive_split(squad_keys: np.ndarray, hci_keys: np.ndarray) -> ExclusiveSplit:
    """The determinants both sets hold, only HCI holds, and only SQuAD holds."""
    return ExclusiveSplit(np.intersect1d(squad_keys, hci_keys, assume_unique=True), np.setdiff1d(hci_keys, squad_keys, assume_unique=True),
                          np.setdiff1d(squad_keys, hci_keys, assume_unique=True))


@lru_cache(maxsize=None)
def squad_runs(system: System) -> pd.DataFrame:
    """The headline replicates with dimension and errors (determinant_sets.squad_runs_and_hci_table); read only."""
    return determinant_sets.squad_runs_and_hci_table(system)['runs']


def squad_bags(system: System) -> list[np.ndarray]:
    """The last-round bag (keys) of each headline replicate, in replicate order."""
    return [systems.squad_bag(path)[0] for path in squad_runs(system).round_psi0_file]


def checked_exact_state(system: System) -> dict:
    """The exact state, after checking that its energy is the reports' reference energy (1e-6 Ha)."""
    exact = systems.exact_state(system)
    reference = squad_runs(system).E_ref.iloc[0]
    assert abs(exact['energy'] - reference) < 1e-6, f'{system.name}: exact {exact["energy"]} against E_ref {reference}'
    return exact


def pairing_seed(system: System) -> str:
    """HCI seed of the pairing: the AF seed where the system has one, else HF."""
    return 'af' if 'af' in system.hci_seeds else 'hf'


def table_one_hci_sets(system: System) -> list[dict]:
    """Per seed, the HCI set nearest the mean SQuAD bag in size (seeds in alphabetical order)."""
    return determinant_sets.hci_sets_nearest_in_size(system, squad_runs(system).dimension.mean())


def pairing_hci_set(system: System) -> dict:
    """The HCI set of the pairing: ``pairing_seed``'s entry of ``table_one_hci_sets``."""
    return next(h for h in table_one_hci_sets(system) if h['seed'] == pairing_seed(system))


def hci_sets_of_dimensions(system: System, dimensions: tuple[int, ...]) -> list[dict]:
    """Every HCI set (any threshold, any seed; [2Fe-2S] AF also 6e-5 Ha) whose dimension is in ``dimensions``."""
    chosen = []
    for seed in system.hci_seeds:
        for eps in list(systems.hci_thresholds(system, seed)) + list(determinant_sets.EXTRA_HCI_THRESHOLDS.get((system.name, seed), ())):
            found = systems.hci_set(system, seed, eps)
            if found['dim'] in dimensions:
                chosen.append(dict(seed=seed, eps=eps, **found))
    return chosen


# ── error against dimension: SQuAD and HCI ───────────────────────────────────────────────────────────────────────────────────────


def energy_check_table(system: System) -> pd.DataFrame:
    """Per HCI seed: SQuAD's mean dimension and errors, HCI's error at that dimension, its tightest set, and the dimension HCI needs."""
    runs, report = squad_runs(system), determinant_sets.report_hci_table(system)
    rows = []
    for seed, table in report.groupby('seed'):
        tightest = table.sort_values('dim').iloc[-1]
        rows.append(dict(system=system.name, geometry=system.geometry, hci_seed=seed, squad_dimension=runs.dimension.mean(),
                         squad_error_before_rotation_mHa=runs.error_before_rotation_mHa.mean(), squad_error_after_rotation_mHa=runs.error_after_rotation_mHa.mean(),
                         hci_error_interpolated_at_squad_dimension_mHa=determinant_sets.hci_error_at(table, runs.dimension.mean()),
                         hci_tightest_dimension=tightest.dim, hci_tightest_error_mHa=tightest.err_mHa,
                         hci_dimension_needed_for_squad_error=determinant_sets.hci_dimension_for(table, runs.error_before_rotation_mHa.mean()),
                         squad_dimension_over_hci_tightest_dimension=runs.dimension.mean() / tightest.dim))
    return pd.DataFrame(rows)


# ── what the exclusive determinants add to the common set ────────────────────────────────────────────────────────────────────────


def exclusive_by_replicate(system: System, hci_dimensions: tuple[int, ...] | None = None) -> pd.DataFrame:
    """Per replicate and HCI set: sizes, errors, lowering of E(common) by each exclusive group, exact weights (cached); ``hci_dimensions``: sets of these sizes."""
    tag = '' if hci_dimensions is None else '_dimensions_' + '_'.join(map(str, hci_dimensions))
    return systems.cached_frame(f'exclusive_by_replicate_{system.name}{tag}', lambda: compute_exclusive_by_replicate(system, hci_dimensions), string_columns=('hci_seed',))


def compute_exclusive_by_replicate(system: System, hci_dimensions: tuple[int, ...] | None) -> pd.DataFrame:
    """The rows of ``exclusive_by_replicate``; solves H in the span of each set (PyCI)."""
    exact = checked_exact_state(system)
    hci_sets = table_one_hci_sets(system) if hci_dimensions is None else hci_sets_of_dimensions(system, hci_dimensions)
    energy_hci = [systems.span_energy(system, h['keys']) for h in hci_sets]
    rows = []
    for _, run in squad_runs(system).iterrows():
        bag = systems.squad_bag(run.round_psi0_file)[0]
        energy_squad = systems.span_energy(system, bag)
        for h, energy_h in zip(hci_sets, energy_hci):
            split = exclusive_split(bag, h['keys'])
            energy_common = systems.span_energy(system, split.common)
            lowering_by_squad = (energy_common - energy_squad) * MILLIHARTREE
            lowering_by_squad_from_recorded_error = (energy_common - run.E_ref) * MILLIHARTREE - run.error_before_rotation_mHa
            lowering_by_hci = (energy_common - energy_h) * MILLIHARTREE
            rows.append(dict(system=system.name, replicate=run.replicate, hci_seed=h['seed'], hci_threshold_Ha=h['eps'], n_squad=len(bag), n_hci=len(h['keys']),
                             n_common=len(split.common), n_squad_only=len(split.squad_only), n_hci_only=len(split.hci_only),
                             squad_error_recorded_mHa=run.error_before_rotation_mHa, squad_error_span_mHa=(energy_squad - run.E_ref) * MILLIHARTREE,
                             hci_error_mHa=(energy_h - run.E_ref) * MILLIHARTREE, common_error_mHa=(energy_common - run.E_ref) * MILLIHARTREE,
                             squad_only_lowering_mHa=lowering_by_squad, squad_only_lowering_from_recorded_error_mHa=lowering_by_squad_from_recorded_error,
                             hci_only_lowering_mHa=lowering_by_hci,
                             squad_only_lowering_per_1000_dets_mHa=lowering_by_squad / len(split.squad_only) * 1e3,
                             hci_only_lowering_per_1000_dets_mHa=lowering_by_hci / len(split.hci_only) * 1e3,
                             squad_only_exact_weight=exact_weight(split.squad_only, exact), hci_only_exact_weight=exact_weight(split.hci_only, exact)))
    return pd.DataFrame(rows)


def exclusive_mean_table(system: System, hci_dimensions: tuple[int, ...] | None = None) -> pd.DataFrame:
    """Mean over replicates of ``exclusive_by_replicate``, one row per HCI set."""
    table = exclusive_by_replicate(system, hci_dimensions)
    return table.groupby(['hci_seed', 'hci_threshold_Ha'], sort=False).mean(numeric_only=True).drop(columns='replicate').reset_index()


TABLE_ONE_COLUMNS = {'squad_dets': 'n_squad', 'squad_error_mHa': 'squad_error_recorded_mHa', 'hci_dets': 'n_hci', 'hci_error_mHa': 'hci_error_mHa',
                     'common_dets': 'n_common', 'common_error_mHa': 'common_error_mHa', 'squad_only_dets': 'n_squad_only',
                     'squad_only_lowering_mHa': 'squad_only_lowering_from_recorded_error_mHa', 'hci_only_dets': 'n_hci_only', 'hci_only_lowering_mHa': 'hci_only_lowering_mHa'}


def exclusive_table_one(system: System) -> pd.DataFrame:
    """Mean and SD over replicates (columns ``<quantity>_mean``, ``<quantity>_sd``) per HCI set of Table 1's pairing, one row per seed."""
    table = exclusive_by_replicate(system)
    table = table.assign(squad_only_lowering_per_1000_dets_mHa=table.squad_only_lowering_from_recorded_error_mHa / table.n_squad_only * 1e3)
    quantities = {**TABLE_ONE_COLUMNS, 'squad_only_lowering_per_1000_dets_mHa': 'squad_only_lowering_per_1000_dets_mHa', 'hci_only_lowering_per_1000_dets_mHa': 'hci_only_lowering_per_1000_dets_mHa'}
    rows = []
    for (seed, eps), group in table.groupby(['hci_seed', 'hci_threshold_Ha'], sort=False):
        row = dict(system=system.name, hci_seed=seed, hci_threshold_Ha=eps)
        for name, column in quantities.items():
            row[f'{name}_mean'], row[f'{name}_sd'] = group[column].mean(), group[column].std(ddof=1)
        rows.append(row)
    return pd.DataFrame(rows)


# ── useful and useless exclusive determinants ────────────────────────────────────────────────────────────────────────────────────


def useful_and_useless_by_replicate(system: System) -> pd.DataFrame:
    """Per replicate and group (``GROUPS``): count, exact weight, lowering of E(common), shares of make-up and of kin held by the other method (cached)."""
    return systems.cached_frame(f'useful_and_useless_by_replicate_{system.name}', lambda: compute_useful_and_useless(system), string_columns=('hci_seed',))


def compute_useful_and_useless(system: System) -> pd.DataFrame:
    """The rows of ``useful_and_useless_by_replicate``; solves H in the span of the common set and of each exclusive group (PyCI)."""
    exact, hci = checked_exact_state(system), pairing_hci_set(system)
    hci_keys = hci['keys']
    hci_patterns = np.unique(determinant_sets.spatial_patterns(hci_keys)[0])
    hci_sectors = np.unique(systems.open_shell_pattern(hci_keys))
    hci_useful_patterns = np.unique(determinant_sets.spatial_patterns(hci_keys[useful_mask(hci_keys, exact, len(hci_keys))])[0])
    ideal = exact['keys'][useful_mask(exact['keys'], exact, len(hci_keys))]
    rows = []
    for _, run in squad_runs(system).iterrows():
        bag = systems.squad_bag(run.round_psi0_file)[0]
        split = exclusive_split(bag, hci_keys)
        useful_common, useful_hci, useful_squad = (useful_mask(split.common, exact, len(bag)), useful_mask(split.hci_only, exact, len(hci_keys)),
                                                   useful_mask(split.squad_only, exact, len(bag)))
        bag_useful_patterns = np.unique(determinant_sets.spatial_patterns(bag[useful_mask(bag, exact, len(bag))])[0])
        # per holder: the other method's patterns and sectors, and the holder's own useful patterns
        kin = {'HCI': dict(other_patterns=np.unique(determinant_sets.spatial_patterns(bag)[0]), other_sectors=np.unique(systems.open_shell_pattern(bag)),
                           own_useful_patterns=hci_useful_patterns),
               'SQuAD': dict(other_patterns=hci_patterns, other_sectors=hci_sectors, own_useful_patterns=bag_useful_patterns)}
        groups = {'common useful': (split.common[useful_common], None), 'common useless': (split.common[~useful_common], None),
                  'HCI-only useful': (split.hci_only[useful_hci], 'HCI'), 'HCI-only useless': (split.hci_only[~useful_hci], 'HCI'),
                  'SQuAD-only useful': (split.squad_only[useful_squad], 'SQuAD'), 'SQuAD-only useless': (split.squad_only[~useful_squad], 'SQuAD'),
                  'ideal set of HCI size': (ideal, None)}
        energy_common = systems.span_energy(system, split.common)
        for group, (keys, holder) in groups.items():
            row = dict(system=system.name, hci_seed=hci['seed'], hci_threshold_Ha=hci['eps'], replicate=run.replicate, group=group, count=len(keys), weight=exact_weight(keys, exact))
            if holder and len(keys):
                patterns = determinant_sets.spatial_patterns(keys)[0]
                row['lowering_mHa'] = (energy_common - systems.span_energy(system, np.union1d(split.common, keys))) * MILLIHARTREE
                row['spin_partner'] = float(np.isin(patterns, kin[holder]['other_patterns']).mean())
                row['sector_held_by_other'] = float(np.isin(systems.open_shell_pattern(keys), kin[holder]['other_sectors']).mean())
                row['sibling_of_useful'] = float(np.isin(patterns, kin[holder]['own_useful_patterns']).mean())
            for descriptor, values in make_up(keys, system).items():
                row.update({f'{descriptor}={level:g}': share for level, share in level_shares(values, DESCRIPTOR_LEVELS[descriptor]).items()})
            rows.append(row)
    return pd.DataFrame(rows)


def useful_and_useless_summary(system: System) -> pd.DataFrame:
    """Mean over replicates: one row per quantity, one column per group; quantities that are empty or zero for every group are left out."""
    table = useful_and_useless_by_replicate(system)
    mean = table.groupby('group', sort=False).mean(numeric_only=True).drop(columns=['replicate', 'hci_threshold_Ha']).dropna(axis=1, how='all')
    order = (['count', 'weight'] + [c for c in mean.columns if c.startswith(('seniority=', 'excitation='))] + ['lowering_mHa', 'spin_partner', 'sector_held_by_other', 'sibling_of_useful']
             + [c for c in mean.columns if c.startswith(('moved=', 'abs_ms_iron_a='))])
    mean = mean[[c for c in order if c in mean.columns]]
    return mean.loc[:, (mean.fillna(0) != 0).any(axis=0)].T


# ── mechanism checks ─────────────────────────────────────────────────────────────────────────────────────────────────────────────


def placement_coverage(keys: np.ndarray, norb: int) -> pd.Series:
    """Per seniority s: mean over the set's sectors of (pair placements held / C(norb - s, (norb - s) / 2))."""
    alpha, beta = systems.from_keys(keys)
    frame = pd.DataFrame(dict(open=(alpha ^ beta).astype(np.int64), closed=(alpha & beta).astype(np.int64)))
    frame['seniority'] = popcount(alpha ^ beta)
    per_sector = frame.groupby(['open', 'seniority']).closed.nunique().reset_index()
    per_sector['share'] = per_sector.closed / per_sector.seniority.map(lambda s: comb(norb - s, (norb - s) // 2))
    return per_sector.groupby('seniority').share.mean()


def placement_coverage_table(system: System) -> pd.DataFrame:
    """Share of each held sector's pair placements that HCI, the ideal set (largest |c|, HCI's size) and SQuAD hold, by seniority."""
    exact, hci = checked_exact_state(system), pairing_hci_set(system)
    ideal = exact['keys'][useful_mask(exact['keys'], exact, len(hci['keys']))]
    rows = [dict(geometry=system.geometry, set=label, **{f'seniority={s}': v for s, v in placement_coverage(keys, system.norb).items()})
            for label, keys in [('HCI', hci['keys']), ('ideal', ideal)] + [('SQuAD', bag) for bag in squad_bags(system)]]
    return pd.DataFrame(rows).groupby(['geometry', 'set'], sort=False).mean().reset_index()


def useful_cut_weight(system: System) -> float:
    """c^2 of the N-th largest determinant of the exact state, N the size of the pairing's HCI set (the useful cut)."""
    return float(np.sort(checked_exact_state(system)['coefficients'] ** 2)[::-1][len(pairing_hci_set(system)['keys']) - 1])


def iron_spin_in_patterns_of_squad_useful_determinants(system: System) -> pd.DataFrame:
    """Per replicate, for the bag's determinants in the spatial patterns of SQuAD's useful exclusives: |M_S| of iron A, split by HCI holding them."""
    blocks = iron_blocks(system)
    exact, hci_keys = checked_exact_state(system), pairing_hci_set(system)['keys']
    rows = []
    for (_, run), bag in zip(squad_runs(system).iterrows(), squad_bags(system)):
        squad_only = exclusive_split(bag, hci_keys).squad_only
        useful = squad_only[useful_mask(squad_only, exact, len(bag))]
        in_patterns = bag[np.isin(determinant_sets.spatial_patterns(bag)[0], np.unique(determinant_sets.spatial_patterns(useful)[0]))]
        held = np.isin(in_patterns, hci_keys)
        spin = absolute_spin_projection(in_patterns, blocks[0])
        for label, selected in (('held by HCI', held), ('not held by HCI', ~held)):
            coefficients = exact['coefficients'][np.searchsorted(exact['keys'], in_patterns[selected])]
            rows.append(dict(system=system.name, replicate=run.replicate, determinants=label, count=int(selected.sum()), mean_abs_exact_coefficient=float(np.mean(np.abs(coefficients))),
                             **{f'abs_ms_iron_a={m:g}': float(np.mean(spin[selected] == m)) for m in (0, 0.5, 1, 1.5, 2)}))
    return pd.DataFrame(rows)


# ── where the exact state's weight sits and which set misses it ([2Fe-2S]) ───────────────────────────────────────────────────────


@lru_cache(maxsize=None)
def exact_state_held(system: System) -> pd.DataFrame:
    """Per determinant of the exact state: make_up, open shells on iron A, spatial configuration, weight c^2, whether the pairing's HCI
    set holds it, the share of SQuAD bags that hold it, and the weight each misses (SQuAD: mean over bags)."""
    exact = checked_exact_state(system)
    keys, weight = exact['keys'], exact['coefficients'] ** 2
    alpha, beta = systems.from_keys(keys)
    held_by_hci = np.isin(keys, pairing_hci_set(system)['keys'])
    held_by_squad = np.mean([np.isin(keys, bag) for bag in squad_bags(system)], axis=0)
    return pd.DataFrame(dict(**make_up(keys, system), open_shells_on_iron_a=popcount((alpha ^ beta) & np.uint64(iron_blocks(system)[0])),
                             open_shells=(alpha ^ beta).astype(np.int64), configuration=determinant_sets.spatial_patterns(keys)[0].astype(np.int64),
                             weight=weight, held_by_hci=held_by_hci, held_by_squad=held_by_squad,
                             hci_missed=weight * ~held_by_hci, squad_missed=weight * (1 - held_by_squad)))


def spin_orientation_table(system: System, seniority: int, open_shells_on_iron_a: int) -> pd.DataFrame:
    """Determinants of ``seniority`` with no electron moved and ``open_shells_on_iron_a`` open shells on iron A, per |M_S| of iron A:
    configurations, determinants, exact weight, weight per determinant, held by HCI, held by SQuAD (mean over bags), weight each misses."""
    frame = exact_state_held(system)
    frame = frame[(frame.seniority == seniority) & (frame.moved == 0) & (frame.open_shells_on_iron_a == open_shells_on_iron_a)]
    table = frame.groupby('abs_ms_iron_a').agg(configurations=('configuration', 'nunique'), determinants=('weight', 'size'), exact_weight=('weight', 'sum'),
                                               hci_holds=('held_by_hci', 'sum'), squad_holds=('held_by_squad', 'sum'),
                                               hci_misses=('hci_missed', 'sum'), squad_misses=('squad_missed', 'sum'))
    table.insert(3, 'weight_per_determinant', table.exact_weight / table.determinants)
    return table.sort_index(ascending=False)


def class_weight_table(system: System) -> pd.DataFrame:
    """Per (seniority, electrons moved between the irons): determinants, exact weight, and the weight SQuAD (mean over bags) and HCI miss; last row all."""
    frame = exact_state_held(system)
    columns = dict(determinants=('weight', 'size'), exact_weight=('weight', 'sum'), squad_misses=('squad_missed', 'sum'), hci_misses=('hci_missed', 'sum'))
    table = frame.groupby(['seniority', 'moved']).agg(**columns).sort_index(level=['seniority', 'moved'], ascending=[False, True])
    total = frame.assign(seniority='all', moved='all').groupby(['seniority', 'moved']).agg(**columns)
    return pd.concat([table, total])


def seniority_eight_sector_table(system: System) -> pd.DataFrame:
    """Seniority-8 sectors (sets of open shells) held by the pairing's HCI set and by each SQuAD bag, split by where the pair and the hole sit:
    on different irons (one electron moved) or on one iron; first row: every sector of the space."""
    def counts(keys: np.ndarray) -> dict[str, int]:
        keys = keys[systems.seniority(keys) == 8]
        moved = make_up(keys, system)['moved']
        return {label: len(np.unique(systems.open_shell_pattern(keys[moved == count]))) for label, count in (('pair_and_hole_on_different_irons', 1), ('pair_and_hole_on_one_iron', 0))}

    rows = [dict(set='every sector', **counts(checked_exact_state(system)['keys'])), dict(set='HCI', **counts(pairing_hci_set(system)['keys']))]
    rows += [dict(set=f'SQuAD replicate {run.replicate}', **counts(bag)) for (_, run), bag in zip(squad_runs(system).iterrows(), squad_bags(system))]
    return pd.DataFrame(rows).set_index('set')


# ── how much of a SQuAD bag its own state does not need ──────────────────────────────────────────────────────────────────────────


def final_state_before_rotation(path: str | Path, reference: dict) -> tuple[np.ndarray, np.ndarray]:
    """(sorted keys, coefficients) of the last round of a round_psi0 file; alignment checked by overlap with ``reference`` (> 0.9)."""
    with np.load(path, allow_pickle=False) as data:
        last = int(data['round'][-1])
        keys = (data['alpha_strings'].astype(np.uint64) << systems.KEY_SHIFT) | data['beta_strings'].astype(np.uint64)
        coefficients = data[f'coefficients_round{last}']
    keys = keys[:len(coefficients)]
    order = np.argsort(keys)
    position = np.searchsorted(reference['keys'], keys[order])
    position[position == len(reference['keys'])] = 0
    inside = reference['keys'][position] == keys[order]
    overlap = abs(float(np.sum(coefficients[order][inside] * reference['coefficients'][position[inside]])))
    assert overlap > 0.9, f'{path}: coefficients not aligned with the strings (overlap {overlap:.3f})'
    return keys[order], coefficients[order]


def deadwood_bag_table(system: System) -> pd.DataFrame:
    """Per replicate: bag size and error before rotation, determinants holding all but a weight deficit, and the weight of the small-|c| ones."""
    exact, rows = checked_exact_state(system), []
    for _, run in squad_runs(system).iterrows():
        keys, coefficients = final_state_before_rotation(run.round_psi0_file, exact)
        weight = np.sort(coefficients ** 2)[::-1]
        cumulative = np.cumsum(weight) / weight.sum()
        row = dict(system=system.name, replicate=run.replicate, bag_dimension=len(keys), bag_error_before_rotation_mHa=run.error_before_rotation_mHa)
        for deficit in DEADWOOD_WEIGHT_DEFICITS:
            row[f'determinants_for_weight_1-{deficit:g}'] = int(np.searchsorted(cumulative, 1 - deficit) + 1)
        for cut in DEADWOOD_COEFFICIENT_CUTS:
            small = np.abs(coefficients) < cut
            row[f'share_of_determinants_abs_c_below_{cut:g}'], row[f'weight_of_determinants_abs_c_below_{cut:g}'] = float(small.mean()), float(np.sum(coefficients[small] ** 2))
        rows.append(row)
    return pd.DataFrame(rows)


def deadwood_pruned_energy_table(system: System, fractions: tuple[float, ...] = DEADWOOD_FRACTIONS, replicates: int = 3) -> pd.DataFrame:
    """Energy error of each of the first ``replicates`` bags cut to its largest determinants, beside HCI at the same dimension (cached)."""
    tag = '_'.join(f'{fraction:g}' for fraction in fractions)
    return systems.cached_frame(f'deadwood_pruned_energy_{system.name}_fractions_{tag}_replicates_{replicates}', lambda: compute_deadwood_pruned_energy(system, fractions, replicates))


def compute_deadwood_pruned_energy(system: System, fractions: tuple[float, ...], replicates: int) -> pd.DataFrame:
    """The rows of ``deadwood_pruned_energy_table``; the tightest HF-seed HCI dimension is added as a last cut when below the bag."""
    exact, report = checked_exact_state(system), determinant_sets.report_hci_table(system)
    tightest_dimension = max(systems.hci_set(system, 'hf', eps)['dim'] for eps in systems.hci_thresholds(system, 'hf'))
    rows = []
    for _, run in squad_runs(system).head(replicates).iterrows():
        keys, coefficients = final_state_before_rotation(run.round_psi0_file, exact)
        order = np.argsort(-np.abs(coefficients))
        sizes = [max(int(round(fraction * len(keys))), 2) for fraction in fractions] + ([tightest_dimension] if tightest_dimension < len(keys) else [])
        for keep in sizes:
            error = (systems.span_energy(system, np.sort(keys[order[:keep]])) - run.E_ref) * MILLIHARTREE
            rows.append(dict(system=system.name, replicate=run.replicate, fraction=keep / len(keys), determinants=keep, squad_pruned_error_mHa=error,
                             hci_hf_seed_error_at_same_dimension_mHa=determinant_sets.hci_error_at(report[report.seed == 'hf'], keep),
                             hci_af_seed_error_at_same_dimension_mHa=determinant_sets.hci_error_at(report[report.seed == 'af'], keep) if 'af' in set(report.seed) else float('nan')))
    return pd.DataFrame(rows)


# ── the determinants every SQuAD replicate agrees on ─────────────────────────────────────────────────────────────────────────────


def groups_by_usefulness(hci_keys: np.ndarray, bag_keys: np.ndarray, exact: dict) -> dict[str, np.ndarray]:
    """Keys of common, HCI-only and SQuAD-only, each whole and split into useful and useless (N: the bag's size; HCI-only: HCI's)."""
    split = exclusive_split(bag_keys, hci_keys)
    groups = {}
    for base, keys, size in (('common', split.common, len(bag_keys)), ('HCI-only', split.hci_only, len(hci_keys)), ('SQuAD-only', split.squad_only, len(bag_keys))):
        useful = useful_mask(keys, exact, size)
        groups.update({base: keys, f'{base} useful': keys[useful], f'{base} useless': keys[~useful]})
    return groups


@lru_cache(maxsize=None)
def replicate_agreement(system: System) -> dict:
    """Per-replicate groups, their intersection over the replicates (``consistent``), ranks of the exact state, and what each method holds; read only."""
    exact, hci, runs, bags = checked_exact_state(system), pairing_hci_set(system), squad_runs(system), squad_bags(system)
    rank = np.empty(exact['keys'].size, dtype=np.int64)
    rank[np.argsort(-np.abs(exact['coefficients']), kind='stable')] = np.arange(1, exact['keys'].size + 1)
    per_replicate = [groups_by_usefulness(hci['keys'], bag, exact) for bag in bags]
    consistent = {name: reduce(np.intersect1d, [g[name] for g in per_replicate]) for name in CONSISTENT_SET_NAMES}
    held = dict(squad_sectors=[np.unique(systems.open_shell_pattern(b)) for b in bags], squad_patterns=[np.unique(determinant_sets.spatial_patterns(b)[0]) for b in bags],
                hci_sectors=np.unique(systems.open_shell_pattern(hci['keys'])), hci_patterns=np.unique(determinant_sets.spatial_patterns(hci['keys'])[0]))
    return dict(exact=exact, hci=hci, runs=runs, bags=bags, rank=rank, per_replicate=per_replicate, consistent=consistent, held=held)


def consistent_determinant_sets(system: System) -> dict[str, np.ndarray]:
    """Keys of each set of ``CONSISTENT_SET_NAMES`` that holds for every SQuAD replicate (HCI-only: in no bag)."""
    return replicate_agreement(system)['consistent']


def consistent_set_counts(system: System) -> pd.DataFrame:
    """Per set: size in each replicate, in all replicates, and in at least one replicate."""
    agreement = replicate_agreement(system)
    replicates = agreement['runs'].replicate.tolist()
    rows = [dict(set=name, **{f'replicate {r}': len(g[name]) for r, g in zip(replicates, agreement['per_replicate'])},
                 **{f'in all {len(replicates)} replicates': len(agreement['consistent'][name]),
                    'in at least one replicate': len(reduce(np.union1d, [g[name] for g in agreement['per_replicate']]))}) for name in CONSISTENT_SET_NAMES]
    return pd.DataFrame(rows)


def make_up_shares(keys: np.ndarray, system: System, exact: dict) -> dict[str, float]:
    """Size, exact weight, number of exact-state zeros, and shares by seniority and the system's descriptors."""
    c = exact['coefficients'][np.searchsorted(exact['keys'], keys)]
    row = {'determinants': len(keys), 'exact weight': float(np.sum(c ** 2)), f'exact |c| < {ZERO_COEFFICIENT:g}': int(np.sum(np.abs(c) < ZERO_COEFFICIENT))}
    labels = {'seniority': 'seniority', 'excitation': 'excitation rank from HF', 'moved': 'electrons moved between irons', 'abs_ms_iron_a': '|M_S of iron A|'}
    for descriptor, values in make_up(keys, system).items():
        levels = range(0, 11, 2) if descriptor == 'seniority' else DESCRIPTOR_LEVELS[descriptor]
        row.update({f'share: {labels[descriptor]} {level:g}': float(np.mean(values == level)) if len(values) else None for level in levels})
    return row


def consistent_set_make_up(system: System) -> pd.DataFrame:
    """Make-up of each set in all replicates beside the mean of the per-replicate sets; rows that are zero everywhere are left out."""
    agreement = replicate_agreement(system)
    shares = {}
    for name in CONSISTENT_SET_NAMES:
        shares[f'{name}: in all replicates'] = make_up_shares(agreement['consistent'][name], system, agreement['exact'])
        shares[f'{name}: mean per replicate'] = pd.DataFrame([make_up_shares(g[name], system, agreement['exact']) for g in agreement['per_replicate']]).mean().to_dict()
    table = pd.DataFrame(shares)
    return table[(table.fillna(0) != 0).any(axis=1) | ~table.index.str.startswith('share')]


def occupation_strings(alpha: np.ndarray, beta: np.ndarray, norb: int) -> list[str]:
    """'22a2b|0a0b0': orbitals left to right, the two halves split by '|'; 2 pair, a alpha only, b beta only, 0 empty."""
    symbols = {(1, 1): '2', (1, 0): 'a', (0, 1): 'b', (0, 0): '0'}
    strings = []
    for a, b in zip(alpha.tolist(), beta.tolist()):
        text = ''.join(symbols[(a >> p & 1, b >> p & 1)] for p in range(norb))
        strings.append(f'{text[:norb // 2]}|{text[norb // 2:]}')
    return strings


def consistent_determinant_table(system: System, set_name: str) -> pd.DataFrame:
    """One row per determinant of a consistent set, ordered by rank in the exact state: occupation, strings, descriptors, exact c, who holds its kin."""
    agreement = replicate_agreement(system)
    exact, rank, held, keys = agreement['exact'], agreement['rank'], agreement['held'], agreement['consistent'][set_name]
    holder = set_name.split('-')[0] if '-only' in set_name else None
    alpha, beta = systems.from_keys(keys)
    opened = alpha ^ beta
    position = np.searchsorted(exact['keys'], keys)
    c = exact['coefficients'][position]
    descriptors = make_up(keys, system)
    table = pd.DataFrame({'occupation 0-4 | 5-9': occupation_strings(alpha, beta, system.norb), 'alpha string (PyCI bits)': alpha.astype(np.int64),
                          'beta string (PyCI bits)': beta.astype(np.int64), 'seniority': descriptors['seniority'],
                          'open orbitals': [' '.join(str(p) for p in range(system.norb) if o >> p & 1) for o in opened.tolist()],
                          'exact coefficient': c, 'exact weight c^2': c ** 2, 'rank in exact state by |c|': rank[position]})
    blocks = iron_blocks(system)
    if blocks is not None:
        table['electrons on iron A'] = electrons_in_orbitals(keys, blocks[0])
        table['electrons moved between irons'] = descriptors['moved']
        table['M_S of iron A'] = (popcount(alpha & np.uint64(blocks[0])) - popcount(beta & np.uint64(blocks[0]))) / 2
        table['M_S of iron B'] = (popcount(alpha & np.uint64(blocks[1])) - popcount(beta & np.uint64(blocks[1]))) / 2
    else:
        table['excitation rank from HF'] = descriptors['excitation']
    pattern = determinant_sets.spatial_patterns(keys)[0]
    if holder == 'HCI':
        table['SQuAD replicates holding its sector'] = sum(np.isin(opened, s) for s in held['squad_sectors'])
        table['SQuAD replicates holding its spatial pattern'] = sum(np.isin(pattern, p) for p in held['squad_patterns'])
    elif holder == 'SQuAD':
        table['sector held by HCI'] = np.where(np.isin(opened, held['hci_sectors']), 'yes', 'no')
        table['spatial pattern held by HCI'] = np.where(np.isin(pattern, held['hci_patterns']), 'yes', 'no')
    return table.sort_values('rank in exact state by |c|', kind='stable')


# ── the workbook ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────


def spreadsheet_column_name(index: int) -> str:
    """Spreadsheet letters of a 0-based column index: 0 'A', 25 'Z', 26 'AA'."""
    name = ''
    index += 1
    while index:
        index, rest = divmod(index - 1, 26)
        name = chr(65 + rest) + name
    return name


def spreadsheet_cell(reference: str, value: object, style: int) -> str:
    """XML of one cell: numbers stay numbers, None and nan are empty, the rest is text."""
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return ''
    if isinstance(value, (int, float, np.integer, np.floating)) and not isinstance(value, bool):
        return f'<c r="{reference}" s="{style}"><v>{float(value):.17g}</v></c>'
    return f'<c r="{reference}" s="{style}" t="inlineStr"><is><t xml:space="preserve">{escape(str(value))}</t></is></c>'


def write_xlsx(path: Path, sheets: dict[str, list[list]]) -> None:
    """Workbook with one sheet per entry (rows of cells; first row bold and frozen); the parts are written directly (no openpyxl)."""
    namespace = 'xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"'
    relations = 'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"'
    package = 'http://schemas.openxmlformats.org/package/2006/relationships'
    document = 'http://schemas.openxmlformats.org/officeDocument/2006/relationships'
    with zipfile.ZipFile(path, 'w', zipfile.ZIP_DEFLATED) as archive:
        overrides = ''.join(f'<Override PartName="/xl/worksheets/sheet{i}.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>'
                            for i in range(1, len(sheets) + 1))
        archive.writestr('[Content_Types].xml', '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                         '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
                         '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="xml" ContentType="application/xml"/>'
                         '<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>'
                         '<Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>'
                         f'{overrides}</Types>')
        archive.writestr('_rels/.rels', f'<?xml version="1.0" encoding="UTF-8" standalone="yes"?><Relationships xmlns="{package}">'
                         f'<Relationship Id="rId1" Type="{document}/officeDocument" Target="xl/workbook.xml"/></Relationships>')
        archive.writestr('xl/workbook.xml', f'<?xml version="1.0" encoding="UTF-8" standalone="yes"?><workbook {namespace} {relations}><sheets>'
                         + ''.join(f'<sheet name="{escape(name)}" sheetId="{i}" r:id="rId{i}"/>' for i, name in enumerate(sheets, 1)) + '</sheets></workbook>')
        archive.writestr('xl/_rels/workbook.xml.rels', f'<?xml version="1.0" encoding="UTF-8" standalone="yes"?><Relationships xmlns="{package}">'
                         + ''.join(f'<Relationship Id="rId{i}" Type="{document}/worksheet" Target="worksheets/sheet{i}.xml"/>' for i in range(1, len(sheets) + 1))
                         + f'<Relationship Id="rId{len(sheets) + 1}" Type="{document}/styles" Target="styles.xml"/></Relationships>')
        archive.writestr('xl/styles.xml', f'<?xml version="1.0" encoding="UTF-8" standalone="yes"?><styleSheet {namespace}>'
                         '<fonts count="2"><font><sz val="11"/><name val="Calibri"/></font><font><b/><sz val="11"/><name val="Calibri"/></font></fonts>'
                         '<fills count="2"><fill><patternFill patternType="none"/></fill><fill><patternFill patternType="gray125"/></fill></fills>'
                         '<borders count="1"><border><left/><right/><top/><bottom/><diagonal/></border></borders>'
                         '<cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs>'
                         '<cellXfs count="2"><xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/><xf numFmtId="0" fontId="1" fillId="0" borderId="0" xfId="0" applyFont="1"/></cellXfs>'
                         '<cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles></styleSheet>')
        for i, rows in enumerate(sheets.values(), 1):
            width = max((len(r) for r in rows), default=1)
            widths = [min(90, max(9, max((len(str(r[j])) for r in rows[:2000] if j < len(r) and r[j] is not None), default=0) + 2)) for j in range(width)]
            body = ''.join(f'<row r="{n}">' + ''.join(spreadsheet_cell(f'{spreadsheet_column_name(j)}{n}', v, int(n == 1)) for j, v in enumerate(r)) + '</row>' for n, r in enumerate(rows, 1))
            archive.writestr(f'xl/worksheets/sheet{i}.xml', f'<?xml version="1.0" encoding="UTF-8" standalone="yes"?><worksheet {namespace}>'
                             '<sheetViews><sheetView workbookViewId="0"><pane ySplit="1" topLeftCell="A2" activePane="bottomLeft" state="frozen"/></sheetView></sheetViews>'
                             '<cols>' + ''.join(f'<col min="{j + 1}" max="{j + 1}" width="{w}" customWidth="1"/>' for j, w in enumerate(widths)) + '</cols>'
                             f'<sheetData>{body}</sheetData></worksheet>')


def rows_of(frame: pd.DataFrame) -> list[list]:
    """Header row, then the frame's rows as lists (missing values as None)."""
    return [list(frame.columns)] + frame.astype(object).where(frame.notna(), None).values.tolist()


def workbook_case(system: System) -> str:
    """Name of the workbook's case: 'fe2s2', or 'n2_10o_<geometry>' for N2."""
    return system.name if system.name == 'fe2s2' else f'{system.name.split("_")[0]}_10o_{system.geometry}'


def consistent_workbook_sheets(system: System) -> dict[str, list[list]]:
    """The sheets of the system's workbook: README, summary, then one per consistent set."""
    agreement = replicate_agreement(system)
    exact, hci, runs, bags, per_replicate, consistent = (agreement[k] for k in ('exact', 'hci', 'runs', 'bags', 'per_replicate', 'consistent'))
    case, replicates, iron = workbook_case(system), runs.replicate.tolist(), iron_blocks(system) is not None
    counts = consistent_set_counts(system)
    make_up_table = consistent_set_make_up(system)
    header = list(counts.columns)
    header[-2] = f'in all {len(replicates)} replicates (the set\'s sheet)'
    summary = ([header] + counts.values.tolist() + [[]] + [['quantity'] + list(make_up_table.columns)]
               + [[index] + row for index, row in zip(make_up_table.index, make_up_table.astype(object).where(make_up_table.notna(), None).values.tolist())])
    borderline = {base: len(reduce(np.intersect1d, [g[base] for g in per_replicate])) - len(consistent[f'{base} useful']) - len(consistent[f'{base} useless'])
                  for base in ('common', 'SQuAD-only')}
    hci_label = f'HCI from the {hci["seed"].upper()} seed, eps {hci["eps"]:.3g} Ha: {len(hci["keys"]):,} determinants'
    readme = [[f'HCI and SQuAD determinant sets, {case}: the determinants every SQuAD replicate agrees on'],
              [f'FCIDUMP: {system.fcidump.relative_to(systems.REPO)}; exact energy {exact["energy"]:.10f} Ha (all 63,504 determinants, PyCI)'],
              [hci_label],
              [f'SQuAD: last-round bag before the final orbital rotation, {len(bags)} replicates (seeds {", ".join(str(s) for s in runs.seed)}), '
               f'{min(map(len, bags)):,} to {max(map(len, bags)):,} determinants'],
              [],
              ['Sets (one sheet each; a determinant is listed only when it is in the set for every SQuAD replicate):'],
              ['  common useful: in HCI and in every bag, and useful for every replicate ("important for both")'],
              ['  HCI-only: in HCI and in no replicate\'s bag'],
              ['  HCI-only useful / useless: HCI-only, split by useful with N = HCI\'s size'],
              ['  SQuAD-only: in every bag and not in HCI'],
              ['  SQuAD-only useful / useless: SQuAD-only, and useful (useless) for every replicate (N = that replicate\'s bag size)'],
              ['  common useless: in HCI and in every bag, and useless for every replicate (not in the five groups asked for; listed to complete the split)'],
              [f'  Left out because the useful verdict changes with the replicate\'s bag size: common {borderline["common"]}, SQuAD-only {borderline["SQuAD-only"]}'],
              ['Useful: among the N largest |c_i| of the exact ground state, N the size of the set that holds it (ties at the N-th |c| count as useful).'],
              [],
              ['Columns:'],
              ['  occupation 0-4 | 5-9: orbitals 0 to 9 left to right; 2 = pair, a = alpha only, b = beta only, 0 = empty. ' +
               ('Orbitals 0-4 are iron A 3d, 5-9 iron B 3d (CASSCF frame).' if iron else 'HF frame: orbitals 0-4 occupied in HF, 5-9 virtual.')],
              ['  alpha / beta string (PyCI bits): integer whose bit p is orbital p'],
              ['  open orbitals: the singly occupied orbitals, i.e. the UCSF sector'],
              ['  exact coefficient: signed, in PyCI\'s determinant phase convention (only |c| is convention-free); rank 1 = largest |c|'],
              [f'  exact |c| < {ZERO_COEFFICIENT:g} (summary): determinants the exact state leaves empty'],
              ['  ' + ('electrons moved between irons = |electrons on iron A - 5|; M_S of an iron = (alpha - beta electrons on it) / 2' if iron
                       else 'excitation rank from HF = electrons in orbitals 5-9')],
              ['  HCI-only sheets: how many SQuAD replicates hold the determinant\'s sector (open orbitals) and its spatial pattern (closed and open orbitals)'],
              ['  SQuAD-only sheets: whether HCI holds the sector and the spatial pattern ("yes" for the pattern: HCI\'s spin completion would add it)'],
              [],
              ['summary sheet: counts per replicate, in all replicates, in at least one; then the make-up of each set in all replicates beside the mean of the per-replicate sets'],
              ['  (the per-replicate means are the numbers of exclusive_determinants.useful_and_useless_by_replicate)'],
              ['Made by notebooks/but_why/exclusive_determinants.py']]
    sheets = {'README': readme, 'summary': summary}
    for name in CONSISTENT_SET_NAMES:
        sheets[name] = rows_of(consistent_determinant_table(system, name))
    return sheets


def write_consistent_determinant_workbooks(output_dir: Path = systems.CACHE / 'workbooks') -> list[Path]:
    """One workbook per system (N2 per geometry, [2Fe-2S]) in ``output_dir``: the determinants every SQuAD replicate agrees on, per set."""
    output_dir.mkdir(parents=True, exist_ok=True)
    paths = []
    for system in systems.SYSTEMS.values():
        paths.append(output_dir / f'hci_and_squad_determinants_{workbook_case(system)}.xlsx')
        write_xlsx(paths[-1], consistent_workbook_sheets(system))
    return paths


# ── figure ───────────────────────────────────────────────────────────────────────────────────────────────────────────────────────


def figure_exclusive_determinants_by_seniority(system_keys: Iterable[str] | None = None) -> Figure:
    """Seniority of the useful and useless determinants only HCI or only SQuAD holds (mean share over replicates), one panel per system."""
    from sqdlab import plots
    keys = list(systems.SYSTEMS) if system_keys is None else list(system_keys)
    columns = 2 if len(keys) > 1 else 1
    fig, axes = plots.grid((len(keys) + columns - 1) // columns, columns, panel=(5.0, 3.6))
    styles = {'HCI-only useful': (plots.style.CB_PURPLE, 1.0), 'HCI-only useless': (plots.style.CB_PURPLE, 0.4),
              'SQuAD-only useful': ('#1F51FF', 1.0), 'SQuAD-only useless': ('#1F51FF', 0.4)}
    for ax, key in zip(axes.ravel(), keys):
        system = systems.SYSTEMS[key]
        table = useful_and_useless_by_replicate(system).groupby('group').mean(numeric_only=True)
        levels = [s for s in range(0, 11, 2) if (table.reindex(list(styles))[f'seniority={s}'].fillna(0) > 0).any()]      # ten electrons: even seniority only
        width = 1.6 / len(styles)
        for offset, (group, (color, alpha)) in enumerate(styles.items()):
            ax.bar(np.array(levels) + (offset - 1.5) * width, [table.loc[group, f'seniority={s}'] for s in levels], width=width, color=color, alpha=alpha, label=group)
        ax.set_xticks(levels)
        ax.set_title(system.label)
        ax.set_xlabel('Seniority (singly occupied orbitals)')
        ax.set_ylabel('Share of the group\'s determinants')
    axes.ravel()[0].legend(loc='upper left', frameon=False, fontsize=plots.REFERENCE_SIZE)
    return fig
