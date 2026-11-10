"""notebooks/but_why_lib.py: the conventions of the sector, composition and preparation analyses.

Checked on hand fixtures and on H4 (36 determinants):
- full against thresholded weight, the oracles of nested domains and the mandatory variant;
- threshold equality, empty sets, duplicates, complex amplitudes, zero-support weight, normalization failures;
- nested-prefix searches (one determinant suffices, only the whole set, unattainable), against a direct scan and dense diagonalization;
- fixed-batch inclusion against Monte Carlo: already-collected determinants, repeated batches, n = 0, p = 0 and p = 1, spin completion;
- the removal penalty against direct trial energies and exact reduced-space solves.
On real runs (skipped without their data; nothing is computed or written): the run-to-sector mapping, the separation of direct draws,
completion additions and injected determinants, the uniform baseline against its fixed-batch expectation, and a missing preparation staying
missing.
"""
import dataclasses
import itertools
import json
import os
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import scipy.linalg

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'notebooks'))
import but_why_lib as lib
from sqdlab import subspace_states as kernel
from sqdlab.round_states import Reference

BENCH_H4 = ROOT / 'benchmark_parallelizations' / 'bench_h4.fcidump'
HAS_RUN_DATA = (ROOT / lib.SYSTEMS['N2 10o 1.50'][0]).exists() and (ROOT / 'experiments' / 'N2_sweep_end_to_end_2026-10-22').exists() and lib.OUT.exists()
real_data = pytest.mark.skipif(not HAS_RUN_DATA, reason='the 10o run data are not on disk')


# ---------------------------------------------------------------- coverage
# 8 determinants in 3 disjoint sectors. Sector 5 and sector 9 hold below-cutoff weight that thresholding would hide.
COEFFICIENTS = np.sqrt(np.array([.40, .20, .05, .15, .10, .05, .03, .02]))
LABELS = np.array([5, 5, 5, 9, 9, 9, 12, 12])
SECTOR_WEIGHT = np.bincount(LABELS, weights=COEFFICIENTS ** 2)


def test_full_and_thresholded_weight_differ_by_the_below_cutoff_weight():
    weights = COEFFICIENTS ** 2
    epsilon = np.sqrt(.12)      # above: .40, .20, .15
    admitted = np.flatnonzero(np.isin(LABELS, [5, 9]))
    above = np.abs(COEFFICIENTS[admitted]) > epsilon
    full, thresholded = weights[admitted].sum(), weights[admitted][above].sum()
    assert full == pytest.approx(.95)
    assert thresholded == pytest.approx(.75)
    assert 1 - thresholded == pytest.approx((1 - full) + weights[admitted][~above].sum())
    # the state on A closest to FCI: its infidelity reaches the full-weight bound, well below the thresholded quantity
    state = COEFFICIENTS[admitted] / np.linalg.norm(COEFFICIENTS[admitted])
    infidelity = 1 - lib.fidelity_with_reference(admitted, state, COEFFICIENTS)
    assert infidelity == pytest.approx(1 - full)
    assert infidelity < 1 - thresholded
    # confined to the above-cutoff part of A, the thresholded quantity is the bound again
    confined = admitted[above]
    state = COEFFICIENTS[confined] / np.linalg.norm(COEFFICIENTS[confined])
    assert 1 - lib.fidelity_with_reference(confined, state, COEFFICIENTS) == pytest.approx(1 - thresholded)


def test_oracle_domains_and_mandatory_sectors():
    every = np.array([5, 9, 12])
    assert lib.oracle_weight(SECTOR_WEIGHT, 1, every) == pytest.approx(.65)
    assert lib.oracle_weight(SECTOR_WEIGHT, 2, every) == pytest.approx(.95)
    assert lib.oracle_weight(SECTOR_WEIGHT, 1, np.array([9, 12])) == pytest.approx(.30)     # a restricted domain lowers the oracle
    assert lib.oracle_weight(SECTOR_WEIGHT, 2, every, mandatory=[12]) == pytest.approx(.70)     # the seed counts in k and displaces sector 9
    assert np.isnan(lib.oracle_weight(SECTOR_WEIGHT, 4, every))         # no such selection, not zero
    assert np.isnan(lib.oracle_weight(SECTOR_WEIGHT, 1, every, mandatory=[5, 9]))
    with pytest.raises(ValueError):
        lib.oracle_weight(SECTOR_WEIGHT, 2, np.array([5, 9]), mandatory=[12])


def test_composition_threshold_equality_counts_below_and_undefined_ratios_are_nan():
    coefficients = np.array([.6, -.6, .3, .3, 0.0])
    row = lib.composition(coefficients, np.array([0, 1, 2, 3, 4]), .3)
    assert (row['above_cutoff'], row['below_cutoff']) == (2, 3)     # |c| == epsilon is below
    assert row['below_per_above'] == pytest.approx(1.5)
    assert row['below_cutoff_numerically_zero'] == 1
    assert row['weight_above_cutoff'] == pytest.approx(.72)
    assert row['weight_below_cutoff'] == pytest.approx(.18)
    nothing_above = lib.composition(coefficients, np.array([2, 4]), .3)
    assert nothing_above['above_cutoff'] == 0 and np.isnan(nothing_above['below_per_above'])
    assert nothing_above['important_fraction'] == 0
    empty = lib.composition(coefficients, np.array([], dtype=np.int64), .3)
    assert empty['below_cutoff'] == 0 and np.isnan(empty['important_fraction']) and np.isnan(empty['below_per_above'])
    assert np.isnan(lib.composition(coefficients, np.array([0]), .9)['important_recall'])       # nothing above anywhere


def test_coverage_benchmark_is_the_exact_descending_prefix():
    cumulative = np.cumsum([.5, .3, .2])
    assert [lib.smallest_set_for_weight(cumulative, w) for w in (.5, .50001, .8, .81, 1.0)] == [1, 2, 2, 3, 3]
    assert np.isnan(lib.smallest_set_for_weight(cumulative, 0.0))


# ---------------------------------------------------------------- validation of states
def test_addresses_and_state_validation():
    assert lib.validated_addresses(np.array([3, 1]), 4).tolist() == [3, 1]
    assert len(lib.validated_addresses(np.array([], dtype=np.int64), 4)) == 0
    for bad in (np.array([1, 1]), np.array([4]), np.array([-1]), np.array([1.0])):
        with pytest.raises(ValueError):
            lib.validated_addresses(bad, 4)
    for bad in (np.array([]), np.array([0.0, 0.0]), np.array([np.nan, 1.0]), np.array([1.0, 1.0])):
        with pytest.raises(ValueError):
            lib.normalized_coefficients(bad)
    with pytest.raises(ValueError):     # no silent normalization of a probability vector far from 1
        lib.state_probabilities(np.array([1.0, 1e-3]))


def test_complex_amplitudes_in_probabilities_and_overlaps():
    amplitudes = np.array([1j, 1.0]) / np.sqrt(2)
    assert lib.state_probabilities(amplitudes) == pytest.approx([.5, .5])
    reference = np.array([1.0, 1j, 0.0]) / np.sqrt(2)
    assert lib.fidelity_with_reference(np.array([0, 1]), amplitudes, reference) == pytest.approx(0.0)      # <ref|state> = (1j + (-1j)) / 2
    assert lib.fidelity_with_reference(np.array([1, 0]), amplitudes, reference) == pytest.approx(1.0)      # dropping the phase would give the same 1


# ---------------------------------------------------------------- nested prefixes
@pytest.mark.parametrize('size, first_true', [(1, 1), (2, 1), (2, 2), (7, 1), (7, 7), (64, 33), (65, 64)])
def test_shortest_prefix_against_a_direct_scan(size, first_true):
    calls = []

    def meets(n):
        calls.append(n)
        return n >= first_true
    assert lib.shortest_prefix_meeting(size, meets) == min(n for n in range(1, size + 1) if n >= first_true)
    assert all(1 <= n <= size for n in calls)


def test_shortest_prefix_without_an_answer():
    assert lib.shortest_prefix_meeting(0, lambda n: True) is None
    assert lib.shortest_prefix_meeting(9, lambda n: False) is None


@pytest.fixture(scope='module')
def h4_system():
    """An H4 System (4 orbitals, (2, 2), 36 determinants) with its dense H and FCI vector, no study or runs."""
    if not BENCH_H4.exists():
        pytest.skip('H4 benchmark FCIDUMP not present')
    hamiltonian = kernel.FullSpaceHamiltonian.from_fcidump(BENCH_H4, (2, 2))
    dense = np.column_stack([hamiltonian.apply(unit) for unit in np.eye(hamiltonian.size)]) + hamiltonian.ecore * np.eye(hamiltonian.size)
    energies, vectors = np.linalg.eigh(dense)
    system = lib.System('H4', None, 'h4', None)
    system.__dict__.update(fcidump=str(BENCH_H4), fci=Reference(float(energies[0]), 'test', vectors[:, 0], hamiltonian))
    return system, dense


@pytest.fixture
def scratch_cache(tmp_path, monkeypatch):
    monkeypatch.setattr(lib, 'OUT', tmp_path)


def dense_energy(dense, addresses):
    return float(np.linalg.eigvalsh(dense[np.ix_(addresses, addresses)])[0])


def test_subspace_energy_small_sets_duplicates_and_empty(h4_system, scratch_cache):
    system, dense = h4_system
    order = lib.largest_first(system)
    assert np.isnan(lib.subspace_energy(system, np.array([], dtype=np.int64)))
    assert lib.subspace_energy(system, order[:1]) == pytest.approx(dense[order[0], order[0]])
    for n in (2, 3, 5, 36):
        assert lib.subspace_energy(system, order[:n]) == pytest.approx(dense_energy(dense, order[:n]), abs=1e-8)
    twice = np.concatenate([order[:3], order[:3]])
    assert lib.subspace_energy(system, twice) == lib.subspace_energy(system, order[:3])
    assert lib.subspace_energy(system, np.concatenate([order[:1], order[:1]])) == pytest.approx(dense[order[0], order[0]])      # two addresses, one SD


def test_fewest_sds_against_a_direct_scan(h4_system, scratch_cache):
    system, dense = h4_system
    order = lib.largest_first(system)
    errors = np.array([dense_energy(dense, order[:n]) - system.fci.energy for n in range(1, 37)])
    for target in (errors[0] + 1e-3, errors[3] + 1e-6, errors[10] + 1e-6, 1e-7):
        expected = int(np.argmax(errors < target)) + 1
        n, error, smallest = lib.fewest_sds_for_error(system, target)
        assert n == expected
        assert error == pytest.approx(errors[expected - 1], abs=1e-8)
        assert smallest == pytest.approx(abs(system.fci_coefficients[order[expected - 1]]))
    assert lib.fewest_sds_for_error(system, errors[0] + 1e-3)[0] == 1       # the bug: this used to return 2


def test_fewest_sds_edge_targets(h4_system, scratch_cache):
    system, dense = h4_system
    order = lib.largest_first(system)
    with pytest.raises(ValueError, match='no candidate'):
        lib.fewest_sds_for_error(system, 1.0, np.array([], dtype=np.int64))
    one = order[:1]
    assert lib.fewest_sds_for_error(system, 10.0, one)[0] == 1
    with pytest.raises(ValueError, match='do not reach'):
        lib.fewest_sds_for_error(system, 1e-6, order[:4])       # unattainable from these
    assert lib.fewest_sds_for_error(system, 1e-7)[0] > 1
    # a target exactly at the energy of a set: strict excludes it, non-strict accepts it
    exact = lib.subspace_energy(system, order[:1]) - system.fci.energy
    assert lib.fewest_sds_for_error(system, exact, strict=False)[0] == 1
    assert lib.fewest_sds_for_error(system, exact, strict=True)[0] > 1


def test_hci_grid_bracket_reports_the_gap_and_a_grid_that_never_meets():
    import pandas as pd
    grid = pd.DataFrame(dict(dim=[100, 200, 900], error=[3.0, 2.0, 1.0]))
    assert lib.hci_grid_bracket(grid, grid.error < 1.5) == dict(hci_dim=900.0, hci_dim_below_missing=200.0, hci_grid_gap=4.5)
    never = lib.hci_grid_bracket(grid, grid.error < .5)
    assert np.isnan(never['hci_dim']) and never['hci_dim_below_missing'] == 900
    first = lib.hci_grid_bracket(grid, grid.error < 9)
    assert first['hci_dim'] == 100 and np.isnan(first['hci_grid_gap'])


# ---------------------------------------------------------------- fixed batches against Monte Carlo
def simulate(batches, size, trials, rng, configurations=None):
    """The fraction of ``trials`` in which each determinant is collected, by actual multinomial draws."""
    found = np.zeros(size)
    for _ in range(trials):
        hit = np.zeros(size, dtype=bool)
        for addresses, probabilities, shots in batches:
            if shots:
                counts = rng.multinomial(shots, probabilities)
                hit[addresses[counts > 0]] = True
        if configurations is not None:
            hit = np.isin(configurations, configurations[hit])
        found += hit
    return found / trials


def test_inclusion_formula_edge_cases():
    addresses = np.arange(4)
    probabilities = np.array([0.0, 1.0, .25, .75])
    assert lib.expected_recovery(np.full(4, .5), [(addresses, probabilities, 0)], [.1])[0]['expected_new_weight'] == 0     # n = 0 draws nothing
    row = lib.expected_recovery(np.full(4, .5), [(addresses, probabilities, 2)], [.1])[0]
    # p = 0 is never drawn, p = 1 always; (1 - (.75)^2) + (1 - (.25)^2) = .4375 + .9375
    assert row['expected_new_above_cutoff'] == pytest.approx(0 + 1 + .4375 + .9375)
    assert row['expected_new_weight'] == pytest.approx(.25 * (1 + .4375 + .9375))
    assert row['expected_new_below_cutoff'] == 0


def test_expected_recovery_matches_monte_carlo_with_collected_and_repeated_batches():
    rng = np.random.default_rng(1)
    coefficients = np.sqrt(np.array([.5, .2, .15, .1, .05]))
    # the same fixed batch twice, and a second preparation sharing determinant 2: 1 - prod_b (1 - p_b,d)^n_b
    first, second = (np.array([0, 1, 2]), np.array([.7, .2, .1]), 3), (np.array([2, 3, 4]), np.array([.2, .3, .5]), 2)
    batches = [first, first, second]
    collected = np.array([0])
    exact = lib.expected_recovery(coefficients, batches, [.3], collected)[0]
    inclusion = simulate(batches, 5, 40000, rng)
    weights = coefficients ** 2
    assert exact['expected_new_weight'] == pytest.approx(np.sum(weights[1:] * inclusion[1:]), abs=4e-3)
    above = np.abs(coefficients) > .3
    above[0] = False        # already collected: not new
    assert exact['expected_new_above_cutoff'] == pytest.approx(inclusion[above].sum(), abs=1e-2)
    assert exact['expected_new_below_cutoff'] == pytest.approx(inclusion[~(np.abs(coefficients) > .3)].sum(), abs=1e-2)
    by_hand = 1 - (1 - .1) ** (3 + 3) * (1 - .2) ** 2
    assert kernel.inclusion_probabilities(batches, 5)[2] == pytest.approx(by_hand)
    assert inclusion[2] == pytest.approx(by_hand, abs=1e-2)


def test_expected_recovery_with_spin_completion_matches_monte_carlo():
    rng = np.random.default_rng(2)
    coefficients = np.sqrt(np.array([.4, .3, .2, .1]))
    configurations = np.array([0, 0, 1, 1])     # 0 and 1 enter together, 2 and 3 enter together
    batches = [(np.arange(4), np.array([.1, 0.0, .05, 0.0]) / .15, 2)]
    row = lib.expected_recovery(coefficients, batches, [.5], None, configurations)[0]
    inclusion = simulate(batches, 4, 40000, rng, configurations)
    assert row['expected_new_weight'] == pytest.approx(np.sum(coefficients ** 2 * inclusion), abs=4e-3)
    assert row['expected_new_above_cutoff'] + row['expected_new_below_cutoff'] == pytest.approx(inclusion.sum(), abs=1e-2)
    assert inclusion[1] == pytest.approx(inclusion[0])      # p = 0 itself, brought by its configuration
    assert row['expected_new_weight_sd'] > 0


def test_recovery_sd_bounds_the_simulated_spread():
    rng = np.random.default_rng(3)
    coefficients = np.sqrt(np.array([.4, .3, .2, .1]))
    # independent batches: exact
    batches = [(np.array([0, 1]), np.array([.9, .1]), 3), (np.array([2, 3]), np.array([.8, .2]), 2)]
    row = lib.expected_recovery(coefficients, batches, [.1])[0]
    samples = []
    for _ in range(20000):
        total = 0.0
        for addresses, probabilities, shots in batches:
            total += np.sum((coefficients ** 2)[addresses[rng.multinomial(shots, probabilities) > 0]])
        samples.append(total)
    assert np.mean(samples) == pytest.approx(row['expected_new_weight'], abs=2e-3)
    # bounds on both sides: "slightly too large" within a state, and the z scores of the reports divide by it
    assert 0.95 * np.std(samples) <= row['expected_new_weight_sd'] <= 1.25 * np.std(samples)


def test_uniform_allocation_conserves_shots():
    assert lib.uniform_allocation(10, 3).tolist() == [4, 3, 3]
    assert lib.uniform_allocation(2, 3).tolist() == [1, 1, 0]


# ---------------------------------------------------------------- preparations
def test_preparation_checks_controls_and_zero_support(h4_system):
    system, _ = h4_system
    # sector with open shells in orbitals 0 and 1 of H4 (2, 2): the determinants of pattern 0b0011
    label = 0b0011
    sector = system.sector_addresses[label]
    norb, nelec = system.fci.hamiltonian.norb, system.fci.hamiltonian.nelec
    from pyscf.fci import cistring
    n_beta = cistring.num_strings(norb, nelec[1])
    alpha, beta = cistring.addrs2str(norb, nelec[0], sector // n_beta), cistring.addrs2str(norb, nelec[1], sector % n_beta)
    occupations = np.zeros((len(sector), 2 * norb), dtype=np.int8)
    for p in range(norb):
        occupations[:, 2 * p], occupations[:, 2 * p + 1] = (alpha >> p) & 1, (beta >> p) & 1
    amplitudes = np.array([0.0, 1e-16, *np.full(len(sector) - 2, 1.0)])
    amplitudes = amplitudes / np.linalg.norm(amplitudes)
    preparation = lib.preparation_from_state(system, occupations, amplitudes, 'test')
    assert preparation.label == label
    assert preparation.probabilities.sum() == pytest.approx(1)
    assert np.array_equal(np.sort(preparation.addresses), sector)
    full, _, n = lib.controlled_batch(system, preparation, 7, 'uniform over full sector')
    assert len(full) == len(sector) and n == 7
    assert len(lib.controlled_batch(system, preparation, 7, 'uniform over nonzero support')[0]) == len(sector) - 1      # p = 0 goes
    assert len(lib.controlled_batch(system, preparation, 7, 'uniform over non-tiny support')[0]) == len(sector) - 2     # roundoff p goes too
    with pytest.raises(ValueError):
        lib.controlled_batch(system, preparation, 7, 'something else')
    row = lib.preparation_sector_rows(system, {label: preparation}, [0.0])[0]
    weights = system.fci_weights[preparation.addresses]
    assert (row['listed'], row['nonzero_support'], row['tiny_probability']) == (len(sector), len(sector) - 1, 1)
    assert row['weight_on_zero_probability'] == pytest.approx(weights[0])
    assert row['weight_on_tiny_probability'] == pytest.approx(weights[1])
    assert row['sector_weight'] == pytest.approx(system.sector_weights[label])
    with pytest.raises(ValueError):     # the state is not normalized
        lib.preparation_from_state(system, occupations, 2 * amplitudes, 'test')
    with pytest.raises(ValueError):     # one determinant twice
        lib.preparation_from_state(system, occupations[[0, 0] + list(range(2, len(sector)))], amplitudes, 'test')
    mixed = occupations.copy()
    mixed[0] = 0
    mixed[0, [0, 1, 2, 3]] = 1          # doubly occupied 0 and 1: another open-shell pattern
    with pytest.raises(ValueError, match='more than one open-shell pattern'):
        lib.preparation_from_state(system, mixed, amplitudes, 'test')


def test_out_of_reach_needs_a_whole_configuration_without_a_drawable_member(h4_system):
    system, _ = h4_system
    label = 0b0011
    sector = system.sector_addresses[label]
    configurations = system.fci.configurations
    first, *others = np.unique(configurations[sector])
    assert others, 'the fixture sector needs more than one spatial configuration'
    probabilities = np.full(len(sector), 1.0)
    in_first = configurations[sector] == first
    probabilities[in_first] = 0.0                                   # the whole first configuration is out of reach
    in_second = np.flatnonzero(configurations[sector] == others[0])
    if len(in_second) > 1:
        probabilities[in_second[0]] = 1e-30                         # one member of the second is tiny, its partner brings it by spin completion
    probabilities /= probabilities.sum()
    preparation = lib.Preparation(label, sector, probabilities, np.sqrt(probabilities), 'test')
    assert np.array_equal(np.sort(lib.out_of_reach_determinants(system, [preparation])), np.sort(sector[in_first]))
    # a second preparation of the sector reaching it takes it out
    probabilities = np.zeros(len(sector))
    probabilities[in_first] = 1 / in_first.sum()
    other = lib.Preparation(label, sector, probabilities, np.sqrt(probabilities), 'test')
    assert len(lib.out_of_reach_determinants(system, [preparation, other])) == 0


PAIR_BASIS = list(itertools.combinations([4, 6, 7, 9], 2))     # pairs on two of two donors and two acceptors, the block of Fe2S2's ucsf_263


def pair_rotations(rotations, phi):
    """Independent of the module: a sequence of exp(sign phi (P_ia - P_ai)) on the pair basis, from pairs on 4 and 6."""
    position = {c: k for k, c in enumerate(PAIR_BASIS)}
    vector = np.zeros(6)
    vector[position[(4, 6)]] = 1
    for i, a, sign in rotations:
        generator = np.zeros((6, 6))
        for c in PAIR_BASIS:
            if i in c and a not in c:
                other = tuple(sorted(set(c) - {i} | {a}))
                generator[position[other], position[c]] += 1
                generator[position[c], position[other]] -= 1
        vector = scipy.linalg.expm(sign * phi * generator) @ vector
    return dict(zip(PAIR_BASIS, vector))


def test_routes_through_several_rotations_cancel_in_amplitude_at_pi_over_4():
    rotations = [(6, 9, 1), (6, 7, -1), (4, 7, 1), (4, 9, -1)]      # ucsf_263's own order and signs
    amplitudes = pair_rotations(rotations, np.pi / 4)
    expected = {(4, 6): .25, (4, 7): 0, (4, 9): .5, (6, 9): -.25, (6, 7): 1 / np.sqrt(8), (7, 9): 1 / np.sqrt(2)}
    assert amplitudes == pytest.approx(expected, abs=1e-12)
    for phi in (.99 * np.pi / 4, .3, .6):
        assert pair_rotations(rotations, phi)[(4, 7)] == pytest.approx(-np.sin(phi) * np.cos(2 * phi), abs=1e-12)     # zero at exactly pi/4 only


def test_one_rotation_never_cancels_and_some_sign_patterns_cancel_at_any_common_angle():
    amplitudes = pair_rotations([(6, 9, 1)], np.pi / 4)
    assert abs(amplitudes[(4, 6)]) == pytest.approx(1 / np.sqrt(2)) and abs(amplitudes[(4, 9)]) == pytest.approx(1 / np.sqrt(2))
    # order and signs of ucsf_429, with its orbitals relabelled onto this block: pairs on both acceptors are lost at every common magnitude, so no fixed cap removes this class
    any_angle = [(6, 7, 1), (4, 7, -1), (4, 9, 1), (6, 9, 1)]
    for phi in (.2, .5, .7, np.pi / 4, 1.1):
        assert abs(pair_rotations(any_angle, phi)[(7, 9)]) < 1e-12
    # different magnitudes on the same rotations: the two routes no longer cancel
    position = pair_rotations([(6, 7, .5), (4, 7, -.6), (4, 9, .7), (6, 9, .8)], 1.0)
    assert abs(position[(7, 9)]) > 1e-3


def test_saved_table_reads_back_only_for_the_same_code_and_inputs(tmp_path, monkeypatch):
    monkeypatch.setattr(lib, 'TABLES', tmp_path)
    calls = []

    def compute():
        calls.append(1)
        return pd.DataFrame(dict(x=[len(calls)]))
    assert lib.saved_table('t', dict(a=1), compute).x.tolist() == [1]
    assert lib.saved_table('t', dict(a=1), compute).x.tolist() == [1] and len(calls) == 1
    assert lib.saved_table('t', dict(a=2), compute).x.tolist() == [2]      # other inputs
    monkeypatch.setattr(lib, 'LIBRARY_SHA', 'another')
    assert lib.saved_table('t', dict(a=2), compute).x.tolist() == [3]      # other code
    assert (tmp_path / 't.json').exists()


def test_saved_table_code_hash_covers_the_kernels_and_the_builders_live_in_the_module():
    assert {path.name for path in lib.TABLE_CODE_FILES} == {'but_why_lib.py', 'subspace_states.py', 'ucsf_states.py', 'round_states.py', 'psi0_referenced_angles.py', 'utilcsf.py'}
    notebooks = [json.loads((ROOT / 'notebooks' / name).read_text()) for name in ('but_why.ipynb', 'but_why_appendix.ipynb')]
    code = '\n'.join(''.join(cell['source']) for notebook in notebooks for cell in notebook['cells'] if cell['cell_type'] == 'code')
    assert 'saved_table' not in code       # a builder in a notebook cell is outside the hash, and its table goes stale silently
    assert 'saved_table' not in (ROOT / 'notebooks' / 'but_why_views.py').read_text()     # nor in the display code, for the same reason


def test_saved_table_gives_the_same_types_and_exact_floats_on_a_first_run_and_a_rerun(tmp_path, monkeypatch):
    monkeypatch.setattr(lib, 'TABLES', tmp_path)
    frame = pd.DataFrame(dict(reason=['', ''], round=[1, 'total'], x=[0.1 + 0.2, 1 / 3]))
    first, again = lib.saved_table('t', {}, lambda: frame), lib.saved_table('t', {}, lambda: pytest.fail('recomputed'))
    pd.testing.assert_frame_equal(first, again)
    assert first.x.tolist() == frame.x.tolist()     # to the last bit: tables are built from each other's values
    with pytest.raises(ValueError, match='no rows'):
        lib.saved_table('empty', {}, pd.DataFrame)


def test_cached_leaves_no_entry_when_compute_fails_or_is_interrupted(tmp_path, monkeypatch):
    monkeypatch.setattr(lib, 'OUT', tmp_path)

    def fails():
        raise RuntimeError('interrupted')
    with pytest.raises(RuntimeError):
        lib.cached('entry', fails)
    assert not list((tmp_path / 'cache').glob('*.npz'))

    def dies_mid_write(path, **arrays):
        Path(path).write_bytes(b'PK half a file')
        raise KeyboardInterrupt
    with monkeypatch.context() as patch:
        patch.setattr(lib.np, 'savez_compressed', dies_mid_write)
        with pytest.raises(KeyboardInterrupt):
            lib.cached('entry', lambda: dict(x=np.arange(3)))
    assert not (tmp_path / 'cache' / 'entry.npz').exists()     # a later run recomputes instead of failing on a corrupt file
    assert lib.cached('entry', lambda: dict(x=np.arange(3)))['x'].tolist() == [0, 1, 2]


def test_hci_match_takes_the_smallest_state_at_least_as_low_and_names_the_next_one_down():
    grid = pd.DataFrame(dict(dim=[100, 200, 400], energy_error=[3e-3, 2e-3, 1e-3], spin_square=[1.5, .5, 0.], fidelity=[.4, .9, .99]))
    row = lib.hci_match(grid, 800., 2e-3)
    assert (row['hci_dim_at_energy'], row['hci_dim_below_missing_energy']) == (200, 100)
    assert row['dim_over_hci_at_energy'] == pytest.approx(4) and row['hci_grid_gap_at_energy'] == pytest.approx(2)
    assert row['hci_spin_square_at_energy'] == .5 and row['hci_fidelity_at_energy'] == .9
    missed = lib.hci_match(grid, 800., 1e-4)      # lower than any grid state
    assert np.isnan(missed['dim_over_hci_at_energy']) and missed['hci_dim_below_missing_energy'] == 400


def test_an_unknown_sector_ranking_is_refused_not_read_as_weight(h4_system):
    system, _ = h4_system
    with pytest.raises(ValueError, match='unknown ranking'):
        lib.optimal_sector_order(system, np.arange(4), by='cuont')


# ---------------------------------------------------------------- removal
def test_removal_penalty_against_trial_energies_and_reduced_solves(h4_system):
    system, dense = h4_system
    energies, vectors = np.linalg.eigh(dense)
    energy, vector = energies[0], vectors[:, 0]
    order = np.argsort(np.abs(vector))
    for removed in (order[-1:], order[:1], order[:3], order[10:20], order[:30]):
        q = np.zeros_like(vector)
        q[removed] = vector[removed]
        result = lib.removal_penalty((dense @ q)[removed], vector[removed], energy)
        retained = np.setdiff1d(np.arange(len(vector)), removed)
        trial = vector[retained] / np.linalg.norm(vector[retained])
        direct = float(trial @ dense[np.ix_(retained, retained)] @ trial) - energy
        assert result['trial_penalty'] == pytest.approx(direct, abs=1e-9)
        reoptimized = float(np.linalg.eigvalsh(dense[np.ix_(retained, retained)])[0]) - energy
        assert -1e-10 <= reoptimized <= result['trial_penalty'] + 1e-10
    d = order[-2]
    single = lib.removal_penalty(np.array([dense[d, d] * vector[d]]), vector[[d]], energy)['trial_penalty']
    assert single == pytest.approx(vector[d] ** 2 * (dense[d, d] - energy) / (1 - vector[d] ** 2))
    pair = order[-2:]
    q = np.zeros_like(vector)
    q[pair] = vector[pair]
    together = lib.removal_penalty((dense @ q)[pair], vector[pair], energy)['trial_penalty']
    apart = sum(lib.removal_penalty(np.array([dense[x, x] * vector[x]]), vector[[x]], energy)['trial_penalty'] for x in pair)
    assert together != pytest.approx(apart, abs=1e-6)      # a group's penalty is not the sum of its members'
    assert np.isnan(lib.removal_penalty(dense @ vector, vector, energy)['trial_penalty'])      # nothing retained


# ---------------------------------------------------------------- real runs (read only)
@pytest.fixture(scope='module')
def n2():
    return lib.load_system('N2 10o 1.50')


@real_data
def test_run_mapping_uses_the_runs_own_states(n2, monkeypatch):
    family = lib.run_family(n2, 'fully adaptive', 3, replicate=2)
    history = lib.run_history(n2, 'fully adaptive', 3, replicate=2)
    assert len(family) == 466 and (family.label.map(lambda x: bin(x).count('1')) == family.seniority).all()
    assert history.label[history.uid == 'ucsf_0|ndets=252|lead_sen=0'].unique().tolist() == [0]
    first = history[history['round'] == 1]
    assert first.label[first.admitted].tolist() == [0]      # the closed-shell seed
    assert (history.funded <= history.admitted).all()       # funded implies admitted, not the other way
    # a family with another determinant count for one uid is refused: equal indices do not make equal states
    broken = family.copy()
    broken.loc[0, 'uid'] = 'ucsf_0|ndets=999|lead_sen=0'
    monkeypatch.setattr(lib, 'run_family', lambda *a, **k: broken)
    with pytest.raises(ValueError, match='outside its own family'):
        lib.run_history(n2, 'fully adaptive', 3, replicate=2)


@real_data
def test_admitted_differs_from_funded_on_a_real_run():
    fe2s2 = lib.load_system('Fe2S2 10o')
    admitted = lib.active_sectors_by_round(fe2s2, 'fully adaptive', 3)
    history = lib.run_history(fe2s2, 'fully adaptive', 3)
    funded = history.label[(history['round'] == 3) & history.funded]
    assert len(funded) < len(admitted[3])
    assert set(funded) <= set(admitted[3])


@real_data
def test_direct_draws_initial_determinants_and_completion_are_separated(n2):
    spaces = lib.run_spaces(n2, 'fully adaptive', 3, replicate=2)
    assert spaces.direct_draws is not None and len(spaces.direct_draws) == spaces.unique_direct_draws
    assert set(spaces.direct_draws.tolist()) <= set(spaces.solve.tolist())
    configurations = n2.fci.configurations
    completion_added = np.setdiff1d(spaces.solve, spaces.direct_draws)
    assert len(completion_added) > 0
    assert np.isin(configurations[completion_added], configurations[spaces.direct_draws]).all()     # nothing injected: no B, no initial pool
    assert (spaces.first_drawn_round[np.isin(spaces.bag, completion_added)] == 0).all()
    # without the export the set is unavailable, not guessed from the solve space, though its size is known
    missing = lib.run_spaces(n2, 'fully adaptive', 3, replicate=1)
    assert missing.direct_draws is None and missing.unique_direct_draws > 0 and len(missing.solve) > missing.unique_direct_draws
    # the uniform baseline's sample file holds draws alone
    uniform = lib.run_spaces(n2, 'uniform', None)
    assert len(uniform.direct_draws) == uniform.unique_direct_draws < len(uniform.solve)


@real_data
def test_uniform_baseline_matches_its_fixed_batch_expectation(n2):
    """A legitimately fixed schedule: the model must reproduce the realized sets, which also validates the state table and the address map."""
    preparations = lib.fixed_reference_preparations(n2)
    history = lib.run_history(n2, 'uniform', None)
    rows = lib.fixed_batch_rows(n2, preparations, dict(zip(history.label, history.shots_round_total)), [1e-3])
    actual = {row['level']: row for row in rows if row['control'] == 'actual'}
    weights = n2.fci_weights
    for replicate in (1, 2, 3):
        spaces = lib.run_spaces(n2, 'uniform', None, replicate=replicate)
        direct, completed = actual['direct draws'], actual['spin completed']
        assert abs(len(spaces.direct_draws) - direct['expected_new_above_cutoff'] - direct['expected_new_below_cutoff']) <= 5 * direct['expected_new_determinants_sd']
        assert abs(len(spaces.solve) - completed['expected_new_above_cutoff'] - completed['expected_new_below_cutoff']) <= 5 * completed['expected_new_determinants_sd']
        assert abs(weights[spaces.direct_draws].sum() - direct['expected_new_weight']) <= 5 * direct['expected_new_weight_sd']
        assert abs(weights[spaces.solve].sum() - completed['expected_new_weight']) <= 5 * completed['expected_new_weight_sd']


@real_data
def test_a_missing_adapted_preparation_stays_missing(n2):
    rows = lib.conditional_next_batch_rows(n2, 'fully adaptive', 3, [1e-3], replicate=1)
    by_round = {row['round']: row for row in rows}
    assert by_round[1]['status'] == 'ok'
    assert by_round[2]['status'] == by_round[3]['status'] == 'preparation unavailable'
    exported = lib.conditional_next_batch_rows(n2, 'fully adaptive', 3, [1e-3], replicate=2)
    actual = [r for r in exported if r['preparation'] == 'actual' and r['allocation'] == 'realized allocation' and r['level'] == 'direct draws' and r['round'] > 1]
    assert len(actual) == 2
    for row in actual:      # the conditional expectation is exact given the history: the realized draws lie within its spread
        assert abs(row['realized_new_weight'] - row['expected_new_weight']) <= 5 * row['expected_new_weight_sd']


@real_data
def test_coverage_rows_shortfalls_are_not_negative_and_the_domains_nest(n2):
    for arm, rounds in (('fully adaptive', 3), ('adaptive sampling only', 3), ('uniform', None)):
        rows = lib.coverage_rows(n2, arm, rounds)
        for row in rows:
            assert row['selection_shortfall'] >= -1e-12
    final = [r for r in lib.coverage_rows(n2, 'fully adaptive', 3) if r['round'] == 3]
    assert {r['oracle_domain'] for r in final} == {'all physical sectors', 'built family', 'built family with seed sectors', "this decision's candidates"}
    assert all(r['k_includes_seed_sectors'] for r in final)
    # seniority 8 and 10 cannot be admitted: the all-sector oracle lies above the built family's
    by_domain = {r['oracle_domain']: r['oracle_weight'] for r in final}
    assert by_domain['all physical sectors'] > by_domain['built family']


@real_data
def test_capped_angles_control_on_real_rebuilt_states():
    fe2s2 = lib.load_system('Fe2S2 10o')
    rows = lib.capped_angle_rows(fe2s2, 'fully adaptive', 3, replicate=2)
    assert len(rows) > 0
    with_unreachable = [r for r in rows if r['unreachable_configurations'] > 0]
    assert with_unreachable and all(r['capped_angles'] >= 2 and r['zero_angles'] == 0 for r in with_unreachable)
    assert sum(r['unreachable_with_capped_scaled'] for r in rows) < 0.2 * sum(r['unreachable_configurations'] for r in rows)
    assert sum(r['unreachable_with_others_scaled'] for r in rows) == sum(r['unreachable_configurations'] for r in rows)
    assert lib.capped_angle_rows(lib.load_system('N2 10o 1.50'), 'fully adaptive', 3, replicate=1) == []      # no export: nothing to read


@real_data
def test_the_worked_example_is_the_runs_own_state():
    fe2s2 = lib.load_system('Fe2S2 10o')
    rows = [r for r in lib.capped_angle_rows(fe2s2, 'fully adaptive', 3, replicate=2) if r['uid'].startswith('ucsf_263|') and r['round'] == 2]
    assert len(rows) == 1 and rows[0]['pairs'] == 4 and rows[0]['seniority'] == 6
    assert rows[0]['unreachable_configurations'] == 1 and rows[0]['unreachable_with_capped_scaled'] == 0 and rows[0]['unreachable_with_others_scaled'] == 1


@real_data
def test_a_rebuild_cache_miss_is_refused_not_a_shorter_table(monkeypatch):
    fe2s2 = lib.load_system('Fe2S2 10o')
    builder = lib.run_states(lib.run_row(fe2s2, 'fully adaptive', 3, replicate=2)).builder
    monkeypatch.setattr(builder, '_load', lambda *a, **k: None)
    with pytest.raises(lib.MissingCachedResult, match='rebuild cache'):
        lib.capped_angle_rows(fe2s2, 'fully adaptive', 3, replicate=2)


@real_data
def test_a_round_with_an_unfunded_admitted_state_lost_is_unavailable_not_a_crash(monkeypatch):
    system = lib.load_system('N2 10o 2.50')
    prepared, missing = lib.run_round_preparations(system, 'fully adaptive', 3, replicate=2)
    history = lib.run_history(system, 'fully adaptive', 3, replicate=2)
    now = history[(history['round'] == 3) & history.admitted & ~history.funded]
    assert len(now), 'the case needs an admitted state without shots'
    lost = {r: dict(states) for r, states in prepared.items()}
    del lost[3][now.uid.iloc[0]]
    monkeypatch.setattr(lib, 'run_round_preparations', lambda *a, **k: (lost, missing))
    rows = lib.conditional_next_batch_rows(system, 'fully adaptive', 3, [1e-3], replicate=2)
    assert {r['status'] for r in rows if r['round'] == 3} == {'preparation unavailable'}
    assert {r['status'] for r in rows if r['round'] == 2} == {'ok'}


@real_data
def test_two_round_exports_are_refused_not_read_as_none(n2, monkeypatch, tmp_path):
    (tmp_path / 'round_psi0_a_shots10000000_x_rounds3_y.npz').touch()
    (tmp_path / 'round_psi0_b_shots10000000_x_rounds3_y.npz').touch()
    monkeypatch.setattr(lib, 'run_folder', lambda row: tmp_path)
    with pytest.raises(ValueError, match='2 round_psi0'):
        lib.round_export_path(lib.run_row(n2, 'fully adaptive', 3), 3)


@real_data
def test_run_states_is_built_once_per_configuration(n2, monkeypatch):
    built = []
    real = lib.RunStates

    def counting(config):
        built.append(1)
        return real(config)
    monkeypatch.setattr(lib, 'RunStates', counting)
    monkeypatch.setattr(lib, 'RUN_STATES', {})
    row = lib.run_row(n2, 'fully adaptive', 3)
    assert lib.run_states(row) is lib.run_states(row)
    assert len(built) == 1


@real_data
def test_a_threshold_that_shares_a_cache_name_gets_no_neighbours_state(tmp_path, monkeypatch):
    fe2s2 = lib.load_system('Fe2S2 10o')
    (tmp_path / 'cache').mkdir()
    grown_at = 8.069719410696352e-05    # the 15,023-SD side of the jump
    name = f'hci_{lib.file_hash(lib.REPO_ROOT / fe2s2.fcidump)}_af_eps{grown_at:g}_tol{fe2s2.study.sections["benchmark"]["hci"]["tol"]:g}'
    for suffix in ('.npz', '.json'):
        shutil.copy(lib.OUT / 'cache' / f'{name}{suffix}', tmp_path / 'cache' / f'{name}{suffix}')
    monkeypatch.setattr(lib, 'OUT', tmp_path)
    assert len(lib.hci_final_state(fe2s2, grown_at, 'af').addresses) == 15023
    with pytest.raises(ValueError, match='does not tell them apart'):
        lib.hci_final_state(fe2s2, 8.069722e-05, 'af')      # same %g, another threshold: the next bisection point of the jump
    (tmp_path / 'cache' / f'{name}.json').unlink()
    with pytest.raises(ValueError, match='does not tell them apart'):
        lib.hci_final_state(fe2s2, grown_at, 'af')          # no JSON and %g does not give it back


@real_data
def test_a_table_inputs_name_the_records_they_read(n2, monkeypatch, tmp_path):
    monkeypatch.setattr(lib, 'TABLES', tmp_path)
    systems = {'N2 10o 1.50': n2}
    grid = pd.read_csv(lib.OUT / 'tables_2026-10-30' / 'hci_states.csv', float_precision='round_trip')
    built = []
    real = lib.hci_match
    monkeypatch.setattr(lib, 'hci_match', lambda *a, **k: built.append(1) or real(*a, **k))
    lib.hci_comparison_table(systems, grid)
    first = len(built)
    lib.hci_comparison_table(systems, grid)
    assert len(built) == first      # the same records: read back
    monkeypatch.setattr(lib, 'record_of', lambda *a, **k: 'another study, same experiment names')
    lib.hci_comparison_table(systems, grid)
    assert len(built) == 2 * first  # other records: recomputed


@real_data
def test_a_solve_space_outside_the_admitted_sectors_is_refused(n2, monkeypatch, tmp_path):
    monkeypatch.setattr(lib, 'TABLES', tmp_path)
    real = lib.run_spaces(n2, 'fully adaptive', 3, replicate=2)
    final_sectors = lib.active_sectors_by_round(n2, 'fully adaptive', 3, replicate=2)[3]
    outside = np.flatnonzero(~np.isin(n2.open_shell_patterns, final_sectors))[0]
    monkeypatch.setattr(lib, 'run_spaces', lambda *a, **k: dataclasses.replace(real, solve=np.append(real.solve, outside)))
    with pytest.raises(ValueError, match='leaves its admitted sectors'):
        lib.composition_table({'N2 10o 1.50': n2}, [('N2 10o 1.50', 'fully adaptive', 3, 2)])


@real_data
def test_a_record_without_an_energy_is_refused(n2, monkeypatch):
    row = lib.run_row(n2, 'uniform', None).copy()
    row['E_before'] = float('nan')
    monkeypatch.setattr(lib, 'run_row', lambda *a, **k: row)
    with pytest.raises(ValueError, match='final state E'):
        lib.qsense_final_state(n2, 'uniform', None)


@real_data
def test_a_cache_miss_of_hci_raises_with_the_flag_off(n2, monkeypatch):
    monkeypatch.setattr(lib, 'ALLOW_EXPENSIVE_COMPUTATION', False)
    with pytest.raises(lib.MissingCachedResult):
        lib.hci_final_state(n2, 7.77e-3, 'hf')
