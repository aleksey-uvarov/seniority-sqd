"""Speed-ups that keep every number bit-identical (plan 2026-12-06, phase 3): the hash-based removal of repeated pair
combinations, the vectorized Slater-Condon diagonal, the identity fast path of the round's residual, the pair-excitation
space without its zero-angle rotation, and the pair-screen prefilter."""
import itertools
import os
import random
import sys
from types import SimpleNamespace

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import utilcsf as u  # noqa: E402
import utils_sample_reallocation_optimized as sampler  # noqa: E402
from utils_ferm import get_on_idx  # noqa: E402


def scan_before_the_hash(list_tmp: list) -> list:
    """make_pair_ex_space_fast's quadratic removal loop before the hash (debug prints dropped)."""
    list_tmp = list(list_tmp)
    l_remove_list = []
    for item in list_tmp:
        list_dmo_tmp = [pair[0] for pair in item]
        list_vmo_tmp = [pair[1] for pair in item]
        l_remove = False
        for jtem in list_tmp[:list_tmp.index(item)]:
            lsame_dmo, _, _ = u.two_lists_with_same_contents([pair[0] for pair in jtem], list_dmo_tmp)
            lsame_vmo, _, _ = u.two_lists_with_same_contents([pair[1] for pair in jtem], list_vmo_tmp)
            if lsame_dmo and lsame_vmo:
                l_remove = True
                break
        if l_remove:
            l_remove_list.append(l_remove)
            continue
        for orbitals in (list_dmo_tmp, list_vmo_tmp):
            for orbital in orbitals:
                if len(np.where(np.array(orbitals) == orbital)[0]) > 1:
                    l_remove = True
        l_remove_list.append(l_remove)
    return [item for item, remove in zip(list_tmp, l_remove_list) if not remove]


def occupation(alpha: list, beta: list, norb: int) -> np.ndarray:
    onvec = np.zeros(2 * norb)
    onvec[[2 * p for p in alpha]] = 1.0
    onvec[[2 * p + 1 for p in beta]] = 1.0
    return onvec


def closed_shell_csf(doubly_occupied: list, norb: int) -> list:
    det = occupation(doubly_occupied, doubly_occupied, norb)
    return [[det], [get_on_idx(det)], np.array([1.0])]


def test_hash_removal_keeps_what_the_scan_kept_in_order():
    rng = random.Random(7)
    for _ in range(400):
        groups = [[[hole, rng.randint(0, 6)] for _ in range(rng.randint(1, 4))]
                  for hole in rng.sample(range(9), rng.randint(1, 4))]
        products = list(itertools.product(*groups))
        products += rng.sample(products, rng.randint(0, len(products)))      # repeated combinations
        rng.shuffle(products)
        assert u.pair_combinations_without_repeated_orbital_sets(products) == scan_before_the_hash(products)


def test_pair_placements_of_a_closed_shell_are_every_choice_of_occupied_orbitals():
    norb, doubly_occupied = 7, [0, 1, 2]
    pairs = [[i, a] for i in doubly_occupied for a in range(3, norb)]
    space, _ = u.make_pair_ex_space_fast(*closed_shell_csf(doubly_occupied, norb), pairs)
    occupied_sets = {tuple(np.flatnonzero(state[0][0][0::2])) for state in space}
    assert len(space) == len(occupied_sets) == 35      # C(7, 3)


def test_vectorized_diagonal_equals_helm_between_sds_bit_for_bit():
    rng = np.random.default_rng(3)
    norb = 6
    obt = rng.standard_normal((2 * norb, 2 * norb))
    tbt = rng.standard_normal((2 * norb,) * 4)
    rows = np.array([occupation(sorted(rng.choice(norb, na, replace=False)), sorted(rng.choice(norb, nb, replace=False)), norb)
                     for na, nb in [(3, 3), (2, 4), (0, 0), (6, 6), (1, 0)] * 40])
    one_at_a_time = np.array([u.Helm_between_SDs(0.731, obt, tbt, row, row, lrdm=False) for row in rows])
    vectorized = u.energies_of_slater_determinants(0.731, obt, tbt, rows)
    assert np.array_equal(one_at_a_time.view(np.int64), vectorized.view(np.int64))


def test_filled_diagonal_cache_returns_the_values_computed_one_at_a_time():
    rng = np.random.default_rng(4)
    norb = 5
    args = SimpleNamespace(Enuc=1.25, obt=rng.standard_normal((10, 10)), tbt=rng.standard_normal((10,) * 4))
    rows = [occupation(sorted(rng.choice(norb, 3, replace=False)), sorted(rng.choice(norb, 2, replace=False)), norb)
            for _ in range(30)]
    decimals = [int(u.occupation_decimals(np.array([row]))[0]) for row in rows]
    filled, lazy = sampler._make_hdiag_cache(args), sampler._make_hdiag_cache(args)
    filled.fill_many(rows, decimals)
    for row, decimal in zip(rows, decimals):
        a, b = filled(row, decimal), lazy(row, decimal)
        assert type(a) is type(b) and np.array_equal(np.array([a]).view(np.int64), np.array([b]).view(np.int64))


def test_round_residual_is_reused_for_the_same_objects_and_recomputed_otherwise(monkeypatch):
    calls = []
    monkeypatch.setattr(sampler, "residual_outside_bag", lambda bag, psi0, *rest: calls.append(psi0.copy()) or object())
    args = SimpleNamespace(residual_of_round={}, fcidump_path="", nelec=2, orbital_window=None)
    bag, psi0 = [1, 2, 3], np.array([0.6, 0.0, 0.8])
    first = sampler.round_residual_outside_bag(args, bag, -1.0, psi0)
    assert sampler.round_residual_outside_bag(args, bag, -1.0, psi0) is first and len(calls) == 1
    assert sampler.round_residual_outside_bag(args, list(bag), -1.0, psi0.copy()) is first and len(calls) == 1
    second = sampler.round_residual_outside_bag(args, bag, -1.0, np.array([0.8, 0.0, 0.6]))
    assert second is not first and len(calls) == 2
    bag.append(4)
    assert sampler.round_residual_outside_bag(args, bag, -1.0, np.array([0.8, 0.0, 0.6, 0.0])) is not second
    assert len(calls) == 3


def test_space_and_generators_without_the_rotation_equal_prepare_ucsf_at_zero_angles():
    norb = 6
    csf = closed_shell_csf([0, 1, 2], norb)
    groups = [[[i, a]] for i in (0, 1, 2) for a in (3, 4, 5)]
    _, _, space, _, generators = u.prepare_UCSF_for_one_CSF(csf, groups, [0.0] * len(groups), False)
    space_new, generators_new = u.pair_excitation_space_and_generators_of_one_CSF(csf, groups)
    assert len(space) == len(space_new)
    for a, b in zip(space, space_new):
        assert all(np.array_equal(x, y) for x, y in zip(a[0], b[0])) and a[1] == b[1] and np.array_equal(a[2], b[2])
    assert all((g != h).nnz == 0 and g.shape == h.shape for g, h in zip(generators, generators_new))


def test_prefilter_says_no_only_when_the_space_is_the_reference_alone():
    rng = random.Random(11)
    norb = 6
    for _ in range(200):
        orbitals = list(range(norb))
        rng.shuffle(orbitals)
        n_open = rng.choice([0, 2, 4])
        open_shells, doubly = sorted(orbitals[:n_open]), sorted(orbitals[n_open:n_open + rng.randint(0, (norb - n_open))])
        alpha = sorted(doubly + open_shells[: n_open // 2])
        beta = sorted(doubly + open_shells[n_open // 2:])
        det = occupation(alpha, beta, norb)
        csf = [[det], [get_on_idx(det)], np.array([1.0])]
        screen = u.PairScreenOfOneCSF(csf)
        for i, a in itertools.permutations(range(norb), 2):
            space, _ = u.make_pair_ex_space_fast([det], [get_on_idx(det)], np.array([1.0]), [[i, a]])
            assert screen.group_can_excite([[[i, a]]]) == (len(space) > 1), (det, i, a)
