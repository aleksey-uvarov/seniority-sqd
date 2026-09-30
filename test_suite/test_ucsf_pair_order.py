"""Deterministic UCSF pair order (select_ia_pairs_parallel).

Each CSF's selected pairs are rotated in the order of the energy they lower, and the
rotations do not commute, so that order defines the UCSF. It must not depend on
eigensolver noise: before CACHE_VERSION 2 it did (ARPACK's random start vector plus
near-equal lowerings of ~1e-13 Ha reordered 144-153 of 512 Fe2S2 states between runs).
"""
import os
import sys

import numpy as np
import scipy.sparse as sp

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from select_ia_pairs_parallel import IMPROVE_TIE_HA, lowest_eigenpair, order_by_improvement  # noqa: E402


def test_noise_level_lowerings_are_ordered_by_pair_index():
    pairs = [[3, 7], [1, 9], [2, 8], [0, 5]]
    expected = [[3, 7], [0, 5], [1, 9], [2, 8]]
    assert order_by_improvement(pairs, [-0.5, -1e-13, 2e-13, -0.2]) == expected
    # swapping the two noise-level lowerings must not change the order
    assert order_by_improvement(pairs, [-0.5, 2e-13, -1e-13, -0.2]) == expected


def test_lowerings_further_apart_than_the_tolerance_keep_their_energy_order():
    assert order_by_improvement([[1, 2], [0, 3]], [0.0, -10 * IMPROVE_TIE_HA]) == [[0, 3], [1, 2]]


def test_lowest_eigenpair_is_reproducible_on_the_sparse_path():
    a = sp.random(200, 200, density=0.05, random_state=1)
    h = ((a + a.T) / 2 + sp.diags(np.arange(200.0))).tocsr()
    e1, v1 = lowest_eigenpair(h)
    e2, v2 = lowest_eigenpair(h)
    assert e1 == e2 and np.array_equal(v1, v2)
    assert np.isclose(e1, np.linalg.eigvalsh(h.toarray())[0])
