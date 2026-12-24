"""notebooks/but_why/exclusive_determinants.py: the counters of electrons per iron block, electrons moved and block spin."""
import os
import sys

import numpy as np

REPO = os.path.join(os.path.dirname(__file__), "..")
sys.path[:0] = [REPO, os.path.join(REPO, "notebooks")]
from but_why import exclusive_determinants as ed  # noqa: E402
from but_why import systems  # noqa: E402


def test_bit_counters_count_electrons_in_a_block_the_electrons_moved_and_the_block_spin():
    keys = systems.to_keys([0b0000011111, 0b0000011111, 0b0000011110], [0b1111100000, 0b0111100001, 0b0000000001])
    block_a = 0b0000011111
    assert ed.popcount(np.array([0b0, 0b1011, 0xFF], dtype=np.uint64)).tolist() == [0, 3, 8]
    alpha, beta = systems.from_keys(keys)
    electrons = ed.electrons_in_orbitals(keys, block_a)
    assert dict(zip(zip(alpha.tolist(), beta.tolist()), electrons.tolist())) == {(0b11111, 0b1111100000): 5, (0b11111, 0b0111100001): 6, (0b11110, 0b1): 5}
    moved = ed.electrons_moved_between_blocks(keys, block_a, 5)
    assert dict(zip(zip(alpha.tolist(), beta.tolist()), moved.tolist())) == {(0b11111, 0b1111100000): 0, (0b11111, 0b0111100001): 1, (0b11110, 0b1): 0}
    spin = ed.absolute_spin_projection(keys, block_a)
    assert dict(zip(zip(alpha.tolist(), beta.tolist()), spin.tolist())) == {(0b11111, 0b1111100000): 2.5, (0b11111, 0b0111100001): 2.0, (0b11110, 0b1): 1.5}
    assert ed.orbital_mask([0, 1, 4]) == 0b10011
