"""utilcsf.make_pair_ex_space_fast: a vmo->dmo pair move flips the CSF's sign once, however many
determinants the CSF has (bug ledger R-40; the flip used to be applied once per determinant)."""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import utilcsf as u  # noqa: E402
from utils_ferm import get_on_idx  # noqa: E402


def occupation(alpha, beta, norb=4):
    """Interleaved occupation vector a0 b0 a1 b1 ... from lists of occupied alpha and beta orbitals."""
    onvec = np.zeros(2 * norb)
    onvec[[2 * p for p in alpha]] = 1.0
    onvec[[2 * p + 1 for p in beta]] = 1.0
    return onvec


def excited_coefficients(dets, coef, pair):
    space, _ = u.make_pair_ex_space_fast(dets, [get_on_idx(d) for d in dets], np.array(coef), [pair])
    assert len(space) == 2  # reference plus the one pair excitation
    return space[1][2]


def test_reverse_move_flips_two_determinant_csf_once():
    # Seniority-2 singlet: orbitals 0, 1 open, 3 doubly occupied, 2 empty; the pair (2, 3) moves 3 -> 2.
    dets = [occupation([0, 3], [1, 3]), occupation([1, 3], [0, 3])]
    coef = [1 / np.sqrt(2), 1 / np.sqrt(2)]
    np.testing.assert_allclose(excited_coefficients(dets, coef, [2, 3]), -np.array(coef))


def test_reverse_move_flips_one_determinant_csf_once():
    dets = [occupation([0, 1, 3], [0, 1, 3])]
    np.testing.assert_allclose(excited_coefficients(dets, [1.0], [2, 3]), [-1.0])


def test_forward_move_keeps_the_sign():
    # Same CSF; the pair (3, 2) moves the doubly occupied orbital 3 into the empty orbital 2.
    dets = [occupation([0, 3], [1, 3]), occupation([1, 3], [0, 3])]
    coef = [1 / np.sqrt(2), 1 / np.sqrt(2)]
    np.testing.assert_allclose(excited_coefficients(dets, coef, [3, 2]), np.array(coef))
