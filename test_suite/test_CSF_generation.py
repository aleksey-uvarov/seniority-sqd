"""
Unit tests for the CSF() function in main.py.

Theoretical background
----------------------
CSFs are built via the *genealogical coupling* (branching-diagram) scheme for
singlets (S = 0).  With l_pair_ex=False (the default), for each choice of
N_SOMO singly-occupied orbitals the DMO loop breaks after the *first*
combination, so the count for a given seniority s is:

    count(s) = C(nactorb, s) * f(s)

where f(s) is the number of genealogical CSF prototypes for s open-shell
electrons in a singlet:

    f(s) = C(s, s//2) - C(s, s//2 + 1)          (ballot theorem)

f(0)=1, f(2)=1, f(4)=2, f(6)=5, f(8)=14  (Catalan-related sequence)

The total number of CSFs up to max_seniority S_max is then:

    total = sum_{s in {0,2,...,min(S_max, N_SOMO_max)}} count(s)

where N_SOMO_max = min(2*nactorb - nactel, nactel).

The active-space parameters translate as:
    nactorb = actmo_end - actmo_start + 1
    nactel  = nelec - actmo_start * 2
"""

import sys
import os
import unittest
from math import comb

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from main import CSFs, seniority


# ---------------------------------------------------------------------------
# Reference formulae
# ---------------------------------------------------------------------------

def n_csf_prototypes(s: int) -> int:
    """
    Number of genealogical CSF prototypes for seniority s (singlet, S=0).

    Derived from the ballot theorem (Bertrand reflection principle):
        f(s) = C(s, s//2) - C(s, s//2 + 1)

    This equals the (s//2)-th Catalan number:
        f(0)=1, f(2)=1, f(4)=2, f(6)=5, f(8)=14, ...
    """
    if s == 0:
        return 1
    return comb(s, s // 2) - comb(s, s // 2 + 1)


def expected_count_for_seniority(nactorb: int, nactel: int, s: int) -> int:
    """
    Expected number of CSFs with *exactly* seniority s.

    Returns 0 when the seniority is outside the feasible range.
    """
    n_somo_max = min(2 * nactorb - nactel, nactel)
    if s > n_somo_max or s < 0:
        return 0
    if (nactel - s) % 2 != 0:      # parity guard (should not happen for even s and even nactel)
        return 0
    return comb(nactorb, s) * n_csf_prototypes(s)


def expected_total(nactorb: int, nactel: int, max_seniority: int) -> int:
    """Total number of CSFs summed over all even seniorities up to max_seniority."""
    n_somo_max = min(2 * nactorb - nactel, nactel)
    return sum(
        expected_count_for_seniority(nactorb, nactel, s)
        for s in range(0, min(max_seniority, n_somo_max) + 1, 2)
    )


# ---------------------------------------------------------------------------
# Test helpers
# ---------------------------------------------------------------------------

def count_by_seniority(list_csf: list) -> dict:
    """Return {seniority: count} for a list of CSFs."""
    counts: dict = {}
    for csf in list_csf:
        sen = seniority(csf[0][0])
        counts[sen] = counts.get(sen, 0) + 1
    return counts


# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------

class TestGenealogicalPrototypeFormula(unittest.TestCase):
    """Spot-check the analytical n_csf_prototypes formula before relying on it."""

    def test_f0(self):
        self.assertEqual(n_csf_prototypes(0), 1)

    def test_f2(self):
        self.assertEqual(n_csf_prototypes(2), 1)

    def test_f4(self):
        self.assertEqual(n_csf_prototypes(4), 2)

    def test_f6(self):
        self.assertEqual(n_csf_prototypes(6), 5)

    def test_f8(self):
        self.assertEqual(n_csf_prototypes(8), 14)


class TestCSFSeniority0(unittest.TestCase):
    """A single closed-shell CSF must be produced when max_seniority=0."""

    def test_4orb_4elec(self):
        list_csf, _ = CSFs(n_spatialmo=4, nelec=4, actmo_start=0, actmo_end=3,
                           max_seniority=0)
        self.assertEqual(len(list_csf), 1)
        self.assertEqual(count_by_seniority(list_csf), {0: 1})

    def test_4orb_2elec(self):
        list_csf, _ = CSFs(n_spatialmo=4, nelec=2, actmo_start=0, actmo_end=3,
                           max_seniority=0)
        self.assertEqual(len(list_csf), 1)

    def test_8orb_8elec(self):
        list_csf, _ = CSFs(n_spatialmo=8, nelec=8, actmo_start=0, actmo_end=7,
                           max_seniority=0)
        self.assertEqual(len(list_csf), 1)

    def test_4orb_0elec(self):
        """Zero-electron system has exactly one (vacuum) CSF."""
        list_csf, _ = CSFs(n_spatialmo=4, nelec=0, actmo_start=0, actmo_end=3,
                           max_seniority=0)
        self.assertEqual(len(list_csf), 1)


class TestCSFMaxSeniority2(unittest.TestCase):
    """Total counts and per-seniority breakdown with max_seniority=2."""

    def _check(self, n_spatialmo, nelec, actmo_start, actmo_end):
        nactorb = actmo_end - actmo_start + 1
        nactel  = nelec - actmo_start * 2
        list_csf, _ = CSFs(n_spatialmo=n_spatialmo, nelec=nelec,
                           actmo_start=actmo_start, actmo_end=actmo_end,
                           max_seniority=2)
        exp_total = expected_total(nactorb, nactel, 2)
        counts    = count_by_seniority(list_csf)
        self.assertEqual(len(list_csf), exp_total)
        for s in (0, 2):
            self.assertEqual(
                counts.get(s, 0),
                expected_count_for_seniority(nactorb, nactel, s),
                msg=f"nactorb={nactorb}, nactel={nactel}: seniority-{s} mismatch",
            )

    def test_4orb_4elec(self):
        # 1 + C(4,2)*1 = 7
        self._check(4, 4, 0, 3)

    def test_4orb_2elec(self):
        # 1 + C(4,2)*1 = 7
        self._check(4, 2, 0, 3)

    def test_8orb_4elec(self):
        # 1 + C(8,2)*1 = 29
        self._check(8, 4, 0, 7)

    def test_8orb_8elec(self):
        # 1 + C(8,2)*1 = 29
        self._check(8, 8, 0, 7)

    def test_10orb_10elec(self):
        # all active: nactorb=10, nactel=10 → 1 + C(10,2)*1 = 46
        self._check(10, 10, 0, 9)


class TestCSFMaxSeniority4(unittest.TestCase):
    """Total counts and per-seniority breakdown with max_seniority=4."""

    def _check(self, n_spatialmo, nelec, actmo_start, actmo_end):
        nactorb = actmo_end - actmo_start + 1
        nactel  = nelec - actmo_start * 2
        list_csf, _ = CSFs(n_spatialmo=n_spatialmo, nelec=nelec,
                           actmo_start=actmo_start, actmo_end=actmo_end,
                           max_seniority=4)
        exp_total = expected_total(nactorb, nactel, 4)
        counts    = count_by_seniority(list_csf)
        self.assertEqual(len(list_csf), exp_total)
        n_somo_max = min(2 * nactorb - nactel, nactel)
        for s in range(0, min(4, n_somo_max) + 1, 2):
            self.assertEqual(
                counts.get(s, 0),
                expected_count_for_seniority(nactorb, nactel, s),
                msg=f"nactorb={nactorb}, nactel={nactel}: seniority-{s} mismatch",
            )

    def test_4orb_4elec(self):
        # 1 + 6 + C(4,4)*2 = 9
        self._check(4, 4, 0, 3)

    def test_6orb_6elec(self):
        # 1 + C(6,2)*1 + C(6,4)*2 = 1 + 15 + 30 = 46
        self._check(6, 6, 0, 5)

    def test_8orb_4elec(self):
        # 1 + C(8,2)*1 + C(8,4)*2 = 1 + 28 + 140 = 169  (nactel=4 caps at s=4)
        self._check(8, 4, 0, 7)

    def test_8orb_8elec(self):
        # 1 + 28 + 140 = 169
        self._check(8, 8, 0, 7)

    def test_10orb_10elec(self):
        # 1 + C(10,2)*1 + C(10,4)*2 = 1 + 45 + 420 = 466
        self._check(10, 10, 0, 9)


class TestCSFMaxSeniority6(unittest.TestCase):
    """Total counts and per-seniority breakdown with max_seniority=6."""

    def _check(self, n_spatialmo, nelec, actmo_start, actmo_end):
        nactorb = actmo_end - actmo_start + 1
        nactel  = nelec - actmo_start * 2
        list_csf, _ = CSFs(n_spatialmo=n_spatialmo, nelec=nelec,
                           actmo_start=actmo_start, actmo_end=actmo_end,
                           max_seniority=6)
        exp_total = expected_total(nactorb, nactel, 6)
        counts    = count_by_seniority(list_csf)
        self.assertEqual(len(list_csf), exp_total)
        n_somo_max = min(2 * nactorb - nactel, nactel)
        for s in range(0, min(6, n_somo_max) + 1, 2):
            self.assertEqual(
                counts.get(s, 0),
                expected_count_for_seniority(nactorb, nactel, s),
                msg=f"nactorb={nactorb}, nactel={nactel}: seniority-{s} mismatch",
            )

    def test_6orb_6elec(self):
        # 1 + 15 + 30 + C(6,6)*5 = 51
        self._check(6, 6, 0, 5)

    def test_8orb_8elec(self):
        # 1 + 28 + 140 + C(8,6)*5 = 1 + 28 + 140 + 140 = 309
        self._check(8, 8, 0, 7)

    def test_10orb_10elec(self):
        # 1 + 45 + 420 + C(10,6)*5 = 1 + 45 + 420 + 1050 = 1516
        self._check(10, 10, 0, 9)


class TestCSFWithCoreElectrons(unittest.TestCase):
    """Tests where actmo_start > 0 introduces core (doubly occupied) orbitals."""

    def test_10orb_10elec_actmo1_to_8_maxsen6(self):
        """
        10 spatial MOs, 10 electrons, active space = orbs 1..8.
        nactorb=8, nactel=10-2=8 → same counts as 8orb/8elec.
        Expected: 1 + 28 + 140 + 140 = 309.
        This matches the notebook output for N2 cc-pVDZ 10o/10e.
        """
        nactorb, nactel = 8, 8
        list_csf, _ = CSFs(n_spatialmo=10, nelec=10, actmo_start=1, actmo_end=8,
                           max_seniority=6)
        self.assertEqual(len(list_csf), expected_total(nactorb, nactel, 6))
        counts = count_by_seniority(list_csf)
        for s in (0, 2, 4, 6):
            self.assertEqual(
                counts.get(s, 0),
                expected_count_for_seniority(nactorb, nactel, s),
                msg=f"seniority-{s} mismatch",
            )

    def test_10orb_8elec_actmo1_to_8_maxsen4(self):
        """
        10 spatial MOs, 8 electrons, active space = orbs 1..8.
        nactorb=8, nactel=8-2=6 → N_SOMO_max = min(10,6) = 6.
        max_seniority capped at 4: 1 + 28 + 140 = 169.
        """
        nactorb, nactel = 8, 6
        list_csf, _ = CSFs(n_spatialmo=10, nelec=8, actmo_start=1, actmo_end=8,
                           max_seniority=4)
        self.assertEqual(len(list_csf), expected_total(nactorb, nactel, 4))


class TestCSFMaxSeniorityCapAtNactel(unittest.TestCase):
    """
    When max_seniority exceeds N_SOMO_max (the physical upper bound determined
    by nactel and nactorb), no seniority above N_SOMO_max should appear.
    The total count must still equal the analytical formula.
    """

    def test_4orb_2elec_maxsen2_nactel_caps(self):
        """
        4 orbs, 2 electrons (nactel=2): N_SOMO_max=2.
        Asking for max_seniority=2 should give 1 + C(4,2) = 7.
        """
        nactorb, nactel = 4, 2
        list_csf, _ = CSFs(n_spatialmo=4, nelec=2, actmo_start=0, actmo_end=3,
                           max_seniority=2)
        self.assertEqual(len(list_csf), expected_total(nactorb, nactel, 2))
        counts = count_by_seniority(list_csf)
        # No CSFs of seniority > 2 should appear
        for s in counts:
            self.assertLessEqual(s, 2)

    def test_8orb_4elec_maxsen4_nactel4_caps(self):
        """
        8 orbs, 4 electrons (nactel=4): N_SOMO_max=4.
        max_seniority=4, total = 1 + 28 + 140 = 169.
        """
        nactorb, nactel = 8, 4
        list_csf, _ = CSFs(n_spatialmo=8, nelec=4, actmo_start=0, actmo_end=7,
                           max_seniority=4)
        self.assertEqual(len(list_csf), expected_total(nactorb, nactel, 4))
        counts = count_by_seniority(list_csf)
        for s in counts:
            self.assertLessEqual(s, 4)


if __name__ == "__main__":
    unittest.main(verbosity=2)
