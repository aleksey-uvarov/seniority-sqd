"""
Tests for select_ia_pairs_for_CSF_E0_with_sym_CSF_parallel
(select_ia_pairs_parallel.py).

Core properties tested
----------------------
1. **Output-structure invariants** – the four returned lists all have the
   same length (one entry per CSF processed); each sym_CSF_vec has its first
   element equal to 1.0 (the reference CSF dominates for a closed-shell
   ground state at theta=0).

2. **Serial-fallback matches the original** – calling the parallel version
   with nparal=1 (serial fallback path) must produce numerically identical
   results to the original ``select_ia_pairs_for_CSF_E0_with_sym_CSF`` from
   utilcsf.

3. **Parallel mode matches serial** – calling with nparal=2 (parallel path)
   must produce numerically identical results to nparal=1.

Test cases
----------
We use small active spaces derived from the existing FCIDUMP fixtures in
test_suite/ and a programmatically generated 4-orbital Hamiltonian:

* 2-orbital / 2-electron (``fcidump_test_less_simple.dat``):
  actmo [0, 1], seniority 0 only → 1 CSF, 1 intra-CAS ia pair.
* 4-orbital / 4-electron (synthetic Hamiltonian written to a temp file):
  actmo [0, 3], seniority 0 and 2 → 7 CSFs, 6 intra-CAS ia pairs.
"""

import os
import sys
import tempfile
import unittest

import numpy as np
import pyscf

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import pyscf.tools.fcidump
from utilcsf import (
    obt_phys_spatial_to_spin,
    tbt_phys_spatial_to_spin,
    prepare_mp2_amplitudes_actmo,
    sort_mp2_amplitudes,
    remove_mp2_amplitudes,
    group_mp2_amplitudes,
    select_ia_pairs_for_CSF_E0_with_sym_CSF,
)
from main import CSFs, fcidump_to_utilcsf
from select_ia_pairs_parallel import select_ia_pairs_for_CSF_E0_with_sym_CSF_parallel


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

_FCIDUMP_LESS_SIMPLE = os.path.join(
    os.path.dirname(__file__), "fcidump_test_less_simple.dat"
)


def _write_4orb_fcidump(path: str) -> None:
    """
    Write a deterministic 4-spatial-orbital / 4-electron FCIDUMP.

    The integrals are chosen to be non-degenerate so that there is a clear
    ground state and non-trivial off-diagonal elements that produce genuine
    ia-pair improvements.
    """
    norb = 4
    nelec = 4
    ecore = 0.5

    # One-body integrals (diagonal + small off-diagonal, symmetric)
    h1 = np.array([
        [ 1.00,  0.20,  0.10,  0.05],
        [ 0.20,  1.50,  0.15,  0.10],
        [ 0.10,  0.15,  2.00,  0.25],
        [ 0.05,  0.10,  0.25,  2.50],
    ])

    # Two-body integrals (physicsist notation, real, 8-fold symmetry)
    # Use a small random-but-deterministic tensor
    rng = np.random.default_rng(42)
    raw = rng.standard_normal((norb, norb, norb, norb)) * 0.1
    # Symmetrize: h2[p,q,r,s] = h2[q,p,s,r] = h2[r,s,p,q] etc.
    h2 = np.zeros((norb, norb, norb, norb))
    for p in range(norb):
        for q in range(norb):
            for r in range(norb):
                for s in range(norb):
                    v = (raw[p, q, r, s] + raw[q, p, s, r]
                         + raw[r, s, p, q] + raw[s, r, q, p]) / 4
                    h2[p, q, r, s] = v

    pyscf.tools.fcidump.from_integrals(
        path, h1, h2, norb, nelec, nuc=ecore, ms=0
    )


def _load_system(fcidump_path: str):
    """Return (fcidump_data, Enuc, obt, tbt, orbene, nelec, obt_spatial)."""
    data = pyscf.tools.fcidump.read(fcidump_path)
    Enuc, obt_spatial, tbt_spatial, orbene, nelec = fcidump_to_utilcsf(data)
    obt = obt_phys_spatial_to_spin(obt_spatial)
    tbt = tbt_phys_spatial_to_spin(tbt_spatial)
    return data, Enuc, obt, tbt, orbene, nelec, obt_spatial


def _build_grouped_ia_pairs(actmo_end, actmo_start, orbene, tbt, list_act_orb):
    """Run the standard MP2 amplitude pipeline and return grouped_ia_pairs."""
    mp2_ampld_list, mp2_Ecorr_list, ia_pair_list = prepare_mp2_amplitudes_actmo(
        hole_upbound=actmo_end,
        part_lowbound=actmo_start,
        orbene=orbene,
        tbt=tbt,
        l_no_sym=True,
        debug=False,
    )
    sorted_ampld, sorted_pairs, sorted_Ecorr = sort_mp2_amplitudes(
        mp2_ampld_list, mp2_Ecorr_list, ia_pair_list, False
    )
    remove_mp2_amplitudes(
        sorted_ampld_list=sorted_ampld,
        sorted_ia_pair_list=sorted_pairs,
        sorted_Ecorr_list=sorted_Ecorr,
        small_thrsh=0.0,
        list_mo_exclud=[],
        list_act_orb=list_act_orb,
        l_remove_actorb_pair=False,
    )
    _, grouped_pairs, _ = group_mp2_amplitudes(
        sorted_ampld, sorted_pairs, sorted_Ecorr, l_no_groupping=True
    )
    return grouped_pairs


def _results_are_equal(orig, para) -> bool:
    """
    Deep-compare the four-tuple of nested lists returned by both functions.

    Numpy arrays are compared with np.allclose; scipy sparse matrices are
    converted to dense first; plain lists/tuples are recursed; scalars use ==.
    """
    try:
        import scipy.sparse as _sp
        _sparse_types = _sp.spmatrix
    except ImportError:
        _sparse_types = ()

    def _eq(a, b):
        if isinstance(a, _sparse_types) or isinstance(b, _sparse_types):
            # Convert both to dense arrays for comparison
            a_d = a.toarray() if isinstance(a, _sparse_types) else np.asarray(a)
            b_d = b.toarray() if isinstance(b, _sparse_types) else np.asarray(b)
            return np.allclose(a_d, b_d, atol=1e-12)
        if isinstance(a, np.ndarray) and isinstance(b, np.ndarray):
            return np.allclose(a, b, atol=1e-12)
        if isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
            if len(a) != len(b):
                return False
            return all(_eq(x, y) for x, y in zip(a, b))
        return a == b

    for o, p in zip(orig, para):
        if not _eq(o, p):
            return False
    return True


# ---------------------------------------------------------------------------
# Test-fixture data: shared across multiple test cases
# ---------------------------------------------------------------------------

class _TestBase:
    """
    Mixin – NOT a TestCase so pytest does not collect it directly.
    Concrete subclasses do ``class TestFoo(_TestBase, unittest.TestCase)``.

    Common setup: loads a FCIDUMP, generates CSFs, and builds grouped_ia_pairs.
    Subclasses override `_setup_params` to vary the scenario.
    """

    @classmethod
    def _setup_params(cls):
        raise NotImplementedError

    @classmethod
    def setUpClass(cls):
        cls._setup_params()

        cls.data, cls.Enuc, cls.obt, cls.tbt, cls.orbene, cls.nelec, cls.obt_spatial = \
            _load_system(cls.fcidump_path)

        cls.list_CSF, cls.list_SOMO_DMO = CSFs(
            n_spatialmo=cls.obt_spatial.shape[0],
            nelec=cls.nelec,
            actmo_start=cls.actmo_start,
            actmo_end=cls.actmo_end,
            max_seniority=cls.max_seniority,
        )
        cls.nCSF = len(cls.list_CSF)

        cls.list_act_orb = list(range(cls.actmo_start, cls.actmo_end + 1))
        cls.grouped_ia_pairs = _build_grouped_ia_pairs(
            cls.actmo_end, cls.actmo_start, cls.orbene, cls.tbt, cls.list_act_orb
        )

        # Run both original and parallel-serial once so assertions can reuse.
        cls.orig_result = select_ia_pairs_for_CSF_E0_with_sym_CSF(
            cls.list_CSF, cls.list_SOMO_DMO, cls.grouped_ia_pairs,
            cls.Enuc, cls.obt, cls.tbt,
            l_include_ia_in_CAS=True,
            actmo_start=cls.actmo_start,
            actmo_end=cls.actmo_end,
            Ethrsh=0.0,
            nparal=1,
        )

        cls.para1_result = select_ia_pairs_for_CSF_E0_with_sym_CSF_parallel(
            cls.list_CSF, cls.list_SOMO_DMO, cls.grouped_ia_pairs,
            cls.Enuc, cls.obt, cls.tbt,
            l_include_ia_in_CAS=True,
            actmo_start=cls.actmo_start,
            actmo_end=cls.actmo_end,
            Ethrsh=0.0,
            nparal=1,
        )

        cls.para2_result = select_ia_pairs_for_CSF_E0_with_sym_CSF_parallel(
            cls.list_CSF, cls.list_SOMO_DMO, cls.grouped_ia_pairs,
            cls.Enuc, cls.obt, cls.tbt,
            l_include_ia_in_CAS=True,
            actmo_start=cls.actmo_start,
            actmo_end=cls.actmo_end,
            Ethrsh=0.0,
            nparal=2,
        )

    # ── Structure invariants ──────────────────────────────────────────────────

    def test_output_has_four_lists(self):
        self.assertEqual(len(self.para1_result), 4)

    def test_all_output_lists_have_length_ncsf(self):
        for lst in self.para1_result:
            self.assertEqual(len(lst), self.nCSF,
                             msg=f"Expected {self.nCSF} entries, got {len(lst)}")

    def test_sym_vec_first_element_is_one_for_each_csf(self):
        """For all-zero thetas the reference CSF is the sole non-zero component."""
        list_sym_CSF_vec = self.para1_result[3]
        for i, vec in enumerate(list_sym_CSF_vec):
            self.assertAlmostEqual(
                vec[0], 1.0, places=12,
                msg=f"CSF {i}: sym_CSF_vec[0] = {vec[0]}, expected 1.0",
            )

    def test_excitation_space_first_entry_is_reference_csf(self):
        """
        The first element of each excitation space is the reference CSF itself.
        Check that the first SD of that leading CSF matches the first SD of
        the original CSF (ex_space[0] is a [onlist, onidx, coef] CSF object).
        """
        list_list_ex_space = self.para1_result[0]
        for i, (ex_space, csf) in enumerate(zip(list_list_ex_space, self.list_CSF)):
            # ex_space[0]      → first CSF in excitation space (a [onlist, onidx, coef] triple)
            # ex_space[0][0]   → onlist  (list of occupation vectors)
            # ex_space[0][0][0]→ first occupation vector
            ref_on  = ex_space[0][0][0]  # first SD of leading ex-space CSF
            orig_on = csf[0][0]           # first SD of original CSF
            self.assertTrue(
                np.allclose(ref_on, orig_on, atol=1e-12),
                msg=f"CSF {i}: excitation-space[0] first SD != original CSF first SD",
            )

    # ── Correctness: serial fallback == original ─────────────────────────────

    def test_serial_fallback_ia_pairs_match_original(self):
        orig_ia   = self.orig_result[1]
        para1_ia  = self.para1_result[1]
        self.assertEqual(orig_ia, para1_ia,
                         msg="ia_pairs differ between original and nparal=1")

    def test_serial_fallback_ex_space_match_original(self):
        orig_ex   = self.orig_result[0]
        para1_ex  = self.para1_result[0]
        self.assertTrue(
            _results_are_equal([orig_ex], [para1_ex]),
            msg="ex_spaces differ between original and nparal=1",
        )

    def test_serial_fallback_sym_vecs_match_original(self):
        orig_vecs  = self.orig_result[3]
        para1_vecs = self.para1_result[3]
        for i, (ov, pv) in enumerate(zip(orig_vecs, para1_vecs)):
            self.assertTrue(
                np.allclose(ov, pv, atol=1e-12),
                msg=f"sym_CSF_vec[{i}] differs: original={ov}, parallel={pv}",
            )

    def test_serial_fallback_genmat_match_original(self):
        orig_gm   = self.orig_result[2]
        para1_gm  = self.para1_result[2]
        self.assertTrue(
            _results_are_equal([orig_gm], [para1_gm]),
            msg="genmats differ between original and nparal=1",
        )

    # ── Correctness: parallel (nparal=2) == serial (nparal=1) ────────────────

    def test_parallel_ia_pairs_match_serial(self):
        self.assertEqual(
            self.para1_result[1], self.para2_result[1],
            msg="ia_pairs differ between nparal=1 and nparal=2",
        )

    def test_parallel_ex_space_match_serial(self):
        self.assertTrue(
            _results_are_equal([self.para1_result[0]], [self.para2_result[0]]),
            msg="ex_spaces differ between nparal=1 and nparal=2",
        )

    def test_parallel_sym_vecs_match_serial(self):
        for i, (sv1, sv2) in enumerate(
            zip(self.para1_result[3], self.para2_result[3])
        ):
            self.assertTrue(
                np.allclose(sv1, sv2, atol=1e-12),
                msg=f"sym_CSF_vec[{i}] differs between nparal=1 and nparal=2",
            )

    def test_parallel_genmat_match_serial(self):
        self.assertTrue(
            _results_are_equal([self.para1_result[2]], [self.para2_result[2]]),
            msg="genmats differ between nparal=1 and nparal=2",
        )


# ---------------------------------------------------------------------------
# Concrete test scenarios
# ---------------------------------------------------------------------------

class Test2Orb2Elec(
    _TestBase,
    unittest.TestCase,
):
    """
    2 spatial orbitals / 2 electrons (fcidump_test_less_simple.dat).
    max_seniority=0 → 1 CSF.  1 intra-CAS ia pair: (0, 1).
    """

    @classmethod
    def _setup_params(cls):
        cls.fcidump_path  = _FCIDUMP_LESS_SIMPLE
        cls.actmo_start   = 0
        cls.actmo_end     = 1
        cls.max_seniority = 0


class Test2Orb2ElecSen2(
    _TestBase,
    unittest.TestCase,
):
    """
    2 spatial orbitals / 2 electrons, max_seniority=2 → 1 + C(2,2)=2 CSFs.
    """

    @classmethod
    def _setup_params(cls):
        cls.fcidump_path  = _FCIDUMP_LESS_SIMPLE
        cls.actmo_start   = 0
        cls.actmo_end     = 1
        cls.max_seniority = 2


class Test4Orb4ElecSen0(
    _TestBase,
    unittest.TestCase,
):
    """
    4 spatial orbitals / 4 electrons (synthetic FCIDUMP), max_seniority=0 → 1 CSF.
    6 intra-CAS ia pairs.
    """

    _tmpfile = None

    @classmethod
    def _setup_params(cls):
        cls._tmpdir = tempfile.mkdtemp()
        cls._tmpfile = os.path.join(cls._tmpdir, "fcidump_4orb.dat")
        _write_4orb_fcidump(cls._tmpfile)
        cls.fcidump_path  = cls._tmpfile
        cls.actmo_start   = 0
        cls.actmo_end     = 3
        cls.max_seniority = 0


class Test4Orb4ElecSen2(
    _TestBase,
    unittest.TestCase,
):
    """
    4 spatial orbitals / 4 electrons (synthetic FCIDUMP), max_seniority=2 → 7 CSFs.
    """

    @classmethod
    def _setup_params(cls):
        cls._tmpdir = tempfile.mkdtemp()
        cls._tmpfile = os.path.join(cls._tmpdir, "fcidump_4orb.dat")
        _write_4orb_fcidump(cls._tmpfile)
        cls.fcidump_path  = cls._tmpfile
        cls.actmo_start   = 0
        cls.actmo_end     = 3
        cls.max_seniority = 2


class Test4Orb4ElecSen4(
    _TestBase,
    unittest.TestCase,
):
    """
    4 spatial orbitals / 4 electrons (synthetic FCIDUMP), max_seniority=4 → 9 CSFs.
    """

    @classmethod
    def _setup_params(cls):
        cls._tmpdir = tempfile.mkdtemp()
        cls._tmpfile = os.path.join(cls._tmpdir, "fcidump_4orb.dat")
        _write_4orb_fcidump(cls._tmpfile)
        cls.fcidump_path  = cls._tmpfile
        cls.actmo_start   = 0
        cls.actmo_end     = 3
        cls.max_seniority = 4


class TestEthreshFiltering(unittest.TestCase):
    """
    Verify that a non-zero Ethrsh filters out pairs with small energy
    improvement identically in both the original and parallel versions.
    """

    @classmethod
    def setUpClass(cls):
        cls._tmpdir  = tempfile.mkdtemp()
        cls._tmpfile = os.path.join(cls._tmpdir, "fcidump_4orb.dat")
        _write_4orb_fcidump(cls._tmpfile)

        _, Enuc, obt, tbt, orbene, nelec, obt_spatial = _load_system(cls._tmpfile)
        cls.list_CSF, cls.list_SOMO_DMO = CSFs(
            n_spatialmo=obt_spatial.shape[0],
            nelec=nelec, actmo_start=0, actmo_end=3, max_seniority=2,
        )
        list_act_orb = list(range(4))
        grouped = _build_grouped_ia_pairs(3, 0, orbene, tbt, list_act_orb)

        cls.orig_strict = select_ia_pairs_for_CSF_E0_with_sym_CSF(
            cls.list_CSF, cls.list_SOMO_DMO, grouped,
            Enuc, obt, tbt,
            l_include_ia_in_CAS=False, actmo_start=0, actmo_end=3,
            Ethrsh=1e-4, nparal=1,
        )
        cls.para_strict = select_ia_pairs_for_CSF_E0_with_sym_CSF_parallel(
            cls.list_CSF, cls.list_SOMO_DMO, grouped,
            Enuc, obt, tbt,
            l_include_ia_in_CAS=False, actmo_start=0, actmo_end=3,
            Ethrsh=1e-4, nparal=1,
        )
        cls.para2_strict = select_ia_pairs_for_CSF_E0_with_sym_CSF_parallel(
            cls.list_CSF, cls.list_SOMO_DMO, grouped,
            Enuc, obt, tbt,
            l_include_ia_in_CAS=False, actmo_start=0, actmo_end=3,
            Ethrsh=1e-4, nparal=2,
        )

    def test_filtered_ia_pairs_match_original(self):
        self.assertEqual(self.orig_strict[1], self.para_strict[1])

    def test_filtered_ia_pairs_parallel_match_serial(self):
        self.assertEqual(self.para_strict[1], self.para2_strict[1])

    def test_filtered_sym_vecs_match_original(self):
        for i, (ov, pv) in enumerate(
            zip(self.orig_strict[3], self.para_strict[3])
        ):
            self.assertTrue(np.allclose(ov, pv, atol=1e-12),
                            msg=f"sym_vec[{i}] filtered mismatch")


if __name__ == "__main__":
    unittest.main(verbosity=2)
