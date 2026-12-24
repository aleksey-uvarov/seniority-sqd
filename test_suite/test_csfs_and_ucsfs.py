"""CSF generation, EN-CSF angles, pair selection and UCSF construction.

Each test compares against an independent route (closed-form CSF counts, PySCF RHF, dense diagonalization,
an explicit Slater-Condon build) or guards a ledger defect that changed states silently (R-40 pair sign).
"""
import os
import tempfile
import unittest
from math import comb

import numpy as np
import pyscf
import pyscf.tools.fcidump
import pytest
import scipy.sparse as sp
from pyscf import ao2mo, gto, scf, tools

import main
import per_csf_thetas
import per_csf_thetas as pct
import psi0_referenced_angles
import ucsf_pair_excitation_orders as orders
import utilcsf
import utilcsf as u
from main import CSFs, fcidump_to_utilcsf, load_molecular_data, seniority
from select_ia_pairs_parallel import (
    lowest_eigenpair,
    order_by_improvement,
    select_ia_pairs_for_CSF_E0_with_sym_CSF_parallel,
)
from utilcsf import (
    build_closed_shell_onvec,
    group_mp2_amplitudes,
    Helm_between_SDs,
    obt_phys_spatial_to_spin,
    prepare_en_amplitudes_actmo,
    prepare_mp2_amplitudes_actmo,
    remove_mp2_amplitudes,
    select_ia_pairs_for_CSF_E0_with_sym_CSF,
    sort_mp2_amplitudes,
    tbt_phys_spatial_to_spin,
)
from utils_ferm import get_on_idx
from utils_sample_reallocation_optimized import InterleavedDeterminantVector


# --- CSF counts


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


def count_by_seniority(list_csf: list) -> dict:
    """Return {seniority: count} for a list of CSFs."""
    counts: dict = {}
    for csf in list_csf:
        sen = seniority(csf[0][0])
        counts[sen] = counts.get(sen, 0) + 1
    return counts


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

    def test_10orb_10elec(self):
        # 1 + C(10,2)*1 + C(10,4)*2 = 1 + 45 + 420 = 466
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


class TestSingleSpinCoupling(unittest.TestCase):
    """l_single_spin_coupling=True must reproduce exactly what the historical
    generate-everything-then-filter-by-unique-SOMO/DMO approach used to keep,
    without ever materializing the discarded genealogical spin-coupling
    prototypes (f(s)-1 out of every f(s) generated per SOMO/DMO pattern)."""

    @staticmethod
    def _dedupe_by_somo_dmo(list_csf, list_somo_dmo):
        """Reproduce main.py's old unique_somo_dmo_sets post-hoc filter."""
        seen = set()
        kept_csf, kept_somo_dmo = [], []
        for csf, somo_dmo in zip(list_csf, list_somo_dmo):
            key = (somo_dmo[0], somo_dmo[1])
            if key not in seen:
                seen.add(key)
                kept_csf.append(csf)
                kept_somo_dmo.append(somo_dmo)
        return kept_csf, kept_somo_dmo

    def test_count_matches_C_nactorb_s(self):
        """count(s) with l_single_spin_coupling=True is exactly C(nactorb, s),
        i.e. f(s) forced to 1, for a spread of seniorities including 10."""
        cases = [
            (8, 8, 0, 7, 4),
            (10, 10, 0, 9, 6),
            (10, 10, 0, 9, 10),
            (12, 10, 0, 11, 10),
        ]
        for n_spatialmo, nelec, actmo_start, actmo_end, s in cases:
            nactorb = actmo_end - actmo_start + 1
            with self.subTest(nactorb=nactorb, s=s):
                list_csf, _ = CSFs(n_spatialmo=n_spatialmo, nelec=nelec,
                                   actmo_start=actmo_start, actmo_end=actmo_end,
                                   max_seniority=s, seniorities=[s],
                                   l_single_spin_coupling=True)
                self.assertEqual(len(list_csf), comb(nactorb, s))


# --- Pair-excitation sign (R-40)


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


def test_forward_move_keeps_the_sign():
    # Same CSF; the pair (3, 2) moves the doubly occupied orbital 3 into the empty orbital 2.
    dets = [occupation([0, 3], [1, 3]), occupation([1, 3], [0, 3])]
    coef = [1 / np.sqrt(2), 1 / np.sqrt(2)]
    np.testing.assert_allclose(excited_coefficients(dets, coef, [3, 2]), np.array(coef))


# --- Epstein-Nesbet amplitudes


@pytest.fixture(scope="module")
def h4_chain(tmp_path_factory):
    """Closed-shell H4/STO-3G RHF: 2 occupied + 2 virtual spatial orbitals,
    with real (nonzero) two-electron coupling among all four -- enough
    structure to exercise occ-virt pairs alongside the occ-occ/virt-virt
    pairs EN must reject."""
    mol = gto.M(atom="H 0 0 0; H 0 0 1.0; H 0 0 2.0; H 0 0 3.0",
                basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run()
    norb = mf.mo_coeff.shape[1]
    h1 = mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff
    h2 = ao2mo.kernel(mol, mf.mo_coeff)
    tmpdir = tmp_path_factory.mktemp("h4")
    path = str(tmpdir / "h4_test")
    tools.fcidump.from_integrals(path, h1, h2, norb, mol.nelectron,
                                  nuc=mf.energy_nuc(), ms=0)
    sidecar = path + "_mo_energy.npy"
    np.save(sidecar, mf.mo_energy)
    return {"path": path, "sidecar": sidecar, "e_tot": mf.e_tot}


@pytest.fixture(scope="module")
def h4_integrals(h4_chain):
    """Load exactly the way main.py's pipeline does, so the test exercises
    the real Enuc/obt/tbt/onvec_ref that UCSFs_from_pair_amplitudes/ucsfs_from_avo see."""
    _, Enuc, obt, tbt, orbene, nelec, obt_spatial = load_molecular_data(
        h4_chain["path"], mo_energy_file=h4_chain["sidecar"], orbene_source="sidecar")
    norb = obt_spatial.shape[0]
    onvec_ref = build_closed_shell_onvec(norb, nelec)
    return {"Enuc": Enuc, "obt": obt, "tbt": tbt, "orbene": orbene,
            "nelec": nelec, "norb": norb, "onvec_ref": onvec_ref}


def test_en_reference_energy_matches_pyscf_rhf(h4_chain, h4_integrals):
    E_ref = Helm_between_SDs(h4_integrals["Enuc"], h4_integrals["obt"], h4_integrals["tbt"],
                              h4_integrals["onvec_ref"], h4_integrals["onvec_ref"], lrdm=False)
    assert E_ref == pytest.approx(h4_chain["e_tot"], abs=1e-8)


def test_en_amplitude_matches_manual_slater_condon_construction(h4_integrals):
    """Recompute prepare_en_amplitudes_actmo's (0,2) pair amplitude directly
    from Helm_between_SDs, independent of trusting the wrapper's own
    numerator/denominator bookkeeping, plus a Hermiticity check on H_ia."""
    Enuc, obt, tbt = h4_integrals["Enuc"], h4_integrals["obt"], h4_integrals["tbt"]
    onvec_ref = h4_integrals["onvec_ref"]
    i, a = 0, 2

    onvec_ia = onvec_ref.copy()
    onvec_ia[2*i], onvec_ia[2*i+1] = 0.0, 0.0
    onvec_ia[2*a], onvec_ia[2*a+1] = 1.0, 1.0

    E_ref = Helm_between_SDs(Enuc, obt, tbt, onvec_ref, onvec_ref, lrdm=False)
    E_ia = Helm_between_SDs(Enuc, obt, tbt, onvec_ia, onvec_ia, lrdm=False)
    H_ia = Helm_between_SDs(Enuc, obt, tbt, onvec_ref, onvec_ia, lrdm=False)
    H_ai = Helm_between_SDs(Enuc, obt, tbt, onvec_ia, onvec_ref, lrdm=False)
    assert H_ia == pytest.approx(H_ai)  # Hermiticity of a real Hamiltonian

    expected_ampld = H_ia / (E_ref - E_ia)
    expected_Ecorr = H_ia * expected_ampld

    en_ampld, en_Ecorr, en_pairs = prepare_en_amplitudes_actmo(
        hole_upbound=h4_integrals["norb"] - 1, part_lowbound=0,
        Enuc=Enuc, obt=obt, tbt=tbt, onvec_ref=onvec_ref, l_no_sym=True)
    k = en_pairs.index([i, a])
    assert en_ampld[k] == pytest.approx(expected_ampld)
    assert en_Ecorr[k] == pytest.approx(expected_Ecorr)


# --- EN-CSF angles


def _make_h6(tmp_path_factory, spacing):
    mol = gto.M(atom="; ".join(f"H 0 0 {spacing * k}" for k in range(6)),
                basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run()
    norb = mf.mo_coeff.shape[1]
    h1 = mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff
    h2 = ao2mo.kernel(mol, mf.mo_coeff)
    path = str(tmp_path_factory.mktemp("h6") / "h6")
    tools.fcidump.from_integrals(path, h1, h2, norb, mol.nelectron,
                                 nuc=mf.energy_nuc(), ms=0)
    np.save(path + "_mo_energy.npy", mf.mo_energy)

    _, Enuc, obt, tbt, orbene, nelec, obt_spatial = load_molecular_data(
        path, mo_energy_file=path + "_mo_energy.npy", orbene_source="sidecar")
    return {"path": path, "Enuc": Enuc, "obt": obt, "tbt": tbt, "orbene": orbene,
            "nelec": nelec, "norb": obt_spatial.shape[0]}


@pytest.fixture(scope="module")
def h6(tmp_path_factory):
    return _make_h6(tmp_path_factory, 1.2)


@pytest.fixture(scope="module")
def psi_ref(h6):
    return pct.build_seniority_reference_state(
        n_spatialmo=h6["norb"], nelec=h6["nelec"], actmo_start=0,
        actmo_end=h6["norb"] - 1, seniority=6,
        Enuc=h6["Enuc"], obt=h6["obt"], tbt=h6["tbt"], nparal=1, verbose=False)


def _csfs_at(h6, sen):
    return CSFs(h6["norb"], h6["nelec"], 0, h6["norb"] - 1, sen,
                l_pair_ex=False, l_single_spin_coupling=True, seniorities=[sen])[0]


@pytest.mark.parametrize("theta", [0.3, -0.7, 1.1, -1.4])
def test_pair_excitation_matches_the_rotation_the_code_applies(h6, theta):
    """exp(theta*T)|Phi> == cos(theta)|Phi> + sin(theta)|Phi^(ia)>.

    theta's SIGN is only meaningful if c2 is computed against the same
    Phi^(ia) that the generator matrix rotates onto. If csf_pair_excitation
    ever picks up the opposite phase, roughly half the angles silently flip
    sign and it reads as noise rather than as a bug -- so pin it here.
    """
    CSF = _csfs_at(h6, 2)[0]
    occ = pct.csf_spatial_occupation(CSF)
    pairs = [(i, a) for i in range(h6["norb"]) for a in range(h6["norb"])
             if pct.pair_is_applicable(occ, i, a)]
    assert pairs, "fixture must offer at least one applicable pair"
    i, a = pairs[0]

    CSF_ia = pct.csf_pair_excitation(CSF, i, a)
    UCSF, _, _, _, _ = u.prepare_UCSF_for_one_CSF(CSF, [[[i, a]]], [theta], False)

    assert u.overlap_CSFs(UCSF, CSF) == pytest.approx(np.cos(theta), abs=1e-10)
    assert u.overlap_CSFs(UCSF, CSF_ia) == pytest.approx(np.sin(theta), abs=1e-10)


def test_psi_ref_is_variationally_below_every_single_coupling(h6, psi_ref):
    """The point of l_single_spin_coupling=False: the ground state of the full
    42-way (here 5-way) coupling space beats any one arbitrary prototype."""
    state, info = psi_ref
    for CSF in _csfs_at(h6, 6):
        diag = u.Helm_between_CSFs(h6["Enuc"], h6["obt"], h6["tbt"], CSF, CSF)
        assert info["E_ref"] <= diag + 1e-10


@pytest.fixture(scope="module")
def computed(h6, psi_ref):
    state, info = psi_ref
    list_CSF = CSFs(h6["norb"], h6["nelec"], 0, h6["norb"] - 1, 6,
                    l_pair_ex=False, l_single_spin_coupling=True,
                    seniorities=[0, 2, 4, 6])[0]
    pool_lookup = {}
    list_list_ia = []
    for CSF in list_CSF:
        occ = pct.csf_spatial_occupation(CSF)
        groups = []
        for i in range(h6["norb"]):
            for a in range(i + 1, h6["norb"]):
                pool_lookup[(i, a)] = 0.05
                if pct.pair_is_applicable(occ, i, a):
                    groups.append([[i, a]])
        list_list_ia.append(groups)

    thetas, summary, rows = pct.compute_per_csf_thetas(
        list_CSF=list_CSF, list_list_ia=list_list_ia, psi_ref=state, ref_info=info,
        Enuc=h6["Enuc"], obt=h6["obt"], tbt=h6["tbt"],
        n_spatialmo=h6["norb"], nelec=h6["nelec"], actmo_start=0,
        actmo_end=h6["norb"] - 1, pool_lookup=pool_lookup, nparal=1,
        want_rows=True, verbose=False)
    return list_CSF, list_list_ia, thetas, summary, rows


def test_direct_rows_reproduce_theta_from_their_own_energies(computed, psi_ref):
    """The exported energies must be sufficient to re-derive theta offline.

    c1 = H_ref_csf/(E_ref - E_csf), c2 = H_ref_csf_ia/(E_ref - E_csf_ia),
    theta = clip_to_quarter_pi(arctan(c2/c1)) (every angle is
    capped at pi/4). If this fails the energy columns are decorative rather
    than auditable.
    """
    _, info = psi_ref
    _, _, _, _, rows = computed
    E_ref = info["E_ref"]
    checked = 0
    for (_sen, _i, _a, theta, c1, _c1_reason, c2, _c2_reason, tier,
         E_csf, E_csf_ia, H_ref_csf, H_ref_csf_ia,
         _occ_csf, _occ_csf_ia) in rows:
        if tier != pct.TIER_DIRECT:
            continue
        assert c1 == pytest.approx(H_ref_csf / (E_ref - E_csf), rel=1e-9)
        assert c2 == pytest.approx(H_ref_csf_ia / (E_ref - E_csf_ia), rel=1e-9)
        assert theta == pytest.approx(
            pct.clip_to_quarter_pi(float(np.arctan(c2 / c1))), rel=1e-9)
        checked += 1
    assert checked > 0


def test_donor_theta_is_the_c1_weighted_mean():
    table = {(0, 3): [(0.2, 1.0), (0.8, 3.0)]}
    assert pct.donor_theta(table, 0, 3) == pytest.approx((0.2 * 1 + 0.8 * 3) / 4)
    assert pct.donor_theta(table, 1, 4) is None


def _computed_with_cap(h6, psi_ref, computed, angle_cap):
    state, info = psi_ref
    list_CSF, list_list_ia, _, _, _ = computed
    return pct.compute_per_csf_thetas(
        list_CSF=list_CSF, list_list_ia=list_list_ia, psi_ref=state, ref_info=info,
        Enuc=h6["Enuc"], obt=h6["obt"], tbt=h6["tbt"], n_spatialmo=h6["norb"], nelec=h6["nelec"], actmo_start=0,
        actmo_end=h6["norb"] - 1, pool_lookup={(i, a): 0.05 for i in range(h6["norb"]) for a in range(i + 1, h6["norb"])},
        nparal=1, verbose=False, angle_cap=angle_cap)


def test_angle_cap_clips_every_returned_angle_after_the_donor_mean(h6, psi_ref, computed):
    """psi_ref at Omega_max seeds no donor entry, so at pi/6 every angle is the pi/4 run's clipped at pi/6, and the summary
    counts the angles above pi/6."""
    _, _, thetas, _, _ = computed
    capped, capped_summary, _ = _computed_with_cap(h6, psi_ref, computed, np.pi / 6)
    assert capped == [[pct.clip_angle(t, np.pi / 6) for t in row] for row in thetas]
    assert capped_summary["capped"] == sum(abs(t) > np.pi / 6 for row in thetas for t in row) > 0


# --- psi_0-referenced angles


@pytest.fixture(scope="module")
def h6_psi0_referenced_angles(tmp_path_factory):
    import main as M
    mol = gto.M(atom="; ".join(f"H 0 0 {1.4 * i}" for i in range(6)), basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run()
    path = str(tmp_path_factory.mktemp("h6_psi0_referenced_angles") / "h6_psi0_angles")
    tools.fcidump.from_integrals(path, mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff, ao2mo.kernel(mol, mf.mo_coeff), 6, 6,
                                 nuc=mf.energy_nuc(), ms=0)
    _, Enuc, obt, tbt, orbene, nelec, obt_spatial = M.load_molecular_data(path, orbene_source="diag_h1")
    list_CSF, list_SOMO_DMO = M.CSFs(6, nelec, 0, 5, 6, l_pair_ex=False, l_single_spin_coupling=True)
    ps = M.compute_pair_selection(list_CSF, list_SOMO_DMO, 0, 5, Enuc, obt, tbt, orbene, 0.0, 1,
                                  pair_amplitude_source="en-csf")
    psi_ref, ref_info = per_csf_thetas.build_seniority_reference_state(
        n_spatialmo=6, nelec=nelec, actmo_start=0, actmo_end=5, seniority=0, Enuc=Enuc, obt=obt, tbt=tbt, nparal=1,
        verbose=False)
    pool_lookup = {tuple(p): a for p, a in zip(ps["sorted_ia"], ps["sorted_ampld"])}
    return dict(path=path, Enuc=Enuc, obt=obt, tbt=tbt, nelec=nelec, ps=ps, psi_ref=psi_ref, ref_info=ref_info,
                pool_lookup=pool_lookup, uids=[f"ucsf_{k}" for k in range(len(list_CSF))])


def _thetas(h6_psi0_referenced_angles, **kwargs):
    kwargs.setdefault("list_CSF", h6_psi0_referenced_angles["ps"]["list_CSF"])
    kwargs.setdefault("list_list_ia", h6_psi0_referenced_angles["ps"]["list_list_ia"])
    return per_csf_thetas.compute_per_csf_thetas(
        Enuc=h6_psi0_referenced_angles["Enuc"], obt=h6_psi0_referenced_angles["obt"], tbt=h6_psi0_referenced_angles["tbt"], n_spatialmo=6, nelec=h6_psi0_referenced_angles["nelec"], actmo_start=0, actmo_end=5,
        pool_lookup=h6_psi0_referenced_angles["pool_lookup"], verbose=False, **{"nparal": 1, **kwargs})


def _builder(h6_psi0_referenced_angles, **kwargs):
    return psi0_referenced_angles.Psi0ReferencedUcsfBuilder(
        pair_selection=h6_psi0_referenced_angles["ps"], uids=h6_psi0_referenced_angles["uids"], Enuc=h6_psi0_referenced_angles["Enuc"], obt=h6_psi0_referenced_angles["obt"], tbt=h6_psi0_referenced_angles["tbt"], n_spatialmo=6,
        nelec=h6_psi0_referenced_angles["nelec"], actmo_start=0, actmo_end=5, fcidump_path=h6_psi0_referenced_angles["path"], verbose=False, **kwargs)


def _closed_shell_reference_residual(h6_psi0_referenced_angles, phase=True):
    """The closed-shell reference's residual on every determinant the angles (and the self-row seeding) ask for."""
    builder = _builder(h6_psi0_referenced_angles)
    pool_pairs = sorted(h6_psi0_referenced_angles["pool_lookup"])
    requests = builder._coupling_requests(list(range(len(h6_psi0_referenced_angles["uids"]))))
    # the canonical CSFs of the donor seniority sectors, which the fixed-reference donor table asks for
    for sen in per_csf_thetas.donor_seniorities_for((0,)):
        sector = per_csf_thetas.donor_csf_items(6, h6_psi0_referenced_angles["nelec"], 0, 5, sen, pool_pairs, remember=True)
        if sector is not None:
            requests.extend((CSF, pairs) for _tag, CSF, pairs in sector[1])
    requests.append((h6_psi0_referenced_angles["psi_ref"], pool_pairs))   # psi_ref's own rows seed the donor table
    needed = builder._needed_occupations(requests, (0,))
    from utils_sample_reallocation_optimized import pyci_to_interleaved_phase
    bag = np.asarray(h6_psi0_referenced_angles["psi_ref"][0], dtype=float)
    # psi_ref is +|HF> in the interleaved convention, i.e. D_HF |HF> in PyCI's: a self row's angle is clip(c2), which
    # flips with the reference's sign (H6's HF determinant has D = -1)
    psi0_pyci = pyci_to_interleaved_phase(bag) * np.asarray(h6_psi0_referenced_angles["psi_ref"][2], dtype=float)
    values = psi0_referenced_angles.pyci_residual_on_determinants(needed, bag, psi0_pyci, h6_psi0_referenced_angles["path"], h6_psi0_referenced_angles["nelec"])
    if phase:
        return InterleavedDeterminantVector.from_pyci(needed, values)
    return InterleavedDeterminantVector(needed, values, _token=InterleavedDeterminantVector._TOKEN)


def test_the_residual_path_reproduces_the_helm_path_exactly(h6_psi0_referenced_angles):
    helm_thetas, helm_summary, _ = _thetas(h6_psi0_referenced_angles, psi_ref=h6_psi0_referenced_angles["psi_ref"], ref_info=h6_psi0_referenced_angles["ref_info"])
    residual = _closed_shell_reference_residual(h6_psi0_referenced_angles)
    res_thetas, res_summary, _ = _thetas(h6_psi0_referenced_angles, psi_ref=h6_psi0_referenced_angles["psi_ref"],
                                         ref_info={**h6_psi0_referenced_angles["ref_info"], "reference_seniorities": (0,)},
                                         reference_residual=residual)
    assert res_thetas == helm_thetas
    res_summary.pop("reference_seniorities")
    assert res_summary == helm_summary
    assert helm_summary["direct"] > 0 and helm_summary["donor"] > 0


def test_without_the_phase_the_angles_change(h6_psi0_referenced_angles):
    helm_thetas, _, _ = _thetas(h6_psi0_referenced_angles, psi_ref=h6_psi0_referenced_angles["psi_ref"], ref_info=h6_psi0_referenced_angles["ref_info"])
    wrong, _, _ = _thetas(h6_psi0_referenced_angles, psi_ref=h6_psi0_referenced_angles["psi_ref"], ref_info={**h6_psi0_referenced_angles["ref_info"], "reference_seniorities": (0,)},
                          reference_residual=_closed_shell_reference_residual(h6_psi0_referenced_angles, phase=False))
    assert wrong != helm_thetas


# --- Pair selection, parallel against serial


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

    def test_parallel_ia_pairs_match_serial(self):
        self.assertEqual(
            self.para1_result[1], self.para2_result[1],
            msg="ia_pairs differ between nparal=1 and nparal=2",
        )

    def test_parallel_sym_vecs_match_serial(self):
        for i, (sv1, sv2) in enumerate(
            zip(self.para1_result[3], self.para2_result[3])
        ):
            self.assertTrue(
                np.allclose(sv1, sv2, atol=1e-12),
                msg=f"sym_CSF_vec[{i}] differs between nparal=1 and nparal=2",
            )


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


# --- Deterministic pair order


def test_noise_level_lowerings_are_ordered_by_pair_index():
    pairs = [[3, 7], [1, 9], [2, 8], [0, 5]]
    expected = [[3, 7], [0, 5], [1, 9], [2, 8]]
    assert order_by_improvement(pairs, [-0.5, -1e-13, 2e-13, -0.2]) == expected
    # swapping the two noise-level lowerings must not change the order
    assert order_by_improvement(pairs, [-0.5, 2e-13, -1e-13, -0.2]) == expected


def test_lowest_eigenpair_is_reproducible_on_the_sparse_path():
    a = sp.random(200, 200, density=0.05, random_state=1)
    h = ((a + a.T) / 2 + sp.diags(np.arange(200.0))).tocsr()
    e1, v1 = lowest_eigenpair(h)
    e2, v2 = lowest_eigenpair(h)
    assert e1 == e2 and np.array_equal(v1, v2)
    assert np.isclose(e1, np.linalg.eigvalsh(h.toarray())[0])


# --- Pair-excitation orders


SEEDED = {"uniform_random": 3}


@pytest.fixture(scope="module")
def h6_ucsf_pair_excitation_order(tmp_path_factory):
    mol = gto.M(atom="; ".join(f"H 0 0 {2.0 * k}" for k in range(6)), basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run()
    path = str(tmp_path_factory.mktemp("h6_ucsf_pair_excitation_order") / "h6_ucsf_pair_excitation_order")
    tools.fcidump.from_integrals(path, mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff, ao2mo.kernel(mol, mf.mo_coeff),
                                 mf.mo_coeff.shape[1], mol.nelectron, nuc=mf.energy_nuc(), ms=0)
    np.save(path + "_mo_energy.npy", mf.mo_energy)
    _, Enuc, obt, tbt, orbene, nelec, obt_spatial = main.load_molecular_data(
        path, mo_energy_file=path + "_mo_energy.npy", orbene_source="sidecar")
    norb = obt_spatial.shape[0]
    list_CSF, list_SOMO_DMO = main.CSFs(norb, nelec, 0, norb - 1, 6, l_pair_ex=False, l_single_spin_coupling=True)
    return dict(path=path, Enuc=Enuc, obt=obt, tbt=tbt, orbene=orbene, nelec=nelec, norb=norb, list_CSF=list_CSF,
                list_SOMO_DMO=list_SOMO_DMO)


def _selection(h6_ucsf_pair_excitation_order, order, orbene=None, psi_ref=None):
    return main.compute_pair_selection(h6_ucsf_pair_excitation_order["list_CSF"], h6_ucsf_pair_excitation_order["list_SOMO_DMO"], 0, h6_ucsf_pair_excitation_order["norb"] - 1, h6_ucsf_pair_excitation_order["Enuc"], h6_ucsf_pair_excitation_order["obt"], h6_ucsf_pair_excitation_order["tbt"],
                                       h6_ucsf_pair_excitation_order["orbene"] if orbene is None else orbene, 0.0, 1, excluded_mo=[],
                                       pair_amplitude_source="mp2", ucsf_pair_excitation_order=order,
                                       ucsf_pair_excitation_order_seed=SEEDED.get(order), fcidump_path=h6_ucsf_pair_excitation_order["path"],
                                       nelec=h6_ucsf_pair_excitation_order["nelec"], psi_ref=psi_ref)


def _helm_pool(h6_ucsf_pair_excitation_order):
    H = u.construct_Hmat_CSFs(h6_ucsf_pair_excitation_order["list_CSF"], h6_ucsf_pair_excitation_order["Enuc"], h6_ucsf_pair_excitation_order["obt"], h6_ucsf_pair_excitation_order["tbt"])
    return np.asarray(H.toarray() if hasattr(H, "toarray") else H)


def _key(pairs):
    return [tuple(map(tuple, g)) for g in pairs]


def test_pyci_couplings_equal_python_elements(h6_ucsf_pair_excitation_order):
    pool, diagonal = orders.state_couplings(h6_ucsf_pair_excitation_order["list_CSF"], h6_ucsf_pair_excitation_order["list_CSF"], h6_ucsf_pair_excitation_order["path"], h6_ucsf_pair_excitation_order["nelec"], max_row_determinants=7)
    expected = _helm_pool(h6_ucsf_pair_excitation_order) - h6_ucsf_pair_excitation_order["Enuc"] * np.eye(len(h6_ucsf_pair_excitation_order["list_CSF"]))
    assert np.abs(pool.toarray() - expected).max() < 1e-12
    assert np.abs(diagonal - np.diag(expected)).max() < 1e-12


def test_secular_lowerings_match_a_dense_solve_including_tiny_and_degenerate_cases():
    rng = np.random.default_rng(1)
    n = 9
    A = rng.standard_normal((n, n))
    H = (A + A.T) / 2
    H[0, :] = H[:, 0] = H[1, :] = H[:, 1] = 0.0
    H[0, 0] = H[1, 1] = -5.0          # a degenerate pair of low states
    E, X = np.linalg.eigh(H)
    hs = [rng.standard_normal(n), 1e-8 * rng.standard_normal(n), np.r_[np.zeros(2), rng.standard_normal(n - 2)]]
    eps = np.array([0.5, 2.0, -6.0])
    got = orders.secular_equation_lowerings(E, X, sp.csr_matrix(np.array(hs)), eps)
    for h, e, g in zip(hs, eps, got):
        border = np.zeros((n + 1, n + 1))
        border[:n, :n], border[n, :n], border[:n, n], border[n, n] = H, h, h, e
        exact = E[0] - np.linalg.eigvalsh(border)[0]
        # abs: the dense difference of two energies near -5 Ha is only good to a few ulps (1.8e-15 with OpenBLAS on Linux)
        assert g == pytest.approx(exact, rel=1e-9, abs=1e-14)


def test_fermi_order_runs_where_the_orbital_energies_do_not_ascend(h6_ucsf_pair_excitation_order):
    """A distance in orbital index: the order of every CSF's pairs is the same whatever the orbital energies (the refusal outside
    the HF frame was removed on 2026-11-19, by the owner's word)."""
    ordered = _selection(h6_ucsf_pair_excitation_order, "fermi_level_distance")
    reversed_frame = _selection(h6_ucsf_pair_excitation_order, "fermi_level_distance", orbene=np.asarray(h6_ucsf_pair_excitation_order["orbene"])[::-1].copy())
    assert [_key(pairs) for pairs in reversed_frame["list_list_ia"]] == [_key(pairs) for pairs in ordered["list_list_ia"]]


# --- Vectorized Slater-Condon diagonal


def occupation_bit_identical_speedups(alpha: list, beta: list, norb: int) -> np.ndarray:
    onvec = np.zeros(2 * norb)
    onvec[[2 * p for p in alpha]] = 1.0
    onvec[[2 * p + 1 for p in beta]] = 1.0
    return onvec


def test_vectorized_diagonal_equals_helm_between_sds_bit_for_bit():
    rng = np.random.default_rng(3)
    norb = 6
    obt = rng.standard_normal((2 * norb, 2 * norb))
    tbt = rng.standard_normal((2 * norb,) * 4)
    rows = np.array([occupation_bit_identical_speedups(sorted(rng.choice(norb, na, replace=False)), sorted(rng.choice(norb, nb, replace=False)), norb)
                     for na, nb in [(3, 3), (2, 4), (0, 0), (6, 6), (1, 0)] * 40])
    one_at_a_time = np.array([u.Helm_between_SDs(0.731, obt, tbt, row, row, lrdm=False) for row in rows])
    vectorized = u.energies_of_slater_determinants(0.731, obt, tbt, rows)
    assert np.array_equal(one_at_a_time.view(np.int64), vectorized.view(np.int64))


# --- UCSF states without full-space matrices


@pytest.fixture(scope="module")
def h6_review_fixes_dense_arrays_spin_line_and_caches(tmp_path_factory):
    mol = gto.M(atom="; ".join(f"H 0 0 {1.8 * k}" for k in range(6)), basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run()
    path = str(tmp_path_factory.mktemp("h6_review_fixes_dense_arrays_spin_line_and_caches") / "h6_review_fixes_dense_arrays_spin_line_and_caches")
    tools.fcidump.from_integrals(path, mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff, ao2mo.kernel(mol, mf.mo_coeff),
                                 mf.mo_coeff.shape[1], mol.nelectron, nuc=mf.energy_nuc(), ms=0)
    np.save(path + "_mo_energy.npy", mf.mo_energy)
    _, Enuc, obt, tbt, orbene, nelec, obt_spatial = main.load_molecular_data(
        path, mo_energy_file=path + "_mo_energy.npy", orbene_source="sidecar")
    norb = obt_spatial.shape[0]
    list_CSF, list_SOMO_DMO = main.CSFs(norb, nelec, 0, norb - 1, 2, l_pair_ex=False, l_single_spin_coupling=True)
    selection = main.compute_pair_selection(list_CSF, list_SOMO_DMO, 0, norb - 1, Enuc, obt, tbt, orbene, 0.0, 1, excluded_mo=[],
                                            pair_amplitude_source="mp2", ucsf_pair_excitation_order="fermi_level_distance",
                                            fcidump_path=path, nelec=nelec)
    return dict(path=path, nelec=nelec, norb=norb, selection=selection)


def test_make_uvec_full_builds_no_full_space_matrices_and_the_same_states(h6_review_fixes_dense_arrays_spin_line_and_caches):
    selection = h6_review_fixes_dense_arrays_spin_line_and_caches["selection"]
    rng = np.random.default_rng(1)
    thetas = [[float(rng.uniform(-0.7, 0.7)) for _ in groups] for groups in selection["list_list_ia"]]
    arguments = (selection["list_list_ia"], thetas, False, selection["list_list_genmat"], selection["start_end"],
                 [[v] for v in selection["sym_CSF_vec"]], selection["pair_ex_space"])
    assert sum(len(t) for t in thetas) > 10
    lean = utilcsf.make_Uvec_full(*arguments)
    full = utilcsf.make_Uvec_full(*arguments, build_full_space_matrices=True)
    assert lean[0] is None and lean[1] is None
    for lean_states, full_states in ((lean[2], full[2]), (lean[3], full[3])):
        assert len(lean_states) == len(full_states)
        for a_list, b_list in zip(lean_states, full_states):
            for a, b in zip(a_list, b_list):
                assert all(np.array_equal(np.asarray(x), np.asarray(y)) for x, y in zip(a, b))
    # the full-space matrices hold each state's rotated and unrotated vectors at its subspace's rows
    columns = sum(len(states) for states in full[3])
    assert full[0].shape == full[1].shape == (selection["start_end"][-1][-1], columns)
