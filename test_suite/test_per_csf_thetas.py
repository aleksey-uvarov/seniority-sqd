"""
test_suite/test_per_csf_thetas.py
---------------------------------
Correctness tests for per_csf_thetas.py, the per-(CSF, i, a) rotation angles
behind ``--pair_amplitude_source en-csf``.

Fixture is H6/STO-3G loaded through main.load_molecular_data, so the tests
exercise the same Enuc/obt/tbt objects UCSFs_from_pair_amplitudes sees rather
than hand-built integrals -- same approach as test_en_amplitudes.py. H6 gives
a maximum seniority of 6, so psi_ref sits at Omega=6 and the Omega<=0 sector
is genuinely disconnected (rank 3), which is what exercises the donor tier.
"""

import os
import sys

import numpy as np
import pytest
from pyscf import gto, scf, ao2mo, tools

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

import per_csf_thetas as pct  # noqa: E402
import utilcsf as u  # noqa: E402
from main import CSFs, load_molecular_data, _pad_selection_rows  # noqa: E402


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
def h6_stretched(tmp_path_factory):
    """Strongly correlated H6 (3.0 A spacing): the HF reference's own first-order
    angles exceed pi/4, which is what the self-row cap exists for."""
    return _make_h6(tmp_path_factory, 3.0)


@pytest.fixture(scope="module")
def psi_ref(h6):
    return pct.build_seniority_reference_state(
        n_spatialmo=h6["norb"], nelec=h6["nelec"], actmo_start=0,
        actmo_end=h6["norb"] - 1, seniority=6,
        Enuc=h6["Enuc"], obt=h6["obt"], tbt=h6["tbt"], nparal=1, verbose=False)


def _csfs_at(h6, sen):
    return CSFs(h6["norb"], h6["nelec"], 0, h6["norb"] - 1, sen,
                l_pair_ex=False, l_single_spin_coupling=True, seniorities=[sen])[0]


# --------------------------------------------------------------------------
# 1. Phase convention -- the trap this whole module has to get right
# --------------------------------------------------------------------------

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


def test_theta_from_coefs_is_the_principal_branch():
    """cos(theta) > 0 always, and the relative sign of c1/c2 is preserved."""
    for c1, c2 in [(1.0, 0.5), (-1.0, 0.5), (1.0, -0.5), (-1.0, -0.5),
                   (1e-3, 7.0), (-2.0, -9.0)]:
        theta = pct.theta_from_coefs(c1, c2)
        assert -np.pi / 2 < theta < np.pi / 2
        assert np.cos(theta) > 0
        # tan(theta) reproduces the ratio the rotation is meant to realise
        assert np.tan(theta) == pytest.approx(c2 / c1, rel=1e-9)


# --------------------------------------------------------------------------
# 2. psi_ref
# --------------------------------------------------------------------------

def test_psi_ref_is_normalised_and_spans_all_spin_couplings(h6, psi_ref):
    state, info = psi_ref
    assert u.overlap_CSFs(state, state) == pytest.approx(1.0)
    # f(6) = C(6,3) - C(6,4) = 20 - 15 = 5 genealogical singlet couplings.
    assert info["ref_ncsf"] == 5
    assert info["ref_sen"] == 6


def test_psi_ref_is_variationally_below_every_single_coupling(h6, psi_ref):
    """The point of l_single_spin_coupling=False: the ground state of the full
    42-way (here 5-way) coupling space beats any one arbitrary prototype."""
    state, info = psi_ref
    for CSF in _csfs_at(h6, 6):
        diag = u.Helm_between_CSFs(h6["Enuc"], h6["obt"], h6["tbt"], CSF, CSF)
        assert info["E_ref"] <= diag + 1e-10


def test_psi_ref_is_orthogonal_to_lower_seniority_csfs(h6, psi_ref):
    state, _ = psi_ref
    for sen in (0, 2, 4):
        for CSF in _csfs_at(h6, sen)[:5]:
            assert u.overlap_CSFs(state, CSF) == pytest.approx(0.0, abs=1e-12)


# --------------------------------------------------------------------------
# 3. Rank screening is exactly Slater-Condon's own zero
# --------------------------------------------------------------------------

def test_rank_screening_agrees_with_exact_zero_coupling(h6, psi_ref):
    """rank_between > 2 must coincide with <psi_ref|H|Phi> being exactly 0.0.

    If these ever disagree the screen is silently discarding real couplings,
    which would look like an unexplained jump in the donor count.
    """
    state, _ = psi_ref
    occ_ref = pct.csf_spatial_occupation(state)
    seen_connected = seen_disconnected = False
    for sen in (0, 2, 4, 6):
        for CSF in _csfs_at(h6, sen)[:6]:
            occ = pct.csf_spatial_occupation(CSF)
            H = u.Helm_between_CSFs(h6["Enuc"], h6["obt"], h6["tbt"], state, CSF)
            if pct.rank_between(occ_ref, occ) > 2:
                assert H == 0.0
                seen_disconnected = True
            else:
                seen_connected = True
    assert seen_connected and seen_disconnected, "fixture must exercise both branches"


# --------------------------------------------------------------------------
# 4. Tier assignment end to end
# --------------------------------------------------------------------------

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


def test_theta_shape_aligns_with_the_selected_pairs(computed):
    """list_list_theta[i][k] must line up with list_list_genmat[i][k] or
    make_and_apply_U_matrix silently applies the wrong angle to the wrong pair."""
    _, list_list_ia, thetas, _, _ = computed
    assert len(thetas) == len(list_list_ia)
    for groups, row in zip(list_list_ia, thetas):
        assert len(groups) == len(row)


def test_every_theta_is_finite_and_in_the_principal_branch(computed):
    _, _, thetas, _, _ = computed
    flat = [t for row in thetas for t in row]
    assert flat
    assert all(np.isfinite(t) for t in flat)
    assert all(-np.pi / 2 < t < np.pi / 2 for t in flat)


def test_disconnected_seniorities_are_never_direct(computed):
    """With psi_ref at Omega=6, Omega=0 is rank 3 away, so H cannot couple them
    and no seniority-0 row may claim the `direct` tier."""
    _, _, _, _, rows = computed
    sen0 = [r for r in rows if r[0] == 0]
    assert sen0, "fixture must contain seniority-0 rows"
    assert all(r[8] != pct.TIER_DIRECT for r in sen0)
    assert all(r[4] == 0.0 and r[6] == 0.0 for r in sen0)


def test_connected_seniorities_produce_direct_rows(computed):
    _, _, _, summary, rows = computed
    assert summary[pct.TIER_DIRECT] > 0
    direct = [r for r in rows if r[8] == pct.TIER_DIRECT]
    assert all(r[0] in (2, 4) for r in direct)


def test_summary_counts_match_the_rows(computed):
    _, _, _, summary, rows = computed
    for tier in pct.TIERS:
        assert summary[tier] == sum(1 for r in rows if r[8] == tier)
    assert sum(summary[t] for t in pct.TIERS) == len(rows)


def test_tier_values_come_from_the_closed_set(computed):
    _, _, _, _, rows = computed
    assert {r[8] for r in rows} <= set(pct.TIERS)


def test_discarded_defaults_to_zero_theta(computed):
    """Default (supplement_en_by_mp2 omitted/False): a (CSF,i,a) with no direct
    signal and no donor either gets theta=0.0, not arctan(pool amplitude) --
    tagged `discarded`, distinct from `pool` (which means a pool-sourced value
    was actually used, see test_supplement_en_by_mp2_restores_the_old_fallback
    below). psi_ref has no opinion on this pair, so don't rotate -- see
    compute_per_csf_thetas' docstring for why substituting MP2's answer isn't
    physically motivated."""
    _, _, _, summary, rows = computed
    discarded_rows = [r for r in rows if r[8] == pct.TIER_DISCARDED]
    assert summary[pct.TIER_DISCARDED] > 0, "fixture must exercise the discarded tier"
    assert all(r[3] == 0.0 for r in discarded_rows)


def test_supplement_en_by_mp2_restores_the_old_fallback(h6, psi_ref):
    """--supplement_en_by_mp2 opts back into arctan(pool amplitude) for pool
    rows, reproducing pre-existing runs that relied on it."""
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

    _, summary, rows = pct.compute_per_csf_thetas(
        list_CSF=list_CSF, list_list_ia=list_list_ia, psi_ref=state, ref_info=info,
        Enuc=h6["Enuc"], obt=h6["obt"], tbt=h6["tbt"],
        n_spatialmo=h6["norb"], nelec=h6["nelec"], actmo_start=0,
        actmo_end=h6["norb"] - 1, pool_lookup=pool_lookup, nparal=1,
        want_rows=True, verbose=False, supplement_en_by_mp2=True)

    pool_rows = [r for r in rows if r[8] == pct.TIER_POOL]
    assert summary[pct.TIER_POOL] > 0, "fixture must exercise the pool tier"
    for r in pool_rows:
        i, a, theta = r[1], r[2], r[3]
        assert theta == pytest.approx(float(np.arctan(pool_lookup[(i, a)])), rel=1e-9)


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


def test_rows_are_fifteen_fields(computed):
    _, _, _, _, rows = computed
    assert all(len(r) == 15 for r in rows)


def test_rejects_grouped_pairs(h6, psi_ref):
    """en-csf assumes l_no_groupping=True; a 2-pair group needs an aggregation
    rule for theta that does not exist, so it must fail loudly."""
    state, info = psi_ref
    CSF = _csfs_at(h6, 2)[0]
    with pytest.raises(ValueError, match="l_no_groupping"):
        pct.compute_per_csf_thetas(
            list_CSF=[CSF], list_list_ia=[[[[2, 4], [3, 5]]]], psi_ref=state,
            ref_info=info, Enuc=h6["Enuc"], obt=h6["obt"], tbt=h6["tbt"],
            n_spatialmo=h6["norb"], nelec=h6["nelec"], actmo_start=0,
            actmo_end=h6["norb"] - 1, pool_lookup={}, nparal=1, verbose=False)


# --------------------------------------------------------------------------
# 5. Donor aggregation and shared helpers
# --------------------------------------------------------------------------

def test_donor_theta_is_the_c1_weighted_mean():
    table = {(0, 3): [(0.2, 1.0), (0.8, 3.0)]}
    assert pct.donor_theta(table, 0, 3) == pytest.approx((0.2 * 1 + 0.8 * 3) / 4)
    assert pct.donor_theta(table, 1, 4) is None


def test_donor_theta_falls_back_to_plain_mean_on_zero_weights():
    table = {(0, 3): [(0.2, 0.0), (0.8, 0.0)]}
    assert pct.donor_theta(table, 0, 3) == pytest.approx(0.5)


def test_combine_duplicate_dets_merges_and_preserves_the_state(h6):
    """LC_CSFs concatenates without merging, so psi_ref would otherwise carry
    many times the determinants it needs -- and Helm_between_LCSDs is an
    unfiltered O(n_bra * n_ket) double loop, so the cost is quadratic in that.

    Uses the multi-spin-coupling set (l_single_spin_coupling=False), which is
    exactly what build_seniority_reference_state combines: all 5 couplings at
    seniority 6 share one orbital-occupation pattern, hence one determinant
    set, so concatenating them is 5x redundant.
    """
    csfs, _ = u.generate_CASCI_space(
        h6["norb"], h6["nelec"], h6["norb"], h6["nelec"], 0, [6],
        l_pair_ex=False, l_single_spin_coupling=False, debug=False)
    assert len(csfs) == 5

    coefs = np.ones(len(csfs)) / np.sqrt(len(csfs))
    raw = u.LC_CSFs(csfs, coefs)
    combined = pct.combine_duplicate_dets(raw)

    # Determinants are now unique ...
    assert len(combined[0]) == len(set(combined[1]))
    # ... and there were real duplicates to remove.
    assert len(combined[0]) < len(raw[0])
    # ... and the state itself is unchanged (overlap_LCSD sums over duplicate
    # index matches, so the raw and merged forms must agree exactly).
    assert u.overlap_CSFs(combined, combined) == pytest.approx(
        u.overlap_CSFs(raw, raw), rel=1e-12)


def test_max_attainable_seniority_matches_generate_casci_space():
    # N_SOMO_max = min(2*nactorb - nelact, nelact)
    assert pct.max_attainable_seniority(10, 10) == 10
    assert pct.max_attainable_seniority(6, 6) == 6
    assert pct.max_attainable_seniority(6, 4) == 4
    assert pct.max_attainable_seniority(6, 10) == 2


def test_connected_donor_seniorities_are_rank_one_and_two():
    # Bidirectional: seniority_coupling_possible is abs(ref_sen - sen) <= 4
    # with no assumption about which side ref_sen sits on, so donors come
    # from BOTH ref_sen -2/-4 and ref_sen +2/+4 (clipped at 0). ref_sen=10
    # (a seniority-Omega_max reference, e.g. Fe2S2) has no realisable +2/+4
    # sector, so it still reduces to the downward-only pairs previously
    # hard-coded here -- this only changes behavior for a LOW-seniority
    # reference (e.g. the literal-HF ref_sen=0 case, see
    # build_hf_reference_state), which used to get an empty donor list and
    # is exactly the bug this generalisation fixes.
    assert pct.connected_donor_seniorities(10) == [6, 8, 12, 14]
    assert pct.connected_donor_seniorities(2) == [0, 4, 6]
    assert pct.connected_donor_seniorities(0) == [2, 4]


# --------------------------------------------------------------------------
# 6. Shared 15-field schema across sources
# --------------------------------------------------------------------------

def test_pad_selection_rows_emits_the_same_width_as_en_csf(h6):
    """mp2/en/avo must produce the same 15-field rows en-csf does, or CSVs
    from different conditions cannot be concatenated (the stated purpose of
    the export)."""
    CSF = _csfs_at(h6, 2)[0]
    occ = pct.csf_spatial_occupation(CSF)
    rows = _pad_selection_rows([CSF], [[[[2, 4]]]], [[0.35]], "pool")
    assert len(rows) == 1 and len(rows[0]) == 15
    assert rows[0][8] == "pool"
    assert rows[0][4:8] == (None, None, None, None)
    assert rows[0][9:13] == (None, None, None, None)
    assert rows[0][13] == pct.occ_string(occ)
    expect_ia = pct.pair_is_applicable(occ, 2, 4)
    assert (rows[0][14] is not None) == expect_ia


# --------------------------------------------------------------------------
# 5. psi_ref's own row: theta = clip_to_quarter_pi(c2)
# --------------------------------------------------------------------------

def test_clip_to_quarter_pi():
    cap = 0.25 * np.pi
    assert pct.clip_to_quarter_pi(0.3) == pytest.approx(0.3)
    assert pct.clip_to_quarter_pi(-0.3) == pytest.approx(-0.3)
    assert pct.clip_to_quarter_pi(1.37) == pytest.approx(cap)
    assert pct.clip_to_quarter_pi(-2.08) == pytest.approx(-cap)
    assert pct.clip_to_quarter_pi(1e9) == pytest.approx(cap)      # unbounded raw ratio
    assert pct.THETA_CAP == pytest.approx(cap)


@pytest.fixture(scope="module")
def sen0_self_row(h6_stretched):
    """compute_per_csf_thetas with psi_ref = the sampled HF CSF (seniority 0)."""
    h = h6_stretched
    psi, info = pct.build_seniority_reference_state(
        h["norb"], h["nelec"], 0, h["norb"] - 1, 0, h["Enuc"], h["obt"], h["tbt"],
        nparal=1, verbose=False)
    CSF = CSFs(h["norb"], h["nelec"], 0, h["norb"] - 1, 0,
               l_pair_ex=False, l_single_spin_coupling=True, seniorities=[0])[0][0]
    occ = pct.csf_spatial_occupation(CSF)
    pool, groups = {}, []
    for i in range(h["norb"]):
        for a in range(i + 1, h["norb"]):
            pool[(i, a)] = 0.0
            if pct.pair_is_applicable(occ, i, a):
                groups.append([[i, a]])
    thetas, summary, rows = pct.compute_per_csf_thetas(
        [CSF], [groups], psi, info, h["Enuc"], h["obt"], h["tbt"], h["norb"], h["nelec"],
        0, h["norb"] - 1, pool, nparal=1, want_rows=True, verbose=False)
    return psi, info, CSF, pool, thetas[0], rows, h


def test_self_row_is_direct_and_capped_at_quarter_pi(sen0_self_row):
    _psi, _info, _CSF, _pool, thetas, rows, _h = sen0_self_row
    c2s = [r[6] for r in rows]
    assert max(abs(c) for c in c2s) > 0.25 * np.pi, "fixture must exercise the cap"
    assert all(r[8] == pct.TIER_DIRECT for r in rows)            # tier unchanged: still 'direct'
    assert all(abs(t) <= 0.25 * np.pi + 1e-15 for t in thetas)
    for th, c2 in zip(thetas, c2s):
        assert th == pytest.approx(pct.clip_to_quarter_pi(c2))   # theta IS the clip of the exported c2
        assert np.sign(th) == np.sign(c2)


def test_self_row_agrees_with_the_seeded_donor_entry(sen0_self_row):
    """The same (psi_ref, i, a) must carry one value, not a raw one in its own row and a
    clipped one in the donor pool."""
    psi, _info, CSF, pool, thetas, rows, _h = sen0_self_row
    table = {}
    n = pct._seed_donor_table_with_psi_ref(table, psi, sorted(pool))
    assert n == len(rows)
    for (i, a), th in zip([(r[1], r[2]) for r in rows], thetas):
        assert pct.donor_theta(table, i, a) == pytest.approx(th)


def test_uncapped_self_row_would_have_exceeded_the_cap(sen0_self_row):
    """Guards the guard: without clip_to_quarter_pi the raw c2 is outside the cap here."""
    _psi, _info, _CSF, _pool, thetas, rows, _h = sen0_self_row
    assert any(abs(r[6]) > abs(t) + 1e-9 for r, t in zip(rows, thetas))


# --------------------------------------------------------------------------
# 5b. angle_cap (main.py --en_csf_angle_cap_magnitude)
# --------------------------------------------------------------------------

def test_clip_angle():
    assert pct.clip_angle(0.3, np.pi / 6) == 0.3
    assert pct.clip_angle(-1.37, np.pi / 6) == -np.pi / 6
    assert pct.clip_angle(1.37, pct.THETA_CAP) == pct.clip_to_quarter_pi(1.37)


def _computed_with_cap(h6, psi_ref, computed, angle_cap):
    state, info = psi_ref
    list_CSF, list_list_ia, _, _, _ = computed
    return pct.compute_per_csf_thetas(
        list_CSF=list_CSF, list_list_ia=list_list_ia, psi_ref=state, ref_info=info,
        Enuc=h6["Enuc"], obt=h6["obt"], tbt=h6["tbt"], n_spatialmo=h6["norb"], nelec=h6["nelec"], actmo_start=0,
        actmo_end=h6["norb"] - 1, pool_lookup={(i, a): 0.05 for i in range(h6["norb"]) for a in range(i + 1, h6["norb"])},
        nparal=1, verbose=False, angle_cap=angle_cap)


def test_default_angle_cap_is_theta_cap_exactly(h6, psi_ref, computed):
    _, _, thetas, summary, _ = computed
    explicit, explicit_summary, _ = _computed_with_cap(h6, psi_ref, computed, pct.THETA_CAP)
    assert explicit == thetas and explicit_summary == summary


def test_angle_cap_clips_every_returned_angle_after_the_donor_mean(h6, psi_ref, computed):
    """psi_ref at Omega_max seeds no donor entry, so at pi/6 every angle is the pi/4 run's clipped at pi/6, and the summary
    counts the angles above pi/6."""
    _, _, thetas, _, _ = computed
    capped, capped_summary, _ = _computed_with_cap(h6, psi_ref, computed, np.pi / 6)
    assert capped == [[pct.clip_angle(t, np.pi / 6) for t in row] for row in thetas]
    assert capped_summary["capped"] == sum(abs(t) > np.pi / 6 for row in thetas for t in row) > 0


@pytest.mark.parametrize("cap", [np.pi / 6, np.pi / 3])
def test_self_row_and_seeded_donor_entries_take_the_given_cap(sen0_self_row, cap):
    """psi_ref's own row is clip_angle(c2, cap), and its seeded donor entries carry the same value (cap above pi/4 too)."""
    psi, info, CSF, pool, _, rows, h = sen0_self_row
    thetas, summary, _ = pct.compute_per_csf_thetas(
        [CSF], [[[[r[1], r[2]]] for r in rows]], psi, info, h["Enuc"], h["obt"], h["tbt"], h["norb"], h["nelec"],
        0, h["norb"] - 1, pool, nparal=1, verbose=False, angle_cap=cap)
    c2s = [r[6] for r in rows]
    assert thetas[0] == [pct.clip_angle(c2, cap) for c2 in c2s]
    assert summary["capped"] == sum(abs(c2) > cap for c2 in c2s)
    table = {}
    pct._seed_donor_table_with_psi_ref(table, psi, sorted(pool), angle_cap=cap)
    for (i, a), th in zip([(r[1], r[2]) for r in rows], thetas[0]):
        assert pct.donor_theta(table, i, a) == pytest.approx(th)


def test_intruder_coefficients_read_the_denominator_sign():
    E_ref, h = -1.0, 0.1
    below, above = -1.5, -0.5                                   # E_x below E_ref is the intruder (E_ref - E_x > 0)
    c_below, c_above = h / (E_ref - below), h / (E_ref - above)
    assert pct.intruder_coefficients(c_below, h, c_above, h) == "c1"
    assert pct.intruder_coefficients(-c_above, -h, -c_below, -h) == "c2"  # a negative coupling flips both signs
    assert pct.intruder_coefficients(c_below, h, c_below, h) == "c1 c2"
    assert pct.intruder_coefficients(0.0, h, None, None) == ""            # zeroed or padded: no denominator


def _intruder_by_energies(row, E_ref):
    (_sen, _i, _a, _theta, c1, _r1, c2, _r2, _tier, E_csf, E_csf_ia, _h1, _h2, _o1, _o2) = row
    return " ".join(name for name, c, E in (("c1", c1, E_csf), ("c2", c2, E_csf_ia))
                    if c not in (None, 0.0) and E is not None and E < E_ref)


@pytest.mark.parametrize("fixture", ["computed", "sen0_self_row"])
def test_intruder_flags_and_counts_match_the_energies(fixture, request, psi_ref):
    if fixture == "computed":
        _, _, _, summary, rows = request.getfixturevalue("computed")
        E_ref = psi_ref[1]["E_ref"]
    else:
        _psi, info, _CSF, _pool, _thetas, rows, _h = request.getfixturevalue("sen0_self_row")
        E_ref, summary = info["E_ref"], None
    for row in rows:
        assert pct.intruder_coefficients(row[4], row[11], row[6], row[12]) == _intruder_by_energies(row, E_ref)
    if summary is not None:
        assert summary["intruders_direct"] == sum(1 for r in rows if r[8] == pct.TIER_DIRECT and _intruder_by_energies(r, E_ref))
        assert "intruders_direct=" in pct.format_theta_summary(summary) and "intruders_donor=" in pct.format_theta_summary(summary)
    assert "intruders_direct=unrecorded" in pct.format_theta_summary(
        {pct.TIER_DIRECT: 1, pct.TIER_DONOR: 0, pct.TIER_POOL: 0, "ref_sen": 0, "ref_ndets": 1, "E_ref": -1.0})
