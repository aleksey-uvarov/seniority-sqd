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
    theta = arctan2(c2*sign(c1), |c1|). If this fails the energy columns are
    decorative rather than auditable.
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
            float(np.arctan2(c2 * np.sign(c1), abs(c1))), rel=1e-9)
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
# 6. --theta_selfref_rule: raw / cap / mp2 / e0 for psi_ref's own pairs
# --------------------------------------------------------------------------

def _selfref_run(fx, **kw):
    """compute_per_csf_thetas on the sen-0 self-row fixture with a nonzero MP2-like pool."""
    psi, info, CSF, pool, _t, _rows, h = fx
    pool = {k: 0.05 * (1 + k[0] + k[1]) for k in pool}
    occ = pct.csf_spatial_occupation(CSF)
    groups = [[[i, a]] for (i, a) in sorted(pool) if pct.pair_is_applicable(occ, i, a)]
    thetas, _s, rows = pct.compute_per_csf_thetas(
        [CSF], [groups], psi, info, h["Enuc"], h["obt"], h["tbt"], h["norb"], h["nelec"],
        0, h["norb"] - 1, pool, nparal=1, want_rows=True, verbose=False, **kw)
    return psi, pool, thetas[0], rows


def test_selfref_default_is_cap(sen0_self_row):
    _p, _pool, base, _r = _selfref_run(sen0_self_row)
    _p, _pool, cap, _r = _selfref_run(sen0_self_row, theta_selfref_rule="cap")
    assert base == cap                                            # exactly, not approximately


def test_selfref_raw_is_c2_and_matches_the_seed(sen0_self_row):
    psi, pool, th, rows = _selfref_run(sen0_self_row, theta_selfref_rule="raw")
    assert th == [r[6] for r in rows]
    table = {}
    pct._seed_donor_table_with_psi_ref(table, psi, sorted(pool), selfref_rule="raw")
    for r, t in zip(rows, th):
        assert pct.donor_theta(table, r[1], r[2]) == pytest.approx(t)


def test_selfref_mp2_is_the_pool_amplitude(sen0_self_row):
    _psi, pool, th, rows = _selfref_run(sen0_self_row, theta_selfref_rule="mp2")
    assert all(r[8] == pct.TIER_DIRECT for r in rows)
    assert th == [pool[(r[1], r[2])] for r in rows]


def test_selfref_e0_formula_and_guards(sen0_self_row):
    psi, info, CSF, _pool, _t, _rows, _h = sen0_self_row
    _p, _pool, base, base_rows = _selfref_run(sen0_self_row)
    E_ia_min = min(r[10] for r in base_rows)
    E_est = E_ia_min - 0.3
    _p, _pool, th, rows = _selfref_run(sen0_self_row, theta_selfref_rule="e0",
                                       theta_selfref_e0_estimate=E_est)
    for t, r in zip(th, rows):
        assert t == pytest.approx(np.arctan(r[12] / (E_est - r[10])))   # V / (E_est - E_phi')
        assert np.sign(t) == np.sign(r[12]) * -1                        # denominator negative
    with pytest.raises(ValueError, match="not below"):
        _selfref_run(sen0_self_row, theta_selfref_rule="e0", theta_selfref_e0_estimate=E_ia_min)
    with pytest.raises(ValueError, match="needs an e0 estimate"):
        _selfref_run(sen0_self_row, theta_selfref_rule="e0")


def test_selfref_seed_rule_only_changes_the_seed(sen0_self_row):
    psi, pool, th_iso, rows = _selfref_run(sen0_self_row, theta_selfref_rule="raw",
                                           theta_selfref_seed_rule="cap")
    assert th_iso == [r[6] for r in rows]                        # direct rows: raw
    assert any(abs(t) > 0.25 * np.pi for t in th_iso), "fixture must exercise the cap"
    # seeding rule is independent of the direct rows
    table = {}
    pct._seed_donor_table_with_psi_ref(table, psi, sorted(pool), selfref_rule="cap")
    assert all(abs(pct.donor_theta(table, r[1], r[2])) <= 0.25 * np.pi + 1e-15 for r in rows)


def test_selfref_theta_range_and_unknown_rule():
    with pytest.raises(ValueError, match="outside"):
        pct.selfref_theta("mp2", 0.1, 0.1, 0.0, 2.0, None)
    assert pct.selfref_theta("raw", 2.0, 0.1, 0.0, None, None) == 2.0    # raw is unbounded
    with pytest.raises(ValueError, match="unknown"):
        pct.selfref_theta("nope", 0.1, 0.1, 0.0, None, None)


def test_resolve_selfref_e0_estimate(sen0_self_row):
    psi = sen0_self_row[0]
    occ = pct.csf_spatial_occupation(psi)
    norb = len(occ)
    pairs = [(i, a) for i in range(norb) for a in range(i + 1, norb)]
    applicable = [pct.pair_is_applicable(occ, i, a) for i, a in pairs]
    assert any(applicable) and not all(applicable)
    ecorr = [-0.1 if ap else -0.02 for ap in applicable]           # virtual-virtual pairs must not count
    r = pct.resolve_selfref_e0_estimate
    assert r("hf_mp2", psi, -100.0, pairs, ecorr) == pytest.approx(-100.0 - 0.1 * sum(applicable))
    assert r("fci", e_fci=-101.0) == -101.0
    assert r("value:-99.5") == -99.5
    bad = [-1.0 if ap else -0.02 for ap in applicable]
    with pytest.raises(ValueError, match="placeholder"):
        r("hf_mp2", psi, -100.0, pairs, bad)
    with pytest.raises(ValueError, match="bad"):
        r("mp2")
