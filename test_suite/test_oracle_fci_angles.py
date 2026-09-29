"""
test_suite/test_oracle_fci_angles.py
------------------------------------
Fast checks for oracle_fci_angles.py (``--oracle_fci_angles``).  The N2-scale
validation (sector sums, sign test on real FCI) lives in
study_amplitudes/oracle_fci_validation.py; these use a 6-orbital / 6-electron
toy so they run in seconds.
"""

import os
import sys

import numpy as np
import pytest

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

import oracle_fci_angles as O   # noqa: E402
import per_csf_thetas as P      # noqa: E402
import utilcsf as U             # noqa: E402
from csf_ucsf_cache import ucsf_cache_key   # noqa: E402

NORB, NELEC = 6, 6


def _csfs(sen, single_coupling=True):
    return U.generate_CASCI_space(NORB, NELEC, NORB, NELEC, 0, [sen], l_pair_ex=False,
                                  l_single_spin_coupling=single_coupling, debug=False)[0]


def _lookup_of(state):
    return {O._det_key(d): float(c) for d, c in zip(state[0], state[2])}


def _applicable(CSF):
    occ = P.csf_spatial_occupation(CSF)
    return [(i, a) for i in range(NORB) for a in range(i + 1, NORB)
            if P.pair_is_applicable(occ, i, a)]


# ---------------------------------------------------------------- theta rule

def test_theta_both_negligible_is_zero():
    assert O.theta_from_overlaps(1e-12, -1e-11) == 0.0


def test_theta_matches_arctan_ratio_and_keeps_relative_sign():
    for c1, c2 in [(0.7, 0.2), (-0.7, 0.2), (0.3, -0.9), (-0.3, -0.9)]:
        assert O.theta_from_overlaps(c1, c2) == pytest.approx(np.arctan(c2 / c1), abs=1e-14)


def test_theta_zero_c1_gives_plus_minus_half_pi_not_zero():
    # np.sign(0) = 0 would turn atan2(0, 0) into 0 and silently drop a large c2
    assert O.theta_from_overlaps(0.0, 0.4) == pytest.approx(0.5 * np.pi)
    assert O.theta_from_overlaps(0.0, -0.4) == pytest.approx(-0.5 * np.pi)


def test_cap_clips_to_quarter_pi():
    assert O.theta_from_overlaps(0.1, 0.9, cap=True) == pytest.approx(0.25 * np.pi)
    assert O.theta_from_overlaps(0.1, -0.9, cap=True) == pytest.approx(-0.25 * np.pi)
    assert O.theta_from_overlaps(0.9, 0.1, cap=True) == pytest.approx(np.arctan(0.1 / 0.9))


# ---------------------------------------------------------------- conventions

def test_interleaved_gauge_matches_pyci_helper():
    import pyscf.fci.cistring as cs
    from utils_sample_reallocation_optimized import pyci_to_interleaved_phase
    norb, na, nb = 5, 3, 2
    D = O.interleaved_gauge_signs(norb, na, nb)
    for ia, a in enumerate(cs.make_strings(range(norb), na)):
        for ib, b in enumerate(cs.make_strings(range(norb), nb)):
            occ = np.zeros(2 * norb)
            for k in range(norb):
                occ[2 * k], occ[2 * k + 1] = (int(a) >> k) & 1, (int(b) >> k) & 1
            assert D[ia, ib] == pyci_to_interleaved_phase(occ)[0]


def test_pair_excited_state_is_the_basis_state_with_the_same_sign():
    n = 0
    for sen in (0, 2, 4):
        for CSF in _csfs(sen)[:6]:
            for i, a in _applicable(CSF):
                x = O.pair_excited_state(CSF, i, a)
                y = P.csf_pair_excitation(CSF, i, a)
                dx = _lookup_of(x)
                ov = sum(c * dx.get(O._det_key(d), 0.0) for d, c in zip(y[0], y[2]))
                assert ov == pytest.approx(1.0, abs=1e-12)
                n += 1
    assert n > 20


def test_pair_excited_state_is_normalised_and_orthogonal_to_phi():
    CSF = _csfs(2)[0]
    i, a = _applicable(CSF)[0]
    x = O.pair_excited_state(CSF, i, a)
    assert U.overlap_CSFs(x, x) == pytest.approx(1.0, abs=1e-12)
    assert U.overlap_CSFs(x, CSF) == pytest.approx(0.0, abs=1e-12)


# ---------------------------------------------------------------- toy recovery

@pytest.mark.parametrize("t", [-1.3, -0.4, 0.1, 0.8, 1.4])
def test_oracle_recovers_a_known_rotation(t):
    for sen in (0, 2):
        CSF = _csfs(sen)[0]
        for (i, a) in _applicable(CSF)[:4]:
            state, *_ = U.prepare_UCSF_for_one_CSF(CSF, [[[i, a]]], [t], False)
            toy = _lookup_of(state)
            c1 = O.overlap_with_lookup(CSF, toy)
            c2 = O.overlap_with_lookup(O.pair_excited_state(CSF, i, a), toy)
            assert O.theta_from_overlaps(c1, c2) == pytest.approx(t, abs=1e-12)


def test_compute_oracle_thetas_variants_and_case_counts():
    csfs = _csfs(0) + _csfs(2)
    # list_list_ia layout: per CSF, a list of singleton groups [[i, a]]
    groups = [[[list(p)] for p in _applicable(c)[:3]] for c in csfs]
    # target: rotate the HF CSF by a known angle on its first pair only
    hf = csfs[0]
    i0, a0 = groups[0][0][0]
    target, *_ = U.prepare_UCSF_for_one_CSF(hf, [[[i0, a0]]], [1.2], False)
    lookup = _lookup_of(target)

    ll, summ, rows = O.compute_oracle_thetas(csfs, groups, lookup, "raw", -1.0, want_rows=True)
    assert ll[0][0] == pytest.approx(1.2, abs=1e-12)
    assert summ["oracle_cases"]["cap_fires"] >= 1
    assert len(rows) == sum(len(g) for g in groups)

    lc, *_ = O.compute_oracle_thetas(csfs, groups, lookup, "cap", -1.0)
    assert lc[0][0] == pytest.approx(0.25 * np.pi)
    lz, *_ = O.compute_oracle_thetas(csfs, groups, lookup, "zero", -1.0)
    assert all(t == 0.0 for th in lz for t in th)
    # every CSF other than HF has zero overlap with the toy target -> both negligible
    assert summ["oracle_cases"]["both_negligible"] > 0


def test_unknown_variant_raises():
    with pytest.raises(ValueError):
        O.compute_oracle_thetas([], [], {}, "bogus", 0.0)


# ---------------------------------------------------------------- joint

def _toy_space(npairs=3):
    CSF = _csfs(0)[0]
    pairs = _applicable(CSF)[:npairs]
    groups = [[list(p)] for p in pairs]
    _, _, space, _, genmats = U.prepare_UCSF_for_one_CSF(CSF, groups, [0.0] * len(pairs), False)
    ini = np.zeros(len(space)); ini[0] = 1.0
    return CSF, groups, space, genmats, ini


def test_apply_rotations_matches_pipeline_U():
    CSF, groups, space, genmats, ini = _toy_space(4)
    rng = np.random.default_rng(1)
    for _ in range(5):
        th = list(rng.uniform(-1.4, 1.4, size=len(genmats)))
        _, ref = U.make_and_apply_U_matrix(genmats, th, True, ini, False)
        assert O.apply_rotations(genmats, th, ini) == pytest.approx(ref, abs=1e-10)


def test_joint_never_worse_than_ratio_angles():
    CSF, groups, space, genmats, ini = _toy_space(3)
    # FCI := a fixed random state in the space, not reachable by ratio angles alone
    rng = np.random.default_rng(0)
    w = rng.normal(size=len(space)); w /= np.linalg.norm(w)
    lookup = {}
    for wk, s in zip(w, space):
        for d, c in zip(s[0], s[2]):
            lookup[O._det_key(d)] = lookup.get(O._det_key(d), 0.0) + wk * float(c)
    th0 = [0.1] * len(genmats)
    out, report = O.joint_optimize_thetas([CSF], [groups], [space], [genmats], [ini], [th0],
                                          lookup, verbose=False)
    assert report[0][2] > report[0][1]      # strictly improves from a poor start
    _, vec = U.make_and_apply_U_matrix(genmats, out[0], True, ini, False)
    b = np.array([O.overlap_with_lookup(s, lookup) for s in space])
    assert float(b @ vec) ** 2 == pytest.approx(report[0][2], abs=1e-10)


def test_joint_leaves_a_csf_with_no_fci_weight_alone():
    CSF, groups, space, genmats, ini = _toy_space(3)
    out, report = O.joint_optimize_thetas([CSF], [groups], [space], [genmats], [ini],
                                          [[0.3, -0.2, 0.1]], {}, verbose=False)
    assert out[0] == [0.3, -0.2, 0.1]


# ---------------------------------------------------------------- cache key

def _key(**kw):
    csf_fields = {"seniority_spec": ["max", 6], "lowest_mo_csf": 0, "highest_mo_csf": 9,
                  "molecule_fingerprint": "x"}
    return ucsf_cache_key(csf_fields=csf_fields, orbene_source="diag_h1",
                          mo_energy_fingerprint=None, lowest_mo_ucsf=0, highest_mo_ucsf=9,
                          mp2_ampld_thrsh=0.0, avo=False, pair_amplitude_source="en-csf",
                          theta_ref_seniority=0, **kw)


def test_cache_key_unchanged_when_oracle_off_and_distinct_per_variant():
    base_key, base_fields = _key()
    assert "oracle_fci_angles" not in base_fields
    assert _key(oracle_fci_angles=None)[0] == base_key
    keys = {v: _key(oracle_fci_angles=v)[0] for v in O.ORACLE_VARIANTS}
    assert len(set(keys.values()) | {base_key}) == len(O.ORACLE_VARIANTS) + 1
