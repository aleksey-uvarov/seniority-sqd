"""
test_suite/test_csf_ucsf_cache.py
---------------------------------
First test coverage for csf_ucsf_cache.py, added alongside the per-CSF-theta
tier summary that now rides in the UCSF manifest.

The summary has to survive a cache HIT: shots/seed/split_spins are sweep axes
that do not affect UCSF content, so in a real grid only the first config
computes UCSFs and every later one is served from cache. Without the manifest
round-trip the tier split would be recorded on 1 JSONL row out of N.
"""

import os
import sys

import numpy as np

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

import csf_ucsf_cache as cache  # noqa: E402


SUMMARY = {"direct": 885, "donor": 2635, "pool": 0,
           "ref_sen": 10, "ref_ndets": 252, "E_ref": -116.4837291}


def _entries():
    return [[[np.array([1.0, 1.0, 0.0, 0.0])], [12], np.array([1.0])]]


def test_theta_summary_round_trips(tmp_path):
    d = str(tmp_path)
    cache.save_entries(d, "k", {"a": 1}, _entries(), theta_summary=SUMMARY)
    assert cache.load_theta_summary(d, "k") == SUMMARY


def test_load_entries_still_returns_a_two_tuple(tmp_path):
    """Regression guard for the decision NOT to widen load_entries: main.py
    unpacks it positionally in two places, both of which break on a 3-tuple."""
    d = str(tmp_path)
    cache.save_entries(d, "k", {"a": 1}, _entries(), theta_summary=SUMMARY)
    loaded = cache.load_entries(d, "k")
    assert isinstance(loaded, tuple) and len(loaded) == 2
    entries, somo_dmo = loaded
    assert len(entries) == 1 and somo_dmo is None


def test_absent_theta_summary_is_none_not_an_error(tmp_path):
    """Every source but en-csf writes entries with no summary; reading one back
    must degrade quietly rather than warn or raise."""
    import warnings
    d = str(tmp_path)
    cache.save_entries(d, "k", {"a": 1}, _entries())
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert cache.load_theta_summary(d, "k") is None


def test_missing_entry_is_none(tmp_path):
    assert cache.load_theta_summary(str(tmp_path), "nope") is None


def test_theta_summary_does_not_disturb_the_entries(tmp_path):
    """Adding manifest metadata must not perturb the dets/coeffs payload."""
    d = str(tmp_path)
    cache.save_entries(d, "with", {"a": 1}, _entries(), theta_summary=SUMMARY)
    cache.save_entries(d, "without", {"a": 1}, _entries())
    a, _ = cache.load_entries(d, "with")
    b, _ = cache.load_entries(d, "without")
    assert np.allclose(a[0][0][0], b[0][0][0])
    assert a[0][1] == b[0][1]
    assert np.allclose(a[0][2], b[0][2])


def test_cache_version_is_unchanged():
    """Bumping CACHE_VERSION invalidates every cached CSF and UCSF entry across
    the user's existing sweeps. Adding an optional manifest field is compatible
    in both directions (old readers ignore unknown keys, new readers .get()),
    so the bump is unnecessary -- make it a deliberate act that fails here.
    Bumped to 2 when UCSF pair order was made deterministic: version-1 entries
    hold one random draw of that order and must not be reused."""
    assert cache.CACHE_VERSION == 2


def test_theta_ref_seniority_changes_the_ucsf_key():
    """Two en-csf runs differing only in psi_ref's sector must not collide."""
    csf_fields = {"lowest_mo_csf": 0, "highest_mo_csf": 9,
                  "seniority_spec": ["max", 10]}
    common = dict(csf_fields=csf_fields, orbene_source="auto",
                  mo_energy_fingerprint=None, lowest_mo_ucsf=0,
                  highest_mo_ucsf=9, mp2_ampld_thrsh=0.0, avo=False,
                  pair_amplitude_source="en-csf")
    k8, f8 = cache.ucsf_cache_key(**common, theta_ref_seniority=8)
    k10, f10 = cache.ucsf_cache_key(**common, theta_ref_seniority=10)
    assert k8 != k10
    assert f8["theta_ref_seniority"] == 8 and f10["theta_ref_seniority"] == 10


def test_theta_ref_seniority_defaults_to_none_for_other_sources():
    csf_fields = {"lowest_mo_csf": 0, "highest_mo_csf": 9,
                  "seniority_spec": ["max", 10]}
    _, fields = cache.ucsf_cache_key(
        csf_fields=csf_fields, orbene_source="auto", mo_energy_fingerprint=None,
        lowest_mo_ucsf=0, highest_mo_ucsf=9, mp2_ampld_thrsh=0.0, avo=False,
        pair_amplitude_source="mp2")
    assert fields["theta_ref_seniority"] is None


def _ucsf_key(source, **kw):
    csf_fields = {"seniority_spec": ["max", 6], "lowest_mo_csf": 0, "highest_mo_csf": 9,
                  "molecule_fingerprint": "x"}
    return cache.ucsf_cache_key(csf_fields=csf_fields, orbene_source="diag_h1",
                                mo_energy_fingerprint=None, lowest_mo_ucsf=0, highest_mo_ucsf=9,
                                mp2_ampld_thrsh=0.0, avo=False, pair_amplitude_source=source, **kw)


def test_en_csf_key_encodes_the_angle_cap_but_other_sources_do_not():
    # every en-csf angle is capped at pi/4 (2026-10-20); entries built before capped only psi_ref's own row (ledger O-8:
    # the key encodes inputs, not the angle code), so en-csf keys must differ from the old ones.
    _, en_csf = _ucsf_key("en-csf", theta_ref_seniority=0)
    assert en_csf["en_csf_angle_cap"] == "every_angle"
    assert "en_csf_selfrow_clip" not in en_csf
    for source in ("mp2", "en", "uniform"):
        assert "en_csf_angle_cap" not in _ucsf_key(source)[1]


def test_en_csf_key_encodes_a_cap_magnitude_only_when_it_is_not_the_default():
    default = _ucsf_key("en-csf", theta_ref_seniority=0)
    for magnitude in (None, "quarter_pi"):
        assert _ucsf_key("en-csf", theta_ref_seniority=0, en_csf_angle_cap_magnitude=magnitude) == default
    sixth = _ucsf_key("en-csf", theta_ref_seniority=0, en_csf_angle_cap_magnitude="sixth_pi")
    assert sixth[1]["en_csf_angle_cap_magnitude"] == "sixth_pi" and sixth[0] != default[0]
    assert sixth[0] != _ucsf_key("en-csf", theta_ref_seniority=0, en_csf_angle_cap_magnitude="third_pi")[0]
    assert "en_csf_angle_cap_magnitude" not in _ucsf_key("mp2", en_csf_angle_cap_magnitude="sixth_pi")[1]
