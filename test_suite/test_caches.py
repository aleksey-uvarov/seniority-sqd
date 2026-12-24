"""The CSF/UCSF cache.

A cache entry served under the wrong key is read as if built by the current code (ledger O-8), so the
keys must carry every input that changes a state; concurrent runs must build an entry once.
"""
import multiprocessing
import os

import numpy as np
import pytest

import csf_ucsf_cache
import csf_ucsf_cache as cache
from csf_ucsf_cache import CacheEntryLock, load_entries, lock_then_load, LOCKS_FOLDER
from test_suite.cache_lock_workers import _worker, KEY


# --- UCSF cache keys and entries


SUMMARY = {"direct": 885, "donor": 2635, "pool": 0,
           "ref_sen": 10, "ref_ndets": 252, "E_ref": -116.4837291}


def _entries():
    return [[[np.array([1.0, 1.0, 0.0, 0.0])], [12], np.array([1.0])]]


def test_theta_summary_round_trips(tmp_path):
    d = str(tmp_path)
    cache.save_entries(d, "k", {"a": 1}, _entries(), theta_summary=SUMMARY)
    assert cache.load_theta_summary(d, "k") == SUMMARY


def test_missing_entry_is_none(tmp_path):
    assert cache.load_theta_summary(str(tmp_path), "nope") is None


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


# --- One build per cache entry across processes

# The spawned workers import cache_lock_workers, not this module: a heavier import would start them too late.


def _context():
    return multiprocessing.get_context("spawn")


def test_a_second_process_waits_for_the_first_ones_build_and_loads_the_entry(tmp_path):
    context = _context()
    building, results = context.Event(), context.Queue()
    cache_dir, builds = str(tmp_path / "cache"), str(tmp_path / "builds.txt")
    first = context.Process(target=_worker, args=(cache_dir, builds, building, None, results))
    first.start()
    assert building.wait(60), "the first process never started its build"
    second = context.Process(target=_worker, args=(cache_dir, builds, None, None, results))
    second.start()
    outcomes = [results.get(timeout=120) for _ in range(2)]
    first.join(30)
    second.join(30)
    assert sorted(outcome for outcome, _ in outcomes) == ["built", "loaded"]
    assert len(open(builds).read().split()) == 1                       # the build ran exactly once
    [waiter] = [stderr for outcome, stderr in outcomes if outcome == "loaded"]
    assert "[CACHE] waited" in waiter and f"for {KEY}, built by another process" in waiter
    assert load_entries(cache_dir, KEY) is not None and os.path.isfile(os.path.join(cache_dir, LOCKS_FOLDER, f"{KEY}.lock"))


def test_with_releases_the_lock_on_an_exception_and_one_lock_is_held_at_a_time(tmp_path):
    with pytest.raises(ZeroDivisionError):
        with CacheEntryLock(str(tmp_path), "a"):
            1 / 0
    assert csf_ucsf_cache._HELD_ENTRY_LOCK is None
    with CacheEntryLock(str(tmp_path), "a") as lock:          # free again
        assert lock.handle is not None and lock.waited_seconds == 0.0
        with pytest.raises(RuntimeError, match="one lock at a time"):
            CacheEntryLock(str(tmp_path), "b").acquire()
    assert csf_ucsf_cache._HELD_ENTRY_LOCK is None
    found_lock, found = lock_then_load(str(tmp_path), "c", lambda: "entry")
    assert found_lock is None and found == "entry" and csf_ucsf_cache._HELD_ENTRY_LOCK is None
    miss_lock, missing = lock_then_load(str(tmp_path), "d", lambda: None)
    assert missing is None and miss_lock is not None and csf_ucsf_cache._HELD_ENTRY_LOCK == "d"
    miss_lock.release()
    assert csf_ucsf_cache._HELD_ENTRY_LOCK is None
