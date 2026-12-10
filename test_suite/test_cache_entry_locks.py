"""The cache entry lock (csf_ucsf_cache.CacheEntryLock, lock_then_load; owner 2026-12-06: no useless repeated work).

Checked, with real processes (multiprocessing, spawn):
- two processes on one key run the build exactly once: the second waits for the first's lock, then loads its entry, and says so;
- the same for two processes started together (whichever wins builds, the other loads);
- the CSF-span weights (csf_span_screen.screen_csfs) and the psi_0 rebuilds (Psi0ReferencedUcsfBuilder.__call__) are solved once;
- a `with` block releases the lock on an exception; one lock at a time (no deadlock); a read-only cache builds unlocked, as before.
"""
import multiprocessing
import os
import sys
import time

import numpy as np
import pytest

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

import csf_ucsf_cache  # noqa: E402
from csf_ucsf_cache import LOCKS_FOLDER, CacheEntryLock, load_entries, lock_then_load, save_entries  # noqa: E402

KEY = "csf__toy__csf0-1__sen0__00000000"
BUILD_SECONDS = 1.5


def _entries():
    occupation = np.array([1.0, 1.0, 0.0, 0.0])
    return [[[occupation], [3], np.ones(1)]]


def _get_or_build(cache_dir, builds_file, building, start):
    """main.py's get-or-build path on KEY: load; on a miss the lock, the load again, then the build and the save."""
    if start is not None:
        start.wait()
    import io
    from contextlib import redirect_stderr
    stderr = io.StringIO()
    with redirect_stderr(stderr):
        loaded = load_entries(cache_dir, KEY)
        lock = None
        if loaded is None:
            lock, loaded = lock_then_load(cache_dir, KEY, lambda: load_entries(cache_dir, KEY))
        if loaded is None:
            if building is not None:
                building.set()
            with open(builds_file, "a") as handle:
                handle.write(f"{os.getpid()}\n")
            time.sleep(BUILD_SECONDS)
            save_entries(cache_dir, KEY, {"kind": "csf"}, _entries(), somo_dmo=[[(), (0,)]])
            outcome = "built"
        else:
            outcome = "loaded"
        if lock is not None:
            lock.release()
    return outcome, stderr.getvalue()


def _worker(cache_dir, builds_file, building, start, results):
    results.put(_get_or_build(cache_dir, builds_file, building, start))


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


def test_two_processes_started_together_build_once(tmp_path):
    context = _context()
    start, results = context.Event(), context.Queue()
    cache_dir, builds = str(tmp_path / "cache"), str(tmp_path / "builds.txt")
    workers = [context.Process(target=_worker, args=(cache_dir, builds, None, start, results)) for _ in range(2)]
    for worker in workers:
        worker.start()
    time.sleep(1.0)       # both are importing and waiting at the start line
    start.set()
    outcomes = sorted(results.get(timeout=120)[0] for _ in workers)
    for worker in workers:
        worker.join(30)
    assert outcomes == ["built", "loaded"] and len(open(builds).read().split()) == 1


def _screen_worker(cache_entry_dir, solves_file, results):
    import csf_span_screen

    def slow_solve(list_CSF, fcidump_path, nelec, tol):
        with open(solves_file, "a") as handle:
            handle.write(f"{os.getpid()}\n")
        time.sleep(BUILD_SECONDS)
        return 0.0, np.linspace(0.0, 1.0, len(list_CSF))

    csf_span_screen.csf_span_ground_state = slow_solve
    kept, _, weights = csf_span_screen.screen_csfs(list(range(5)), list(range(5)), "unused", 0, 0.3, cache_entry_dir)
    results.put((kept, weights.tolist()))


def test_the_csf_span_weights_are_solved_once_by_two_processes(tmp_path):
    context = _context()
    results = context.Queue()
    entry = tmp_path / "cache" / "csf__toy__00000000"
    entry.mkdir(parents=True)
    solves = str(tmp_path / "solves.txt")
    workers = [context.Process(target=_screen_worker, args=(str(entry), solves, results)) for _ in range(2)]
    for worker in workers:
        worker.start()
    outcomes = [results.get(timeout=120) for _ in workers]
    for worker in workers:
        worker.join(30)
    assert len(open(solves).read().split()) == 1 and outcomes[0] == outcomes[1] and outcomes[0][0] == [2, 3, 4]
    from csf_span_screen import span_weights_lock_key
    assert (tmp_path / "cache" / LOCKS_FOLDER / f"{span_weights_lock_key(str(entry))}.lock").is_file()


def _psi0_worker(cache_dir, builds_file, results):
    from psi0_referenced_angles import Psi0ReferencedUcsfBuilder

    def build_and_save(self, uids, candidate_indices, bag_occupations, psi0, E0, fingerprint, t0):
        with open(builds_file, "a") as handle:
            handle.write(f"{os.getpid()}\n")
        time.sleep(BUILD_SECONDS)
        self._save(fingerprint, uids, [[0.1]], {"u": -1.0}, {"rebuilt": 1, "cache": "miss"})
        return {"u": "built"}, {"u": -1.0}, {"rebuilt": 1, "cache": "miss"}

    Psi0ReferencedUcsfBuilder._fingerprint = lambda self, uids, bag, psi0, E0: "f" * 16
    Psi0ReferencedUcsfBuilder._states = lambda self, indices, thetas, orders=None: [f"loaded {thetas}"]
    Psi0ReferencedUcsfBuilder._build_and_save = build_and_save
    builder = object.__new__(Psi0ReferencedUcsfBuilder)
    builder.donors_from_rebuilt_candidates, builder.index_of_uid, builder.cache_dir = True, {"u": 0}, cache_dir
    states, _, summary = builder(["u"], [[[np.zeros(4)]]], -1.0, np.ones(1))
    results.put((states["u"], summary["cache"]))


def test_a_psi0_rebuild_is_built_once_by_two_processes(tmp_path):
    context = _context()
    results = context.Queue()
    cache_dir, builds = str(tmp_path / "cache"), str(tmp_path / "builds.txt")
    workers = [context.Process(target=_psi0_worker, args=(cache_dir, builds, results)) for _ in range(2)]
    for worker in workers:
        worker.start()
    outcomes = sorted(results.get(timeout=120) for _ in workers)
    for worker in workers:
        worker.join(30)
    assert outcomes == [("built", "miss"), ("loaded [[0.1]]", "hit")] and len(open(builds).read().split()) == 1
    assert (tmp_path / "cache" / LOCKS_FOLDER / f"psi0_referenced_ucsfs__{'f' * 16}.lock").is_file()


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


@pytest.mark.skipif(os.geteuid() == 0, reason="root writes into read-only folders")
def test_a_read_only_cache_builds_without_a_lock_as_before(tmp_path, capsys):
    cache = tmp_path / "cache"
    cache.mkdir()
    cache.chmod(0o500)
    try:
        lock = CacheEntryLock(str(cache), "a").acquire()
        assert lock.handle is None and csf_ucsf_cache._HELD_ENTRY_LOCK is None
        assert "[CACHE] no lock for a" in capsys.readouterr().err
        lock.release()
    finally:
        cache.chmod(0o700)
