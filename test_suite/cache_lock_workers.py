"""Workers of the cache-lock tests in test_caches.py.

Spawned processes import this module only; it must stay light so a worker starts within BUILD_SECONDS.
"""
import os
import time

import numpy as np

from csf_ucsf_cache import load_entries, lock_then_load, save_entries


KEY = "csf__toy__csf0-1__sen0__00000000"


BUILD_SECONDS = 1.5


def _entries_cache_entry_locks():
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
            save_entries(cache_dir, KEY, {"kind": "csf"}, _entries_cache_entry_locks(), somo_dmo=[[(), (0,)]])
            outcome = "built"
        else:
            outcome = "loaded"
        if lock is not None:
            lock.release()
    return outcome, stderr.getvalue()


def _worker(cache_dir, builds_file, building, start, results):
    results.put(_get_or_build(cache_dir, builds_file, building, start))
