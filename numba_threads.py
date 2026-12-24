"""The thread count the threaded rotation engine takes from the job. Stdlib only: the sweep drivers import it too."""
import os
from typing import Optional


def jobs_thread_count() -> Optional[int]:
    """The first of PYCI_NUM_THREADS, OMP_NUM_THREADS that is a positive integer, else None."""
    for name in ("PYCI_NUM_THREADS", "OMP_NUM_THREADS"):
        value = os.environ.get(name, "")
        if value.isdigit() and int(value) > 0:
            return int(value)
    return None


def pass_the_jobs_threads_to_numba() -> None:
    """Set NUMBA_NUM_THREADS from jobs_thread_count() unless the caller set it. The sweep drivers call this before joblib
    starts its workers: joblib gives every worker NUMBA_NUM_THREADS = cores // n_jobs when the parent has none, and the
    engine would read that as the caller's choice and ignore the job's PYCI_NUM_THREADS."""
    count = jobs_thread_count()
    if count is not None:
        os.environ.setdefault("NUMBA_NUM_THREADS", str(count))
