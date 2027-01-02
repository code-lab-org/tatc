"""
Executors of worker processes for parallel trade studies.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import atexit
import os
import threading
from concurrent.futures import Executor
from typing import Any

_WORKER_TIMEOUT = 120
"""The seconds that an idle worker process waits for evaluations before it
exits: long enough to outlast the pauses of a study between its runs (such
as the bootstrap of each round of `refine`), which would otherwise start new
workers (with a warning of loky's, if evaluations arrive as a worker exits)."""

_THREADS = {
    f"{name}_NUM_THREADS": "1"
    for name in ("OMP", "OPENBLAS", "MKL", "NUMEXPR", "NUMBA")
}
"""One thread per worker for the numerical libraries, whose thread pools (one
thread per processor in each worker) otherwise exhaust memory."""

_EXECUTORS: dict[int, Any] = {}
"""The executors of parallel studies, by number of workers."""

_EXECUTORS_LOCK = threading.Lock()
"""A lock of `_EXECUTORS`, for studies run from several threads."""


def _count_processors() -> int:
    """
    Counts the processors that this process may use, by joblib's loky (if
    installed), which respects limits that `os.cpu_count` does not (such as
    of a container, of a job on a shared computer, of the environment
    variable `LOKY_MAX_CPU_COUNT`, or of the processes of an executor on
    Windows).
    """
    try:
        # pylint: disable=import-outside-toplevel
        from joblib.externals.loky import cpu_count
    except ImportError:
        return os.cpu_count() or 1
    return max(cpu_count(), 1)


def count_workers(n_jobs: int, tasks: int) -> int:
    """
    Counts the worker processes for a number of tasks: `n_jobs`, or as many as there
    are processors if -1, but no more than the tasks.
    """
    if n_jobs == 0 or n_jobs < -1:
        raise ValueError("n_jobs must be positive or -1")
    return min(_count_processors() if n_jobs == -1 else n_jobs, tasks)


def _get_executor(n_jobs: int) -> Executor:
    """
    Gets an executor of `n_jobs` worker processes (from joblib's loky, which
    serializes functions defined in notebooks and lambdas), reused by later
    studies of as many workers. The executor is TAT-C's own, rather than
    loky's reusable executor, which joblib's `Parallel` also reuses and
    expects to have created (a `Parallel` after a study on loky's reusable
    executor would fail, as would a study after a `Parallel`).
    """
    try:
        # pylint: disable=import-outside-toplevel
        from joblib.externals.loky import ProcessPoolExecutor
    except ImportError as error:
        raise ImportError(
            "parallel trade studies require joblib (pip install joblib), "
            + "or pass an executor"
        ) from error
    with _EXECUTORS_LOCK:
        flags = getattr(_EXECUTORS.get(n_jobs), "_flags", None)
        if flags is None or flags.broken or flags.shutdown:
            _EXECUTORS[n_jobs] = ProcessPoolExecutor(
                max_workers=n_jobs, env=_THREADS, timeout=_WORKER_TIMEOUT
            )
        return _EXECUTORS[n_jobs]


@atexit.register
def _shutdown_executors() -> None:
    """
    Shuts down the executors of parallel studies as the interpreter exits
    (rather than as it tears down modules, which loky reports as an error).
    """
    with _EXECUTORS_LOCK:
        for executor in _EXECUTORS.values():
            executor.shutdown(wait=True)
        _EXECUTORS.clear()
