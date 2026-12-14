from contextlib import contextmanager
from itertools import starmap
import multiprocessing
import os
import sys

from threadpoolctl import threadpool_limits


@contextmanager
def cpu_budget(n_cores):
    if n_cores < 1:
        raise ValueError("--threads must be at least 1")
    original = os.sched_getaffinity(0) if hasattr(os, "sched_getaffinity") else None
    workers = min(n_cores, len(original)) if original else n_cores
    saved_masks = {}
    numexpr = sys.modules.get("numexpr")
    previous_numexpr = numexpr.get_num_threads() if numexpr else None
    # Affinity is per thread on Linux. BLAS and Arrow may already have workers
    # from an earlier call; new threads and forked processes inherit the mask.
    allowed = set(sorted(original)[:workers]) if original else None
    try:
        if allowed:
            for tid in os.listdir("/proc/self/task"):
                try:
                    tid = int(tid)
                    mask = os.sched_getaffinity(tid)
                    saved_masks[tid] = mask
                    if not mask <= allowed:
                        os.sched_setaffinity(tid, mask & allowed or allowed)
                except ProcessLookupError:
                    continue
        if numexpr:
            numexpr.set_num_threads(min(workers, numexpr.MAX_THREADS))
        with threadpool_limits(limits=workers):
            yield workers
    finally:
        if numexpr:
            numexpr.set_num_threads(previous_numexpr)
        if allowed:
            for tid in map(int, os.listdir("/proc/self/task")):
                try:
                    os.sched_setaffinity(tid, saved_masks.get(tid, original))
                except ProcessLookupError:
                    continue


def run_tasks(function, arguments, n_cores):
    workers = min(n_cores, len(arguments))
    if workers <= 1:
        with threadpool_limits(limits=n_cores):
            return list(starmap(function, arguments))
    ctx = multiprocessing.get_context("fork" if sys.platform == "linux" else "spawn")
    with ctx.Pool(workers, initializer=threadpool_limits, initargs=(n_cores // workers,)) as pool:
        return pool.starmap(function, arguments)
