"""Process pool that survives the sporadic Windows worker start-up failure
("OSError: [WinError 6] The handle is invalid" in a freshly spawned worker -> BrokenProcessPool).

Every worker is started up-front by a short warm-up task, so a bad start is detected within seconds, before any long
task is running. A broken pool is rebuilt and the tasks that have no result yet are resubmitted (tasks must be resumable).
"""
import os, time
from concurrent.futures import ProcessPoolExecutor, as_completed
from concurrent.futures.process import BrokenProcessPool
import multiprocessing as mp


def _warm(t):
    time.sleep(t)
    return os.getpid()


def run(fn, todo, workers, done, fmt, attempts=40):
    """Run fn(*args) for every args in todo. done(args) -> True if the task already has its result. fmt: result -> log line."""
    if workers == 1:                                   # no process pool (A6 on PBS: one process per shard, see scripts/a6_*.pbs)
        for z in todo:
            if not done(z):
                print(fmt(fn(*z)), flush=True)
        return
    for attempt in range(1, attempts + 1):
        todo = [z for z in todo if not done(z)]
        if not todo:
            return
        n = min(workers, len(todo))
        ex = ProcessPoolExecutor(n, mp_context=mp.get_context("spawn"))
        try:
            pids = {f.result() for f in [ex.submit(_warm, 4.0) for _ in range(n)]}
            print(f"pool ready: {len(pids)} workers, {len(todo)} tasks (attempt {attempt})", flush=True)
            for f in as_completed([ex.submit(fn, *z) for z in todo]):
                print(fmt(f.result()), flush=True)
            ex.shutdown()
            return
        except BrokenProcessPool as e:
            print(f"pool broken on attempt {attempt}: {e}; rebuilding", flush=True)
            ex.shutdown(wait=False, cancel_futures=True)
            time.sleep(5)
    raise RuntimeError("the worker pool could not be kept alive")
