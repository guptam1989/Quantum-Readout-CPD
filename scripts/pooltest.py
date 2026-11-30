"""Diagnose worker deaths under PBS: spawn and fork pools, a heavy NumPy task, worker exit codes, limits."""
import os, sys, time, resource, signal
import multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor
import numpy as np


def heavy(i):
    x = np.random.default_rng(i).normal(size=(3000, 3000))
    for _ in range(5):
        x = np.tanh(x @ x.T / 3000)
    return i, os.getpid(), float(x.mean())


if __name__ == "__main__":
    print("limits AS", resource.getrlimit(resource.RLIMIT_AS), "NPROC", resource.getrlimit(resource.RLIMIT_NPROC), "CPU", resource.getrlimit(resource.RLIMIT_CPU), flush=True)
    print("shm", os.listdir("/dev/shm")[:3], "cgroup", open("/proc/self/cgroup").read()[:300], flush=True)
    for method in ("spawn", "fork"):
        t = time.time()
        try:
            with ProcessPoolExecutor(8, mp_context=mp.get_context(method)) as ex:
                r = list(ex.map(heavy, range(24)))
            print(method, "OK", len(r), "%.1fs" % (time.time() - t), flush=True)
        except Exception as e:
            print(method, "FAILED", repr(e), "%.1fs" % (time.time() - t), flush=True)
    # raw Process exit codes
    ps = [mp.get_context("spawn").Process(target=heavy, args=(i,)) for i in range(8)]
    [p.start() for p in ps]
    [p.join() for p in ps]
    print("exit codes", [p.exitcode for p in ps], flush=True)
