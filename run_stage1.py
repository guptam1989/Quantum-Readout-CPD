"""Stage 1 runner: resumable, parallel over (seed, sigma, model) tasks; one JSON per task in results/stage1/.

  python run_stage1.py --quick     # smoke test: 1 seed, 2 epochs, no files written to results/stage1
  python run_stage1.py             # all cores
"""
import os, sys, json, time, platform
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))
import yaml
import numpy as np
from concurrent.futures import ProcessPoolExecutor, as_completed
import multiprocessing as mp
import stage1_lib as S

CFG = yaml.safe_load(open(os.path.join(S.ROOT, "configs", "stage1.yaml")))
RES = os.path.join(S.ROOT, "results", "stage1")


def res_path(seed, sigma, task):
    return os.path.join(RES, f"seed{seed}_{S.sigma_tag(sigma)}_{task}.json")


def prep(seed, sigma):
    S.get_dataset(CFG, seed, sigma)
    return seed, sigma


def job(seed, sigma, task, quick=False):
    r = S.run_model_task(CFG, seed, sigma, task, quick)
    r["config"] = CFG
    if not quick:
        os.makedirs(RES, exist_ok=True)
        p = res_path(seed, sigma, task)
        json.dump(r, open(p + ".tmp", "w"))
        os.replace(p + ".tmp", p)
    return seed, sigma, task, r["wall_s"]


def write_meta():
    import scipy, numpy, subprocess
    try:
        import pennylane; pl = pennylane.__version__
    except Exception:
        pl = None
    try:
        commit = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=S.ROOT, stderr=subprocess.DEVNULL).decode().strip()
    except Exception:
        commit = "N/A (project directory is not a git repository)"
    meta = {"time": time.strftime("%Y-%m-%d %H:%M:%S"), "python": platform.python_version(), "numpy": numpy.__version__,
            "scipy": scipy.__version__, "pennylane": pl, "platform": platform.platform(),
            "cpu": platform.processor(), "cpu_count_logical": os.cpu_count(), "workers": CFG["workers"],
            "gpu_used": False, "git_commit": commit, "seeds": CFG["seeds"], "config": CFG}
    os.makedirs(RES, exist_ok=True)
    json.dump(meta, open(os.path.join(RES, "_meta.json"), "w"), indent=1)


if __name__ == "__main__":
    mp.freeze_support()
    if "--quick" in sys.argv:
        t = time.time()
        for task in S.TASKS:
            print(job(0, 1.0, task, True), flush=True)
        print("quick total %.1fs" % (time.time() - t))
        sys.exit()
    write_meta()
    sel = sys.argv[sys.argv.index("--tasks") + 1].split(",") if "--tasks" in sys.argv else S.TASKS
    todo = [(s, g, t) for t in sel for s in CFG["seeds"] for g in CFG["sigmas"] if not os.path.exists(res_path(s, g, t))]
    print(f"{len(todo)} of {len(S.TASKS) * len(CFG['seeds']) * len(CFG['sigmas'])} jobs to run", flush=True)
    ctx = mp.get_context("spawn")
    t0 = time.time()
    with ProcessPoolExecutor(CFG["workers"], mp_context=ctx) as ex:
        list(ex.map(prep, *zip(*[(s, g) for s in CFG["seeds"] for g in CFG["sigmas"]])))
        print("datasets ready %.0fs" % (time.time() - t0), flush=True)
        futs = [ex.submit(job, s, g, t) for s, g, t in todo]  # costliest tasks first (TASKS order)
        for i, f in enumerate(as_completed(futs), 1):
            s, g, t, w = f.result()
            print(f"[{i}/{len(futs)}] seed={s} sigma={g} {t} {w:.0f}s (elapsed {time.time() - t0:.0f}s)", flush=True)
