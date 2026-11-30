"""Stage 1E (Amendment A4b): the A4 multi-rate chart on the Stage 1 synthetic streams. Closed-form, no tuning.
One JSON per (seed, sigma) in results/stage1e/.   python run_stage1e.py
"""
import os, sys, json, time
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))
import yaml
import numpy as np
from concurrent.futures import ProcessPoolExecutor, as_completed
import multiprocessing as mp
import stage1_lib as S, detect, charts as C, charts2 as C2

CFG = yaml.safe_load(open(os.path.join(S.ROOT, "configs", "stage1.yaml")))
RES = os.path.join(S.ROOT, "results", "stage1e")
MULTI = (0.05, 0.2, 0.8)


def job(seed, sigma):
    t0 = time.time()
    d = S.get_dataset(CFG, seed, sigma)
    atr = d["a_tr"].reshape(-1, 8); av = d["a_va"]; at = d["a_te"]; c = d["c_te"]; cond = d["cond"]
    out = {"seed": seed, "sigma": sigma, "rates": list(MULTI), "models": {}}
    rng = np.random.default_rng([seed, int(sigma * 10), 78])

    def rule(name, xtr, xv, xt, extra=None):
        t2 = C.T2().fit(xtr)
        hs, fa = C2.calibrate_multi(xv, t2.mu, t2.P, MULTI, CFG["fa_target_per_window"])
        al = C2.multi_alarms(xt, t2.mu, t2.P, MULTI, hs)
        out["models"][name] = {"rule": "multi-rate MEWMA", "val_fa_rate": float(fa), **(extra or {}),
                               "conditions": {cd: detect.event_eval(al[cond == cd], c[cond == cd], CFG["tolerance_windows"]) for cd in dict.fromkeys(cond)}}

    zread = lambda a, n: np.cos(a) if n is None else 1.0 - 2.0 * rng.binomial(n, np.sin(a / 2) ** 2) / n
    rule("Classical MEWMA multi", atr, av, at)
    for n in (1, 4, 16, 64, None):
        rule(f"Z-MEWMA multi n={'exact' if n is None else n}", zread(atr, n), zread(av, n), zread(at, n), {"shots": n})
    out["wall_s"] = time.time() - t0
    os.makedirs(RES, exist_ok=True)
    p = os.path.join(RES, f"seed{seed}_{S.sigma_tag(sigma)}.json")
    json.dump(out, open(p + ".tmp", "w"))
    os.replace(p + ".tmp", p)
    return seed, sigma, out["wall_s"]


if __name__ == "__main__":
    mp.freeze_support()
    todo = [(s, g) for s in CFG["seeds"] for g in CFG["sigmas"] if not os.path.exists(os.path.join(RES, f"seed{s}_{S.sigma_tag(g)}.json"))]
    print(len(todo), "jobs", flush=True)
    if "--serial" in sys.argv:                       # closed-form and light: a single process is enough
        for s, g in todo:
            print("done seed=%d sigma=%s %.0fs" % job(s, g), flush=True)
    else:
        with ProcessPoolExecutor(min(len(todo) or 1, 10), mp_context=mp.get_context("spawn")) as ex:
            for f in as_completed([ex.submit(job, s, g) for s, g in todo]):
                print("done seed=%d sigma=%s %.0fs" % f.result(), flush=True)
