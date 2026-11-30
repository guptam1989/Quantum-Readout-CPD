"""Stage 1H (Amendment A6): combined alarm rule on the synthetic Stage 1 streams, seeds 0-19, sigma 0.5 and 1.0. Closed-form.
Same features and calibration as run_a6.job_closed (no stream baseline: synthetic streams have no unit offset).
One JSON per (seed, sigma) in results/stage1h/.     python -I run_stage1h.py [--seeds 0-19]
"""
import os, sys, json, time
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(ROOT, "src"))
import yaml
import numpy as np
import stage1_lib as S, detect, charts as C, charts2 as C2, charts6 as C6, pool

CFG = yaml.safe_load(open(os.path.join(ROOT, "configs", "stage1.yaml")))
RES = os.path.join(ROOT, "results", "stage1h")
MULTI = (0.05, 0.2, 0.8)
TOL, TARGET, K = CFG["tolerance_windows"], CFG["fa_target_per_window"], CFG["cusum_k"]


def job(seed, sigma):
    t0 = time.time()
    d = S.get_dataset(CFG, seed, sigma)
    atr = d["a_tr"].reshape(-1, 8); av = d["a_va"]; at = d["a_te"]; c = d["c_te"]; cond = d["cond"]
    out = {"seed": seed, "sigma": sigma, "rates": list(MULTI), "models": {}}
    rng = np.random.default_rng([seed, int(sigma * 10), 1601])
    pc = lambda al: {cd: detect.event_eval(al[cond == cd], c[cond == cd], TOL) for cd in dict.fromkeys(cond)}

    def chart(nm, X, ex):
        t2 = C.T2().fit(X[0])
        hs, fa = C2.calibrate_multi(X[1], t2.mu, t2.P, MULTI, TARGET)
        out["models"][nm] = {"rule": "MEWMA", "val_fa_rate": float(fa), **ex, "conditions": pc(C2.multi_alarms(X[2], t2.mu, t2.P, MULTI, hs))}

    def scores(X):
        t2 = C.T2().fit(X[0])
        sv, st = (t2.score(v.reshape(-1, v.shape[-1])).reshape(v.shape[:2]) for v in X[1:])
        return t2, detect.standardise(sv, st)

    def cusum(nm, X, ex):
        _, (zv, zt) = scores(X)
        h, fa = detect.calibrate_threshold(zv, TARGET, K)
        out["models"][nm] = {"rule": "score->CUSUM", "val_fa_rate": float(fa), **ex, "conditions": pc(detect.cusum_alarms(zt, h, K))}

    def combined(nm, X, ex):
        t2, (zv, zt) = scores(X)
        hs, hc, kap, fa = C6.calibrate_union(X[1], zv, t2.mu, t2.P, MULTI, TARGET, K)
        out["models"][nm] = {"rule": "combined", "val_fa_rate": float(fa), "kappa": kap, **ex,
                             "conditions": pc(C6.union_alarms(X[2], t2.mu, t2.P, MULTI, hs, zt, hc, K))}

    def read(a, n, th):
        p1 = np.sin((a - th) / 2) ** 2
        return (1 - 2 * p1) if n is None else 1.0 - 2.0 * rng.binomial(n, p1) / n

    W = (atr, av, at)
    for n in (1, 8, None):
        lab = "exact" if n is None else f"{n}+{n}"
        F = tuple(np.concatenate([read(v, n, 0.0), read(v, n, np.pi / 2)], axis=-1) for v in W)
        ex = {"shots": None if n is None else 2 * n}
        chart(f"ZX-MEWMA multi n={lab}", F, ex)
        cusum(f"ZX-T2->CUSUM n={lab}", F, ex)
        combined(f"ZX-Combined n={lab}", F, ex)
    X2 = tuple(np.concatenate([v, (v - np.pi / 2) ** 2], axis=-1) for v in W)
    chart("Classical two-moment MEWMA multi", X2, {})
    cusum("Classical two-moment T2->CUSUM", X2, {})
    combined("Classical two-moment Combined", X2, {})
    chart("Classical MEWMA multi", W, {})
    cusum("Classical T2->CUSUM", W, {})
    combined("Classical Combined", W, {})
    out["wall_s"] = time.time() - t0
    os.makedirs(RES, exist_ok=True)
    p = os.path.join(RES, f"seed{seed}_{S.sigma_tag(sigma)}.json")
    json.dump(out, open(p + ".tmp", "w"))
    os.replace(p + ".tmp", p)
    return seed, sigma, out["wall_s"]


if __name__ == "__main__":
    import multiprocessing as mp
    mp.freeze_support()
    a = sys.argv[sys.argv.index("--seeds") + 1] if "--seeds" in sys.argv else "0-19"
    lo, hi = map(int, a.split("-"))
    i, n = map(int, (sys.argv[sys.argv.index("--shard") + 1] if "--shard" in sys.argv else "0/1").split("/"))
    todo = [(s, g) for s in range(lo, hi + 1) for g in CFG["sigmas"]][i::n]
    W = int(os.environ.get("QAE_WORKERS", CFG["workers"]))
    pool.run(job, todo, W, lambda z: os.path.exists(os.path.join(RES, f"seed{z[0]}_{S.sigma_tag(z[1])}.json")), lambda r: "done seed=%d sigma=%s %.0fs" % r)
