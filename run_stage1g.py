"""Stage 1G (Amendment A5c): per-window T2 -> CUSUM on the two-basis signed readout, synthetic Stage 1 streams. Closed-form.
One JSON per (seed, sigma) in results/stage1g/. Single process:   python -I run_stage1g.py
"""
import os, sys, json, time
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))
import yaml
import numpy as np
import stage1_lib as S, detect, charts as C

CFG = yaml.safe_load(open(os.path.join(S.ROOT, "configs", "stage1.yaml")))
RES = os.path.join(S.ROOT, "results", "stage1g")


def job(seed, sigma):
    t0 = time.time()
    d = S.get_dataset(CFG, seed, sigma)
    atr = d["a_tr"].reshape(-1, 8); av = d["a_va"]; at = d["a_te"]; c = d["c_te"]; cond = d["cond"]
    out = {"seed": seed, "sigma": sigma, "models": {}}
    rng = np.random.default_rng([seed, int(sigma * 10), 80])

    def read(a, n, th):
        p1 = np.sin((a - th) / 2) ** 2
        return (1 - 2 * p1) if n is None else 1.0 - 2.0 * rng.binomial(n, p1) / n

    for n in (1, 8, None):
        lab = "exact" if n is None else f"{n}+{n}"
        xtr, xv, xt = (np.concatenate([read(v, n, 0.0), read(v, n, np.pi / 2)], axis=-1) for v in (atr, av, at))
        t2 = C.T2().fit(xtr)
        sv, st = t2.score(xv.reshape(-1, 16)).reshape(xv.shape[:2]), t2.score(xt.reshape(-1, 16)).reshape(xt.shape[:2])
        zv, zt = detect.standardise(sv, st)
        h, fa = detect.calibrate_threshold(zv, CFG["fa_target_per_window"], CFG["cusum_k"])
        al = detect.cusum_alarms(zt, h, CFG["cusum_k"])
        out["models"][f"ZX-T2->CUSUM n={lab}"] = {"rule": "score->CUSUM", "val_fa_rate": float(fa), "shots": None if n is None else 2 * n,
                                                  "conditions": {cd: detect.event_eval(al[cond == cd], c[cond == cd], CFG["tolerance_windows"]) for cd in dict.fromkeys(cond)}}
    out["wall_s"] = time.time() - t0
    os.makedirs(RES, exist_ok=True)
    p = os.path.join(RES, f"seed{seed}_{S.sigma_tag(sigma)}.json")
    json.dump(out, open(p + ".tmp", "w"))
    os.replace(p + ".tmp", p)
    return seed, sigma, out["wall_s"]


if __name__ == "__main__":
    todo = [(s, g) for s in CFG["seeds"] for g in CFG["sigmas"] if not os.path.exists(os.path.join(RES, f"seed{s}_{S.sigma_tag(g)}.json"))]
    print(len(todo), "jobs", flush=True)
    for s, g in todo:
        print("done seed=%d sigma=%s %.0fs" % job(s, g), flush=True)
