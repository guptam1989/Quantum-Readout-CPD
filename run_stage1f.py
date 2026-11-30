"""Stage 1F (Amendment A5b): the two-basis (Z and X) signed readout on the Stage 1 synthetic streams. Closed-form, no tuning.
One JSON per (seed, sigma) in results/stage1f/. Single process (light):   python -I run_stage1f.py
"""
import os, sys, json, time
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))
import yaml
import numpy as np
import stage1_lib as S, detect, charts as C, charts2 as C2

CFG = yaml.safe_load(open(os.path.join(S.ROOT, "configs", "stage1.yaml")))
RES = os.path.join(S.ROOT, "results", "stage1f")
MULTI = (0.05, 0.2, 0.8)


def job(seed, sigma):
    t0 = time.time()
    d = S.get_dataset(CFG, seed, sigma)
    atr = d["a_tr"].reshape(-1, 8); av = d["a_va"]; at = d["a_te"]; c = d["c_te"]; cond = d["cond"]
    out = {"seed": seed, "sigma": sigma, "rates": list(MULTI), "models": {}}
    rng = np.random.default_rng([seed, int(sigma * 10), 79])

    def rule(name, xtr, xv, xt, extra=None):
        t2 = C.T2().fit(xtr)
        hs, fa = C2.calibrate_multi(xv, t2.mu, t2.P, MULTI, CFG["fa_target_per_window"])
        al = C2.multi_alarms(xt, t2.mu, t2.P, MULTI, hs)
        out["models"][name] = {"rule": "multi-rate MEWMA", "val_fa_rate": float(fa), **(extra or {}),
                               "conditions": {cd: detect.event_eval(al[cond == cd], c[cond == cd], CFG["tolerance_windows"]) for cd in dict.fromkeys(cond)}}

    def read(a, n, th):
        p1 = np.sin((a - th) / 2) ** 2
        return (1 - 2 * p1) if n is None else 1.0 - 2.0 * rng.binomial(n, p1) / n

    X = (atr, av, at)
    for n in (1, 2, 8, 32, None):
        lab = "exact" if n is None else f"{n}+{n}"
        rule(f"ZX-MEWMA multi n={lab}", *(np.concatenate([read(v, n, 0.0), read(v, n, np.pi / 2)], axis=-1) for v in X), {"shots": None if n is None else 2 * n})
    rule("Z-MEWMA multi n=2", *(read(v, 2, 0.0) for v in X), {"shots": 2})
    rule("Classical two-moment MEWMA multi", *(np.concatenate([v, (v - np.pi / 2) ** 2], axis=-1) for v in X))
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
