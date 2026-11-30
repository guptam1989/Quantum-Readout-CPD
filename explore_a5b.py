"""A5 design exploration: does a second measurement basis help? Training and validation units only (tuning transitions
a_tu); test streams are not read. Stream baseline B = 10, multi-rate chart (0.05, 0.2, 0.8), settings of A4 unchanged.

Readouts of the encoded product state RY(a)|0> per qubit:
  Z basis: outcome +-1 with mean cos(a)  (odd in the feature deviation: sensitive to a shift of the mean)
  X basis: outcome +-1 with mean sin(a)  (even in the feature deviation: sensitive to a change of spread)
  tilt   : one basis half-way between Z and X, mean cos(a - pi/4)

python -I explore_a5b.py uschad,motionsense,wisdm
"""
import os, sys, json, time
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(ROOT, "src"))
import numpy as np
import charts as C, charts2 as C2, detect, data_a5 as D5, data_a4 as D4

TARGET, TOL, MULTI, B = 1e-3, D5.TOL, (0.05, 0.2, 0.8), D5.B_WARM


def one(name, seed, units):
    d = D4.load_uschad(os.path.join(ROOT, "data", "uschad", "USC-HAD"), seed, B) if name == "uschad" else D5.load_switch(name, seed, B, units)
    A = (d["a_tr"], d["a_va"], d["a_tu"])
    c, cond = d["c_tu"], d["cond_tu"]
    rng = np.random.default_rng([seed, 79])
    mon = lambda x: x[:, B:]

    def f1(al, sel):
        e = C2.ev(al[sel], c[sel], TOL, B)
        return 2 * e["tp"] / max(1, 2 * e["tp"] + e["fp"] + e["fn"])

    def read(a, n, th):                                    # mean cos(a - th); n shots or exact
        p1 = np.sin((a - th) / 2) ** 2
        return (1 - 2 * p1) if n is None else 1.0 - 2.0 * rng.binomial(n, p1) / n

    Z = lambda n: tuple(read(a, n, 0.0) for a in A)
    ZX = lambda n: tuple(np.concatenate([read(a, n, 0.0), read(a, n, np.pi / 2)], axis=-1) for a in A)
    TI = lambda n: tuple(read(a, n, np.pi / 4) for a in A)
    feats = {"classical angles": A, "classical angles + squared deviation": tuple(np.concatenate([a, (a - np.pi / 2) ** 2], axis=-1) for a in A),
             "Z exact": Z(None), "Z+X exact": ZX(None), "tilt exact": TI(None),
             "Z 1 shot": Z(1), "tilt 1 shot": TI(1), "Z 2 shots": Z(2), "Z+X 1+1 shots": ZX(1),
             "Z 16 shots": Z(16), "tilt 16 shots": TI(16), "Z+X 8+8 shots": ZX(8)}
    out = {}
    allsel = np.ones(len(c), bool)
    for fn, (xtr, xv, xt) in feats.items():
        t2 = C.T2().fit(xtr.reshape(-1, xtr.shape[-1]))
        hs, _ = C2.calibrate_multi(mon(xv), t2.mu, t2.P, MULTI, TARGET)
        al = np.zeros(xt.shape[:2], bool)
        al[:, B:] = C2.multi_alarms(mon(xt), t2.mu, t2.P, MULTI, hs)
        out[fn + " | chart"] = {"all": f1(al, allsel), **{str(cd): f1(al, cond == cd) for cd in dict.fromkeys(cond)}}
        if fn in ("classical angles", "Z+X exact"):
            k = xv.shape[-1]
            sv, st = t2.score(xv.reshape(-1, k)).reshape(xv.shape[:2]), t2.score(xt.reshape(-1, k)).reshape(xt.shape[:2])
            zv, zt = detect.standardise(mon(sv), mon(st))
            h, _ = detect.calibrate_threshold(zv, TARGET, 0.5)
            al = np.zeros(xt.shape[:2], bool)
            al[:, B:] = detect.cusum_alarms(zt, h, 0.5)
            out[fn + " | T2->CUSUM"] = {"all": f1(al, allsel), **{str(cd): f1(al, cond == cd) for cd in dict.fromkeys(cond)}}
    return out


if __name__ == "__main__":
    os.makedirs(os.path.join(ROOT, "results", "a5_explore"), exist_ok=True)
    for name in sys.argv[1].split(","):
        t0 = time.time()
        units = None if name == "uschad" else D5.load_units(name)
        R = [one(name, s, units) for s in range(5)]
        json.dump(R, open(os.path.join(ROOT, "results", "a5_explore", name + "_two_basis.json"), "w"))
        conds = [k for k in R[0][next(iter(R[0]))] if k != "all"]
        print(f"\n=== {name}, validation units, B={B}, mean F1 over 5 seeds")
        print(f"{'features | rule':48s} {'all':>6s}  " + " ".join(f"{cd[:10]:>10s}" for cd in conds))
        for k in R[0]:
            print(f"{k:48s} {np.mean([r[k]['all'] for r in R]):6.3f}  " + " ".join(f"{np.mean([r[k].get(cd, np.nan) for r in R]):10.2f}" for cd in conds))
        print(f"   ({time.time() - t0:.0f} s)", flush=True)
