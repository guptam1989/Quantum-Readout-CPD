"""A5 sanity check on the new datasets. Uses ONLY training and validation units (tuning transitions a_tu built from the
validation units); test streams and test-unit change-free streams are not read. No setting is tuned here: the USC-HAD
settings of A4 are applied unchanged. Output: results/a5_explore/<dataset>.json

python -I explore_a5.py motionsense,wisdm,cwru,pamap2
"""
import os, sys, json, time
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(ROOT, "src"))
import numpy as np
import charts as C, charts2 as C2, detect, data_a5 as D5

TARGET, TOL, MULTI = 1e-3, D5.TOL, (0.05, 0.2, 0.8)


def one(name, seed, B, units):
    d = D5.load_switch(name, seed, B, units)
    atr, av, at, c, cond = d["a_tr"], d["a_va"], d["a_tu"], d["c_tu"], d["cond_tu"]
    rng = np.random.default_rng([seed, 78, B])
    out = {"seed": seed, "B": B, "n_units": d["n_units"].tolist(), "n_train": int(len(atr)), "n_val": int(av.shape[0]), "n_tune": int(at.shape[0]),
           "pca_var": float(d["pca_var"].sum()), "res": {}, "by_cond": {}}
    mon = lambda x: x[:, B:]

    def stat(al, sel=None):
        sel = np.ones(len(c), bool) if sel is None else sel
        e = C2.ev(al[sel], c[sel], TOL, B)
        return {"f1": 2 * e["tp"] / max(1, 2 * e["tp"] + e["fp"] + e["fn"]), "fa": 1000 * e["fp"] / max(1, e["n_prewin"]),
                "rec": e["tp"] / max(1, e["tp"] + e["fn"]), "delay": float(np.median(e["delays"])) if e["delays"] else float("nan")}

    def zread(a, n):
        p1 = np.sin(a / 2) ** 2
        return (1 - 2 * p1) if n is None else 1.0 - 2.0 * rng.binomial(n, p1) / n

    feats = {"classical": (atr, av, at)}
    for n in (1, 16):
        feats[f"Z n={n}"] = (zread(atr, n), zread(av, n), zread(at, n))
    for fn, (xtr, xv, xt) in feats.items():
        t2 = C.T2().fit(xtr)
        hs, _ = C2.calibrate_multi(mon(xv), t2.mu, t2.P, MULTI, TARGET)
        al = np.zeros(xt.shape[:2], bool)
        al[:, B:] = C2.multi_alarms(mon(xt), t2.mu, t2.P, MULTI, hs)
        out["res"][f"{fn} | multi-rate MEWMA"] = stat(al)
        if fn == "Z n=1":
            out["by_cond"] = {str(cd): stat(al, cond == cd)["f1"] for cd in dict.fromkeys(cond)}
        sv, st = t2.score(xv.reshape(-1, 8)).reshape(xv.shape[:2]), t2.score(xt.reshape(-1, 8)).reshape(xt.shape[:2])
        zv, zt = detect.standardise(mon(sv), mon(st))
        h, _ = detect.calibrate_threshold(zv, TARGET, 0.5)
        al = np.zeros(xt.shape[:2], bool)
        al[:, B:] = detect.cusum_alarms(zt, h, 0.5)
        out["res"][f"{fn} | T2->CUSUM"] = stat(al)
    return out


if __name__ == "__main__":
    os.makedirs(os.path.join(ROOT, "results", "a5_explore"), exist_ok=True)
    for name in sys.argv[1].split(","):
        t0 = time.time()
        units = D5.load_units(name)
        R = [one(name, s, B, units) for s in range(5) for B in (D5.B_WARM, 0)]
        json.dump(R, open(os.path.join(ROOT, "results", "a5_explore", name + ".json"), "w"))
        for B in (D5.B_WARM, 0):
            rr = [r for r in R if r["B"] == B]
            print(f"\n=== {name}, validation units, warm-up B={B}: units train/val/test {rr[0]['n_units']}, train windows {[r['n_train'] for r in rr]}, "
                  f"val streams {[r['n_val'] for r in rr]}, tuning events {[r['n_tune'] for r in rr]}, PCA(8) variance {np.mean([r['pca_var'] for r in rr]):.3f}")
            print(f"{'method':34s} {'F1':>6s} {'recall':>7s} {'FA/1000':>8s} {'delay(w)':>8s}   F1 by seed")
            for k in rr[0]["res"]:
                g = lambda f: np.nanmean([r["res"][k][f] for r in rr])
                print(f"{k:34s} {g('f1'):6.3f} {g('rec'):7.3f} {g('fa'):8.2f} {g('delay'):8.1f}   " + " ".join(f"{r['res'][k]['f1']:.2f}" for r in rr))
            if B:
                cds = sorted({cd for r in rr for cd in r["by_cond"]})
                print("   Z n=1 multi-rate, F1 by regime: " + ", ".join(f"{cd} {np.mean([r['by_cond'][cd] for r in rr if cd in r['by_cond']]):.2f}" for cd in cds))
        print(f"   ({time.time() - t0:.0f} s)", flush=True)
