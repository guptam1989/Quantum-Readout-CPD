"""A4 design exploration on USC-HAD. Uses ONLY training and validation subjects (tuning transitions a_tu);
test streams and test-subject change-free streams are not read. Also prints AFDB event counts (no outcomes).

python -I explore_a4.py
"""
import os, sys, json
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(ROOT, "src"))
import numpy as np
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp
import charts as C, charts2 as C2, detect, data_a4 as D4, data_real as DR

TARGET, TOL = 1e-3, DR.HAD_TOL
RS = [0.05, 0.1, 0.2, 0.4, 0.7, 1.0]
MULTI = {"multi(0.05,0.2,0.8)": [0.05, 0.2, 0.8], "multi(0.05,0.3)": [0.05, 0.3], "multi(0.05,1)": [0.05, 1.0],
         "multi(0.05,0.1,0.2,0.4,0.8)": [0.05, 0.1, 0.2, 0.4, 0.8]}
KS = [0.25, 0.5, 1.0, 2.0]


def one(args):
    seed, B = args
    d = D4.load_uschad(os.path.join(ROOT, "data", "uschad", "USC-HAD"), seed, B)
    atr, av, at, c = d["a_tr"], d["a_va"], d["a_tu"], d["c_tu"]
    if B == 0:                                       # reproducibility check against the A3 cache
        z = np.load(os.path.join(ROOT, "results", "real_data", f"uschad_seed{seed}.npz"))
        same = bool(np.allclose(z["a_te"], d["a_te"]) and np.allclose(z["a_va"], d["a_va"]))
    else:
        same = None
    rng = np.random.default_rng([seed, 77, B])
    out = {"seed": seed, "B": B, "same_as_A3": same, "n_val": int(av.shape[0]), "n_tune": int(at.shape[0]), "n_train": int(len(atr)), "res": {}}
    mon = lambda x: x[:, B:]

    def stat(al):
        e = C2.ev(al, c, TOL, B)
        return {"f1": 2 * e["tp"] / max(1, 2 * e["tp"] + e["fp"] + e["fn"]), "fa": 1000 * e["fp"] / e["n_prewin"],
                "rec": e["tp"] / max(1, e["tp"] + e["fn"]), "delay": float(np.median(e["delays"])) if e["delays"] else float("nan")}

    def zread(a, n):
        p1 = np.sin(a / 2) ** 2
        return (1 - 2 * p1) if n is None else 1.0 - 2.0 * rng.binomial(n, p1) / n

    feats = {"classical": (atr, av, at)}
    for n in (1, 16, None):
        feats[f"Z n={'exact' if n is None else n}"] = (zread(atr, n), zread(av, n), zread(at, n))
    for fn, (xtr, xv, xt) in feats.items():
        t2 = C.T2().fit(xtr)
        for nm, rs in list({f"r={r}": [r] for r in RS}.items()) + list(MULTI.items()):
            hs, _ = C2.calibrate_multi(mon(xv), t2.mu, t2.P, rs, TARGET)
            al = np.zeros(xt.shape[:2], bool)
            al[:, B:] = C2.multi_alarms(mon(xt), t2.mu, t2.P, rs, hs)
            out["res"][f"{fn} | MEWMA {nm}"] = stat(al)
        sv, st = t2.score(xv.reshape(-1, 8)).reshape(xv.shape[:2]), t2.score(xt.reshape(-1, 8)).reshape(xt.shape[:2])
        zv, zt = detect.standardise(mon(sv), mon(st))
        for k in KS:
            h, _ = detect.calibrate_threshold(zv, TARGET, k)
            al = np.zeros(xt.shape[:2], bool)
            al[:, B:] = detect.cusum_alarms(zt, h, k)
            out["res"][f"{fn} | T2->CUSUM k={k}"] = stat(al)
    return out


if __name__ == "__main__":
    mp.freeze_support()
    jobs = [(s, B) for s in range(5) for B in (0, D4.HAD_B)]
    with ProcessPoolExecutor(10, mp_context=mp.get_context("spawn")) as ex:
        R = list(ex.map(one, jobs))
    os.makedirs(os.path.join(ROOT, "results", "a4_explore"), exist_ok=True)
    json.dump(R, open(os.path.join(ROOT, "results", "a4_explore", "uschad_validation_subjects.json"), "w"))
    for B in (0, D4.HAD_B):
        rr = [r for r in R if r["B"] == B]
        print(f"\n=== USC-HAD validation subjects, warm-up B={B}; A3 reproduced: {[r['same_as_A3'] for r in rr]}; "
              f"val streams {[r['n_val'] for r in rr]}, tuning events {[r['n_tune'] for r in rr]}, train windows {[r['n_train'] for r in rr]}")
        print(f"{'method':48s} {'F1':>6s} {'recall':>7s} {'FA/1000':>8s} {'delay(w)':>8s}")
        for k in rr[0]["res"]:
            g = lambda f: np.nanmean([r["res"][k][f] for r in rr])
            print(f"{k:48s} {g('f1'):6.3f} {g('rec'):7.3f} {g('fa'):8.2f} {g('delay'):8.1f}")
    root = os.path.join(ROOT, "data", "afdb")
    tot, per = 0, []
    for rec in D4.af_records(root):
        beats, segs, ns = D4.af_meta(root, rec)
        ev = D4.af_events(segs, ns)
        nN = sum(max(0, (e - s - 60 * D4.AF_FS) // D4.AF_NS_STREAM) for s, e, a in segs if a == "(N")
        rr = np.diff(beats) / D4.AF_FS
        per.append((rec, len(ev), int(nN), len(beats), round(float(np.median(rr)), 3)))
        tot += len(ev)
    print("\nAFDB (record, qualifying AF onsets, change-free N streams available, beats, median RR s):")
    for p in per:
        print("  ", p)
    print("total qualifying onsets:", tot, "; records with >= 1:", sum(p[1] > 0 for p in per))
