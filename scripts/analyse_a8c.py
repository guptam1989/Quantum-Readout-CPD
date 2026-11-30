"""Amendment A8, Part C (classical sensor data): hypothesis C6 and the fairness additions reported without criterion.
C6: the combined rule at 1+1 shots (A6 closed6 result of the same unit, B = 10) against the spectral QAE and the trained QAE L=1, each read with
2 shots (cls8), paired over seed x regime cells, pooled over the nine datasets (bootstrap 5,000; lower bound > 0), per dataset, and a Wilcoxon
signed-rank test over the nine dataset means. Fairness: tuned LSTM-AE, NEWMA, alpha sweep (F1 at a realised 1 false alarm per 1,000 windows on
change-free test streams, linear interpolation on the sweep), QAE grid extended to L = 3 (four datasets). Writes results/a8/a8c_report.json.
python -I scripts/analyse_a8c.py [ROOT]
"""
import os, sys, json, glob, re
import numpy as np

ROOT = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
NBOOT = 5000
PROP = "ZX-Combined n=1+1"
C6_COMP = ("Spectral QAE shots=2", "QAE L=1 shots=2")
SWEEP = ("ZX-Combined n=1+1", "ZX-Combined n=8+8", "Spectral QAE", "AE h=1", "BOCPD m=20")


def F(e):
    d = 2 * e["tp"] + e["fp"] + e["fn"]
    return 2 * e["tp"] / d if d else 0.0


def boot(d, seed=0):
    d = np.asarray(d, float)
    r = np.random.default_rng(seed)
    m = d[r.integers(0, len(d), (NBOOT, len(d)))].mean(1)
    return float(d.mean()), float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))


def load(sub, task, B=10):
    """dataset -> seed -> models of the task's unit files."""
    out = {}
    for p in sorted(glob.glob(os.path.join(RES, sub, f"*_B{B}_seed*_fold0_{task}.json"))):
        j = json.load(open(p))
        out.setdefault(j["dataset"], {})[j["seed"]] = j
    return out


def cells(unit_models, name):
    m = unit_models.get(name)
    return {cd: v for cd, v in m["conditions"].items()} if m else None


def paired_cells(A, B, ds, na, nb):
    """per (seed, condition) F1 differences for datasets where both files exist."""
    d = []
    for s in sorted(set(A.get(ds, {})) & set(B.get(ds, {}))):
        ca, cb = cells(A[ds][s]["models"], na), cells(B[ds][s]["models"], nb)
        if ca is None or cb is None:
            continue
        for cd in sorted(set(ca) & set(cb)):
            d.append(F(ca[cd]) - F(cb[cd]))
    return np.array(d)


def seed_f1(U, ds, name):
    """mean over seeds of the F1 pooled over each seed's conditions (as in the paper tables)."""
    v = []
    for s, j in sorted(U.get(ds, {}).items()):
        m = j["models"].get(name)
        if m is None:
            continue
        t = np.sum([[c["tp"], c["fp"], c["fn"]] for c in m["conditions"].values()], 0)
        v.append(F({"tp": t[0], "fp": t[1], "fn": t[2]}))
    return (float(np.mean(v)), len(v)) if v else (None, 0)


def fa_and_f1(U, ds, name):
    fp = n = 0
    t = np.zeros(3)
    for s, j in U.get(ds, {}).items():
        m = j["models"].get(name)
        if m is None:
            return None
        fp += m["free"]["fp"]; n += m["free"]["n"]
        t += np.sum([[c["tp"], c["fp"], c["fn"]] for c in m["conditions"].values()], 0)
    return 1000 * fp / n if n else None, F({"tp": t[0], "fp": t[1], "fn": t[2]})


def interp_at(points, x0=1.0):
    """linear interpolation of F1 at a realised FA of x0 per 1,000 windows; None if the sweep does not bracket x0."""
    pts = sorted((fa, f) for fa, f in points if fa is not None)
    for (a, fa_), (b, fb) in zip(pts, pts[1:]):
        if a <= x0 <= b:
            return fa_ if b == a else fa_ + (fb - fa_) * (x0 - a) / (b - a)
    return None


def main():
    C8, C6, Q3, T7 = load("a8", "cls8"), load("a6", "closed6"), load("a8", "qae3"), load("a7", "qaetune7")
    ds_all = sorted(set(C8) & set(C6))
    rep = {"datasets": ds_all, "seeds": {ds: len(set(C8[ds]) & set(C6[ds])) for ds in ds_all}, "C6": {}, "fairness": {}}
    try:
        from scipy import stats
    except Exception:
        stats = None
    for comp in C6_COMP:
        pooled, per_ds, dmeans = [], {}, []
        for ds in ds_all:
            d = paired_cells(C6, C8, ds, PROP, comp)
            if len(d) == 0:
                continue
            m, lo, hi = boot(d)
            per_ds[ds] = {"diff": m, "ci": [lo, hi], "cells": int(len(d))}
            pooled.append(d); dmeans.append(m)
        allc = np.concatenate(pooled) if pooled else np.array([])
        m, lo, hi = boot(allc) if len(allc) else (np.nan, np.nan, np.nan)
        w = None
        if stats is not None and len(dmeans) >= 5 and np.any(np.array(dmeans) != 0):
            w = float(stats.wilcoxon(dmeans).pvalue)
        rep["C6"][comp] = {"diff": m, "ci": [lo, hi], "cells": int(len(allc)), "supported": bool(lo > 0), "per_dataset": per_ds,
                           "wilcoxon_p_over_datasets": w, "n_datasets": len(dmeans),
                           "datasets_positive": int(sum(x > 0 for x in dmeans))}
    # fairness additions (no criterion)
    tab = {}
    for ds in ds_all:
        row = {"combined_1+1": seed_f1(C6, ds, PROP)[0], "combined_8+8": seed_f1(C6, ds, "ZX-Combined n=8+8")[0]}
        for nm in ("LSTM-AE tuned", "NEWMA", "Spectral QAE shots=2", "QAE L=1 shots=2"):
            row[nm] = seed_f1(C8, ds, nm)[0]
        ch = [j["models"]["LSTM-AE tuned"].get("hidden"), ] if False else None
        row["lstm_choice"] = {f'{j["models"]["LSTM-AE tuned"].get("hidden")}x{j["models"]["LSTM-AE tuned"].get("context")}': 0
                              for j in C8[ds].values() if "LSTM-AE tuned" in j["models"]}
        cnt = {}
        for j in C8[ds].values():
            if "LSTM-AE tuned" in j["models"]:
                k = f'{j["models"]["LSTM-AE tuned"].get("hidden")}x{j["models"]["LSTM-AE tuned"].get("context")}'
                cnt[k] = cnt.get(k, 0) + 1
        row["lstm_choice"] = cnt
        sw = {}
        for fam in SWEEP:
            pts = []
            for nm in [n for n in next(iter(C8[ds].values()))["models"] if n.startswith(fam + " [alpha=")]:
                r = fa_and_f1(C8, ds, nm)
                if r:
                    pts.append(r)
            sw[fam] = {"points": pts, "f1_at_1_per_1000": interp_at(pts)}
        row["alpha_sweep"] = sw
        tab[ds] = row
    rep["fairness"]["per_dataset"] = tab
    q3 = {}
    for ds in sorted(Q3):
        q3[ds] = {"QAE tuned L<=3": seed_f1(Q3, ds, "QAE tuned L<=3")[0], "QAE tuned (A7, L<=2)": seed_f1(T7, ds, "QAE tuned")[0],
                  "combined_1+1": seed_f1(C6, ds, PROP)[0],
                  "chosen_L": {str(L): sum(1 for j in Q3[ds].values() if j.get("chosen", {}).get("L") == L) for L in (1, 2, 3)}}
    rep["fairness"]["qae_L3"] = q3
    json.dump(rep, open(os.path.join(RES, "a8", "a8c_report.json"), "w"), indent=1)
    print("Part C datasets:", ds_all, "seeds:", rep["seeds"])
    for comp, r in rep["C6"].items():
        print(f"C6 vs {comp}: {r['diff']:+.3f} [{r['ci'][0]:+.3f}, {r['ci'][1]:+.3f}] over {r['cells']} cells "
              f"({'SUPPORTED' if r['supported'] else 'NOT SUPPORTED'}); positive on {r['datasets_positive']}/{r['n_datasets']} datasets; "
              f"Wilcoxon p {r['wilcoxon_p_over_datasets']}")
        for ds, x in r["per_dataset"].items():
            print(f"   {ds:12s} {x['diff']:+.3f} [{x['ci'][0]:+.3f}, {x['ci'][1]:+.3f}] ({x['cells']} cells)")
    print("mean F1 per dataset (fairness):")
    for ds, row in tab.items():
        f = lambda v: "  -  " if v is None else f"{v:.3f}"
        print(f"   {ds:12s} comb1+1 {f(row['combined_1+1'])} comb8+8 {f(row['combined_8+8'])} LSTM-AE {f(row['LSTM-AE tuned'])} "
              f"NEWMA {f(row['NEWMA'])} specQAE2 {f(row['Spectral QAE shots=2'])} QAE2 {f(row['QAE L=1 shots=2'])} | F1 at 1/1000: " +
              " ".join(f"{fam.split()[0]}{'' if 'n=' not in fam else fam.split('n=')[1]} {f(v['f1_at_1_per_1000'])}"
                       for fam, v in row["alpha_sweep"].items()))
    for ds, r in q3.items():
        print(f"   QAE L<=3 {ds:10s} {r['QAE tuned L<=3']} vs A7 tuned {r['QAE tuned (A7, L<=2)']} vs comb1+1 {r['combined_1+1']} chosen L {r['chosen_L']}")


if __name__ == "__main__":
    main()
