"""NumPy-only: Stage 1E (multi-rate chart on synthetic streams) against Stage 1 and Stage 1D results -> results/stage1e_report/."""
import os, json, glob
import numpy as np
from scipy import stats

ROOT = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(ROOT, "results", "stage1e_report")
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(13)
R = {}
for pat in ("stage1g", "stage1f", "stage1e", "stage1d", "stage1"):
    for f in sorted(glob.glob(os.path.join(ROOT, "results", pat, "seed*_s*.json"))):
        j = json.load(open(f))
        for nm, m in j["models"].items():
            for cd, v in m["conditions"].items():
                R.setdefault(nm, {})[(j["seed"], j["sigma"], cd)] = v
f1 = lambda v: 2 * v["tp"] / max(1, 2 * v["tp"] + v["fp"] + v["fn"])
md = lambda rows, cols: "\n".join(["| " + " | ".join(cols) + " |", "|" + "|".join("---" for _ in cols) + "|"] +
                                  ["| " + " | ".join(str(r[c]) for c in cols) + " |" for r in rows])


def summ(nm):
    seeds = sorted({k[0] for k in R[nm]})
    sf = np.array([np.mean([f1(v) for k, v in R[nm].items() if k[0] == s]) for s in seeds])
    h = stats.t.ppf(0.975, len(sf) - 1) * sf.std(ddof=1) / np.sqrt(len(sf))
    V = list(R[nm].values())
    fp = sum(v["fp"] for v in V); npre = sum(v["n_prewin"] for v in V)
    dl = np.concatenate([np.asarray(v["delays"], float) for v in V]) * 0.5
    return {"Model": nm, "Event F1 [95% CI over seeds]": f"{sf.mean():.3f} [{sf.mean() - h:.3f}, {sf.mean() + h:.3f}]",
            "Median delay (s)": f"{np.median(dl):.1f}", "FA per 1000 windows (test)": f"{1000 * fp / npre:.2f}", "Conditions": len(V)}


def paired(a, b):
    ks = sorted(set(R[a]) & set(R[b]))
    d = np.array([f1(R[a][k]) - f1(R[b][k]) for k in ks])
    bs = rng.choice(d, (5000, len(d))).mean(1)
    return d.mean(), np.percentile(bs, 2.5), np.percentile(bs, 97.5), stats.wilcoxon(d).pvalue if np.any(d != 0) else 1.0, len(d)


names = ["Z-MEWMA multi n=1", "Z-MEWMA multi n=2", "Z-MEWMA multi n=4", "Z-MEWMA multi n=16", "Z-MEWMA multi n=64", "Z-MEWMA multi n=exact", "Classical MEWMA multi",
         "ZX-MEWMA multi n=1+1", "ZX-MEWMA multi n=2+2", "ZX-MEWMA multi n=8+8", "ZX-MEWMA multi n=32+32", "ZX-MEWMA multi n=exact", "Classical two-moment MEWMA multi",
         "ZX-T2->CUSUM n=1+1", "ZX-T2->CUSUM n=8+8", "ZX-T2->CUSUM n=exact",
         "Z-MEWMA n=1", "Z-MEWMA n=16", "Z-MEWMA n=exact", "Classical MEWMA (8 angles)", "Classical T2->CUSUM (8 angles)", "QAE L=1", "QAE L=3", "AE h=1", "AE h=2"]
rows = [summ(n) for n in names if n in R]
tests = [("S1", "Z-MEWMA multi n=1", "QAE L=1", "lower CI bound > 0", lambda m, lo: lo > 0),
         ("S2", "Z-MEWMA multi n=16", "Classical MEWMA multi", "lower CI bound > -0.02", lambda m, lo: lo > -0.02),
         ("S3", "Z-MEWMA multi n=16", "Z-MEWMA n=16", "lower CI bound > -0.02", lambda m, lo: lo > -0.02),
         ("multi-rate vs r=0.05, 1 shot", "Z-MEWMA multi n=1", "Z-MEWMA n=1", "reported", None),
         ("multi-rate vs r=0.05, classical", "Classical MEWMA multi", "Classical MEWMA (8 angles)", "reported", None),
         ("vs per-window classical score", "Z-MEWMA multi n=16", "Classical T2->CUSUM (8 angles)", "reported", None),
         ("vs classical AE", "Z-MEWMA multi n=16", "AE h=1", "reported", None),
         ("T1", "ZX-MEWMA multi n=8+8", "Z-MEWMA multi n=16", "lower CI bound > 0", lambda m, lo: lo > 0),
         ("T2", "ZX-MEWMA multi n=8+8", "Classical two-moment MEWMA multi", "lower CI bound > -0.02", lambda m, lo: lo > -0.02),
         ("E3 (expected to fail)", "ZX-T2->CUSUM n=1+1", "ZX-MEWMA multi n=1+1", "lower CI bound > 0", lambda m, lo: lo > 0),
         ("Z+X per-window 2 shots vs QAE L=1", "ZX-T2->CUSUM n=1+1", "QAE L=1", "reported", None),
         ("Z+X 2 shots vs Z 2 shots", "ZX-MEWMA multi n=1+1", "Z-MEWMA multi n=2", "reported", None),
         ("classical two-moment chart vs classical chart", "Classical two-moment MEWMA multi", "Classical MEWMA multi", "reported", None)]
hrows = []
for h, a, b, crit, ok in tests:
    if a in R and b in R:
        m, lo, hi, p, n = paired(a, b)
        hrows.append({"Test": h, "A": a, "B": b, "F1 diff (A-B)": f"{m:+.3f}", "95% CI": f"[{lo:+.3f}, {hi:+.3f}]", "Wilcoxon p": f"{p:.1e}", "Pairs": n,
                      "Criterion": crit, "Outcome": "-" if ok is None else ("SUPPORTED" if ok(m, lo) else "NOT SUPPORTED")})
open(os.path.join(OUT, "table_main.md"), "w", encoding="utf-8").write(md(rows, list(rows[0].keys())))
open(os.path.join(OUT, "table_hypotheses.md"), "w", encoding="utf-8").write(md(hrows, list(hrows[0].keys())))
print(md(rows, list(rows[0].keys()))); print(); print(md(hrows, list(hrows[0].keys())))
key = [n for n in ("Z-MEWMA multi n=16", "ZX-MEWMA multi n=8+8", "ZX-MEWMA multi n=1+1", "ZX-T2->CUSUM n=1+1", "Classical MEWMA multi", "Classical two-moment MEWMA multi", "Classical T2->CUSUM (8 angles)", "QAE L=1") if n in R]
trows = []
for ct in dict.fromkeys(k[2].split("|")[0] for k in R[key[0]]):
    r = {"Change type": ct}
    for n in key:
        c3 = np.sum([[v["tp"], v["fp"], v["fn"]] for k, v in R[n].items() if k[2].split("|")[0] == ct], axis=0)
        r[n] = f"{2 * c3[0] / max(1, 2 * c3[0] + c3[1] + c3[2]):.3f}"
    trows.append(r)
open(os.path.join(OUT, "table_by_change_type.md"), "w", encoding="utf-8").write(md(trows, ["Change type"] + key))
print(); print(md(trows, ["Change type"] + key))
