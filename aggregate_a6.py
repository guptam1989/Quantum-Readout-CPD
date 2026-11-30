"""NumPy/SciPy/Matplotlib aggregation for Amendment A6 -> results/a6_report/ and paper/ (tables, figures, numbers.tex).

Every number used in the manuscript is written to paper/numbers.tex as \\setR{key}{value} and read there with \\R{key}.
F1 = mean over seeds of the per-seed F1 pooled over regimes (t interval); paired tests over seed x regime cells
(bootstrap 5,000, Wilcoxon). Works on partial results: each table states how many seeds entered.

python -I aggregate_a6.py
"""
import os, sys, json, glob, re
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(ROOT, "src"))
import data_a6 as D6, data_a5 as D5

OUT = os.path.join(ROOT, "results", "a6_report")
PAPER = os.path.join(ROOT, "paper")
for d in (OUT, os.path.join(PAPER, "tables"), os.path.join(PAPER, "figures")):
    os.makedirs(d, exist_ok=True)
rng = np.random.default_rng(66)
NB, PB = 5000, 10
NEWD = ["harth", "har70plus", "dsads", "paderborn"]
OLDD = ["uschad", "motionsense", "wisdm", "cwru", "pamap2"]
REAL = NEWD + OLDD
NAME = {"harth": "HARTH", "har70plus": "HAR70+", "dsads": "DSADS", "paderborn": "Paderborn", "uschad": "USC-HAD", "motionsense": "MotionSense",
        "wisdm": "WISDM", "cwru": "CWRU", "pamap2": "PAMAP2", "synthetic": "Synthetic"}
STRIDE_S = {"uschad": 0.5, **{k: v["stride_s"] for k, v in D5.SETS.items()}, "synthetic": 0.5}
KEY = [("Z+X combined, 1+1 shots", "ZX-Combined n=1+1"), ("Z+X combined, 8+8 shots", "ZX-Combined n=8+8"), ("Z+X combined, exact", "ZX-Combined n=exact"),
       ("Z+X chart, 1+1 shots", "ZX-MEWMA multi n=1+1"), ("Z+X chart, 8+8 shots", "ZX-MEWMA multi n=8+8"),
       ("Z+X per-window score, 1+1 shots", "ZX-T2->CUSUM n=1+1"), ("Z+X per-window score, 8+8 shots", "ZX-T2->CUSUM n=8+8"),
       ("Z chart, 1 shot", "Z-MEWMA multi n=1"), ("Z chart, 16 shots", "Z-MEWMA multi n=16"),
       ("Classical two-moment combined", "Classical two-moment Combined"), ("Classical two-moment combined, LW", "Classical two-moment Combined LW"),
       ("Classical combined", "Classical Combined"), ("Classical chart", "Classical MEWMA multi"), ("Classical per-window T2", "Classical T2->CUSUM"),
       ("Classical per-window T2, LW", "Classical T2->CUSUM LW"), ("Mahalanobis", "Mahalanobis"), ("Classical AE h=1", "AE h=1"), ("Classical AE h=2", "AE h=2"),
       ("Trained QAE L=1, exact", "QAE L=1"), ("Trained QAE L=1, 1,024 shots", "QAE L=1 shots=1024"), ("Trained QAE L=1, 16 shots", "QAE L=1 shots=16"),
       ("Trained QAE L=1, 1 shot", "QAE L=1 shots=1")]
LAB = {m: l for l, m in KEY}
NUM = {}


def setR(k, v):
    NUM[k] = v


def F(tp, fp, fn):
    den = 2 * tp + fp + fn
    return float(2 * tp / den) if den > 0 else 0.0


def md(rows, cols):
    return "\n".join(["| " + " | ".join(cols) + " |", "|" + "|".join("---" for _ in cols) + "|"] +
                     ["| " + " | ".join(str(r.get(c, "-")) for c in cols) + " |" for r in rows])


def save(name, rows, cols):
    if not rows:
        return
    open(os.path.join(OUT, name + ".md"), "w", encoding="utf-8").write(md(rows, cols) + "\n")
    open(os.path.join(OUT, name + ".csv"), "w", encoding="utf-8").write(
        ",".join(cols) + "\n" + "\n".join(",".join(str(r.get(c, "-")).replace(",", ";") for c in cols) for r in rows) + "\n")


def tex_escape(s):
    return str(s).replace("&", "\\&").replace("%", "\\%").replace("_", "\\_").replace("#", "\\#").replace("->", "$\\to$")


def save_tex(name, rows, cols, colfmt=None, bold=None):
    if not rows:
        return
    colfmt = colfmt or "l" + "c" * (len(cols) - 1)
    L = ["\\begin{tabular}{%s}" % colfmt, "\\toprule", " & ".join(tex_escape(c) for c in cols) + " \\\\", "\\midrule"]
    for r in rows:
        if r.get("_rule"):
            L.append("\\midrule")
            continue
        cells = []
        for c in cols:
            v = tex_escape(r.get(c, "--"))
            if bold and (r.get("_key"), c) in bold:
                v = "\\textbf{%s}" % v
            cells.append(v)
        L.append(" & ".join(cells) + " \\\\")
    L += ["\\bottomrule", "\\end{tabular}"]
    open(os.path.join(PAPER, "tables", name + ".tex"), "w", encoding="utf-8").write("\n".join(L) + "\n")


def entry():
    return {"cells": {}, "matched": {}, "natural": {}, "fp_free": 0, "n_free": 0, "val_fa": [], "seeds": set()}


def add(R, ds, B, nm, m, seed):
    e = R.setdefault(ds, {}).setdefault(B, {}).setdefault(nm, entry())
    e["seeds"].add(seed)
    for cd, v in m.get("conditions", {}).items():
        e["cells"][(seed, cd)] = v
    for cd, v in m.get("matched", {}).get("conditions", {}).items():
        e["matched"][(seed, cd)] = v
    for cd, v in m.get("natural", {}).items():
        e["natural"][(seed, cd)] = v
    if "free" in m:
        e["fp_free"] += m["free"]["fp"]; e["n_free"] += m["free"]["n"]
    e["val_fa"].append(m.get("val_fa_rate", np.nan))


R, META = {}, {}
for f in sorted(glob.glob(os.path.join(ROOT, "results", "a6", "*_fold0_*.json"))):
    j = json.load(open(f))
    for nm, m in j["models"].items():
        add(R, j["dataset"], j["B"], nm, m, j["seed"])
    META.setdefault((j["dataset"], j["B"], j["task"]), []).append(j)
for f in sorted(glob.glob(os.path.join(ROOT, "results", "stage1h", "*.json"))):
    j = json.load(open(f))
    seed = j["seed"] * 10 + int(round(j["sigma"] * 2))                    # one "unit" per (seed, sigma)
    for nm, m in j["models"].items():
        add(R, "synthetic", 0, nm, m, seed)
    META.setdefault(("synthetic", 0, "closed6"), []).append(j)
DS_ALL = [d for d in REAL if d in R and PB in R[d]] + (["synthetic"] if "synthetic" in R else [])
BOF = lambda ds: 0 if ds == "synthetic" else PB


def point_ci(cells):
    bs = {}
    for (s, cd), v in cells.items():
        bs[s] = bs.get(s, np.zeros(3)) + np.array([v["tp"], v["fp"], v["fn"]])
    sf = np.array([F(*bs[s]) for s in sorted(bs)])
    h = stats.t.ppf(0.975, len(sf) - 1) * sf.std(ddof=1) / np.sqrt(len(sf)) if len(sf) > 1 else float("nan")
    return float(sf.mean()), float(sf.mean() - h), float(sf.mean() + h), sf


def paired(ca, cb):
    ks = sorted(set(ca) & set(cb))
    if len(ks) < 2:
        return None
    d = np.array([F(ca[k]["tp"], ca[k]["fp"], ca[k]["fn"]) - F(cb[k]["tp"], cb[k]["fp"], cb[k]["fn"]) for k in ks])
    bs = rng.choice(d, (NB, len(d))).mean(1)
    p = stats.wilcoxon(d).pvalue if np.any(d != 0) else 1.0
    return float(d.mean()), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5)), float(p), len(d)


def ptex(p):
    """p-value as LaTeX a x 10^b."""
    if not np.isfinite(p):
        return "--"
    if p >= 0.01:
        return f"{p:.3f}"
    m, e = f"{p:.1e}".split("e")
    return "$" + m + chr(92) + "times10^{" + str(int(e)) + "}$"


def rank_biserial(ca, cb):
    """Matched-pairs rank-biserial correlation of the paired cell F1 differences (zeros dropped)."""
    ks = sorted(set(ca) & set(cb))
    d = np.array([F(ca[k]["tp"], ca[k]["fp"], ca[k]["fn"]) - F(cb[k]["tp"], cb[k]["fp"], cb[k]["fn"]) for k in ks])
    d = d[d != 0]
    if len(d) == 0:
        return 0.0
    rk = stats.rankdata(np.abs(d))
    return float((rk[d > 0].sum() - rk[d < 0].sum()) / rk.sum())


def get(ds, nm, B=None):
    B = BOF(ds) if B is None else B
    return R.get(ds, {}).get(B, {}).get(nm)


def fmt3(x):
    return f"{x:.3f}"


def sgn3(x):
    return f"{x:+.3f}"


def kslug(s):
    return re.sub(r"[^a-z0-9]+", "", s.lower())


# ---------------------------------------------------------------- per-dataset main tables
SUM = {}
for ds in DS_ALL:
    rows = []
    for lab, nm in KEY:
        e = get(ds, nm)
        if e is None or not e["cells"]:
            continue
        f, lo, hi, sf = point_ci(e["cells"])
        V = list(e["cells"].values())
        tp = sum(v["tp"] for v in V); fp = sum(v["fp"] for v in V); fn = sum(v["fn"] for v in V); npre = sum(v["n_prewin"] for v in V)
        dl = np.array([d for v in V for d in v["delays"]], float) * STRIDE_S[ds]
        fm = point_ci(e["matched"]) if e["matched"] else None
        fa_free = 1000 * e["fp_free"] / e["n_free"] if e["n_free"] else float("nan")
        SUM[(ds, nm)] = dict(f1=f, lo=lo, hi=hi, seeds=len(sf), events=tp + fn, prec=tp / max(1, tp + fp), rec=tp / max(1, tp + fn),
                             delay=float(np.median(dl)) if len(dl) else float("nan"), fa_free=fa_free, fa_pre=1000 * fp / max(1, npre), sf=sf)
        rows.append({"Model": lab, "_key": nm, "Event F1 [95% CI]": f"{f:.3f} [{lo:.3f}, {hi:.3f}]", "Precision": f"{tp / max(1, tp + fp):.3f}",
                     "Recall": f"{tp / max(1, tp + fn):.3f}", "Median delay (s)": (f"{np.median(dl):.2f}" if STRIDE_S[ds] < 0.1 else f"{np.median(dl):.1f}") if len(dl) else "-",
                     "FA/1000 (change-free test)": "-" if np.isnan(fa_free) else f"{fa_free:.2f}", "FA/1000 (validation)": f"{1000 * np.nanmean(e['val_fa']):.2f}",
                     "F1 at matched FA": f"{fm[0]:.3f}" if fm else "-", "Events": tp + fn, "Seeds": len(sf)})
        setR(f"f1-{kslug(ds)}-{kslug(nm)}", fmt3(f))
        if not np.isnan(fa_free):
            setR(f"fa-{kslug(ds)}-{kslug(nm)}", f"{fa_free:.2f}")
        if fm:
            setR(f"fm-{kslug(ds)}-{kslug(nm)}", fmt3(fm[0]))
        if len(dl):
            setR(f"dl-{kslug(ds)}-{kslug(nm)}", f"{np.median(dl):.2f}" if STRIDE_S[ds] < 0.1 else f"{np.median(dl):.1f}")
    save(f"{ds}_table_main", rows, ["Model", "Event F1 [95% CI]", "Precision", "Recall", "Median delay (s)", "FA/1000 (change-free test)",
                                    "FA/1000 (validation)", "F1 at matched FA", "Events", "Seeds"])
    if rows:
        setR(f"events-{kslug(ds)}", str(rows[0]["Events"]))
        setR(f"seeds-{kslug(ds)}", str(rows[0]["Seeds"]))

# ---------------------------------------------------------------- hypotheses
gt0 = lambda m, lo: lo > 0
ni = lambda m, lo: lo > -0.02
HYP = [("C1a", "ZX-Combined n=1+1", "ZX-MEWMA multi n=1+1", ni, "lower CI > -0.02"),
       ("C1b", "ZX-Combined n=1+1", "ZX-T2->CUSUM n=1+1", ni, "lower CI > -0.02"),
       ("C2", "ZX-Combined n=8+8", "QAE L=1", ni, "lower CI > -0.02"),
       ("C3", "ZX-Combined n=8+8", "Classical two-moment Combined", ni, "lower CI > -0.02")]
REP = [("combined 8+8 vs chart 8+8", "ZX-Combined n=8+8", "ZX-MEWMA multi n=8+8"), ("combined 8+8 vs per-window 8+8", "ZX-Combined n=8+8", "ZX-T2->CUSUM n=8+8"),
       ("combined 1+1 vs QAE L=1 exact", "ZX-Combined n=1+1", "QAE L=1"), ("combined 1+1 vs QAE L=1 at 1 shot", "ZX-Combined n=1+1", "QAE L=1 shots=1"),
       ("combined 8+8 vs QAE L=1 at 16 shots", "ZX-Combined n=8+8", "QAE L=1 shots=16"), ("combined 8+8 vs AE h=1", "ZX-Combined n=8+8", "AE h=1"),
       ("combined 8+8 vs classical per-window T2", "ZX-Combined n=8+8", "Classical T2->CUSUM"),
       ("classical two-moment combined: LW vs sample", "Classical two-moment Combined LW", "Classical two-moment Combined"),
       ("classical chart: LW vs sample", "Classical MEWMA multi LW", "Classical MEWMA multi"),
       ("classical per-window T2: LW vs sample", "Classical T2->CUSUM LW", "Classical T2->CUSUM"),
       ("QAE L=1 vs AE h=1", "QAE L=1", "AE h=1")]
hrows, OUTC, PR = [], {}, {}
for ds in DS_ALL:
    status = "confirmatory" if ds in NEWD or ds == "synthetic" else "development data (post hoc)"
    for h, a, b, ok, crit in HYP:
        if ds == "synthetic" and h == "C2":
            continue
        ea, eb = get(ds, a), get(ds, b)
        if not ea or not eb:
            continue
        r = paired(ea["cells"], eb["cells"])
        if r is None:
            continue
        m, lo, hi, p, n = r
        oc = ("SUPPORTED" if ok(m, lo) else "NOT SUPPORTED") if status == "confirmatory" else ("meets criterion" if ok(m, lo) else "does not meet criterion")
        OUTC[(h, ds)] = (m, lo, hi, oc, n)
        PR[(h, ds)] = (p, rank_biserial(ea["cells"], eb["cells"]))
        setR(f"{h.lower()}-{kslug(ds)}-p", ptex(p)); setR(f"{h.lower()}-{kslug(ds)}-rrb", f"{PR[(h, ds)][1]:+.2f}")
        hrows.append({"Test": h, "Dataset": NAME[ds], "Status": status, "A": LAB.get(a, a), "B": LAB.get(b, b), "F1 diff (A-B)": sgn3(m), "95% CI": f"[{lo:+.3f}, {hi:+.3f}]",
                      "Wilcoxon p": f"{p:.1e}", "Cells": n, "Criterion": crit, "Outcome": oc})
        setR(f"{h.lower()}-{kslug(ds)}-d", sgn3(m)); setR(f"{h.lower()}-{kslug(ds)}-ci", f"[{lo:+.3f}, {hi:+.3f}]"); setR(f"{h.lower()}-{kslug(ds)}-oc", oc.lower())
    for h, a, b in REP:
        ea, eb = get(ds, a), get(ds, b)
        if not ea or not eb:
            continue
        r = paired(ea["cells"], eb["cells"])
        if r is None:
            continue
        m, lo, hi, p, n = r
        OUTC[(h, ds)] = (m, lo, hi, "-", n)
        hrows.append({"Test": h, "Dataset": NAME[ds], "Status": "reported", "A": LAB.get(a, a), "B": LAB.get(b, b), "F1 diff (A-B)": sgn3(m), "95% CI": f"[{lo:+.3f}, {hi:+.3f}]",
                      "Wilcoxon p": f"{p:.1e}", "Cells": n, "Criterion": "-", "Outcome": "-"})
        setR(f"rep-{kslug(h)}-{kslug(ds)}-d", sgn3(m)); setR(f"rep-{kslug(h)}-{kslug(ds)}-ci", f"[{lo:+.3f}, {hi:+.3f}]")
HC = ["Test", "Dataset", "Status", "A", "B", "F1 diff (A-B)", "95% CI", "Wilcoxon p", "Cells", "Criterion", "Outcome"]
save("table_hypotheses", hrows, HC)
trows = []
for h in ("C1a", "C1b", "C2", "C3"):
    for ds in DS_ALL:
        if (h, ds) in OUTC:
            m, lo, hi, oc, n = OUTC[(h, ds)]
            trows.append({"Test": h, "Dataset": NAME[ds] + ("" if ds in NEWD or ds == "synthetic" else "$^\\dagger$"), "Diff.": sgn3(m),
                          "95% CI": f"[{lo:+.3f}, {hi:+.3f}]", "Wilcoxon $p$": ptex(PR[(h, ds)][0]), "Rank-biserial": f"{PR[(h, ds)][1]:+.2f}", "Cells": n, "Outcome": oc})
    trows.append({"_rule": True})
save_tex("tab_hypotheses", [r for r in trows[:-1]], ["Test", "Dataset", "Diff.", "95% CI", "Wilcoxon $p$", "Rank-biserial", "Cells", "Outcome"], "llrcrrrl")
for h in ("C1a", "C1b", "C2", "C3"):
    conf = [ds for ds in NEWD + ["synthetic"] if (h, ds) in OUTC]
    sup = [ds for ds in conf if OUTC[(h, ds)][3] == "SUPPORTED"]
    setR(f"{h.lower()}-nsup", str(len(sup))); setR(f"{h.lower()}-nconf", str(len(conf)))
    setR(f"{h.lower()}-sup-list", ", ".join(NAME[d] for d in sup) if sup else "none")
    setR(f"{h.lower()}-fail-list", ", ".join(NAME[d] for d in conf if d not in sup) if len(sup) < len(conf) else "none")

# ---------------------------------------------------------------- cross-dataset F1 table (main)
CROSS = ["ZX-Combined n=1+1", "ZX-Combined n=8+8", "ZX-MEWMA multi n=1+1", "ZX-T2->CUSUM n=1+1", "Z-MEWMA multi n=1", "Classical two-moment Combined",
         "Classical MEWMA multi", "Classical T2->CUSUM", "AE h=1", "QAE L=1", "QAE L=1 shots=16", "QAE L=1 shots=1"]
crow, best = [], set()
for nm in CROSS:
    r = {"Method": LAB[nm], "_key": nm}
    for ds in DS_ALL:
        s = SUM.get((ds, nm))
        r[NAME[ds]] = fmt3(s["f1"]) if s else "--"
    vals = [SUM[(ds, nm)]["f1"] for ds in REAL if (ds, nm) in SUM]
    r["Mean (real)"] = fmt3(np.mean(vals)) if len(vals) == len([d for d in REAL if d in DS_ALL]) and vals else "--"
    crow.append(r)
for ds in DS_ALL:
    v = [(SUM[(ds, nm)]["f1"], nm) for nm in CROSS if (ds, nm) in SUM]
    if v:
        mx = max(x for x, _ in v)
        best |= {(nm, NAME[ds]) for x, nm in v if abs(x - mx) < 5e-4}
ccols = ["Method"] + [NAME[d] for d in DS_ALL] + ["Mean (real)"]
save("cross_dataset_f1", crow, ccols)
save_tex("tab_cross_f1", crow, ccols, "l" + "c" * (len(ccols) - 1), bold=best)
for r in crow:
    if r["Mean (real)"] != "--":
        setR(f"mean-{kslug(r['_key'])}", r["Mean (real)"])

# ---------------------------------------------------------------- per-dataset compact LaTeX tables (new datasets + synthetic)
COMPACT = ["ZX-Combined n=1+1", "ZX-Combined n=8+8", "ZX-MEWMA multi n=1+1", "ZX-T2->CUSUM n=1+1", "Classical two-moment Combined", "Classical T2->CUSUM",
           "AE h=1", "QAE L=1", "QAE L=1 shots=16"]
for ds in DS_ALL:
    rows = []
    for nm in COMPACT:
        s = SUM.get((ds, nm))
        if not s:
            continue
        rows.append({"Method": LAB[nm], "F1 [95% CI]": f"{s['f1']:.3f} [{s['lo']:.3f}, {s['hi']:.3f}]", "Prec.": fmt3(s["prec"]), "Rec.": fmt3(s["rec"]),
                     "Delay (s)": (f"{s['delay']:.2f}" if STRIDE_S[ds] < 0.1 else f"{s['delay']:.1f}") if not np.isnan(s["delay"]) else "--",
                     "FA/1000": "--" if np.isnan(s["fa_free"]) else f"{s['fa_free']:.2f}", "Seeds": s["seeds"]})
    save_tex(f"tab_main_{ds}", rows, ["Method", "F1 [95% CI]", "Prec.", "Rec.", "Delay (s)", "FA/1000", "Seeds"], "lcccccc")

# ---------------------------------------------------------------- per-regime table (new datasets)
for ds in [d for d in NEWD + ["synthetic"] if d in DS_ALL]:
    key = [m for m in ("ZX-Combined n=1+1", "ZX-MEWMA multi n=1+1", "ZX-T2->CUSUM n=1+1", "ZX-Combined n=8+8", "Classical two-moment Combined", "AE h=1", "QAE L=1") if get(ds, m)]
    rows = []
    for cd in sorted({k[1] for k in get(ds, key[0])["cells"]}):
        r = {"Regime": cd, "Events": int(sum(v["tp"] + v["fn"] for k, v in get(ds, key[0])["cells"].items() if k[1] == cd))}
        for m in key:
            c3 = sum(np.array([v["tp"], v["fp"], v["fn"]]) for k, v in get(ds, m)["cells"].items() if k[1] == cd)
            r[LAB[m]] = f"{F(*c3):.2f}"
        rows.append(r)
    save(f"{ds}_table_by_regime", rows, ["Regime", "Events"] + [LAB[m] for m in key])

# synthetic by change type (pool sizes)
if "synthetic" in DS_ALL:
    key = ["ZX-Combined n=1+1", "ZX-MEWMA multi n=1+1", "ZX-T2->CUSUM n=1+1", "ZX-Combined n=8+8", "Classical two-moment Combined"]
    types = sorted({re.split(r"[^a-z]", k[1])[0] for k in get("synthetic", key[0])["cells"]})
    rows = []
    for ty in types:
        r = {"Change type": ty}
        for m in key:
            c3 = sum(np.array([v["tp"], v["fp"], v["fn"]]) for k, v in get("synthetic", m)["cells"].items() if k[1].startswith(ty))
            r[LAB[m]] = f"{F(*c3):.3f}"
        rows.append(r)
    save("synthetic_by_type", rows, ["Change type"] + [LAB[m] for m in key])
    save_tex("tab_synth_type", rows, ["Change type"] + [LAB[m] for m in key], "l" + "c" * len(key))

# ---------------------------------------------------------------- device noise (C4) and trained QAE under noise
nrows, ncells = [], {b: ([], []) for b in ("brisbane", "torino")}
pool = {b: ({}, {}) for b in ("brisbane", "torino")}
qpool = ({}, {}, {}, {})
mit_same, mit_tot = 0, 0
for ds in REAL:
    for b in ("brisbane", "torino"):
        en, ei = get(ds, f"ZX-Combined n=8+8 [{b}]"), get(ds, "ZX-Combined n=8+8")
        if not en or not ei:
            continue
        ei_c = {k: v for k, v in ei["cells"].items() if k[0] in en["seeds"]}
        r = paired(en["cells"], ei_c)
        if r is None:
            continue
        m, lo, hi, p, n = r
        oc = "SUPPORTED" if lo > -0.02 else "NOT SUPPORTED"
        for k, v in en["cells"].items():
            pool[b][0][(ds,) + k] = v
        for k, v in ei_c.items():
            pool[b][1][(ds,) + k] = v
        fn_, _, _, _ = point_ci(en["cells"]); fi_, _, _, _ = point_ci(ei_c)
        nrows.append({"Dataset": NAME[ds], "Backend": b, "F1 ideal (same seeds)": fmt3(fi_), "F1 device noise": fmt3(fn_), "Diff.": sgn3(m),
                      "95% CI": f"[{lo:+.3f}, {hi:+.3f}]", "Cells": n, "C4": oc})
        setR(f"c4-{kslug(ds)}-{b}-d", sgn3(m))
        em = get(ds, f"ZX-Combined n=8+8 [{b}] mitigated")
        if em:
            for k in en["cells"]:
                if k in em["cells"]:
                    mit_tot += 1
                    mit_same += int(all(en["cells"][k][x] == em["cells"][k][x] for x in ("tp", "fp", "fn")))
    eq, ei = get(ds, "QAE L=1 [brisbane]"), get(ds, "QAE L=1")
    if eq and ei:
        ei_c = {k: v for k, v in ei["cells"].items() if k[0] in eq["seeds"]}
        r = paired(eq["cells"], ei_c)
        if r:
            m, lo, hi, p, n = r
            for k, v in eq["cells"].items():
                qpool[0][(ds,) + k] = v
            for k, v in ei_c.items():
                qpool[1][(ds,) + k] = v
            nrows.append({"Dataset": NAME[ds], "Backend": "brisbane", "F1 ideal (same seeds)": fmt3(point_ci(ei_c)[0]), "F1 device noise": fmt3(point_ci(eq["cells"])[0]),
                          "Diff.": sgn3(m), "95% CI": f"[{lo:+.3f}, {hi:+.3f}]", "Cells": n, "C4": "trained QAE L=1, exact (reported)"})
            setR(f"qaenoise-{kslug(ds)}-d", sgn3(m))
save("table_noise", nrows, ["Dataset", "Backend", "F1 ideal (same seeds)", "F1 device noise", "Diff.", "95% CI", "Cells", "C4"])
for b in ("brisbane", "torino"):
    if pool[b][0]:
        m, lo, hi, p, n = paired(*pool[b])
        setR(f"c4-pooled-{b}-d", sgn3(m)); setR(f"c4-pooled-{b}-ci", f"[{lo:+.3f}, {hi:+.3f}]"); setR(f"c4-pooled-{b}-n", str(n))
        setR(f"c4-pooled-{b}-oc", "supported" if lo > -0.02 else "not supported")
        nds = [r for r in nrows if r["Backend"] == b and r["C4"] in ("SUPPORTED", "NOT SUPPORTED")]
        setR(f"c4-{b}-nsup", str(sum(r["C4"] == "SUPPORTED" for r in nds))); setR(f"c4-{b}-nds", str(len(nds)))
if qpool[0]:
    m, lo, hi, p, n = paired(qpool[0], qpool[1])
    setR("qaenoise-pooled-d", sgn3(m)); setR("qaenoise-pooled-ci", f"[{lo:+.3f}, {hi:+.3f}]")
setR("mit-identical", f"{mit_same} of {mit_tot}")
# noise LaTeX table: per dataset, Brisbane / Torino differences for the combined rule and the QAE
tn = []
for ds in REAL:
    r = {"Dataset": NAME[ds]}
    for col, nm, ref in (("Comb. ideal", None, "ZX-Combined n=8+8"), ("Comb. Brisbane", "ZX-Combined n=8+8 [brisbane]", None), ("Comb. Torino", "ZX-Combined n=8+8 [torino]", None),
                         ("QAE ideal", None, "QAE L=1"), ("QAE Brisbane", "QAE L=1 [brisbane]", None), ("QAE Brisbane 1,024", "QAE L=1 shots=1024 [brisbane]", None)):
        e = get(ds, nm or ref)
        if e is None:
            r[col] = "--"; continue
        cells = e["cells"]
        if ref:
            sd = get(ds, "ZX-Combined n=8+8 [brisbane]")
            if sd:
                cells = {k: v for k, v in cells.items() if k[0] in sd["seeds"]}
        r[col] = fmt3(point_ci(cells)[0]) if cells else "--"
    if any(v != "--" for k, v in r.items() if k != "Dataset" and "ideal" not in k):
        tn.append(r)
save_tex("tab_noise", tn, ["Dataset", "Comb. ideal", "Comb. Brisbane", "Comb. Torino", "QAE ideal", "QAE Brisbane", "QAE Brisbane 1,024"], "lcccccc")
save("table_noise_compact", tn, ["Dataset", "Comb. ideal", "Comb. Brisbane", "Comb. Torino", "QAE ideal", "QAE Brisbane", "QAE Brisbane 1,024"])
for b in ("brisbane", "torino"):
    p = os.path.join(ROOT, "results", "a6", f"noise_tables_{b}.json")
    if os.path.exists(p):
        t = json.load(open(p))
        setR(f"{b}-caldate", t["calibration_date"][:10])
        ro = np.array(t["transpiled"]["Z"]["readout_p1_given_0"] + t["transpiled"]["Z"]["readout_p0_given_1"])
        setR(f"{b}-ro-mean", f"{100 * ro.mean():.2f}"); setR(f"{b}-ro-max", f"{100 * ro.max():.2f}")
        setR(f"{b}-val-zmax", f"{max(v['max_abs_z'] for v in t['validation'].values()):.2f}")
        for bs, v in t["validation"].items():
            setR(f"{b}-val-zmax-{bs.lower()}", f"{v['max_abs_z']:.2f}")
            setR(f"{b}-val-n-{bs.lower()}", f"{v['n_windows']}")
    ps = os.path.join(ROOT, "results", "a6", "diag_symmetric.json")
    if os.path.exists(ps):
        dsym = json.load(open(ps)).get(b)
        if dsym:
            setR(f"{b}-sym-zmax", f"{dsym['max_abs_z_symmetric']:.1f}")
            setR(f"{b}-sym-pdiff", f"{dsym['max_abs_prob_diff']:.4f}")
        setR(f"{b}-val-cmax", f"{max(v['max_abs_pair_corr'] for v in t['validation'].values()):.3f}")
qi = [j.get("qae_transpiled") for (ds, B, task), js in META.items() if task == "noise" for j in js if j.get("qae_transpiled")]
if qi:
    g2 = [q["two_qubit_gates"] for q in qi]; dp = [q["depth"] for q in qi]
    setR("qae-ecr-min", str(min(g2))); setR("qae-ecr-max", str(max(g2))); setR("qae-depth-min", str(min(dp))); setR("qae-depth-max", str(max(dp)))
    setR("qae-gate-check", f"{max(q['gate_order_check_max_abs_diff'] for q in qi):.0e}")
    sp = [j["qae_noisy_sim_s_per_window"] for (ds, B, task), js in META.items() if task == "noise" for j in js]
    setR("qae-noisy-ms", f"{1000 * np.median(sp):.0f}")

# ---------------------------------------------------------------- natural transitions (C5), HARTH + HAR70+ pooled
NATM = ["ZX-Combined n=1+1", "ZX-Combined n=8+8", "ZX-MEWMA multi n=8+8", "ZX-T2->CUSUM n=8+8", "Classical two-moment Combined", "Classical T2->CUSUM", "AE h=1", "QAE L=1"]
natrows, natcells = [], {}
for nm in NATM:
    cells = {}
    for ds in ("harth", "har70plus"):
        e = get(ds, nm)
        if e:
            cells.update({(ds,) + k: v for k, v in e["natural"].items()})
    natcells[nm] = cells
    if cells:
        V = list(cells.values())
        tp = sum(v["tp"] for v in V); fp = sum(v["fp"] for v in V); fn = sum(v["fn"] for v in V)
        dl = np.array([d for v in V for d in v["delays"]], float) * 0.5
        natrows.append({"Method": LAB[nm], "F1 (pooled)": f"{F(tp, fp, fn):.3f}", "Recall": f"{tp / max(1, tp + fn):.3f}", "Precision": f"{tp / max(1, tp + fp):.3f}",
                        "Median delay (s)": f"{np.median(dl):.1f}" if len(dl) else "--", "Event evaluations": tp + fn})
        setR(f"nat-{kslug(nm)}-f1", f"{F(tp, fp, fn):.3f}"); setR("nat-evals", str(tp + fn))
save("table_natural", natrows, ["Method", "F1 (pooled)", "Recall", "Precision", "Median delay (s)", "Event evaluations"])
save_tex("tab_natural", natrows, ["Method", "F1 (pooled)", "Recall", "Precision", "Median delay (s)", "Event evaluations"], "lccccc")
if natcells.get("ZX-Combined n=8+8") and natcells.get("QAE L=1"):
    r = paired(natcells["ZX-Combined n=8+8"], natcells["QAE L=1"])
    if r:
        m, lo, hi, p, n = r
        setR("c5-d", sgn3(m)); setR("c5-ci", f"[{lo:+.3f}, {hi:+.3f}]"); setR("c5-n", str(n)); setR("c5-oc", "supported" if lo > -0.02 else "not supported")
nat_counts = {}
for ds in ("harth", "har70plus"):
    js = META.get((ds, PB, "closed6"), [])
    if js:
        nat_counts[ds] = (min(j["n_natural_streams"] for j in js), max(j["n_natural_streams"] for j in js))

# ---------------------------------------------------------------- Friedman / Nemenyi over the nine real datasets
CD_M = ["ZX-Combined n=1+1", "ZX-Combined n=8+8", "ZX-MEWMA multi n=8+8", "ZX-T2->CUSUM n=1+1", "Z-MEWMA multi n=1", "Classical two-moment Combined",
        "Classical T2->CUSUM", "AE h=1", "QAE L=1", "QAE L=1 shots=16"]
Q05 = {2: 1.960, 3: 2.343, 4: 2.569, 5: 2.728, 6: 2.850, 7: 2.949, 8: 3.031, 9: 3.102, 10: 3.164}
dsr = [d for d in REAL if all((d, m) in SUM for m in CD_M)]
if len(dsr) >= 3:
    M = np.array([[SUM[(d, m)]["f1"] for m in CD_M] for d in dsr])
    rk = np.array([stats.rankdata(-row) for row in M])
    avg = rk.mean(0)
    fr = stats.friedmanchisquare(*M.T)
    k, N = len(CD_M), len(dsr)
    cd = Q05[k] * np.sqrt(k * (k + 1) / (6 * N))
    setR("friedman-p", f"{fr.pvalue:.1e}"); setR("friedman-p-tex", ptex(fr.pvalue)); setR("friedman-chi2", f"{fr.statistic:.1f}"); setR("cd", f"{cd:.2f}"); setR("cd-ndatasets", str(N))
    rrows = [{"Method": LAB[m], "Mean rank": f"{a:.2f}", "Mean F1": fmt3(M[:, i].mean())} for i, (m, a) in sorted(enumerate(zip(CD_M, avg)), key=lambda t: t[1][1])]
    save("table_ranks", rrows, ["Method", "Mean rank", "Mean F1"])
    save_tex("tab_ranks", rrows, ["Method", "Mean rank", "Mean F1"], "lcc")
    for m, a in zip(CD_M, avg):
        setR(f"rank-{kslug(m)}", f"{a:.2f}")
    # CD diagram
    order = np.argsort(avg)
    fig, ax = plt.subplots(figsize=(7.2, 2.9))
    lo_r, hi_r = 1, k
    ax.set_xlim(lo_r - 0.3, hi_r + 0.3); ax.set_ylim(0, 1); ax.axis("off")
    ax.plot([lo_r, hi_r], [0.82, 0.82], color="#52514e", lw=1)
    for t in range(lo_r, hi_r + 1):
        ax.plot([t, t], [0.82, 0.85], color="#52514e", lw=1); ax.text(t, 0.88, str(t), ha="center", va="bottom", fontsize=8, color="#52514e")
    ax.plot([lo_r, lo_r + cd], [0.97, 0.97], color="#0b0b0b", lw=2); ax.text(lo_r + cd / 2, 0.99, f"CD = {cd:.2f}", ha="center", va="bottom", fontsize=8)
    half = (k + 1) // 2
    for i, idx in enumerate(order):
        x = avg[idx]
        if i < half:
            y = 0.72 - 0.11 * i; tx = lo_r - 0.25; ha = "right"
        else:
            y = 0.72 - 0.11 * (k - 1 - i); tx = hi_r + 0.25; ha = "left"
        quantum = CD_M[idx].startswith(("ZX", "Z-", "QAE"))
        col = "#2a78d6" if quantum else "#eb6834"
        ax.plot([x, x, tx], [0.82, y, y], color=col, lw=1.2)
        ax.text(tx + (-0.05 if ha == "right" else 0.05), y, f"{LAB[CD_M[idx]]} ({x:.2f})", ha=ha, va="center", fontsize=7.5, color="#0b0b0b")
    # cliques: maximal groups with rank range < cd
    s = avg[order]; bars, yb = [], 0.78
    for i in range(k):
        j = i
        while j + 1 < k and s[j + 1] - s[i] < cd:
            j += 1
        if j > i and not any(a <= i and j <= b for a, b in bars):
            bars.append((i, j))
    for n_, (i, j) in enumerate(bars):
        yy = 0.79 - 0.035 * (n_ + 1)
        ax.plot([s[i] - 0.03, s[j] + 0.03], [yy, yy], color="#0b0b0b", lw=2.5, solid_capstyle="round")
    ax.set_xlim(-3.2, k + 4.2)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(PAPER, "figures", f"fig_cd.{ext}"), dpi=300)
    plt.close(fig)

# ---------------------------------------------------------------- figure: F1 per dataset, key methods (dot plot)
FIGM = [("ZX-Combined n=8+8", "#2a78d6", "o"), ("ZX-Combined n=1+1", "#1baf7a", "s"), ("QAE L=1", "#eda100", "D"), ("Classical two-moment Combined", "#eb6834", "^"),
        ("AE h=1", "#e87ba4", "v")]
dsf = [d for d in DS_ALL if any((d, m) in SUM for m, _, _ in FIGM)]
if dsf:
    fig, ax = plt.subplots(figsize=(7.2, 3.4))
    x = np.arange(len(dsf))
    for i, (m, c, mk) in enumerate(FIGM):
        off = (i - (len(FIGM) - 1) / 2) * 0.14
        xs = [xi + off for xi, d in zip(x, dsf) if (d, m) in SUM]
        ys = [SUM[(d, m)]["f1"] for d in dsf if (d, m) in SUM]
        lo = [SUM[(d, m)]["f1"] - SUM[(d, m)]["lo"] for d in dsf if (d, m) in SUM]
        hi = [SUM[(d, m)]["hi"] - SUM[(d, m)]["f1"] for d in dsf if (d, m) in SUM]
        ax.errorbar(xs, ys, yerr=[lo, hi], fmt=mk, color=c, ms=5, lw=1, capsize=0, label=LAB[m], mec="#fcfcfb", mew=0.6)
    ax.set_xticks(x); ax.set_xticklabels([NAME[d] for d in dsf], fontsize=7)
    ax.axvline(len([d for d in dsf if d in NEWD]) - 0.5, color="#c3c2b7", lw=0.8, ls="--")
    ax.set_ylabel("Event F1 (mean over seeds, 95% CI)", fontsize=8); ax.tick_params(axis="y", labelsize=8)
    ax.grid(axis="y", color="#e6e5e0", lw=0.6); ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.legend(fontsize=7, ncol=3, frameon=False, loc="lower left")
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(PAPER, "figures", f"fig_f1_datasets.{ext}"), dpi=300)
    plt.close(fig)

# ---------------------------------------------------------------- figure: F1 against shots per window (combined rule vs trained QAE), new datasets
SH = [("ZX-Combined n=%s", ["1+1", "8+8", "exact"], [2, 16, None], "#2a78d6", "o", "Z+X combined rule"),
      ("QAE L=1 shots=%s", ["1", "16", "1024"], [1, 16, 1024], "#eda100", "D", "Trained QAE L=1")]
dsn = [d for d in NEWD if d in DS_ALL]
if dsn:
    fig, axs = plt.subplots(1, len(dsn), figsize=(7.2, 2.3), sharey=True)
    axs = np.atleast_1d(axs)
    for ax, d in zip(axs, dsn):
        for pat, labs, shots, c, mk, nmlab in SH:
            xs, ys = [], []
            for l, s in zip(labs, shots):
                key = pat % l
                if (d, key) in SUM:
                    xs.append(s if s else 4096); ys.append(SUM[(d, key)]["f1"])
            exact = SUM.get((d, "QAE L=1")) if nmlab.startswith("Trained") else None
            if exact:
                xs.append(4096); ys.append(exact["f1"])
            if xs:
                ax.plot(xs, ys, marker=mk, color=c, lw=1.5, ms=4.5, label=nmlab, mec="#fcfcfb", mew=0.6)
        ax.set_xscale("log", base=2); ax.set_xticks([1, 16, 256, 4096]); ax.set_xticklabels(["1", "16", "256", "exact"], fontsize=7)
        ax.set_title(NAME[d], fontsize=8); ax.tick_params(axis="y", labelsize=7); ax.grid(color="#e6e5e0", lw=0.6)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    axs[0].set_ylabel("Event F1", fontsize=8); fig.supxlabel("Shots per window", fontsize=8)
    axs[0].legend(fontsize=6.5, frameon=False, loc="lower right")
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(PAPER, "figures", f"fig_shots.{ext}"), dpi=300)
    plt.close(fig)

# ---------------------------------------------------------------- figure: detection delay distributions (new datasets)
if dsn:
    DM = [("ZX-Combined n=8+8", "#2a78d6"), ("ZX-MEWMA multi n=8+8", "#9ec3ef"), ("ZX-T2->CUSUM n=8+8", "#1b4e8c"), ("QAE L=1", "#eda100"), ("AE h=1", "#e87ba4")]   # same entity colours as fig_f1_datasets; chart and per-window score are light/dark shades of the combined rule
    fig, axs = plt.subplots(1, len(dsn), figsize=(7.2, 2.7))
    axs = np.atleast_1d(axs)
    for ax, d in zip(axs, dsn):
        data, cols = [], []
        for m, c in DM:
            e = get(d, m)
            if e:
                data.append(np.array([x for v in e["cells"].values() for x in v["delays"]], float) * STRIDE_S[d]); cols.append(c)
        if data:
            bp = ax.boxplot(data, widths=0.6, patch_artist=True, showfliers=False, medianprops=dict(color="#0b0b0b", lw=1.2))
            for b, c in zip(bp["boxes"], cols):
                b.set_facecolor(c); b.set_edgecolor("#fcfcfb"); b.set_alpha(0.9)
        ax.set_xticks([]); ax.set_title(NAME[d], fontsize=8); ax.tick_params(axis="y", labelsize=7); ax.grid(axis="y", color="#e6e5e0", lw=0.6)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    axs[0].set_ylabel("Detection delay (s)", fontsize=8)
    from matplotlib.patches import Patch
    fig.legend([Patch(color=c) for _, c in DM], [LAB[m] for m, _ in DM], fontsize=6.5, ncol=3, frameon=False, loc="lower center")
    fig.tight_layout(rect=(0, 0.17, 1, 1))
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(PAPER, "figures", f"fig_delay.{ext}"), dpi=300)
    plt.close(fig)

# ---------------------------------------------------------------- dataset summary + run metadata
drows = []
for ds in DS_ALL:
    js = META.get((ds, BOF(ds), "closed6"), [])
    if not js:
        continue
    if ds == "synthetic":
        drows.append({"Dataset": NAME[ds], "Units (seeds x sigma)": len(js)})
        continue
    drows.append({"Dataset": NAME[ds], "Seeds": len(js), "Train windows": f"{min(j['n_train_windows'] for j in js)}-{max(j['n_train_windows'] for j in js)}",
                  "Val. streams": f"{min(j['n_val_streams'] for j in js)}-{max(j['n_val_streams'] for j in js)}",
                  "Test event streams": f"{min(j['n_test_streams'] for j in js)}-{max(j['n_test_streams'] for j in js)}",
                  "Change-free test streams": f"{min(j['n_free_streams'] for j in js)}-{max(j['n_free_streams'] for j in js)}",
                  "Natural streams": f"{min(j['n_natural_streams'] for j in js)}-{max(j['n_natural_streams'] for j in js)}"})
save("table_data", drows, ["Dataset", "Seeds", "Train windows", "Val. streams", "Test event streams", "Change-free test streams", "Natural streams"])
wall = {t: [j["wall_s"] for (ds, B, tt), js in META.items() if tt == t for j in js] for t in ("closed6", "qae_l1", "noise")}
for t, w in wall.items():
    if w:
        setR(f"wall-{t}-median-s", f"{np.median(w):.0f}"); setR(f"wall-{t}-n", str(len(w)))
envs = [j.get("env", {}) for js in META.values() for j in js if j.get("env")]
if envs:
    setR("env-numpy", envs[0].get("numpy", "?")); setR("env-qiskit", envs[0].get("qiskit", "?")); setR("env-aer", envs[0].get("qiskit_aer", "?"))
qv = [j["val_loss"] for (ds, B, t), js in META.items() if t == "qae_l1" for j in js]
done = {}
for (ds, B, t), js in META.items():
    done.setdefault(t, {})[(ds, B)] = len(js)
open(os.path.join(OUT, "completeness.md"), "w").write("\n".join(f"- {t} {ds} B={B}: {n} units" for t, d in sorted(done.items()) for (ds, B), n in sorted(d.items())) + "\n")
with open(os.path.join(PAPER, "numbers.tex"), "w", encoding="utf-8") as f:
    f.write("% generated by aggregate_a6.py from results/ -- do not edit\n")
    for k in sorted(NUM):
        f.write("\\setR{%s}{%s}\n" % (k, str(NUM[k]).replace("%", "\\%")))
json.dump(NUM, open(os.path.join(OUT, "numbers.json"), "w"), indent=1, sort_keys=True)

# ---------------------------------------------------------------- compact labels for the journal tables only (the sn-jnl class cannot scale a
# tabular, so wide tables are narrowed by abbreviation; the abbreviations are explained in the captions; .md/.csv keep the full labels)
TEXSHORT = [("Z+X combined, ", "Comb. "), ("Z+X chart, ", "Chart "), ("Z+X per-window score, ", "Per-window "), ("Z chart, ", "Z chart "),
            (" shots", ""), (" shot", ""), ("Classical two-moment combined", "Cl. two-moment comb."), ("Classical per-window T2", "Cl. per-window $T^2$"),
            ("Classical AE h=1", "Cl. AE $h=1$"), ("Trained QAE L=1, ", "QAE $L=1$, "), ("Median delay (s)", "Delay (s)"), ("Event evaluations", "Evals"),
            ("Comb. Brisbane", "Comb. Bris."), ("Comb. Torino", "Comb. Tor."), ("QAE Brisbane 1,024", "QAE Bris. 1,024"), ("QAE Brisbane", "QAE Bris."),
            ("F1 (pooled)", "F1")]
TEXDS = [("MotionSense", "MotionS."), ("Paderborn", "Paderb."), ("Synthetic", "Synth."), ("Mean (real)", "Mean")]
for fn in ("tab_cross_f1", "tab_synth_type", "tab_noise", "tab_natural", "tab_ranks") + tuple(f"tab_main_{d}" for d in DS_ALL):
    pth = os.path.join(PAPER, "tables", fn + ".tex")
    if not os.path.exists(pth):
        continue
    txt = open(pth, encoding="utf-8").read()
    for a, b in TEXSHORT:
        txt = txt.replace(a, b)
    if fn == "tab_cross_f1":
        head, rest = txt.split("\\midrule", 1)
        for a, b in TEXDS:
            head = head.replace(a, b)
        txt = head + "\\midrule" + rest
    open(pth, "w", encoding="utf-8").write(txt)
print(open(os.path.join(OUT, "completeness.md")).read())
print(f"{len(NUM)} numbers written; datasets: {', '.join(DS_ALL)}")
if os.path.exists(os.path.join(OUT, "table_hypotheses.md")):
    print(open(os.path.join(OUT, "table_hypotheses.md")).read())
