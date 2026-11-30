"""Master aggregation for the Elsevier revision (generated from aggregate_a6.py by scripts/make_aggregate_paper.py).
A6 computations are unchanged; A7 (post hoc, reviewer-driven) analyses are added. Output: results/paper_report/ and paper_eswa/.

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

OUT = os.path.join(ROOT, "results", "paper_report")
PAPER = os.path.join(ROOT, "paper_eswa")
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
       ("Trained QAE L=1, 1 shot", "QAE L=1 shots=1"),
       ("BOCPD (m=3, as registered)", "BOCPD"), ("BOCPD (m=20)", "BOCPD m=20"), ("RuLSIF", "RuLSIF"), ("LSTM autoencoder", "LSTM-AE"), ("SSA-AN-AE (earlier design)", "SSA-AN-AE"),
       ("Spectral QAE (optimal), exact", "Spectral QAE"), ("Spectral QAE (optimal), 16 shots", "Spectral QAE shots=16"),
       ("Exact Z+X, inflated covariance (1+1)", "Classical ZX Combined inflated n=1+1"), ("Exact Z+X, inflated covariance (8+8)", "Classical ZX Combined inflated n=8+8"),
       ("Tuned QAE, exact", "QAE tuned"), ("Tuned QAE, 1,024 shots", "QAE tuned shots=1024"), ("Tuned QAE, 16 shots", "QAE tuned shots=16")]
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


def texnum(s):
    """typographic minus for negative numbers (not inside exponents or words)."""
    return re.sub(r"(?<![\w{$\\^])-(?=\d)", "$-$", str(s))


TEXLAB = [(" T2", " $T^2$"), ("L=1", "$L=1$"), ("h=1", "$h=1$"), ("h=2", "$h=2$")]


def texcell(s):
    s = texnum(tex_escape(s))
    for a, b in TEXLAB:
        s = s.replace(a, b)
    return s


def save_tex(name, rows, cols, colfmt=None, bold=None):
    if not rows:
        return
    colfmt = colfmt or "l" + "c" * (len(cols) - 1)
    L = ["\\begin{tabular}{%s}" % colfmt, "\\toprule", " & ".join(texcell(c) for c in cols) + " \\\\", "\\midrule"]
    for r in rows:
        if r.get("_rule"):
            L.append("\\midrule")
            continue
        cells = []
        for c in cols:
            v = texcell(r.get(c, "--"))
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
META7, NU, HW, HWSIM, HWX = {}, {}, [], [], []
A6NAMES = lambda nm: (nm.startswith("ZX-") and "[" in nm and "contraction" not in nm) or (nm.startswith("QAE L=1") and "[brisbane]" in nm)
for f in sorted(glob.glob(os.path.join(ROOT, "results", "a7", "*_fold0_*.json"))):
    j = json.load(open(f))
    if j["task"].startswith("hw7"):
        (HW if j["task"] == "hw7" else HWSIM if j["task"] == "hw7sim" else
         HWX if re.fullmatch(r"hw7x_[a-z]+", j["task"]) and j["hardware"].get("mode") == "real" else []).append(j)
        continue
    for nm, m in j["models"].items():
        add(R, j["dataset"], j["B"], nm + " {A7}" if (j["task"] == "noise7" and A6NAMES(nm)) else nm, m, j["seed"])
    META7.setdefault((j["dataset"], j["task"]), []).append(j)
    if j.get("n_units"):
        NU.setdefault(j["dataset"], []).append(j["n_units"])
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
         "Classical Combined", "Classical MEWMA multi", "Classical T2->CUSUM", "Mahalanobis", "AE h=1", "AE h=2", "SSA-AN-AE", "LSTM-AE", "BOCPD", "BOCPD m=20", "RuLSIF",
         "QAE L=1", "QAE L=1 shots=16", "QAE L=1 shots=1", "QAE tuned", "Spectral QAE"]
NOCEIL = [d for d in REAL if d not in ("har70plus", "cwru")]
crow, best = [], set()
for nm in CROSS:
    r = {"Method": LAB[nm], "_key": nm}
    for ds in DS_ALL:
        s = SUM.get((ds, nm))
        r[NAME[ds]] = fmt3(s["f1"]) if s else "--"
    vals = [SUM[(ds, nm)]["f1"] for ds in REAL if (ds, nm) in SUM]
    r["Mean (real)"] = fmt3(np.mean(vals)) if len(vals) == len([d for d in REAL if d in DS_ALL]) and vals else "--"
    v7 = [SUM[(ds, nm)]["f1"] for ds in NOCEIL if (ds, nm) in SUM]
    r["Mean excl. ceiling"] = fmt3(np.mean(v7)) if len(v7) == len(NOCEIL) else "--"
    crow.append(r)
for ds in DS_ALL:
    v = [(SUM[(ds, nm)]["f1"], nm) for nm in CROSS if (ds, nm) in SUM]
    if v:
        mx = max(x for x, _ in v)
        best |= {(nm, NAME[ds]) for x, nm in v if abs(x - mx) < 5e-4}
ccols = ["Method"] + [NAME[d] for d in DS_ALL] + ["Mean (real)", "Mean excl. ceiling"]
save("cross_dataset_f1", crow, ccols)
save_tex("tab_cross_f1", crow, ccols, "l" + "c" * (len(ccols) - 1), bold=best)
for r in crow:
    if r["Mean (real)"] != "--":
        setR(f"mean-{kslug(r['_key'])}", r["Mean (real)"])
    if r["Mean excl. ceiling"] != "--":
        setR(f"meannc-{kslug(r['_key'])}", r["Mean excl. ceiling"])

# ---------------------------------------------------------------- per-dataset compact LaTeX tables (new datasets + synthetic)
COMPACT = ["ZX-Combined n=1+1", "ZX-Combined n=8+8", "ZX-MEWMA multi n=1+1", "ZX-T2->CUSUM n=1+1", "Classical two-moment Combined",
           "AE h=1", "SSA-AN-AE", "LSTM-AE", "BOCPD m=20", "QAE L=1", "QAE tuned", "Spectral QAE"]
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
NATM = ["ZX-Combined n=1+1", "ZX-Combined n=8+8", "ZX-MEWMA multi n=8+8", "ZX-T2->CUSUM n=8+8", "Classical two-moment Combined", "Classical T2->CUSUM", "AE h=1",
        "SSA-AN-AE", "LSTM-AE", "BOCPD m=20", "QAE L=1"]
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
CD_M = ["ZX-Combined n=8+8", "Classical two-moment Combined", "Classical MEWMA multi", "Classical T2->CUSUM", "Mahalanobis", "AE h=1", "SSA-AN-AE",
        "LSTM-AE", "BOCPD m=20", "RuLSIF", "QAE L=1", "Spectral QAE"]          # one configuration per distinct method
Q05 = {2: 1.960, 3: 2.343, 4: 2.569, 5: 2.728, 6: 2.850, 7: 2.949, 8: 3.031, 9: 3.102, 10: 3.164, 11: 3.219, 12: 3.268}
dsr = [d for d in REAL if all((d, m) in SUM for m in CD_M)]
if len(dsr) >= 3:
    M = np.array([[SUM[(d, m)]["f1"] for m in CD_M] for d in dsr])
    rk = np.array([stats.rankdata(-row) for row in M])
    avg = rk.mean(0)
    fr = stats.friedmanchisquare(*M.T)
    k, N = len(CD_M), len(dsr)
    cd = Q05[k] * np.sqrt(k * (k + 1) / (6 * N))
    setR("friedman-p", f"{fr.pvalue:.1e}"); setR("friedman-p-tex", ptex(fr.pvalue)); setR("friedman-chi2", f"{fr.statistic:.1f}"); setR("cd", f"{cd:.2f}"); setR("cd-ndatasets", str(N))
    # pairwise Wilcoxon over datasets against the proposed rule, Holm-adjusted (Benavoli et al. 2016)
    ip = CD_M.index("ZX-Combined n=8+8")
    praw = {m: (stats.wilcoxon(M[:, ip] - M[:, i]).pvalue if np.any(M[:, ip] != M[:, i]) else 1.0) for i, m in enumerate(CD_M) if i != ip}
    order_p = sorted(praw, key=lambda m: praw[m]); padj, run = {}, 0.0
    for r_, m in enumerate(order_p):
        run = max(run, min(1.0, (len(order_p) - r_) * praw[m])); padj[m] = run
    for m in praw:
        setR(f"wxh-{kslug(m)}", ptex(padj[m]))
    setR("wxh-min", ptex(min(padj.values()))); setR("cd-nmethods", str(len(CD_M)))
    rrows = [{"Method": LAB[m], "Mean rank": f"{a:.2f}", "Mean F1": fmt3(M[:, i].mean()), "Holm $p$ vs proposed": (ptex(padj[m]) if m in padj else "--")}
             for i, (m, a) in sorted(enumerate(zip(CD_M, avg)), key=lambda t: t[1][1])]
    save("table_ranks", rrows, ["Method", "Mean rank", "Mean F1", "Holm $p$ vs proposed"])
    save_tex("tab_ranks", rrows, ["Method", "Mean rank", "Mean F1", "Holm $p$ vs proposed"], "lccc")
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
        quantum = CD_M[idx].startswith(("ZX", "Z-", "QAE", "Spectral"))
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

# ======================================================================================== A7 (post hoc, reviewer-driven) analyses
# Inserted into aggregate_paper.py by scripts/make_aggregate_paper.py. Runs in the aggregator namespace.
TOLW = 20
NEW4 = [d for d in NEWD if d in DS_ALL]


def ratio_te_tr(ds):
    """test/train unit ratio for the Nadeau-Bengio correction (synthetic: independent data per seed -> 0)."""
    if ds == "synthetic":
        return 0.0
    if ds == "uschad":
        return 4 / 5
    nu = NU.get(ds)
    return float(np.mean([u[2] / u[0] for u in nu])) if nu else 0.8


def seed_of(ds, s):
    return s // 10 if ds == "synthetic" else s


def robust(ca, cb, ds, keep=None, margin=0.02):
    """corrected resampled t over seed-level mean differences + seed-cluster bootstrap. Returns dict."""
    ks = sorted(set(ca) & set(cb))
    if keep is not None:
        ks = [k for k in ks if keep(k)]
    g = {}
    for k in ks:
        g.setdefault(seed_of(ds, k[0]), []).append(F(ca[k]["tp"], ca[k]["fp"], ca[k]["fn"]) - F(cb[k]["tp"], cb[k]["fp"], cb[k]["fn"]))
    if len(g) < 3:
        return None
    sm = np.array([np.mean(v) for v in g.values()]); J = len(sm)
    mean, s2 = sm.mean(), sm.var(ddof=1)
    se = np.sqrt((1 / J + ratio_te_tr(ds)) * s2) + 1e-12
    tq = stats.t.ppf(0.975, J - 1)
    arr = [np.array(v) for v in g.values()]
    bs = np.array([np.concatenate([arr[i] for i in rng.integers(0, J, J)]).mean() for _ in range(2000)])
    return {"mean": float(mean), "lo": float(mean - tq * se), "hi": float(mean + tq * se), "p_ni": float(1 - stats.t.cdf((mean + margin) / se, J - 1)),
            "blo": float(np.percentile(bs, 2.5)), "bhi": float(np.percentile(bs, 97.5)), "J": J, "ratio": ratio_te_tr(ds)}


def holm(ps):
    keys = sorted(ps, key=lambda k: ps[k]); out, run = {}, 0.0
    for r_, k in enumerate(keys):
        run = max(run, min(1.0, (len(keys) - r_) * ps[k])); out[k] = run
    return out


# ---------------------------------------------------------------- robustness of C1-C3 (corrected t, cluster bootstrap, Holm; synthetic seeds 5-19)
rob_rows, ROB = [], {}
for h, a, b, ok, crit in HYP:
    fam = {}
    for ds in NEW4 + (["synthetic"] if "synthetic" in DS_ALL and h != "C2" else []):
        ea, eb = get(ds, a), get(ds, b)
        if not ea or not eb:
            continue
        keep = (lambda k: k[0] // 10 >= 5) if ds == "synthetic" else None
        r = robust(ea["cells"], eb["cells"], ds, keep)
        if r:
            fam[ds] = r
            if ds == "synthetic":                                          # pre-registered cell bootstrap on seeds 5-19 only
                ca = {k: v for k, v in ea["cells"].items() if k[0] // 10 >= 5}; cb = {k: v for k, v in eb["cells"].items() if k[0] // 10 >= 5}
                m_, lo_, hi_, p_, n_ = paired(ca, cb)
                setR(f"syn519-{h.lower()}-d", sgn3(m_)); setR(f"syn519-{h.lower()}-ci", f"[{lo_:+.3f}, {hi_:+.3f}]")
                setR(f"syn519-{h.lower()}-oc", "supported" if lo_ > -0.02 else "not supported")
                fam[ds]["prereg519"] = (lo_ > -0.02)
    ph = holm({ds: r["p_ni"] for ds, r in fam.items()})
    for ds, r in fam.items():
        r["p_holm"] = ph[ds]; r["oc"] = "supported" if ph[ds] < 0.025 else "not supported"
        ROB[(h, ds)] = r
        pre = OUTC.get((h, ds), (0, 0, 0, "-", 0))[3]
        if ds == "synthetic":
            pre = ("SUPPORTED" if r.get("prereg519") else "NOT SUPPORTED") + " (seeds 5-19)"
        rob_rows.append({"Test": h, "Dataset": NAME[ds] + (" (seeds 5-19)" if ds == "synthetic" else ""), "Pre-registered": pre,
                         "Corrected 95% CI": f"[{r['lo']:+.3f}, {r['hi']:+.3f}]", "Cluster bootstrap CI": f"[{r['blo']:+.3f}, {r['bhi']:+.3f}]",
                         "Holm $p$ (non-inferiority)": ptex(r["p_holm"]), "Corrected-t outcome": r["oc"],
                         "Bootstrap outcome": "supported" if r["blo"] > -0.02 else "not supported"})
        setR(f"rob-{h.lower()}-{kslug(ds)}-ci", f"[{r['lo']:+.3f}, {r['hi']:+.3f}]"); setR(f"rob-{h.lower()}-{kslug(ds)}-oc", r["oc"])
        setR(f"rob-{h.lower()}-{kslug(ds)}-p", ptex(r["p_holm"]))
    rob_rows.append({"_rule": True})
if rob_rows:
    rob_rows = rob_rows[:-1]
    cols = ["Test", "Dataset", "Pre-registered", "Corrected 95% CI", "Holm $p$ (non-inferiority)", "Corrected-t outcome", "Cluster bootstrap CI", "Bootstrap outcome"]
    save("table_robust", rob_rows, cols); save_tex("tab_robust", rob_rows, cols, "lllcccc" + "c")
    setR("robb-nsup", str(sum(1 for r in ROB.values() if r["blo"] > -0.02)))
    agree = sum(1 for (h, ds), r in ROB.items() if (r["oc"] == "supported") == (("SUPPORTED" in OUTC.get((h, ds), (0, 0, 0, ""))[3] and "NOT" not in OUTC.get((h, ds), (0, 0, 0, ""))[3]) if ds != "synthetic" else r.get("prereg519", False)))
    setR("rob-agree", str(agree)); setR("rob-total", str(len(ROB)))
    for h in ("C1a", "C1b", "C2", "C3"):
        rs = [r for (hh, ds), r in ROB.items() if hh == h]
        setR(f"rob-{h.lower()}-nsup", str(sum(r["oc"] == "supported" for r in rs))); setR(f"rob-{h.lower()}-n", str(len(rs)))
    rat = sorted({round(ratio_te_tr(d), 2) for d in REAL})
    setR("nb-ratio-min", f"{min(rat):.2f}"); setR("nb-ratio-max", f"{max(rat):.2f}")

# ---------------------------------------------------------------- ablation (existing results only)
ABL = [("Combined rule, 1+1 shots", "ZX-Combined n=1+1", PB), ("Combined rule, 8+8 shots", "ZX-Combined n=8+8", PB),
       ("Chart only, 1+1", "ZX-MEWMA multi n=1+1", PB), ("Per-window score only, 1+1", "ZX-T2->CUSUM n=1+1", PB),
       ("Z basis only (chart, 1 shot)", "Z-MEWMA multi n=1", PB), ("Exact features (no shot noise)", "ZX-Combined n=exact", PB),
       ("Exact features, inflated covariance (8+8)", "Classical ZX Combined inflated n=8+8", PB),
       ("No stream baseline, 1+1", "ZX-Combined n=1+1", 0), ("No stream baseline, 8+8", "ZX-Combined n=8+8", 0),
       ("Classical two-moment, sample covariance", "Classical two-moment Combined", PB), ("Classical two-moment, Ledoit--Wolf", "Classical two-moment Combined LW", PB)]
arows = []
for lab, nm, B in ABL:
    r = {"Variant": lab}
    f9, fa9 = [], []
    for ds in REAL:
        e = get(ds, nm, B)
        if not e or not e["cells"]:
            continue
        f = point_ci(e["cells"])[0]
        if ds in NEW4:
            r[NAME[ds]] = fmt3(f)
        f9.append(f)
        if e["n_free"]:
            fa9.append(1000 * e["fp_free"] / e["n_free"])
    r["Mean (9 real)"] = fmt3(np.mean(f9)) if len(f9) == len(REAL) else "--"
    r["FA/1000 (mean)"] = f"{np.mean(fa9):.2f}" if len(fa9) == len(REAL) else "--"
    arows.append(r)
    if r["Mean (9 real)"] != "--":
        setR(f"abl-{kslug(nm)}-b{B}", r["Mean (9 real)"]); setR(f"ablfa-{kslug(nm)}-b{B}", r["FA/1000 (mean)"])
acols = ["Variant"] + [NAME[d] for d in NEW4] + ["Mean (9 real)", "FA/1000 (mean)"]
save("table_ablation", arows, acols); save_tex("tab_ablation", arows, acols, "l" + "c" * (len(acols) - 1))

# ---------------------------------------------------------------- sensitivity (sens7) and detection-versus-false-alarm curves
SENS = [("Default (A6 setting)", "[default]"), ("$\\alpha=2.5\\times10^{-4}$", "[alpha=0.00025]"), ("$\\alpha=5\\times10^{-4}$", "[alpha=0.0005]"),
        ("$\\alpha=2\\times10^{-3}$", "[alpha=0.002]"), ("$\\alpha=4\\times10^{-3}$", "[alpha=0.004]"), ("CUSUM $k=0.25$", "[k=0.25]"), ("CUSUM $k=1$", "[k=1]"),
        ("Rates (0.05)", "[rates=0.05]"), ("Rates (0.2)", "[rates=0.2]"), ("Rates (0.8)", "[rates=0.8]"), ("Rates (0.02, 0.1, 0.5)", "[rates=0.02,0.1,0.5]"),
        ("Tolerance $W=10$", "[W=10]"), ("$d=2$ angles", "[d=2]"), ("$d=4$ angles", "[d=4]"), ("$d=6$ angles", "[d=6]"),
        ("Angle scale $s\\times0.5$", "[s x0.5]"), ("Angle scale $s\\times2$", "[s x2]"), ("Warm-up $B=5$", "[B=5]"), ("Warm-up $B=20$", "[B=20]")]
srows = []
for lab, sfx in SENS:
    r = {"Setting": lab}
    for n in ("1+1", "8+8"):
        f, fa = [], []
        for ds in NEW4:
            e = get(ds, f"ZX-Combined n={n} {sfx}")
            if e and e["cells"]:
                f.append(point_ci(e["cells"])[0])
                if e["n_free"]:
                    fa.append(1000 * e["fp_free"] / e["n_free"])
        r[f"F1 {n}"] = fmt3(np.mean(f)) if len(f) == len(NEW4) else "--"
        r[f"FA/1000 {n}"] = f"{np.mean(fa):.2f}" if len(fa) == len(NEW4) else "--"
        if r[f"F1 {n}"] != "--":
            setR(f"sens-{kslug(sfx)}-{kslug(n)}", r[f"F1 {n}"]); setR(f"sensfa-{kslug(sfx)}-{kslug(n)}", r[f"FA/1000 {n}"])
    srows.append(r)
scols = ["Setting", "F1 1+1", "F1 8+8", "FA/1000 1+1", "FA/1000 8+8"]
save("table_sensitivity", srows, scols); save_tex("tab_sens", srows, scols, "lcccc")
vals = [float(r["F1 1+1"]) for r in srows if r["F1 1+1"] != "--"] + [float(r["F1 8+8"]) for r in srows if r["F1 8+8"] != "--"]
if vals:
    setR("sens-f1-min", fmt3(min(vals))); setR("sens-f1-max", fmt3(max(vals)))
ALPHAS = [0.00025, 0.0005, 0.001, 0.002, 0.004]
CURV = [("ZX-Combined n=8+8", "#2a78d6", "o", "Z+X combined, 8+8 shots"), ("ZX-Combined n=1+1", "#1baf7a", "s", "Z+X combined, 1+1 shots"),
        ("Classical two-moment Combined", "#eb6834", "^", "Classical two-moment combined"), ("AE h=1", "#e87ba4", "v", "Classical AE h=1"),
        ("QAE L=1", "#eda100", "D", "Trained QAE L=1, exact")]
if NEW4 and get(NEW4[0], "ZX-Combined n=8+8 [alpha=0.001]"):
    from matplotlib.ticker import FixedLocator, NullFormatter, NullLocator
    fig, axs = plt.subplots(1, len(NEW4), figsize=(7.2, 3.0))
    for ax, d in zip(np.atleast_1d(axs), NEW4):
        for nm, c, mk, lab in CURV:
            xs, ys = [], []
            for a in ALPHAS:
                e = get(d, f"{nm} [alpha={a:g}]")
                if e and e["n_free"]:
                    xs.append(1000 * e["fp_free"] / e["n_free"] + 1e-3); ys.append(point_ci(e["cells"])[0])
            if xs:
                ax.plot(xs, ys, marker=mk, color=c, lw=1.4, ms=4, label=lab, mec="#fcfcfb", mew=0.5)
        ax.set_xscale("log")
        ax.xaxis.set_major_locator(FixedLocator([0.5, 1, 2, 5, 10])); ax.xaxis.set_minor_locator(NullLocator())
        ax.set_xticklabels(["0.5", "1", "2", "5", "10"]); ax.xaxis.set_minor_formatter(NullFormatter())
        ax.set_title(NAME[d], fontsize=8); ax.tick_params(labelsize=7); ax.grid(color="#e6e5e0", lw=0.6)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    np.atleast_1d(axs)[0].set_ylabel("Event F1", fontsize=8)
    fig.text(0.5, 0.2, "False alarms per 1,000 windows on change-free test streams (log scale)", ha="center", fontsize=8)
    h_, l_ = np.atleast_1d(axs)[0].get_legend_handles_labels()
    fig.legend(h_, l_, fontsize=6.5, ncol=3, frameon=False, loc="lower center", bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=(0, 0.24, 1, 1))
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(PAPER, "figures", f"fig_alpha.{ext}"), dpi=300)
    plt.close(fig)
    # W = 10 for the baselines
    for nm in ("ZX-Combined n=8+8", "ZX-Combined n=1+1", "AE h=1", "QAE L=1", "Classical two-moment Combined"):
        f = [point_ci(get(d, f"{nm} [W=10]")["cells"])[0] for d in NEW4 if get(d, f"{nm} [W=10]")]
        if len(f) == len(NEW4):
            setR(f"w10-{kslug(nm)}", fmt3(np.mean(f)))

# ---------------------------------------------------------------- detection delay with misses penalised at W (seconds)
def pen_cells(e, ds):
    out = {}
    for k, v in e["cells"].items():
        n = v["tp"] + v["fn"]
        if n:
            out[k] = (sum(v["delays"]) + v["fn"] * TOLW) / n * STRIDE_S[ds]
    return out


def paired_val(a, b):
    ks = sorted(set(a) & set(b))
    d = np.array([a[k] - b[k] for k in ks])
    bs = rng.choice(d, (NB, len(d))).mean(1)
    p = stats.wilcoxon(d).pvalue if np.any(d != 0) else 1.0
    return float(d.mean()), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5)), float(p)


drows_pen = []
for ds in NEW4:
    r = {"Dataset": NAME[ds]}
    P = {nm: pen_cells(get(ds, nm), ds) for nm in ("ZX-Combined n=8+8", "AE h=1", "QAE L=1") if get(ds, nm)}
    for nm in P:
        r[LAB[nm]] = f"{np.mean(list(P[nm].values())):.2f}" if STRIDE_S[ds] < 0.1 else f"{np.mean(list(P[nm].values())):.1f}"
    for ref, col in (("QAE L=1", "Diff. vs trained QAE"), ("AE h=1", "Diff. vs classical AE")):
        if ref in P and "ZX-Combined n=8+8" in P:
            m, lo, hi, p = paired_val(P["ZX-Combined n=8+8"], P[ref])
            fmt = (lambda x: f"{x:+.3f}") if STRIDE_S[ds] < 0.1 else (lambda x: f"{x:+.2f}")
            r[col] = f"{fmt(m)} [{fmt(lo)}, {fmt(hi)}]"
            setR(f"dpen-{kslug(ds)}-{kslug(ref)}-d", fmt(m)); setR(f"dpen-{kslug(ds)}-{kslug(ref)}-ci", f"[{fmt(lo)}, {fmt(hi)}]")
            setR(f"dpen-{kslug(ds)}-{kslug(ref)}-p", ptex(p))
    drows_pen.append(r)
pcols = ["Dataset", LAB["ZX-Combined n=8+8"], LAB["AE h=1"], LAB["QAE L=1"], "Diff. vs trained QAE", "Diff. vs classical AE"]
save("table_delay_penalised", drows_pen, pcols); save_tex("tab_delay_pen", drows_pen, pcols, "lccccc")

# ---------------------------------------------------------------- precision of the validation calibration (exact Poisson interval at the target)
cal_rows = []
for ds in REAL:
    js = META.get((ds, PB, "closed6"), [])
    if not js:
        continue
    nwin = int(np.median([j["n_val_streams"] * j["monitored_windows"] for j in js]))
    c = 1e-3 * nwin
    lo_, hi_ = stats.chi2.ppf(0.025, 2 * c) / 2 / nwin * 1000, stats.chi2.ppf(0.975, 2 * c + 2) / 2 / nwin * 1000
    cal_rows.append({"Dataset": NAME[ds], "Validation windows": nwin, "Expected alarms at target": f"{c:.1f}", "95% interval (per 1,000)": f"[{lo_:.2f}, {hi_:.2f}]",
                     "Change-free test streams": int(np.median([j["n_free_streams"] for j in js]))})
    setR(f"valwin-{kslug(ds)}", f"{nwin:,}"); setR(f"valexp-{kslug(ds)}", f"{c:.1f}"); setR(f"valci-{kslug(ds)}", f"[{lo_:.2f}, {hi_:.2f}]")
    setR(f"nfree-{kslug(ds)}", str(int(np.median([j["n_free_streams"] for j in js]))))
save("table_calibration_precision", cal_rows, ["Dataset", "Validation windows", "Expected alarms at target", "95% interval (per 1,000)", "Change-free test streams"])

# ---------------------------------------------------------------- new baselines and tuned QAE against the proposed rule
NBM = ["BOCPD", "BOCPD m=20", "RuLSIF", "LSTM-AE", "SSA-AN-AE", "Spectral QAE", "QAE tuned", "Mahalanobis", "AE h=2", "Classical ZX Combined inflated n=8+8"]
for nm in NBM:
    better, worse, tot = 0, 0, 0
    for ds in REAL:
        ea, eb = get(ds, "ZX-Combined n=8+8"), get(ds, nm)
        if not ea or not eb:
            continue
        r = paired(ea["cells"], eb["cells"])
        if not r:
            continue
        m, lo, hi, p, n = r
        setR(f"nb-{kslug(nm)}-{kslug(ds)}-d", sgn3(m)); setR(f"nb-{kslug(nm)}-{kslug(ds)}-ci", f"[{lo:+.3f}, {hi:+.3f}]")
        tot += 1; better += int(lo > 0); worse += int(hi < 0)
    setR(f"nb-{kslug(nm)}-better", str(better)); setR(f"nb-{kslug(nm)}-worse", str(worse)); setR(f"nb-{kslug(nm)}-n", str(tot))
qt = META7.get
chosen = [j["chosen"] for ds in NEW4 for j in META7.get((ds, "qaetune7"), [])]
if chosen:
    setR("qt-n", str(len(chosen))); setR("qt-l2", str(sum(c["L"] == 2 for c in chosen)))
    for lr in (0.01, 0.03, 0.1):
        setR(f"qt-lr-{kslug(str(lr))}", str(sum(abs(c["lr"] - lr) < 1e-9 for c in chosen)))
    nni = 0
    for ds in NEW4:
        ea, eb = get(ds, "QAE tuned"), get(ds, "QAE L=1")
        if ea and eb:
            m, lo, hi, p, n = paired(ea["cells"], eb["cells"])
            setR(f"qt-{kslug(ds)}-d", sgn3(m)); setR(f"qt-{kslug(ds)}-ci", f"[{lo:+.3f}, {hi:+.3f}]")
        ea, eb = get(ds, "ZX-Combined n=8+8"), get(ds, "QAE tuned")
        if ea and eb:
            m, lo, hi, p, n = paired(ea["cells"], eb["cells"])
            setR(f"c2t-{kslug(ds)}-d", sgn3(m)); setR(f"c2t-{kslug(ds)}-ci", f"[{lo:+.3f}, {hi:+.3f}]")
            setR(f"c2t-{kslug(ds)}-oc", "non-inferior" if lo > -0.02 else "not non-inferior")
            nni += int(lo > -0.02)
    setR("c2t-nni", str(nni))
# emulation control: sampled readout against exact features with the same expected shot-noise covariance
for ds in REAL:
    ea, eb = get(ds, "ZX-Combined n=8+8"), get(ds, "Classical ZX Combined inflated n=8+8")
    if ea and eb:
        m, lo, hi, p, n = paired(ea["cells"], eb["cells"])
        setR(f"emu-{kslug(ds)}-d", sgn3(m)); setR(f"emu-{kslug(ds)}-ci", f"[{lo:+.3f}, {hi:+.3f}]")

# ---------------------------------------------------------------- device noise extended to seeds 0-9, contraction control, QAE on Torino
xrows = []
for b in ("brisbane", "torino"):
    nz, idl, con = {}, {}, {}
    for ds in REAL:
        e6, e7, ei, ec = get(ds, f"ZX-Combined n=8+8 [{b}]"), get(ds, f"ZX-Combined n=8+8 [{b}] {{A7}}"), get(ds, "ZX-Combined n=8+8"), get(ds, f"ZX-Combined n=8+8 [contraction {b}]")
        cells = {}
        for e in (e6, e7):
            if e:
                cells.update({(ds,) + k: v for k, v in e["cells"].items()})
        nz.update(cells)
        if ei:
            idl.update({(ds,) + k: v for k, v in ei["cells"].items() if k[0] < 10})
        if ec:
            con.update({(ds,) + k: v for k, v in ec["cells"].items()})
    if nz and idl:
        m, lo, hi, p, n = paired(nz, idl)
        setR(f"c4x-{b}-d", sgn3(m)); setR(f"c4x-{b}-ci", f"[{lo:+.3f}, {hi:+.3f}]"); setR(f"c4x-{b}-n", str(n))
        setR(f"c4x-{b}-seeds", str(len({k[1] for k in nz})))
    if con and idl:
        m, lo, hi, p, n = paired(con, idl)
        setR(f"contr-{b}-d", sgn3(m)); setR(f"contr-{b}-ci", f"[{lo:+.3f}, {hi:+.3f}]")
    if con and nz:
        m, lo, hi, p, n = paired(nz, con)
        setR(f"nzcontr-{b}-d", sgn3(m)); setR(f"nzcontr-{b}-ci", f"[{lo:+.3f}, {hi:+.3f}]")
for b in ("brisbane", "torino"):
    qn, qi = {}, {}
    for ds in REAL:
        for nm in (f"QAE L=1 [{b}]", f"QAE L=1 [{b}] {{A7}}"):
            e = get(ds, nm)
            if e:
                qn.update({(ds,) + k: v for k, v in e["cells"].items()})
        e = get(ds, "QAE L=1")
        if e:
            qi.update({(ds,) + k: v for k, v in e["cells"].items() if k[0] < 10})
    if qn and qi:
        m, lo, hi, p, n = paired(qn, qi)
        setR(f"qaex-{b}-d", sgn3(m)); setR(f"qaex-{b}-ci", f"[{lo:+.3f}, {hi:+.3f}]"); setR(f"qaex-{b}-seeds", str(len({k[1] for k in qn})))
mx_same, mx_tot = 0, 0
for ds in REAL:
    for b in ("brisbane", "torino"):
        for sfx in ("", " {A7}"):
            en, em = get(ds, f"ZX-Combined n=8+8 [{b}]{sfx}"), get(ds, f"ZX-Combined n=8+8 [{b}] mitigated{sfx}")
            if en and em:
                for k in en["cells"]:
                    if k in em["cells"]:
                        mx_tot += 1; mx_same += int(all(en["cells"][k][x] == em["cells"][k][x] for x in ("tp", "fp", "fn")))
setR("mitx-identical", f"{mx_same} of {mx_tot}")
for ds in REAL:
    r = {"Dataset": NAME[ds]}
    def f1of(names, filt=lambda k: True):
        cells = {}
        for nm in names:
            e = get(ds, nm)
            if e:
                cells.update({k: v for k, v in e["cells"].items() if filt(k)})
        return fmt3(point_ci(cells)[0]) if cells else "--"
    lt10 = lambda k: k[0] < 10
    r["Comb. ideal"] = f1of(["ZX-Combined n=8+8"], lt10)
    r["Comb. Brisbane"] = f1of(["ZX-Combined n=8+8 [brisbane]", "ZX-Combined n=8+8 [brisbane] {A7}"])
    r["Comb. Torino"] = f1of(["ZX-Combined n=8+8 [torino]", "ZX-Combined n=8+8 [torino] {A7}"])
    r["Contraction (Brisbane)"] = f1of(["ZX-Combined n=8+8 [contraction brisbane]"])
    r["QAE ideal"] = f1of(["QAE L=1"], lt10)
    r["QAE Brisbane"] = f1of(["QAE L=1 [brisbane]", "QAE L=1 [brisbane] {A7}"])
    r["QAE Torino"] = f1of(["QAE L=1 [torino]"])
    xrows.append(r)
xcols = ["Dataset", "Comb. ideal", "Comb. Brisbane", "Comb. Torino", "Contraction (Brisbane)", "QAE ideal", "QAE Brisbane", "QAE Torino"]
save("table_noise_extended", xrows, xcols); save_tex("tab_noise", xrows, xcols, "l" + "c" * (len(xcols) - 1))

# ---------------------------------------------------------------- units actually used, autocorrelation, compute cost, hardware
for ds, nu in NU.items():
    setR(f"units-{kslug(ds)}", str(int(np.sum(nu[0]))))
pa = os.path.join(ROOT, "results", "a7", "acf.json")
if os.path.exists(pa):
    acf = json.load(open(pa))
    for ds, v in acf.items():
        setR(f"acf-{kslug(ds)}", f"{v['median_lag1']:.2f}")
    allv = [v["median_lag1"] for v in acf.values()]
    setR("acf-min", f"{min(allv):.2f}"); setR("acf-max", f"{max(allv):.2f}")
pb = os.path.join(ROOT, "results", "a7", "bocpd_sanity.json")
if os.path.exists(pb):
    for row in json.load(open(pb)):
        setR(f"bocs-r{int(10 * row['rho'])}-s{int(10 * row['shift'])}-m{row['m']}", f"{row['recall']:.2f}")
pc = os.path.join(ROOT, "results", "a7", "cost.json")
if os.path.exists(pc):
    cost = json.load(open(pc))
    crows = []
    for row in cost["rows"]:
        crows.append({"Method": row["method"], "Trainable parameters": row["params"], "Training": row["training"], "Shots per window": row["shots"],
                      "Alarm layer per window (ms)": f"{row['ms_per_window']:.3f}"})
        setR(f"cost-{kslug(row['key'])}-ms", f"{row['ms_per_window']:.3f}")
    ccols2 = ["Method", "Trainable parameters", "Training", "Shots per window", "Alarm layer per window (ms)"]
    save("table_cost", crows, ccols2); save_tex("tab_cost", crows, ccols2, "lcccc")
    setR("cost-cpu", cost.get("cpu", "?"))
hrows2 = []
for pre, lst in (("hwsim", HWSIM), ("hw", HW)):
    if not lst:
        continue
    j = lst[-1]; hw = j["hardware"]
    setR(f"{pre}-backend", hw["backend"].replace("_", "\\_")); setR(f"{pre}-dataset", NAME[j["dataset"]]); setR(f"{pre}-seed", str(j["seed"]))
    setR(f"{pre}-nwin", f"{hw['n_windows']:,}"); setR(f"{pre}-ncirc", f"{hw['n_circuits_per_basis']:,}"); setR(f"{pre}-slots", str(hw["slots"]))
    setR(f"{pre}-shots", f"{hw['total_shots']:,}")
    us = hw.get("metrics_usage") or {}
    if hw.get("usage_s") is not None:
        setR(f"{pre}-qsec", f"{float(hw['usage_s']):.0f}")
    elif "quantum_seconds" in us:
        setR(f"{pre}-qsec", f"{us['quantum_seconds']:.0f}")
    if "wall_submit_to_result_s" in hw:
        setR(f"{pre}-wall-min", f"{hw['wall_submit_to_result_s'] / 60:.0f}")
    setR(f"{pre}-dz", f"{hw['mean_abs_freq_minus_ideal_Z']:.3f}"); setR(f"{pre}-dx", f"{hw['mean_abs_freq_minus_ideal_X']:.3f}")
    setR(f"{pre}-biasz", f"{hw['mean_freq_minus_ideal_Z']:+.3f}"); setR(f"{pre}-biasx", f"{hw['mean_freq_minus_ideal_X']:+.3f}")
    ts = hw.get("timestamps") or {}
    if ts.get("created") and ts.get("finished"):
        from datetime import datetime
        tp_ = lambda s: datetime.fromisoformat(s.replace("Z", "+00:00"))
        setR(f"{pre}-jobsec", f"{(tp_(ts['finished']) - tp_(ts['created'])).total_seconds():.0f}")
    mu = hw.get("metrics_usage") or {}
    if "value" in mu:
        setR(f"{pre}-ru", f"{mu['value']:.3f}")
    setR(f"{pre}-ro", f"{100 * hw['readout_error_mean']:.2f}")
    for nm, m in j["models"].items():
        if pre == "hwsim" and "ideal" in nm:
            continue
        V = list(m["conditions"].values())
        tp = sum(v["tp"] for v in V); fp = sum(v["fp"] for v in V); fn = sum(v["fn"] for v in V)
        fa = 1000 * m["free"]["fp"] / m["free"]["n"] if "free" in m else float("nan")
        hrows2.append({"Readout": nm.replace("ZX-Combined ", "Z+X combined "), "Event F1": f"{F(tp, fp, fn):.3f}", "Recall": f"{tp / max(1, tp + fn):.3f}",
                       "Precision": f"{tp / max(1, tp + fp):.3f}", "FA/1000": f"{fa:.2f}"})
        setR(f"{pre}-{kslug(nm)}-f1", f"{F(tp, fp, fn):.3f}"); setR(f"{pre}-{kslug(nm)}-fa", f"{fa:.2f}")
if hrows2:
    save("table_hardware", hrows2, ["Readout", "Event F1", "Recall", "Precision", "FA/1000"])
    save_tex("tab_hardware", hrows2, ["Readout", "Event F1", "Recall", "Precision", "FA/1000"], "lcccc")
# A7 hardware extension: every real-hardware run (hw7 plus hw7x), device outcomes against ideal sampling of the same windows
HWALL = HW[-1:] + HWX
if HWALL:
    BKO = ["ibm_kingston", "ibm_fez", "ibm_marrakesh"]

    def evx(m):
        V = list(m["conditions"].values())
        tp = sum(v["tp"] for v in V); fp = sum(v["fp"] for v in V); fn = sum(v["fn"] for v in V)
        return F(tp, fp, fn), 1000 * m["free"]["fp"] / m["free"]["n"]
    xrows, D1, D8, FAD, FAI, JOBS, PERDEV, FV = [], [], [], [], [], {}, {}, []
    for j in sorted(HWALL, key=lambda j: (BKO.index(j["hardware"]["backend"]) if j["hardware"]["backend"] in BKO else 9,
                                          REAL.index(j["dataset"]) if j["dataset"] in REAL else 99)):
        hw, M = j["hardware"], j["models"]
        f1d, _ = evx(M["ZX-Combined n=1+1 [hardware]"]); f8d, fa8d = evx(M["ZX-Combined n=8+8 [hardware]"])
        f1i, _ = evx(M["ZX-Combined n=1+1 [ideal, same windows]"]); f8i, fa8i = evx(M["ZX-Combined n=8+8 [ideal, same windows]"])
        dev = hw["backend"].replace("ibm_", "")
        xrows.append({"Dataset": NAME[j["dataset"]], "Device": dev, "Windows": f"{hw['n_windows']:,}", "1+1 device": f"{f1d:.3f}",
                      "1+1 ideal": f"{f1i:.3f}", "8+8 device": f"{f8d:.3f}", "8+8 ideal": f"{f8i:.3f}", "FA device": f"{fa8d:.2f}",
                      "FA ideal": f"{fa8i:.2f}"})
        D1.append(f1d - f1i); D8.append(f8d - f8i); FAD.append(fa8d); FAI.append(fa8i)
        FV.append((f1d, f1i, f8d, f8i))
        for k, v in (("f1d", f1d), ("f1i", f1i), ("f8d", f8d), ("f8i", f8i)):
            setR(f"hwx-{dev}-{j['dataset']}-{k}", f"{v:.3f}")
        PERDEV.setdefault(dev, []).append((f1d - f1i, f8d - f8i))
        mu = hw.get("metrics_usage") or {}
        JOBS[hw.get("job_id")] = (float(hw.get("usage_s") or 0), float(mu.get("value", 0.0)))
    xcols = ["Dataset", "Device", "Windows", "1+1 device", "1+1 ideal", "8+8 device", "8+8 ideal", "FA device", "FA ideal"]
    save("table_hardware_all", xrows, xcols)
    save_tex("tab_hardware_all", xrows, xcols, "llrcccccc")
    setR("hwx-nrun", str(len(xrows))); setR("hwx-ndata", str(len({r["Dataset"] for r in xrows}))); setR("hwx-ndev", str(len(PERDEV)))
    setR("hwx-njobs", str(len(JOBS))); setR("hwx-qsec", f"{sum(v[0] for v in JOBS.values()):.0f}"); setR("hwx-ru", f"{sum(v[1] for v in JOBS.values()):.2f}")
    setR("hwx-nwin", f"{sum(int(r['Windows'].replace(',', '')) for r in xrows):,}")
    for k, D in (("d1", D1), ("d8", D8)):
        setR(f"hwx-{k}-mean", f"{np.mean(D):+.3f}"); setR(f"hwx-{k}-min", f"{np.min(D):+.3f}"); setR(f"hwx-{k}-max", f"{np.max(D):+.3f}")
        setR(f"hwx-{k}-nge", str(int(np.sum(np.array(D) >= 0))))
    for dev, L in PERDEV.items():
        setR(f"hwx-{dev}-n", str(len(L)))
        setR(f"hwx-{dev}-d1-mean", f"{np.mean([a for a, _ in L]):+.3f}"); setR(f"hwx-{dev}-d8-mean", f"{np.mean([b for _, b in L]):+.3f}")
    for i, k in enumerate(("f1d", "f1i", "f8d", "f8i")):
        setR(f"hwx-{k}-mean", f"{np.mean([v[i] for v in FV]):.3f}")
    setR("hwx-fa-dev-mean", f"{np.mean(FAD):.2f}"); setR("hwx-fa-ideal-mean", f"{np.mean(FAI):.2f}")
    setR("hwx-fa-dev-max", f"{np.max(FAD):.2f}"); setR("hwx-fa-ideal-max", f"{np.max(FAI):.2f}")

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
    f.write("% generated by aggregate_paper.py from results/ -- do not edit\n")
    for k in sorted(NUM):
        f.write("\\setR{%s}{%s}\n" % (k, texnum(str(NUM[k]).replace("%", "\\%"))))
json.dump(NUM, open(os.path.join(OUT, "numbers.json"), "w"), indent=1, sort_keys=True)

print(open(os.path.join(OUT, "completeness.md")).read())
print(f"{len(NUM)} numbers written; datasets: {', '.join(DS_ALL)}")
if os.path.exists(os.path.join(OUT, "table_hypotheses.md")):
    print(open(os.path.join(OUT, "table_hypotheses.md")).read())
