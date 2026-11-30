"""NumPy-only aggregation for Amendment A5 -> results/a5_report/.

Datasets: USC-HAD (A4 results in results/a4 + two-basis task in results/a5) and the A5 datasets (results/a5).
F1 = mean over seeds of the per-seed pooled F1 (t interval); paired tests over seed x regime cells (bootstrap 5,000, Wilcoxon).
A trained model is reported only if it finished for every unit. The cross-dataset tables also carry the AFDB and synthetic
rows, read from results/a4_report and results/stage1e_report (their own statistics; see those reports).

python -I aggregate_a5.py
"""
import os, sys, json, glob
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(ROOT, "src"))
import data_a5 as D5

OUT = os.path.join(ROOT, "results", "a5_report")
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(12)
NB, PB = 5000, 10
DSETS = ["uschad", "motionsense", "wisdm", "cwru", "pamap2"]
STRIDE_S = {"uschad": 0.5, **{k: v["stride_s"] for k, v in D5.SETS.items()}}
TITLE = {"uschad": "USC-HAD (hip IMU, 100 Hz)", "motionsense": "MotionSense (pocket phone, 50 Hz)", "wisdm": "WISDM (phone accelerometer, 20 Hz)",
         "cwru": "CWRU bearing (vibration, 48 kHz)", "pamap2": "PAMAP2 (chest IMU, 100 Hz)"}
ZX = ["ZX-MEWMA multi n=%s" % n for n in ("1+1", "2+2", "8+8", "32+32", "exact")]
ORDER = (["Z-MEWMA multi n=%s" % n for n in (1, 2, 4, 16, 64, "exact")] + ZX +
         ["Z-MEWMA multi n=1 + readout error", "Z-MEWMA multi n=16 + readout error", "ZX-MEWMA multi n=1+1 + readout error", "ZX-MEWMA multi n=8+8 + readout error",
          "Classical MEWMA multi", "Classical two-moment MEWMA multi", "Classical T2->CUSUM", "Classical two-moment T2->CUSUM", "Mahalanobis"] +
         ["Z-T2->CUSUM n=%s" % n for n in (1, 16, "exact")] + ["ZX-T2->CUSUM n=%s" % n for n in ("1+1", "8+8", "exact")] +
         ["QAE L=1", "QAE L=1 shots=1024", "QAE L=1 shots=16", "QAE L=1 shots=1", "QAE L=3", "QAE L=3 shots=1024", "QAE L=3 shots=16", "QAE L=3 shots=1"] +
         ["Spectral QAE k=3 n=exact", "Spectral QAE k=3 n=16", "Spectral QAE k=3 n=1", "AE h=1", "AE h=2", "AE large"])
KEY = [("Signed readout, Z, 1 shot", "Z-MEWMA multi n=1"), ("Signed readout, Z, 16 shots", "Z-MEWMA multi n=16"),
       ("Signed readout, Z+X, 2 shots", "ZX-MEWMA multi n=1+1"), ("Signed readout, Z+X, 16 shots", "ZX-MEWMA multi n=8+8"),
       ("Z+X, 2 shots, per-window score (post hoc)", "ZX-T2->CUSUM n=1+1"),
       ("Classical chart, exact", "Classical MEWMA multi"), ("Classical two-moment chart, exact", "Classical two-moment MEWMA multi"),
       ("Classical per-window score, exact", "Classical T2->CUSUM"), ("Trained QAE L=1, infinite shots", "QAE L=1"), ("Trained QAE L=3, infinite shots", "QAE L=3"),
       ("Trained QAE L=1, 16 shots", "QAE L=1 shots=16"), ("Trained QAE L=1, 1 shot", "QAE L=1 shots=1"), ("Classical AE h=1, exact", "AE h=1")]
gt0 = lambda m, lo: lo > 0
ni = lambda m, lo: lo > -0.02
TESTS = [("P1", "Z-MEWMA multi n=1", "QAE L=1", "lower CI bound > 0", gt0), ("P1b", "Z-MEWMA multi n=1", "QAE L=3", "lower CI bound > 0", gt0),
         ("P2", "Z-MEWMA multi n=16", "Classical MEWMA multi", "lower CI bound > -0.02", ni),
         ("P3", "Z-MEWMA multi n=1", "Z-T2->CUSUM n=1", "mean > 0.10 and lower CI bound > 0", lambda m, lo: m > 0.10 and lo > 0),
         ("P5", "Z-MEWMA multi n=16", "Classical T2->CUSUM", "lower CI bound > -0.02", ni),
         ("T1", "ZX-MEWMA multi n=8+8", "Z-MEWMA multi n=16", "lower CI bound > 0", gt0),
         ("T2", "ZX-MEWMA multi n=8+8", "Classical two-moment MEWMA multi", "lower CI bound > -0.02", ni),
         ("T3", "ZX-MEWMA multi n=8+8", "Classical T2->CUSUM", "lower CI bound > -0.02", ni),
         ("T4", "ZX-MEWMA multi n=1+1", "ZX-T2->CUSUM n=1+1", "mean > 0.10 and lower CI bound > 0", lambda m, lo: m > 0.10 and lo > 0),
         ("E1 (confirmatory on PAMAP2 only)", "ZX-T2->CUSUM n=1+1", "QAE L=1", "lower CI bound > -0.02", ni),
         ("E2 (confirmatory on PAMAP2 only)", "ZX-T2->CUSUM n=1+1", "ZX-MEWMA multi n=1+1", "lower CI bound > 0", gt0),
         ("Z+X per-window 2 shots vs classical per-window score", "ZX-T2->CUSUM n=1+1", "Classical T2->CUSUM", "reported", None),
         ("Z+X per-window 2 shots vs classical AE", "ZX-T2->CUSUM n=1+1", "AE h=1", "reported", None),
         ("Z+X per-window 2 shots vs QAE L=1 at 16 shots", "ZX-T2->CUSUM n=1+1", "QAE L=1 shots=16", "reported", None),
         ("Z+X per-window 2 shots vs QAE L=3 at infinite shots", "ZX-T2->CUSUM n=1+1", "QAE L=3", "reported", None),
         ("Z 1 shot vs QAE L=1 at 1 shot", "Z-MEWMA multi n=1", "QAE L=1 shots=1", "reported", None),
         ("Z 1 shot vs QAE L=3 at 1 shot", "Z-MEWMA multi n=1", "QAE L=3 shots=1", "reported", None),
         ("Z 16 shots vs QAE L=1 at 16 shots", "Z-MEWMA multi n=16", "QAE L=1 shots=16", "reported", None),
         ("Z 16 shots vs QAE L=3 at 16 shots", "Z-MEWMA multi n=16", "QAE L=3 shots=16", "reported", None),
         ("Z+X 16 shots vs QAE L=1 at 16 shots", "ZX-MEWMA multi n=8+8", "QAE L=1 shots=16", "reported", None),
         ("Z+X 16 shots vs QAE L=3 at 16 shots", "ZX-MEWMA multi n=8+8", "QAE L=3 shots=16", "reported", None),
         ("Z+X 16 shots vs QAE L=1 at infinite shots", "ZX-MEWMA multi n=8+8", "QAE L=1", "reported", None),
         ("Z+X 16 shots vs QAE L=3 at infinite shots", "ZX-MEWMA multi n=8+8", "QAE L=3", "reported", None),
         ("Z+X 2 shots vs QAE L=1 at infinite shots", "ZX-MEWMA multi n=1+1", "QAE L=1", "reported", None),
         ("Z+X 2 shots vs Z 2 shots", "ZX-MEWMA multi n=1+1", "Z-MEWMA multi n=2", "reported", None),
         ("Z+X readout error, 16 shots", "ZX-MEWMA multi n=8+8 + readout error", "ZX-MEWMA multi n=8+8", "reported", None),
         ("Z readout error, 16 shots", "Z-MEWMA multi n=16 + readout error", "Z-MEWMA multi n=16", "reported", None),
         ("classical two-moment chart vs classical chart", "Classical two-moment MEWMA multi", "Classical MEWMA multi", "reported", None),
         ("classical chart vs per-window score", "Classical MEWMA multi", "Classical T2->CUSUM", "reported", None),
         ("Z+X 16 shots vs classical AE", "ZX-MEWMA multi n=8+8", "AE h=1", "reported", None),
         ("QAE L=1 vs matched AE", "QAE L=1", "AE h=1", "reported", None)]
BASE_T = [("P4", "Z-MEWMA multi n=16", "lower CI bound > 0", gt0), ("baseline effect", "ZX-MEWMA multi n=8+8", "reported", None),
          ("baseline effect", "Z-MEWMA multi n=1", "reported", None), ("baseline effect", "Classical MEWMA multi", "reported", None),
          ("baseline effect", "Classical T2->CUSUM", "reported", None)]


def F(tp, fp, fn):
    den = 2 * tp + fp + fn
    return np.where(den > 0, 2 * tp / np.maximum(den, 1), 0.0)


def md(rows, cols):
    return "\n".join(["| " + " | ".join(cols) + " |", "|" + "|".join("---" for _ in cols) + "|"] +
                     ["| " + " | ".join(str(r.get(c, "-")) for c in cols) + " |" for r in rows])


def save(name, rows, cols):
    open(os.path.join(OUT, name + ".md"), "w", encoding="utf-8").write(md(rows, cols))
    open(os.path.join(OUT, name + ".csv"), "w", encoding="utf-8").write(
        ",".join(cols) + "\n" + "\n".join(",".join(str(r.get(c, "-")).replace(",", ";") for c in cols) for r in rows))


def load(ds):
    R, INFO = {}, {}
    files = sorted(glob.glob(os.path.join(ROOT, "results", "a4", f"{ds}_B*_seed*_fold*_*.json")) +
                   glob.glob(os.path.join(ROOT, "results", "a5", f"{ds}_B*_seed*_fold*_*.json")))
    for f in files:
        j = json.load(open(f))
        B = j["B"]
        for nm, m in j["models"].items():
            e = R.setdefault(B, {}).setdefault(nm, {"val": {}, "matched": {}, "fp_free": 0, "n_free": 0, "val_fa": [], "units": set()})
            e["units"].add(j["seed"])
            for cd, v in m["conditions"].items():
                e["val"][(j["seed"], cd)] = v
            if "matched" in m:
                for cd, v in m["matched"]["conditions"].items():
                    e["matched"][(j["seed"], cd)] = v
            if "free" in m:
                e["fp_free"] += m["free"]["fp"]; e["n_free"] += m["free"]["n"]
            e["val_fa"].append(m["val_fa_rate"])
        if j["task"] == "closed":
            INFO.setdefault(B, []).append(j)
    drop = {}
    for B in list(R):
        n = len(INFO.get(B, []))
        for nm in list(R[B]):
            if len(R[B][nm]["units"]) < n:
                drop[(B, nm)] = (len(R[B][nm]["units"]), n)
                del R[B][nm]
    return R, INFO, drop


def point_ci(cells):
    bs = {}
    for (s, cd), v in cells.items():
        bs[s] = bs.get(s, np.zeros(3)) + np.array([v["tp"], v["fp"], v["fn"]])
    sf = np.array([float(F(*bs[s])) for s in sorted(bs)])
    h = stats.t.ppf(0.975, len(sf) - 1) * sf.std(ddof=1) / np.sqrt(len(sf)) if len(sf) > 1 else float("nan")
    return sf.mean(), sf.mean() - h, sf.mean() + h, sf


def paired(ca, cb):
    ks = sorted(set(ca) & set(cb))
    d = np.array([float(F(ca[k]["tp"], ca[k]["fp"], ca[k]["fn"])) - float(F(cb[k]["tp"], cb[k]["fp"], cb[k]["fn"])) for k in ks])
    bs = rng.choice(d, (NB, len(d))).mean(1)
    p = stats.wilcoxon(d).pvalue if np.any(d != 0) else 1.0
    return d.mean(), np.percentile(bs, 2.5), np.percentile(bs, 97.5), p, len(d)


SUM, OUTC, DONE = {}, {}, []
for ds in DSETS:
    R, INFO, DROP = load(ds)
    if PB not in R or len(INFO.get(PB, [])) < 5:
        print(ds, f": closed-form task finished for {len(INFO.get(PB, []))} of 5 seeds, not reported"); continue
    DONE.append(ds)
    lab = {PB: f"stream baseline (B={PB})", 0: "population reference (B=0)"}
    note = [f"- B={B}: {nm} finished for {a} of {n} seeds, not reported" for (B, nm), (a, n) in sorted(DROP.items()) if " k=" not in nm and " shots=" not in nm]
    note += [f"- B={B}: {nm} was not run" for B in sorted(R) for nm in ("QAE L=1", "QAE L=3", "ZX-MEWMA multi n=8+8") if nm not in R[B] and (B, nm) not in DROP]
    open(os.path.join(OUT, f"{ds}_not_complete.md"), "w", encoding="utf-8").write("\n".join(note) if note else "all models complete")
    for B in sorted(R, reverse=True):
        rows = []
        for nm in [m for m in ORDER if m in R[B]]:
            e = R[B][nm]
            f, lo, hi, sf = point_ci(e["val"])
            V = list(e["val"].values())
            tp = sum(v["tp"] for v in V); fp = sum(v["fp"] for v in V); fn = sum(v["fn"] for v in V); npre = sum(v["n_prewin"] for v in V)
            dl = np.array([d for v in V for d in v["delays"]], float) * STRIDE_S[ds]
            fm = point_ci(e["matched"]) if e["matched"] else None
            SUM[(ds, B, nm)] = {"f1": f, "lo": lo, "hi": hi, "fa_free": 1000 * e["fp_free"] / max(1, e["n_free"]), "events": tp + fn}
            rows.append({"Model": nm, "Event F1 [95% CI over seeds]": f"{f:.3f} [{lo:.3f}, {hi:.3f}]", "F1 by seed (min-max)": f"{sf.min():.3f}-{sf.max():.3f}",
                         "Precision": f"{tp / max(1, tp + fp):.3f}", "Recall": f"{tp / max(1, tp + fn):.3f}",
                         "Median delay (s)": (f"{np.median(dl):.3f}" if STRIDE_S[ds] < 0.1 else f"{np.median(dl):.1f}") if len(dl) else "-",
                         "FA per 1000 windows (test, before change)": f"{1000 * fp / max(1, npre):.2f}",
                         "FA per 1000 windows (test, change-free streams)": f"{1000 * e['fp_free'] / max(1, e['n_free']):.2f}",
                         "FA per 1000 windows (validation)": f"{1000 * np.mean(e['val_fa']):.2f}",
                         "F1 at matched false alarms": f"{fm[0]:.3f} [{fm[1]:.3f}, {fm[2]:.3f}]" if fm else "-", "Events": tp + fn, "Seeds": len(sf)})
        save(f"{ds}_table_main_B{B}", rows, list(rows[0].keys()))
        if B == PB:
            print(f"\n===== {ds} | {lab[B]} | train windows {min(j['n_train_windows'] for j in INFO[B])}-{max(j['n_train_windows'] for j in INFO[B])}, "
                  f"val streams {min(j['n_val_streams'] for j in INFO[B])}-{max(j['n_val_streams'] for j in INFO[B])}, events {rows[0]['Events']}" +
                  ("\n" + "\n".join(note) if note else ""))
            print(md(rows, ["Model", "Event F1 [95% CI over seeds]", "Precision", "Recall", "Median delay (s)", "FA per 1000 windows (test, before change)",
                            "FA per 1000 windows (test, change-free streams)", "F1 at matched false alarms"]))
    hrows = []
    for B, cal in ((PB, "val"), (PB, "matched"), (0, "val")):
        if B not in R:
            continue
        for h, a, b, crit, ok in TESTS:
            if a in R[B] and b in R[B] and R[B][a][cal] and R[B][b][cal]:
                m, lo, hi, p, n = paired(R[B][a][cal], R[B][b][cal])
                primary = (B == PB and cal == "val")
                oc = "-" if ok is None else ("SUPPORTED" if ok(m, lo) else "NOT SUPPORTED")
                if primary:
                    OUTC[(h, ds)] = (m, lo, hi, oc)
                hrows.append({"Test": h, "Reference": lab[B], "Calibration": "validation" if cal == "val" else "matched false alarms (test units)", "A": a, "B": b,
                              "F1 diff (A-B)": f"{m:+.3f}", "95% CI": f"[{lo:+.3f}, {hi:+.3f}]", "p": f"{p:.1e}", "Cells": n, "Criterion": crit,
                              "Outcome": oc + ("" if primary or ok is None else " (secondary)")})
    if 0 in R:
        for h, nm, crit, ok in BASE_T:
            if nm in R[PB] and nm in R[0]:
                m, lo, hi, p, n = paired(R[PB][nm]["val"], R[0][nm]["val"])
                oc = "-" if ok is None else ("SUPPORTED" if ok(m, lo) else "NOT SUPPORTED")
                OUTC[(h if ok else f"baseline effect: {nm}", ds)] = (m, lo, hi, oc)
                hrows.append({"Test": h, "Reference": "stream baseline vs population reference", "Calibration": "validation", "A": nm + f" (B={PB})", "B": nm + " (B=0)",
                              "F1 diff (A-B)": f"{m:+.3f}", "95% CI": f"[{lo:+.3f}, {hi:+.3f}]", "p": f"{p:.1e}", "Cells": n, "Criterion": crit, "Outcome": oc})
    hc = ["Test", "Reference", "Calibration", "A", "B", "F1 diff (A-B)", "95% CI", "p", "Cells", "Criterion", "Outcome"]
    save(f"{ds}_table_hypotheses", hrows, hc)
    print(); print(md([r for r in hrows if r["Calibration"] == "validation" and "B=0)" not in r["Reference"]], hc))
    key = [m for m in ("Z-MEWMA multi n=1", "Z-MEWMA multi n=16", "ZX-MEWMA multi n=8+8", "Classical MEWMA multi", "Classical T2->CUSUM", "QAE L=1", "QAE L=3", "AE h=1") if m in R[PB]]
    crow = []
    for cd in sorted({k[1] for k in R[PB][key[0]]["val"]}):
        r = {"Regime": cd, "Events": int(sum(v["tp"] + v["fn"] for k, v in R[PB][key[0]]["val"].items() if k[1] == cd))}
        for m in key:
            c3 = sum(np.array([v["tp"], v["fp"], v["fn"]]) for k, v in R[PB][m]["val"].items() if k[1] == cd)
            r[m] = f"{float(F(*c3)):.2f}"
        crow.append(r)
    save(f"{ds}_table_by_regime_B{PB}", crow, ["Regime", "Events"] + key)
    print(); print(md(crow, ["Regime", "Events"] + key))

# ---------------------------------------------------------------- cross-dataset tables
def csv_rows(path):                               # reads the markdown twin of a report table (cells never contain '|')
    path = path[:-4] + ".md"
    if not os.path.exists(path):
        return []
    L = [[c.strip() for c in l.strip().strip("|").split("|")] for l in open(path, encoding="utf-8").read().splitlines()]
    return [dict(zip(L[0], l)) for l in L[2:]]


xrows = []
syn = {}
p = os.path.join(ROOT, "results", "stage1e_report", "table_main.md")
if os.path.exists(p):
    for l in open(p, encoding="utf-8").read().splitlines()[2:]:
        c = [x.strip() for x in l.strip("|").split("|")]
        syn[c[0]] = c[1].split(" ")[0]
if syn:
    m = {"Z-MEWMA multi n=1": "Z-MEWMA multi n=1", "Z-MEWMA multi n=16": "Z-MEWMA multi n=16", "Classical MEWMA multi": "Classical MEWMA multi",
         "Classical T2->CUSUM": "Classical T2->CUSUM (8 angles)", "QAE L=1": "QAE L=1", "QAE L=3": "QAE L=3", "AE h=1": "AE h=1"}
    xrows.append({"Dataset": "Synthetic (Stage 1, A4b)", "Events": "-", **{lb: syn.get(m.get(nm, ""), "-") for lb, nm in KEY}})
for ds in DONE:
    xrows.append({"Dataset": TITLE[ds], "Events": SUM[(ds, PB, "Z-MEWMA multi n=1")]["events"],
                  **{lb: (f"{SUM[(ds, PB, nm)]['f1']:.3f}" if (ds, PB, nm) in SUM else "-") for lb, nm in KEY}})
af = {r["Model"]: r for r in csv_rows(os.path.join(ROOT, "results", "a4_report", "afdb_table_main_B40.csv"))}
if af:
    fcol = [c for c in next(iter(af.values())) if c.startswith("Event F1")][0]
    xrows.append({"Dataset": "MIT-BIH AFDB ECG (A4, set aside)", "Events": af["Z-MEWMA multi n=1"]["Events"], **{lb: (af[nm][fcol].split(" ")[0] if nm in af else "-") for lb, nm in KEY}})
xc = ["Dataset", "Events"] + [lb for lb, _ in KEY]
save("cross_dataset_f1", xrows, xc)
print("\n===== cross-dataset event F1 (stream baseline, validation calibration)"); print(md(xrows, xc))

tests = ["P1", "P1b", "P2", "P3", "P4", "P5", "T1", "T2", "T3", "T4", "E1 (confirmatory on PAMAP2 only)", "E2 (confirmatory on PAMAP2 only)"] + [t[0] for t in TESTS if t[4] is None]
afh = {r["Test"]: r for r in csv_rows(os.path.join(ROOT, "results", "a4_report", "afdb_table_hypotheses.csv"))
       if r["Calibration"] == "validation" and not r["Reference"].startswith("population")}
orow = []
for t in tests:
    r = {"Test": t}
    for ds in DONE:
        if (t, ds) in OUTC:
            m, lo, hi, oc = OUTC[(t, ds)]
            r[TITLE[ds]] = f"{m:+.3f} [{lo:+.3f}, {hi:+.3f}]" + ("" if oc == "-" else " " + oc)
    if t in afh:
        r["AFDB (A4)"] = f"{afh[t]['F1 diff (A-B)']} {afh[t]['95% CI']}" + ("" if afh[t]["Outcome"] == "-" else " " + afh[t]["Outcome"])
    orow.append(r)
oc_cols = ["Test"] + [TITLE[ds] for ds in DONE] + (["AFDB (A4)"] if afh else [])
save("cross_dataset_outcomes", orow, oc_cols)
print("\n===== outcomes per dataset (primary analysis)"); print(md(orow, oc_cols))

# ---------------- Friedman test and mean ranks over the real datasets that have every key model (descriptive)
fk = [(lb, nm) for lb, nm in KEY if all((ds, PB, nm) in SUM for ds in DONE)]
if len(DONE) >= 3 and len(fk) >= 3:
    M = np.array([[SUM[(ds, PB, nm)]["f1"] for _, nm in fk] for ds in DONE])
    rk = np.array([stats.rankdata(-row) for row in M])
    st, pv = stats.friedmanchisquare(*M.T)
    frow = sorted([{"Method": lb, "Mean rank (1 = best)": f"{rk[:, i].mean():.2f}", "Mean F1": f"{M[:, i].mean():.3f}"} for i, (lb, _) in enumerate(fk)],
                  key=lambda r: float(r["Mean rank (1 = best)"]))
    save("cross_dataset_ranks", frow, ["Method", "Mean rank (1 = best)", "Mean F1"])
    print(f"\n===== mean ranks over {len(DONE)} datasets ({', '.join(DONE)}); Friedman chi2 = {st:.2f}, p = {pv:.3g} (descriptive, few datasets)")
    print(md(frow, ["Method", "Mean rank (1 = best)", "Mean F1"]))

# ---------------- figure: F1 against shots per window, one panel per dataset (stream baseline)
INK, INK2, MUTED, GRID, AXIS, SURF = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7", "#fcfcfb"
BLUE, ORANGE, AQUA, BLUE_LIGHT = "#2a78d6", "#eb6834", "#1baf7a", "#86b6ef"
plt.rcParams.update({"font.family": ["Segoe UI", "DejaVu Sans"], "font.size": 9, "axes.edgecolor": AXIS, "axes.labelcolor": INK2,
                     "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelcolor": INK2, "ytick.labelcolor": INK2,
                     "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": SURF, "axes.facecolor": SURF,
                     "savefig.facecolor": SURF, "axes.titlesize": 9.5, "axes.titlecolor": INK, "legend.frameon": False})
if DONE:
    nc = min(3, len(DONE)); nr = int(np.ceil(len(DONE) / nc))
    fig, axes = plt.subplots(nr, nc, figsize=(4.3 * nc, 3.3 * nr + 0.9), sharey=True, squeeze=False)
    for ax in axes.ravel()[len(DONE):]:
        ax.axis("off")
    for ax, ds in zip(axes.ravel(), DONE):
        ax.grid(axis="y", color=GRID, lw=0.8); ax.set_axisbelow(True); ax.tick_params(length=0)
        g = lambda nm: SUM[(ds, PB, nm)]["f1"]
        for pts, col, mk, t, z in (
                ([(2 * n, f"ZX-MEWMA multi n={n}+{n}") for n in (1, 2, 8, 32)], BLUE, "o", "Signed readout, Z and X bases + multi-rate chart", 5),
                ([(n, f"Z-MEWMA multi n={n}") for n in (1, 2, 4, 16, 64)], BLUE_LIGHT, "s", "Signed readout, Z basis + multi-rate chart", 4),
                ([(n, f"QAE L=1 shots={n}") for n in (1, 16, 1024)], ORANGE, "D", "Trained QAE, 1 layer, score then CUSUM", 3),
                ([(n, f"QAE L=3 shots={n}") for n in (1, 16, 1024)], AQUA, "^", "Trained QAE, 3 layers, score then CUSUM", 3)):
            pts = [(x, g(nm)) for x, nm in pts if (ds, PB, nm) in SUM]
            if pts:
                ax.plot(*zip(*pts), color=col, lw=2, marker=mk, ms=5.5, mec=SURF, mew=1.1, label=t, zorder=z)
        for nm, ls, t in (("Classical MEWMA multi", "--", "Exact features, classical multi-rate chart"), ("Classical T2->CUSUM", ":", "Exact features, classical per-window score")):
            if (ds, PB, nm) in SUM:
                ax.axhline(g(nm), color=INK2, ls=ls, lw=1.2, zorder=2, label=t)
        ax.set_xscale("log", base=2); ax.set_xticks([1, 4, 16, 64, 256, 1024]); ax.set_xticklabels(["1", "4", "16", "64", "256", "1024"])
        ax.set_title(TITLE[ds], loc="left"); ax.set_ylim(0.35, 1.02); ax.set_xlim(0.8, 1300)
        ax.set_xlabel("shots per window")
    for ax in axes[:, 0]:
        ax.set_ylabel("event F1 (axis starts at 0.35)")
    hd, lb = axes[0][0].get_legend_handles_labels()
    fig.suptitle("Detection quality against measurement budget, stream baseline, test units", x=0.01, ha="left", fontsize=10.5, color=INK)
    if len(DONE) < nr * nc:                      # legend in the empty panel
        fig.tight_layout(rect=(0, 0, 1, 0.95))
        axes.ravel()[len(DONE)].legend(hd, lb, loc="center", fontsize=8, labelcolor=INK2)
    else:
        fig.legend(hd, lb, loc="lower center", ncol=2, fontsize=8, labelcolor=INK2, bbox_to_anchor=(0.5, 0.0))
        fig.tight_layout(rect=(0, 0.5 / (3.3 * nr + 0.9) + 0.07, 1, 0.96))
    fig.savefig(os.path.join(OUT, "fig_f1_vs_shots_all.png"), dpi=200); plt.close(fig)
print("\nreport written to", OUT)
