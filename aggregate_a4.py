"""NumPy-only aggregation of results/a4/*.json -> results/a4_report/ (tables and two figures per dataset).

USC-HAD: F1 = mean over seeds of the per-seed pooled F1 (t interval); paired tests over seed x activity cells (bootstrap 5,000).
AFDB: the patient (record) is the unit. F1 = pooled over all seeds; intervals and paired tests resample records (cluster bootstrap 5,000).
"""
import os, json, glob
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(ROOT, "results", "a4_report")
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(11)
NB = 5000
STRIDE_S = {"uschad": 0.5, "afdb": 2.5}
PRIMARY_B = {"uschad": 10, "afdb": 40}
TITLE = {"uschad": "USC-HAD activity transitions", "afdb": "MIT-BIH AFDB atrial-fibrillation onsets"}
R_GRID = (0.05, 0.1, 0.2, 0.4, 0.7, 1.0)
K_GRID = (0.25, 0.5, 1.0, 2.0)
ORDER = (["Z-MEWMA multi n=%s" % n for n in (1, 4, 16, 64, "exact")] +
         ["Z-MEWMA multi n=1 + readout error", "Z-MEWMA multi n=16 + readout error", "Classical MEWMA multi"] +
         ["Z-MEWMA r=0.05 n=%s" % n for n in (1, 16, "exact")] + ["Classical MEWMA r=0.05"] +
         ["Z-T2->CUSUM n=%s" % n for n in (1, 16, "exact")] + ["Classical T2->CUSUM", "Mahalanobis"] +
         ["QAE L=1", "QAE L=1 shots=1024", "QAE L=1 shots=16", "QAE L=1 shots=1", "QAE L=3", "QAE L=3 shots=1024", "QAE L=3 shots=16", "QAE L=3 shots=1"] +
         ["Spectral QAE k=3 n=exact", "Spectral QAE k=3 n=16", "Spectral QAE k=3 n=1", "AE h=1", "AE h=2", "AE large"])


def F(tp, fp, fn):
    den = 2 * tp + fp + fn
    return np.where(den > 0, 2 * tp / np.maximum(den, 1), 0.0)


def md(rows, cols):
    return "\n".join(["| " + " | ".join(cols) + " |", "|" + "|".join("---" for _ in cols) + "|"] +
                     ["| " + " | ".join(str(r[c]) for c in cols) + " |" for r in rows])


def save(name, rows, cols):
    open(os.path.join(OUT, name + ".md"), "w", encoding="utf-8").write(md(rows, cols))
    open(os.path.join(OUT, name + ".csv"), "w", encoding="utf-8").write(
        ",".join(cols) + "\n" + "\n".join(",".join(str(r[c]).replace(",", ";") for c in cols) for r in rows))


def load(ds):
    R, INFO = {}, {}
    for f in sorted(glob.glob(os.path.join(ROOT, "results", "a4", f"{ds}_B*_seed*_fold*_*.json"))):
        j = json.load(open(f))
        B = j["B"]
        for nm, m in j["models"].items():
            e = R.setdefault(B, {}).setdefault(nm, {"val": {}, "matched": {}, "fp_free": 0, "n_free": 0, "val_fa": [], "val_loss": [], "mcal": [], "units": set()})
            e["units"].add((j["seed"], j["fold"]))
            for cd, v in m["conditions"].items():
                e["val"][(j["seed"], j["fold"], cd)] = v
            if "matched" in m:
                for cd, v in m["matched"]["conditions"].items():
                    e["matched"][(j["seed"], j["fold"], cd)] = v
                e["mcal"].append(m["matched"]["cal_fa_rate"])
            if "free" in m:
                e["fp_free"] += m["free"]["fp"]; e["n_free"] += m["free"]["n"]
            e["val_fa"].append(m["val_fa_rate"])
            if m.get("val_loss") is not None:
                e["val_loss"].append(m["val_loss"])
        if j["task"] == "closed":
            INFO.setdefault(B, []).append(j)
    drop = {}                                        # models whose training did not finish for every unit are not reported
    for B in list(R):
        n = len(INFO.get(B, []))
        for nm in list(R[B]):
            if len(R[B][nm]["units"]) < n:
                drop[(B, nm)] = (len(R[B][nm]["units"]), n)
                del R[B][nm]
    return R, INFO, drop


def counts(cells, keyf):
    """cells -> dict group -> np.array([tp, fp, fn])."""
    out = {}
    for k, v in cells.items():
        g = keyf(k)
        out[g] = out.get(g, np.zeros(3)) + np.array([v["tp"], v["fp"], v["fn"]])
    return out


def point_ci(ds, cells):
    """F1 point estimate and 95% interval (see module docstring)."""
    bs = counts(cells, lambda k: k[0])
    sf = np.array([float(F(*bs[s])) for s in sorted(bs)])
    if ds == "uschad":
        h = stats.t.ppf(0.975, len(sf) - 1) * sf.std(ddof=1) / np.sqrt(len(sf)) if len(sf) > 1 else float("nan")
        return sf.mean(), sf.mean() - h, sf.mean() + h, sf
    br = counts(cells, lambda k: k[2])
    A = np.array([br[r] for r in sorted(br)])
    idx = rng.integers(0, len(A), (NB, len(A)))
    b = F(*A[idx].sum(1).T)
    return float(F(*A.sum(0))), np.percentile(b, 2.5), np.percentile(b, 97.5), sf


def paired(ds, ca, cb):
    """Difference A - B with a 95% interval and a p value."""
    ks = sorted(set(ca) & set(cb))
    if ds == "uschad":
        d = np.array([float(F(ca[k]["tp"], ca[k]["fp"], ca[k]["fn"])) - float(F(cb[k]["tp"], cb[k]["fp"], cb[k]["fn"])) for k in ks])
        bs = rng.choice(d, (NB, len(d))).mean(1)
        p = stats.wilcoxon(d).pvalue if np.any(d != 0) else 1.0
        return d.mean(), np.percentile(bs, 2.5), np.percentile(bs, 97.5), p, len(d), "seed x activity cells"
    ra = counts({k: ca[k] for k in ks}, lambda k: k[2]); rb = counts({k: cb[k] for k in ks}, lambda k: k[2])
    recs = sorted(ra)
    A = np.array([ra[r] for r in recs]); Bm = np.array([rb[r] for r in recs])
    idx = rng.integers(0, len(recs), (NB, len(recs)))
    b = F(*A[idx].sum(1).T) - F(*Bm[idx].sum(1).T)
    p = min(1.0, 2 * min((b <= 0).mean(), (b >= 0).mean()))
    return float(F(*A.sum(0)) - F(*Bm.sum(0))), np.percentile(b, 2.5), np.percentile(b, 97.5), p, len(recs), "records"


# ---------------------------------------------------------------- figure style (validated default palette, first three slots)
INK, INK2, MUTED, GRID, AXIS, SURF = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7", "#fcfcfb"
BLUE, ORANGE, AQUA, BLUE_LIGHT = "#2a78d6", "#eb6834", "#1baf7a", "#86b6ef"
plt.rcParams.update({"font.family": ["Segoe UI", "DejaVu Sans"], "font.size": 9, "axes.edgecolor": AXIS, "axes.labelcolor": INK2,
                     "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelcolor": INK2, "ytick.labelcolor": INK2,
                     "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": SURF, "axes.facecolor": SURF,
                     "savefig.facecolor": SURF, "axes.titlesize": 9.5, "axes.titlecolor": INK, "legend.frameon": False})


def style(ax):
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(length=0)


for ds in ("uschad", "afdb"):
    R, INFO, DROP = load(ds)
    if not R:
        print(ds, ": no results"); continue
    note = [f"- B={B}: {nm} finished for {a} of {n} units, not reported" for (B, nm), (a, n) in sorted(DROP.items()) if " k=" not in nm and " shots=" not in nm]
    for B in sorted(R):
        note += [f"- B={B}: {nm} was not run" for nm in ("QAE L=1", "QAE L=3") if nm not in R[B] and (B, nm) not in DROP]
    open(os.path.join(OUT, f"{ds}_not_complete.md"), "w", encoding="utf-8").write("\n".join(note) if note else "all models complete")
    print(f"\n##### {ds}: incomplete or missing trained models\n" + ("\n".join(note) if note else "none"))
    PB = PRIMARY_B[ds]
    lab = {PB: f"stream baseline (B={PB})", 0: "population reference (B=0)"}
    f1lab = "Event F1 [95% CI over seeds]" if ds == "uschad" else "Event F1, pooled [95% CI over records]"
    SUM = {}
    for B in sorted(R, reverse=True):
        rows = []
        for nm in [m for m in ORDER if m in R[B]]:
            e = R[B][nm]
            f, lo, hi, sf = point_ci(ds, e["val"])
            V = list(e["val"].values())
            tp = sum(v["tp"] for v in V); fp = sum(v["fp"] for v in V); fn = sum(v["fn"] for v in V); npre = sum(v["n_prewin"] for v in V)
            dl = np.array([d for v in V for d in v["delays"]], float) * STRIDE_S[ds]
            fm = point_ci(ds, e["matched"]) if e["matched"] else None
            SUM[(B, nm)] = {"f1": f, "lo": lo, "hi": hi, "fm": fm[0] if fm else np.nan, "fa_pre": 1000 * fp / max(1, npre),
                            "fa_free": 1000 * e["fp_free"] / max(1, e["n_free"])}
            rows.append({"Model": nm, f1lab: f"{f:.3f} [{lo:.3f}, {hi:.3f}]", "F1 by seed (min-max)": f"{sf.min():.3f}-{sf.max():.3f}",
                         "Precision": f"{tp / max(1, tp + fp):.3f}", "Recall": f"{tp / max(1, tp + fn):.3f}",
                         "Median delay (s)": f"{np.median(dl):.1f}" if len(dl) else "-",
                         "FA per 1000 windows (test, before change)": f"{1000 * fp / max(1, npre):.2f}",
                         "FA per 1000 windows (test, change-free streams)": f"{1000 * e['fp_free'] / max(1, e['n_free']):.2f}",
                         "FA per 1000 windows (validation)": f"{1000 * np.mean(e['val_fa']):.2f}",
                         "F1 at matched false alarms": f"{fm[0]:.3f} [{fm[1]:.3f}, {fm[2]:.3f}]" if fm else "-",
                         "Val loss": f"{np.mean(e['val_loss']):.4f}" if e["val_loss"] else "-", "Events": tp + fn, "Seeds": len(sf)})
        save(f"{ds}_table_main_B{B}", rows, list(rows[0].keys()))
        print(f"\n===== {ds} | {lab[B]} | units {len(INFO[B])}, train windows {min(j['n_train_windows'] for j in INFO[B])}-{max(j['n_train_windows'] for j in INFO[B])}, "
              f"val streams {min(j['n_val_streams'] for j in INFO[B])}-{max(j['n_val_streams'] for j in INFO[B])}, change-free test streams {sum(j['n_free_streams'] for j in INFO[B])}")
        if "rr_windows_filled" in INFO[B][0]:
            fl = np.array([j["rr_windows_filled"] for j in INFO[B]]).sum(0)
            print(f"RR windows filled from an earlier window: {fl[0]} of {fl[1]} ({100 * fl[0] / fl[1]:.2f}%)")
        print(md(rows, ["Model", f1lab, "Precision", "Recall", "Median delay (s)", "FA per 1000 windows (test, before change)",
                        "FA per 1000 windows (test, change-free streams)", "F1 at matched false alarms", "Events"]))

    # ---------------- hypotheses
    T = [("P1", "Z-MEWMA multi n=1", "QAE L=1", "lower CI bound > 0", lambda m, lo: lo > 0),
         ("P1b", "Z-MEWMA multi n=1", "QAE L=3", "lower CI bound > 0", lambda m, lo: lo > 0),
         ("P2", "Z-MEWMA multi n=16", "Classical MEWMA multi", "lower CI bound > -0.02", lambda m, lo: lo > -0.02),
         ("P3", "Z-MEWMA multi n=1", "Z-T2->CUSUM n=1", "mean > 0.10 and lower CI bound > 0", lambda m, lo: m > 0.10 and lo > 0),
         ("P5", "Z-MEWMA multi n=16", "Classical T2->CUSUM", "lower CI bound > -0.02", lambda m, lo: lo > -0.02),
         ("equal budget, 1 shot", "Z-MEWMA multi n=1", "QAE L=1 shots=1", "reported", None),
         ("equal budget, 1 shot", "Z-MEWMA multi n=1", "QAE L=3 shots=1", "reported", None),
         ("equal budget, 16 shots", "Z-MEWMA multi n=16", "QAE L=1 shots=16", "reported", None),
         ("equal budget, 16 shots", "Z-MEWMA multi n=16", "QAE L=3 shots=16", "reported", None),
         ("16 shots vs QAE at infinite shots", "Z-MEWMA multi n=16", "QAE L=1", "reported", None),
         ("16 shots vs QAE at infinite shots", "Z-MEWMA multi n=16", "QAE L=3", "reported", None),
         ("readout error, 16 shots", "Z-MEWMA multi n=16 + readout error", "Z-MEWMA multi n=16", "reported", None),
         ("readout error, 1 shot", "Z-MEWMA multi n=1 + readout error", "Z-MEWMA multi n=1", "reported", None),
         ("multi-rate vs r=0.05, 16 shots", "Z-MEWMA multi n=16", "Z-MEWMA r=0.05 n=16", "reported", None),
         ("classical chart vs per-window score", "Classical MEWMA multi", "Classical T2->CUSUM", "reported", None),
         ("QAE vs matched AE", "QAE L=1", "AE h=1", "reported", None)]
    hrows = []
    for B, cal in ((PB, "val"), (PB, "matched"), (0, "val"), (0, "matched")):
        if B not in R:
            continue
        for h, a, b, crit, ok in T:
            if a in R[B] and b in R[B] and R[B][a][cal] and R[B][b][cal]:
                m, lo, hi, p, n, unit = paired(ds, R[B][a][cal], R[B][b][cal])
                primary = (B == PB and cal == "val")
                hrows.append({"Test": h, "Reference": lab[B], "Calibration": "validation" if cal == "val" else "matched false alarms (test subjects)",
                              "A": a, "B": b, "F1 diff (A-B)": f"{m:+.3f}", "95% CI": f"[{lo:+.3f}, {hi:+.3f}]", "p": f"{p:.1e}", "Units": f"{n} {unit}",
                              "Criterion": crit, "Outcome": "-" if ok is None else (("SUPPORTED" if ok(m, lo) else "NOT SUPPORTED") + ("" if primary else " (secondary)"))})
    if PB in R and 0 in R:
        for cal in ("val", "matched"):
            for h, nm, crit, ok in (("P4", "Z-MEWMA multi n=16", "lower CI bound > 0", lambda m, lo: lo > 0),
                                    ("baseline effect", "Z-MEWMA multi n=1", "reported", None), ("baseline effect", "Classical MEWMA multi", "reported", None),
                                    ("baseline effect", "Classical T2->CUSUM", "reported", None), ("baseline effect", "QAE L=1", "reported", None),
                                    ("baseline effect", "QAE L=3", "reported", None)):
                if nm in R[PB] and nm in R[0] and R[PB][nm][cal] and R[0][nm][cal]:
                    m, lo, hi, p, n, unit = paired(ds, R[PB][nm][cal], R[0][nm][cal])
                    hrows.append({"Test": h, "Reference": "stream baseline vs population reference", "Calibration": "validation" if cal == "val" else "matched false alarms (test subjects)",
                                  "A": nm + f" (B={PB})", "B": nm + " (B=0)", "F1 diff (A-B)": f"{m:+.3f}", "95% CI": f"[{lo:+.3f}, {hi:+.3f}]", "p": f"{p:.1e}",
                                  "Units": f"{n} {unit}", "Criterion": crit,
                                  "Outcome": "-" if ok is None else (("SUPPORTED" if ok(m, lo) else "NOT SUPPORTED") + ("" if cal == "val" else " (secondary)"))})
    hc = ["Test", "Reference", "Calibration", "A", "B", "F1 diff (A-B)", "95% CI", "p", "Units", "Criterion", "Outcome"]
    save(f"{ds}_table_hypotheses", hrows, hc)
    print(); print(md(hrows, hc))

    # ---------------- sweeps (descriptive)
    FE = [("Classical (exact angles)", "Classical MEWMA r={r}", "Classical MEWMA multi"), ("Signed readout, 1 shot", "Z-MEWMA r={r} n=1", "Z-MEWMA multi n=1"),
          ("Signed readout, 16 shots", "Z-MEWMA r={r} n=16", "Z-MEWMA multi n=16"), ("Signed readout, exact", "Z-MEWMA r={r} n=exact", "Z-MEWMA multi n=exact")]
    SW, srows = {}, []
    for B in sorted(R, reverse=True):
        for fl, pat, mul in FE:
            r = {"Reference": lab[B], "Features": fl}
            for x in R_GRID:
                v = float(point_ci(ds, R[B][pat.format(r=x)]["val"])[0]); SW[(B, fl, x)] = v; r[f"r={x}"] = f"{v:.3f}"
            v = float(point_ci(ds, R[B][mul]["val"])[0]); SW[(B, fl, "multi")] = v; r["multi-rate"] = f"{v:.3f}"
            srows.append(r)
    save(f"{ds}_table_r_sweep", srows, list(srows[0].keys()))
    print(); print(md(srows, list(srows[0].keys())))
    krows = []
    for B in sorted(R, reverse=True):
        for base in ("Classical T2->CUSUM", "QAE L=1", "QAE L=3"):
            if base in R[B]:
                r = {"Reference": lab[B], "Score": base}
                for k in K_GRID:
                    nm = base + ("" if k == 0.5 else f" k={k}")
                    r[f"k={k}"] = f"{float(point_ci(ds, R[B][nm]['val'])[0]):.3f}" if nm in R[B] else "-"
                krows.append(r)
    save(f"{ds}_table_k_sweep", krows, list(krows[0].keys()))
    print(); print(md(krows, list(krows[0].keys())))

    # ---------------- per condition (primary reference)
    key = [m for m in ("Z-MEWMA multi n=1", "Z-MEWMA multi n=16", "Classical MEWMA multi", "Classical T2->CUSUM", "QAE L=1", "QAE L=3", "AE h=1") if m in R[PB]]
    conds = sorted({k[2] for k in R[PB][key[0]]["val"]})
    crow = []
    for cd in conds:
        r = {"Condition": cd, "Events": int(sum(v["tp"] + v["fn"] for k, v in R[PB][key[0]]["val"].items() if k[2] == cd))}
        for m in key:
            c3 = counts({k: v for k, v in R[PB][m]["val"].items() if k[2] == cd}, lambda k: 0)[0]
            r[m] = f"{float(F(*c3)):.2f}"
        crow.append(r)
    save(f"{ds}_table_by_condition_B{PB}", crow, ["Condition", "Events"] + key)
    print(); print(md(crow, ["Condition", "Events"] + key))

    # ---------------- figure 1: F1 vs shots per window, one panel per reference
    Bs = [B for B in (PB, 0) if B in R]
    fig, axes = plt.subplots(1, len(Bs), figsize=(4.9 * len(Bs), 3.9), sharey=True, squeeze=False)
    for ax, B in zip(axes[0], Bs):
        style(ax)
        xs = [n for n in (1, 4, 16, 64) if (B, f"Z-MEWMA multi n={n}") in SUM]
        y = np.array([SUM[(B, f"Z-MEWMA multi n={n}")]["f1"] for n in xs])
        ax.plot(xs, y, color=BLUE, lw=2, marker="o", ms=6, mec=SURF, mew=1.2, label="Signed readout + multi-rate chart (proposed)", zorder=4)
        for L, col, mk in ((1, ORANGE, "s"), (3, AQUA, "^")):
            pts = [(n, SUM[(B, f"QAE L={L} shots={n}")]["f1"]) for n in (1, 16, 1024) if (B, f"QAE L={L} shots={n}") in SUM]
            if pts:
                ax.plot(*zip(*pts), color=col, lw=2, marker=mk, ms=6, mec=SURF, mew=1.2, label=f"Trained QAE, {L} layer{'s' if L > 1 else ''}, score then CUSUM", zorder=3)
        for nm, ls, t in (("Classical MEWMA multi", "--", "classical multi-rate chart"), ("Classical T2->CUSUM", ":", "classical per-window score")):
            if (B, nm) in SUM:
                ax.axhline(SUM[(B, nm)]["f1"], color=INK2, ls=ls, lw=1.2, zorder=2, label=f"Exact angles, {t}")
        ax.set_xscale("log", base=2); ax.set_xticks([1, 4, 16, 64, 256, 1024]); ax.set_xticklabels(["1", "4", "16", "64", "256", "1024"])
        ax.set_xlabel("shots per window"); ax.set_title(lab[B], loc="left")
        ax.set_ylim(0, 1.02)
    axes[0][0].set_ylabel("event F1")
    hd, lb = axes[0][0].get_legend_handles_labels()
    fig.legend(hd, lb, loc="lower center", ncol=2, fontsize=8, labelcolor=INK2, bbox_to_anchor=(0.5, 0.0))
    fig.suptitle(f"{TITLE[ds]}: detection quality against measurement budget", x=0.01, ha="left", fontsize=10.5, color=INK)
    fig.tight_layout(rect=(0, 0.17, 1, 0.95))
    fig.savefig(os.path.join(OUT, f"{ds}_fig_f1_vs_shots.png"), dpi=200); plt.close(fig)

    # ---------------- figure 2: smoothing-constant sweep, one panel per reference
    fig, axes = plt.subplots(1, len(Bs), figsize=(4.9 * len(Bs), 3.9), sharey=True, squeeze=False)
    xp = np.arange(len(R_GRID)); xm = len(R_GRID) + 0.4
    for ax, B in zip(axes[0], Bs):
        style(ax)
        for fl, col, mk, t, dx in ((FE[0][0], INK2, "D", "Exact angles (classical)", -0.28), (FE[2][0], BLUE, "s", "Signed readout, 16 shots", 0.0),
                                   (FE[1][0], BLUE_LIGHT, "o", "Signed readout, 1 shot", 0.28)):
            ax.plot(xp, [SW[(B, fl, x)] for x in R_GRID], color=col, lw=2, marker=mk, ms=6, mec=SURF, mew=1.2, label=t, zorder=3)
            ax.plot([xm + dx], [SW[(B, fl, "multi")]], color=col, marker=mk, ms=7, mec=SURF, mew=1.2, ls="none", zorder=4)
        ax.axvline(len(R_GRID) - 0.3, color=AXIS, lw=0.8)
        ax.set_xticks(list(xp) + [xm]); ax.set_xticklabels([str(x) for x in R_GRID] + ["multi-\nrate"])
        ax.set_xlabel("smoothing constant r of the chart"); ax.set_title(lab[B], loc="left"); ax.set_ylim(0, 1.02)
    axes[0][0].set_ylabel("event F1")
    hd, lb = axes[0][0].get_legend_handles_labels()
    fig.legend(hd, lb, loc="lower center", ncol=3, fontsize=8, labelcolor=INK2, bbox_to_anchor=(0.5, 0.0))
    fig.suptitle(f"{TITLE[ds]}: single-rate sweep and the multi-rate chart", x=0.01, ha="left", fontsize=10.5, color=INK)
    fig.tight_layout(rect=(0, 0.1, 1, 0.95))
    fig.savefig(os.path.join(OUT, f"{ds}_fig_r_sweep.png"), dpi=200); plt.close(fig)
print("\nreport written to", OUT)
