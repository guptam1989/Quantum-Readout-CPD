"""NumPy-only aggregation of results/real/*.json -> results/real_report/ (tables and one figure per dataset)."""
import os, json, glob
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(ROOT, "results", "real_report")
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(7)
STRIDE_S = {"uschad": 0.5, "afdb": 2.5}
ORDER = ["Z-MEWMA n=1", "Z-MEWMA n=4", "Z-MEWMA n=16", "Z-MEWMA n=64", "Z-MEWMA n=exact", "Z-MEWMA n=1 + readout error",
         "Z-MEWMA n=16 + readout error", "Classical MEWMA (8 angles)", "Z-T2->CUSUM n=exact", "Classical T2->CUSUM (8 angles)",
         "Mahalanobis", "QAE L=1", "QAE L=1 shots=1024", "QAE L=1 shots=16", "QAE L=1 shots=1", "QAE L=3", "QAE L=3 shots=1024",
         "QAE L=3 shots=16", "QAE L=3 shots=1", "Spectral QAE k=3 CUSUM n=exact", "Spectral QAE k=3 CUSUM n=16",
         "Spectral QAE k=3 CUSUM n=1", "Spectral QAE k=8 CUSUM n=exact", "Spectral QAE k=8 CUSUM n=16", "Spectral QAE k=8 CUSUM n=1",
         "AE h=1", "AE h=2", "AE large"]


def f1(v):
    return 2 * v["tp"] / max(1, 2 * v["tp"] + v["fp"] + v["fn"])


def md(rows, cols):
    return "\n".join(["| " + " | ".join(cols) + " |", "|" + "|".join("---" for _ in cols) + "|"] +
                     ["| " + " | ".join(str(r[c]) for c in cols) + " |" for r in rows])


for ds in ("uschad", "afdb"):
    R, META, INFO = {}, {}, []
    for f in sorted(glob.glob(os.path.join(ROOT, "results", "real", f"{ds}_seed*.json"))):
        j = json.load(open(f))
        if j["task"] == "closed":
            INFO.append((j["seed"], j["n_train_windows"], j["n_val_streams"], j["n_test_streams"], j.get("optimal_loss_by_trash", {}).get("3")))
        for nm, m in j["models"].items():
            for cd, v in m["conditions"].items():
                R.setdefault(nm, {})[(j["seed"], cd)] = v
            META.setdefault(nm, []).append(m)
    if not R:
        print(ds, ": no results"); continue
    names = [m for m in ORDER if m in R]
    nseed = len({k[0] for k in R[names[0]]})

    def pooled(nm, sel=lambda k: True):
        V = [v for k, v in R[nm].items() if sel(k)]
        tp = sum(v["tp"] for v in V); fp = sum(v["fp"] for v in V); fn = sum(v["fn"] for v in V)
        return tp, fp, fn, V

    def seed_f1(nm):
        """Per seed: F1 pooled over all test streams of that seed (micro), then mean and CI over seeds."""
        out = []
        for s in sorted({k[0] for k in R[nm]}):
            tp, fp, fn, _ = pooled(nm, lambda k: k[0] == s)
            out.append(2 * tp / max(1, 2 * tp + fp + fn))
        return np.array(out)

    SUM, rows = {}, []
    for nm in names:
        sf = seed_f1(nm)
        h = stats.t.ppf(0.975, len(sf) - 1) * sf.std(ddof=1) / np.sqrt(len(sf)) if len(sf) > 1 else float("nan")
        tp, fp, fn, V = pooled(nm)
        dl = np.concatenate([np.asarray(v["delays"], float) for v in V]) * STRIDE_S[ds]
        npre = sum(v["n_prewin"] for v in V)
        SUM[nm] = {"F1": sf.mean(), "lo": sf.mean() - h, "hi": sf.mean() + h}
        vl = [m.get("val_loss") for m in META[nm] if m.get("val_loss") is not None]
        rows.append({"Model": nm, "Event F1 [95% CI over seeds]": f"{sf.mean():.3f} [{sf.mean() - h:.3f}, {sf.mean() + h:.3f}]",
                     "Precision": f"{tp / max(1, tp + fp):.3f}", "Recall": f"{tp / max(1, tp + fn):.3f}",
                     "Median delay (s)": f"{np.median(dl):.1f}" if len(dl) else "-",
                     "P95 delay (s)": f"{np.percentile(dl, 95):.1f}" if len(dl) else "-",
                     "FA per 1000 windows (test)": f"{1000 * fp / npre:.2f}",
                     "FA per hour (test)": f"{3600 / STRIDE_S[ds] * fp / npre:.2f}",
                     "FA per 1000 windows (val)": f"{1000 * np.mean([m['val_fa_rate'] for m in META[nm]]):.2f}",
                     "Val loss": f"{np.mean(vl):.4f}" if vl else "-", "Events": tp + fn, "Seeds": len(sf)})
    cols = list(rows[0].keys())
    open(os.path.join(OUT, f"{ds}_table_main.md"), "w", encoding="utf-8").write(md(rows, cols))
    open(os.path.join(OUT, f"{ds}_table_main.csv"), "w", encoding="utf-8").write(
        ",".join(cols) + "\n" + "\n".join(",".join(str(r[c]).replace(",", ";") for c in cols) for r in rows))

    def paired(a, b):
        ks = sorted(set(R[a]) & set(R[b]))
        d = np.array([f1(R[a][k]) - f1(R[b][k]) for k in ks])
        bs = np.array([rng.choice(d, len(d)).mean() for _ in range(5000)])
        p = stats.wilcoxon(d).pvalue if np.any(d != 0) else 1.0
        return d.mean(), np.percentile(bs, 2.5), np.percentile(bs, 97.5), p, len(d)

    tests = [("R1", "Z-MEWMA n=1", "QAE L=1", "lower CI bound > 0", lambda m, lo, hi: lo > 0),
             ("R1b", "Z-MEWMA n=1", "QAE L=3", "lower CI bound > 0", lambda m, lo, hi: lo > 0),
             ("R1c (16 shots)", "Z-MEWMA n=16", "QAE L=1", "reported", None),
             ("R2", "Z-MEWMA n=16", "Classical MEWMA (8 angles)", "lower CI bound > -0.02", lambda m, lo, hi: lo > -0.02),
             ("R3", "Z-MEWMA n=exact", "Z-T2->CUSUM n=exact", "mean > 0.10 and lower CI bound > 0", lambda m, lo, hi: m > 0.10 and lo > 0),
             ("vs classical AE", "Z-MEWMA n=16", "AE h=1", "reported", None),
             ("vs optimal QAE", "Z-MEWMA n=16", "Spectral QAE k=3 CUSUM n=exact", "reported", None),
             ("equal shots 16", "Z-MEWMA n=16", "QAE L=1 shots=16", "reported", None),
             ("readout error", "Z-MEWMA n=16 + readout error", "Z-MEWMA n=16", "reported", None),
             ("QAE vs matched AE", "QAE L=1", "AE h=1", "reported", None)]
    hrows = []
    for h, a, b, crit, ok in tests:
        if a in R and b in R:
            m, lo, hi, p, n = paired(a, b)
            hrows.append({"Test": h, "A": a, "B": b, "Mean F1 diff (A-B)": f"{m:+.4f}", "Bootstrap 95% CI": f"[{lo:+.4f}, {hi:+.4f}]",
                          "Wilcoxon p": f"{p:.2e}", "Pairs": n, "Criterion": crit,
                          "Outcome": "-" if ok is None else ("SUPPORTED" if ok(m, lo, hi) else "NOT SUPPORTED")})
    hc = ["Test", "A", "B", "Mean F1 diff (A-B)", "Bootstrap 95% CI", "Wilcoxon p", "Pairs", "Criterion", "Outcome"]
    open(os.path.join(OUT, f"{ds}_table_hypotheses.md"), "w", encoding="utf-8").write(md(hrows, hc))

    # per-condition F1 (mean over seeds in which the condition occurs)
    conds = sorted({k[1] for k in R[names[0]]})
    key = [m for m in ("Z-MEWMA n=1", "Z-MEWMA n=16", "Classical MEWMA (8 angles)", "QAE L=1", "QAE L=3", "AE h=1", "Mahalanobis") if m in R]
    crow = []
    for cd in conds:
        r = {"Condition": cd, "Events": sum(v["tp"] + v["fn"] for k, v in R[key[0]].items() if k[1] == cd)}
        for m in key:
            tp, fp, fn, _ = pooled(m, lambda k, cd=cd: k[1] == cd)
            r[m] = f"{2 * tp / max(1, 2 * tp + fp + fn):.2f}"
        crow.append(r)
    open(os.path.join(OUT, f"{ds}_table_by_condition.md"), "w", encoding="utf-8").write(md(crow, ["Condition", "Events"] + key))

    fig, ax = plt.subplots(figsize=(7, 4.4))
    xs = [n for n in (1, 4, 16, 64) if f"Z-MEWMA n={n}" in SUM]
    y = np.array([SUM[f"Z-MEWMA n={n}"]["F1"] for n in xs]); lo = np.array([SUM[f"Z-MEWMA n={n}"]["lo"] for n in xs]); hi = np.array([SUM[f"Z-MEWMA n={n}"]["hi"] for n in xs])
    ax.errorbar(xs, y, yerr=[y - lo, hi - y], marker="o", capsize=3, color="#1f77b4", label="Signed Z readout + MEWMA (proposed)")
    for L, col in ((1, "#ff7f0e"), (3, "#9467bd")):
        pts = [(n, SUM[f"QAE L={L} shots={n}"]["F1"]) for n in (1, 16, 1024) if f"QAE L={L} shots={n}" in SUM]
        if pts:
            ax.plot(*zip(*pts), marker="s", color=col, label=f"Trained QAE L={L} score -> CUSUM")
    for nm, col, lab in (("Classical MEWMA (8 angles)", "black", "Classical MEWMA, exact angles"), ("AE h=1", "#2ca02c", "Classical AE h=1 -> CUSUM")):
        if nm in SUM:
            ax.axhline(SUM[nm]["F1"], color=col, ls="--", lw=1.2, label=lab)
    ax.set_xscale("log", base=2); ax.set_xlabel("shots per window"); ax.set_ylabel("event F1 (mean over seeds)")
    ax.set_title(f"{ds}: detection quality vs measurement budget"); ax.grid(alpha=.3); ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, f"{ds}_fig_f1_vs_shots.png"), dpi=170); plt.close(fig)

    print(f"\n===== {ds}: seeds={nseed}; (seed, train windows, val streams, test streams, optimal k=3 loss) = {INFO}")
    print(md(rows, ["Model", "Event F1 [95% CI over seeds]", "Precision", "Recall", "Median delay (s)", "FA per 1000 windows (test)", "FA per 1000 windows (val)", "Val loss", "Events"]))
    print(); print(md(hrows, ["Test", "A", "B", "Mean F1 diff (A-B)", "Bootstrap 95% CI", "Wilcoxon p", "Pairs", "Outcome"]))
    print(); print(md(crow, ["Condition", "Events"] + key))
