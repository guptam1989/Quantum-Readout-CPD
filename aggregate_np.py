"""NumPy-only aggregation (pandas is blocked on this machine). Reads results/stage1 and results/stage1d only.
Writes Markdown/CSV tables and figures to results/stage1d_report/.   python aggregate_np.py
"""
import os, json, glob
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(ROOT, "results", "stage1d_report")
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(2026)
STRIDE_S = 0.5
TYPES = ["mean", "variance", "frequency", "correlation", "drift"]

R, META, EXTRA = {}, {}, {}
for d in ("stage1", "stage1d"):
    for f in sorted(glob.glob(os.path.join(ROOT, "results", d, "seed*.json"))):
        j = json.load(open(f))
        for name, m in j["models"].items():
            for cd, v in m["conditions"].items():
                ty, sz = cd.split("|")
                R.setdefault(name, {})[(j["seed"], j["sigma"], ty, float(sz))] = v
            META.setdefault(name, []).append({k: m.get(k) for k in ("val_fa_rate", "n_params", "shots", "val_loss", "history")})
        for k in ("shot_law", "spectral"):
            if k in j:
                EXTRA.setdefault(k, []).append(j[k])


def f1(v):
    return 2 * v["tp"] / max(1, 2 * v["tp"] + v["fp"] + v["fn"])


def seed_means(name, sel=lambda k: True):
    s = {}
    for k, v in R[name].items():
        if sel(k):
            s.setdefault(k[0], []).append(f1(v))
    return np.array([np.mean(x) for x in s.values()])


def ci(x):
    h = stats.t.ppf(0.975, len(x) - 1) * x.std(ddof=1) / np.sqrt(len(x))
    return x.mean(), x.mean() - h, x.mean() + h


def summary(name):
    sm = seed_means(name)
    m, lo, hi = ci(sm)
    V = list(R[name].values())
    dl = np.concatenate([np.asarray(v["delays"], float) for v in V]) * STRIDE_S
    fa = 1000 * sum(v["fp"] for v in V) / sum(v["n_prewin"] for v in V)
    tp = sum(v["tp"] for v in V); fp = sum(v["fp"] for v in V); fn = sum(v["fn"] for v in V)
    return {"F1": m, "lo": lo, "hi": hi, "prec": tp / max(1, tp + fp), "rec": tp / max(1, tp + fn),
            "med_delay": np.median(dl), "p95_delay": np.percentile(dl, 95), "fa_test": fa,
            "fa_val": 1000 * np.mean([x["val_fa_rate"] for x in META[name]]), "n_jobs": len(META[name])}


def paired(a, b):
    ks = sorted(set(R[a]) & set(R[b]))
    d = np.array([f1(R[a][k]) - f1(R[b][k]) for k in ks])
    bs = np.array([rng.choice(d, len(d)).mean() for _ in range(5000)])
    p = stats.wilcoxon(d).pvalue if np.any(d != 0) else 1.0
    return {"mean": d.mean(), "lo": np.percentile(bs, 2.5), "hi": np.percentile(bs, 97.5), "p": p, "n": len(d)}


def md_table(rows, cols):
    out = ["| " + " | ".join(cols) + " |", "|" + "|".join("---" for _ in cols) + "|"]
    out += ["| " + " | ".join(str(r[c]) for c in cols) + " |" for r in rows]
    return "\n".join(out)


def write(name, rows, cols):
    open(os.path.join(OUT, name + ".md"), "w", encoding="utf-8").write(md_table(rows, cols))
    open(os.path.join(OUT, name + ".csv"), "w", encoding="utf-8").write(
        ",".join(cols) + "\n" + "\n".join(",".join(str(r[c]).replace(",", ";") for c in cols) for r in rows))


# ------------------------------------------------------------------ Table A: main comparison
MAIN = ["Z-MEWMA n=1", "Z-MEWMA n=2", "Z-MEWMA n=4", "Z-MEWMA n=16", "Z-MEWMA n=64", "Z-MEWMA n=256", "Z-MEWMA n=1024",
        "Z-MEWMA n=exact", "Classical MEWMA (8 angles)", "Z-T2->CUSUM n=1", "Z-T2->CUSUM n=16", "Z-T2->CUSUM n=exact",
        "Classical T2->CUSUM (8 angles)",
        "QAE L=1", "QAE L=3", "QAE L=3 shots=256", "QAE L=3 shots=1024", "QAE no entanglement",
        "Spectral QAE k=3 CUSUM n=exact", "Spectral QAE k=3 CUSUM n=1024", "Spectral QAE k=3 CUSUM n=256",
        "Spectral QAE k=3 CUSUM n=64", "Spectral QAE k=3 CUSUM n=16", "Spectral QAE k=3 CUSUM n=4", "Spectral QAE k=3 CUSUM n=1",
        "Spectral QAE k=8 CUSUM n=exact", "Spectral QAE k=8 CUSUM n=16", "Spectral QAE k=8 CUSUM n=1",
        "Spectral QAE k=3 EWMA n=exact", "Spectral QAE k=3 EWMA n=16", "Spectral QAE k=3 EWMA n=1",
        "AE h=1", "AE h=2", "AE large", "Mahalanobis", "PCA-residual k=2"]
MAIN = [m for m in MAIN if m in R]
rows = []
SUM = {}
for m in MAIN:
    s = summary(m); SUM[m] = s
    bt = {t: seed_means(m, lambda k, t=t: k[2] == t).mean() for t in TYPES}
    rows.append({"Model": m, "Event F1 [95% CI, 5 seeds]": f"{s['F1']:.3f} [{s['lo']:.3f}, {s['hi']:.3f}]",
                 "Precision": f"{s['prec']:.3f}", "Recall": f"{s['rec']:.3f}", "Median delay (s)": f"{s['med_delay']:.1f}",
                 "P95 delay (s)": f"{s['p95_delay']:.1f}", "FA/1000 win (test)": f"{s['fa_test']:.2f}",
                 "FA/1000 win (val)": f"{s['fa_val']:.2f}", **{t: f"{bt[t]:.2f}" for t in TYPES}, "Jobs": s["n_jobs"]})
cols = ["Model", "Event F1 [95% CI, 5 seeds]", "Precision", "Recall", "Median delay (s)", "P95 delay (s)",
        "FA/1000 win (test)", "FA/1000 win (val)"] + TYPES + ["Jobs"]
write("tableA_main", rows, cols)

# ------------------------------------------------------------------ Table B: pre-registered hypotheses
tests = [("H1", "Z-MEWMA n=1", "QAE L=1", "lower CI bound > 0", lambda r: r["lo"] > 0),
         ("H1b (vs pre-registered main QAE)", "Z-MEWMA n=1", "QAE L=3", "lower CI bound > 0", lambda r: r["lo"] > 0),
         ("H1c (vs optimal QAE, exact)", "Z-MEWMA n=1", "Spectral QAE k=3 CUSUM n=exact", "lower CI bound > 0", lambda r: r["lo"] > 0),
         ("H1d (vs matched classical AE)", "Z-MEWMA n=1", "AE h=1", "lower CI bound > 0", lambda r: r["lo"] > 0),
         ("H2", "Z-MEWMA n=16", "Classical MEWMA (8 angles)", "lower CI bound > -0.02", lambda r: r["lo"] > -0.02),
         ("H2b (1 shot vs ceiling)", "Z-MEWMA n=1", "Classical MEWMA (8 angles)", "reported", lambda r: None),
         ("H3", "Z-MEWMA n=exact", "Z-T2->CUSUM n=exact", "mean > 0.10 and lower CI bound > 0", lambda r: r["mean"] > 0.10 and r["lo"] > 0),
         ("H3b (unsigned score + EWMA)", "Spectral QAE k=3 EWMA n=exact", "Spectral QAE k=3 CUSUM n=exact", "reported", lambda r: None),
         ("H4", "Spectral QAE k=3 CUSUM n=exact", "QAE L=1", "upper CI bound < 0.02", lambda r: r["hi"] < 0.02),
         ("Equal shots (16)", "Z-MEWMA n=16", "Spectral QAE k=3 CUSUM n=16", "reported", lambda r: None),
         ("Equal shots (1)", "Z-MEWMA n=1", "Spectral QAE k=3 CUSUM n=1", "reported", lambda r: None)]
rows, HY = [], {}
for h, a, b, crit, ok in tests:
    if a in R and b in R:
        r = paired(a, b); HY[h] = r
        v = ok(r)
        rows.append({"Hypothesis": h, "A": a, "B": b, "Mean F1 diff (A-B)": f"{r['mean']:+.4f}",
                     "Bootstrap 95% CI": f"[{r['lo']:+.4f}, {r['hi']:+.4f}]", "Wilcoxon p": f"{r['p']:.2e}", "Pairs": r["n"],
                     "Criterion": crit, "Outcome": "-" if v is None else ("SUPPORTED" if v else "NOT SUPPORTED")})
write("tableB_hypotheses", rows, ["Hypothesis", "A", "B", "Mean F1 diff (A-B)", "Bootstrap 95% CI", "Wilcoxon p", "Pairs", "Criterion", "Outcome"])
HROWS = rows

# ------------------------------------------------------------------ Table C: compression vs detection, shot law
sp = EXTRA["spectral"]
opt = {k: np.mean([s["optimal_loss_by_trash"][str(k)] for s in sp]) for k in range(1, 9)}
var_loss = {}
for nm in ("QAE L=1", "QAE L=2", "QAE L=3", "QAE L=4", "QAE no entanglement"):
    if nm in META:
        vv = [x["history"]["val"][-1] for x in META[nm] if x.get("history")]
        if vv:
            var_loss[nm] = float(np.mean(vv))
rows = [{"Model": f"Closed-form optimum, k={k} trash qubits", "Loss (1 - P(trash=0))": f"{opt[k]:.4f}",
         "Event F1": f"{SUM[f'Spectral QAE k={k} CUSUM n=exact']['F1']:.3f}" if f"Spectral QAE k={k} CUSUM n=exact" in SUM else "not run"} for k in (3, 8)]
for nm, v in var_loss.items():
    s = summary(nm)
    rows.append({"Model": nm + " (variational, k=3)", "Loss (1 - P(trash=0))": f"{v:.4f}", "Event F1": f"{s['F1']:.3f}"})
write("tableC_compression_vs_detection", rows, ["Model", "Loss (1 - P(trash=0))", "Event F1"])
CROWS = rows
sl = EXTRA["shot_law"]
nstar = np.mean([s["n_star"] for s in sl], axis=0)
rows = [{"Qubit (PCA component)": i + 1, "Between-window variance": f"{np.mean([s['sigma_w2'][i] for s in sl]):.4f}",
         "Single-shot variance": f"{np.mean([s['shot_var'][i] for s in sl]):.4f}", "n* (shots where shot noise = window noise)": f"{nstar[i]:.1f}"} for i in range(8)]
write("tableD_shot_law", rows, ["Qubit (PCA component)", "Between-window variance", "Single-shot variance", "n* (shots where shot noise = window noise)"])

# ------------------------------------------------------------------ Figures
def curve(prefix, shots):
    xs, ys, lo, hi = [], [], [], []
    for n in shots:
        nm = f"{prefix} n={n}"
        if nm in SUM:
            xs.append(n); ys.append(SUM[nm]["F1"]); lo.append(SUM[nm]["lo"]); hi.append(SUM[nm]["hi"])
    return np.array(xs), np.array(ys), np.array(lo), np.array(hi)

fig, ax = plt.subplots(figsize=(7.2, 4.6))
for prefix, col, lab, mk in (("Z-MEWMA", "#1f77b4", "Signed Z readout + MEWMA (proposed, 0 trained parameters)", "o"),
                             ("Spectral QAE k=3 CUSUM", "#d62728", "Optimal QAE (closed form, k=3) score -> CUSUM", "s")):
    x, y, lo, hi = curve(prefix, [1, 2, 4, 16, 64, 256, 1024])
    ax.errorbar(x, y, yerr=[y - lo, hi - y], marker=mk, color=col, capsize=3, label=lab)
    e = SUM.get(f"{prefix} n=exact")
    if e:
        ax.axhline(e["F1"], color=col, ls=":", lw=1)
for nm, col, lab in (("Classical MEWMA (8 angles)", "black", "Classical MEWMA on exact angles (ceiling)"),
                     ("QAE L=1", "#ff7f0e", "Best trained QAE (L=1), infinite shots"),
                     ("QAE L=3", "#9467bd", "Trained QAE L=3, infinite shots"), ("AE h=1", "#2ca02c", "Classical AE h=1 (25 params) -> CUSUM")):
    if nm in SUM:
        ax.axhline(SUM[nm]["F1"], color=col, ls="--", lw=1.2, label=lab)
ax.set_xscale("log", base=2); ax.set_xlabel("shots per window"); ax.set_ylabel("event F1 (mean, 95% CI over 5 seeds)")
ax.set_title("Stage 1D: detection quality vs measurement budget"); ax.grid(alpha=.3); ax.legend(fontsize=7, loc="lower right")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig_f1_vs_shots.png"), dpi=170); plt.close(fig)

show = [("Z-MEWMA n=1", "#1f77b4", "-"), ("Z-MEWMA n=16", "#17becf", "-"), ("Classical MEWMA (8 angles)", "black", "--"),
        ("QAE L=1", "#ff7f0e", "-"), ("QAE L=3", "#9467bd", "-"), ("AE h=1", "#2ca02c", "-")]
fig, axs = plt.subplots(1, 5, figsize=(16, 3.4), sharey=True)
for ax, ty in zip(axs, TYPES):
    for nm, col, ls in show:
        if nm not in R:
            continue
        sizes = sorted({k[3] for k in R[nm]})
        y = [seed_means(nm, lambda k, ty=ty, s=s: k[2] == ty and k[3] == s).mean() for s in sizes]
        ax.plot(sizes, y, marker="o", ms=3, color=col, ls=ls, label=nm)
    ax.set_title(ty); ax.set_xscale("log", base=2); ax.set_xticks([0.25, 0.5, 1, 2]); ax.set_xticklabels(["0.25", "0.5", "1", "2"]); ax.grid(alpha=.3)
    ax.set_xlabel("change size m")
axs[0].set_ylabel("event F1"); axs[0].legend(fontsize=6)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig_f1_vs_size_by_type.png"), dpi=170); plt.close(fig)

print(md_table([r for r in json.loads(json.dumps([]))], ["x"]) if False else open(os.path.join(OUT, "tableA_main.md"), encoding="utf-8").read())
print(); print(md_table(HROWS, ["Hypothesis", "A", "B", "Mean F1 diff (A-B)", "Bootstrap 95% CI", "Wilcoxon p", "Outcome"]))
print(); print(md_table(CROWS, ["Model", "Loss (1 - P(trash=0))", "Event F1"]))
print(); print("n* per qubit:", np.round(nstar, 1))
