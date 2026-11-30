"""Tables (CSV, Markdown, LaTeX) and figures from results/<stage>/*.json only.   python aggregate.py results/stage1"""
import os, sys, json, glob
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.abspath(__file__))
src = sys.argv[1] if len(sys.argv) > 1 else "results/stage1"
src = src if os.path.isabs(src) else os.path.join(ROOT, src)
OUT = src + "_report"
os.makedirs(OUT, exist_ok=True)
STRIDE_S = 0.5
rng = np.random.default_rng(12345)

# ------------------------------------------------------------------ load
rows, meta = [], {}
for f in sorted(glob.glob(os.path.join(src, "seed*.json"))):
    j = json.load(open(f))
    for name, m in j["models"].items():
        meta_row = {"seed": j["seed"], "sigma": j["sigma"], "model": name}
        meta[(j["seed"], j["sigma"], name)] = {k: m.get(k) for k in
            ["n_params", "threshold_h", "val_fa_rate", "latency_ms", "two_qubit_gates", "hp", "history", "restarts", "best_restart", "trained"]}
        for cd, v in m["conditions"].items():
            ty, sz = cd.split("|")
            rows.append({**meta_row, "type": ty, "size": float(sz), "tp": v["tp"], "fp": v["fp"], "fn": v["fn"],
                         "delays": v["delays"], "n_prewin": v["n_prewin"]})
df = pd.DataFrame(rows)
if df.empty:
    sys.exit("no results found in " + src)
df["F1"] = 2 * df.tp / (2 * df.tp + df.fp + df.fn).clip(lower=1)
df["prec"] = df.tp / (df.tp + df.fp).clip(lower=1)
df["rec"] = df.tp / (df.tp + df.fn).clip(lower=1)
MODELS = list(dict.fromkeys(df.model))
ORDER = ["QAE L=1", "QAE L=2", "QAE L=3", "QAE L=4", "QAE no entanglement", "QAE untrained",
         "QAE L=3 shots=256", "QAE L=3 shots=1024", "QAE L=3 shots=4096",
         "AE h=1", "AE h=2", "AE h=4", "AE h=8", "AE large", "Mahalanobis", "PCA-residual k=2", "PCA-residual k=5"]
MODELS = [m for m in ORDER if m in MODELS]
NSEEDS = df.seed.nunique()
df.to_csv(os.path.join(OUT, "condition_level_results.csv"), index=False, columns=[c for c in df.columns if c != "delays"])


def ci(x):
    x = np.asarray(x, float)
    if len(x) < 2:
        return float(x.mean()), float("nan"), float("nan")
    h = stats.t.ppf(0.975, len(x) - 1) * x.std(ddof=1) / np.sqrt(len(x))
    return float(x.mean()), float(x.mean() - h), float(x.mean() + h)


def fmt(m, lo, hi, d=3):
    return f"{m:.{d}f} [{lo:.{d}f}, {hi:.{d}f}]"


def save(tbl, name, index=False, caption=""):
    tbl.to_csv(os.path.join(OUT, name + ".csv"), index=index)
    with open(os.path.join(OUT, name + ".md"), "w", encoding="utf-8") as fh:
        fh.write(tbl.to_markdown(index=index))
    cols = list(tbl.columns) if not index else [tbl.index.name or ""] + list(tbl.columns)
    lines = ["\\begin{tabular}{" + "l" * len(cols) + "}", "\\hline", " & ".join(str(c) for c in cols) + " \\\\", "\\hline"]
    for i, r in tbl.iterrows():
        vals = ([str(i)] if index else []) + [str(v) for v in r.values]
        lines.append(" & ".join(v.replace("_", "\\_").replace("%", "\\%") for v in vals) + " \\\\")
    lines += ["\\hline", "\\end{tabular}"]
    open(os.path.join(OUT, name + ".tex"), "w", encoding="utf-8").write("\n".join(lines))


def seed_level(sub, col="F1"):
    return sub.groupby("seed")[col].mean()


# ------------------------------------------------------------------ Table 1: overall
t1 = []
for m in MODELS:
    s = df[df.model == m]
    sl = seed_level(s)
    me, lo, hi = ci(sl)
    d = np.concatenate([np.asarray(x, float) for x in s.delays]) if len(s) else np.array([])
    fa = 1000 * s.fp.sum() / s.n_prewin.sum()
    mm = [v for (sd, sg, n), v in meta.items() if n == m]
    vfa = np.mean([v["val_fa_rate"] for v in mm]) * 1000
    t1.append({"Model": m, "Params": mm[0]["n_params"], "F1 (mean [95% CI over seeds])": fmt(me, lo, hi),
               "Precision": f"{s.tp.sum() / max(1, (s.tp + s.fp).sum()):.3f}", "Recall": f"{s.tp.sum() / max(1, (s.tp + s.fn).sum()):.3f}",
               "Median delay (s)": f"{np.median(d) * STRIDE_S:.1f}" if len(d) else "-",
               "P95 delay (s)": f"{np.percentile(d, 95) * STRIDE_S:.1f}" if len(d) else "-",
               "False alarms /1000 win (test pre-change)": f"{fa:.2f}", "Val FA /1000 win": f"{vfa:.2f}",
               "Latency ms/window": f"{np.mean([v['latency_ms'] for v in mm]):.3f}",
               "2-qubit gates": mm[0].get("two_qubit_gates") if mm[0].get("two_qubit_gates") is not None else "-"})
T1 = pd.DataFrame(t1)
save(T1, "table1_overall")

# ------------------------------------------------------------------ Table 2: by change type / size
for key, name in (("type", "table2_f1_by_type"), ("size", "table3_f1_by_size")):
    rws = []
    for m in MODELS:
        r = {"Model": m}
        for v in sorted(df[key].unique(), key=lambda z: (str(type(z)), z)):
            sl = seed_level(df[(df.model == m) & (df[key] == v)])
            r[str(v)] = fmt(*ci(sl), d=2)
        rws.append(r)
    save(pd.DataFrame(rws), name)
# type x size grid for the key models
grid = df[df.model.isin(["QAE L=3", "AE h=2", "AE large", "Mahalanobis"])].groupby(["model", "type", "size"]).F1.mean().unstack("size").round(3)
grid.to_csv(os.path.join(OUT, "table4_f1_type_size.csv"))
open(os.path.join(OUT, "table4_f1_type_size.md"), "w").write(grid.to_markdown())

# ------------------------------------------------------------------ paired comparisons
KEY = ["seed", "sigma", "type", "size"]


def paired(a, b, label):
    A = df[df.model == a].set_index(KEY).F1
    B = df[df.model == b].set_index(KEY).F1
    d = (A - B.reindex(A.index)).dropna().values
    if len(d) == 0:
        return None
    bs = np.array([rng.choice(d, len(d)).mean() for _ in range(5000)])
    lo, hi = np.percentile(bs, [2.5, 97.5])
    try:
        p = stats.wilcoxon(d).pvalue if np.any(d != 0) else 1.0
    except ValueError:
        p = 1.0
    return {"Comparison": label, "n pairs": len(d), "Mean diff F1 (A-B)": round(float(d.mean()), 4),
            "Bootstrap 95% CI": f"[{lo:.4f}, {hi:.4f}]", "Wilcoxon p": f"{p:.3g}", "_lo": lo, "_hi": hi, "_mean": d.mean(), "_p": p}


def pair_table(pairs, name):
    out = [paired(a, b, f"{a} - {b}") for a, b in pairs if a in MODELS and b in MODELS]
    out = [o for o in out if o]
    if out:
        save(pd.DataFrame([{k: v for k, v in o.items() if not k.startswith("_")} for o in out]), name)
    return out


rq1 = pair_table([("QAE L=3", "AE h=2")], "rq1_noninferiority_vs_matched_ae")
rq1b = pair_table([("QAE L=3", "AE h=2"), ("QAE L=3", "AE large"), ("QAE L=3", "Mahalanobis")] +
                  [(f"QAE L={l}", "AE large") for l in (1, 2, 4)], "rq2_qae_vs_large_ae")
rq3 = pair_table([("QAE L=3", "QAE no entanglement"), ("QAE L=3", "QAE untrained"),
                  ("QAE L=3", "QAE L=3 shots=256"), ("QAE L=3", "QAE L=3 shots=1024"), ("QAE L=3", "QAE L=3 shots=4096")],
                 "rq3_rq6_ablations_and_shots")

# ------------------------------------------------------------------ RQ1 delay
dl = {}
for m in ("QAE L=3", "AE h=2"):
    if m in MODELS:
        d = np.concatenate([np.asarray(x, float) for x in df[df.model == m].delays])
        dl[m] = d * STRIDE_S
# paired delays only on conditions where both models detect >=10 of 50 streams
A = df[df.model == "QAE L=3"].set_index(KEY)
B = df[df.model == "AE h=2"].set_index(KEY) if "AE h=2" in MODELS else None
delay_rows = []
if B is not None:
    ok = [(i, np.median(A.loc[i, "delays"]) * STRIDE_S, np.median(B.loc[i, "delays"]) * STRIDE_S)
          for i in A.index if i in B.index and A.loc[i, "tp"] >= 10 and B.loc[i, "tp"] >= 10]
    dd = np.array([a - b for _, a, b in ok])
    if len(dd):
        bs = np.array([rng.choice(dd, len(dd)).mean() for _ in range(5000)])
        delay_rows.append({"Comparison": "median delay QAE L=3 - AE h=2 (s), conditions where both detect >=10/50",
                           "n pairs": len(dd), "Mean diff": round(float(dd.mean()), 3),
                           "Bootstrap 95% CI": f"[{np.percentile(bs, 2.5):.3f}, {np.percentile(bs, 97.5):.3f}]",
                           "Wilcoxon p": f"{stats.wilcoxon(dd).pvalue:.3g}" if np.any(dd != 0) else "1"})
        save(pd.DataFrame(delay_rows), "rq1_delay_paired")

# ------------------------------------------------------------------ RQ2: params needed
fam = []
for m in MODELS:
    if m.startswith("QAE L=") and "shots" not in m or m.startswith("AE"):
        sl = seed_level(df[df.model == m])
        fam.append({"Model": m, "Family": "QAE" if m.startswith("QAE") else "AE", "Params": meta[next(k for k in meta if k[2] == m)]["n_params"],
                    "F1": sl.mean(), "lo": ci(sl)[1], "hi": ci(sl)[2]})
FAM = pd.DataFrame(fam)
save(FAM.round(4), "rq2_f1_vs_params")

# ------------------------------------------------------------------ checklist
chk = []
tgt = 1.0
vfa = {m: np.mean([v["val_fa_rate"] for (sd, sg, n), v in meta.items() if n == m]) * 1000 for m in MODELS}
chk.append({"Item": "Validation FA <= 1/1000 windows for every model",
            "Result": "PASS" if all(v <= tgt + 1e-9 for v in vfa.values()) else "FAIL: " + str({k: round(v, 3) for k, v in vfa.items() if v > tgt})})
# training loss does not get worse with more layers
vl = {}
for l, nm in ((1, "QAE L=1"), (2, "QAE L=2"), (3, "QAE L=3"), (4, "QAE L=4")):
    vv = [v["history"]["val"][-1] for (sd, sg, n), v in meta.items() if n == nm and v["history"]]
    if vv:
        vl[nm] = float(np.mean(vv))
chk.append({"Item": "QAE final validation loss by depth (mean over seeds, sigmas); should not increase with L",
            "Result": json.dumps({k: round(v, 4) for k, v in vl.items()}) + (" PASS" if all(a >= b - 1e-4 for a, b in zip(list(vl.values()), list(vl.values())[1:])) else " NOT MONOTONE")})
mh = df[df.model == "Mahalanobis"]
if len(mh):
    big = mh[mh["size"] == 2.0].groupby("type").F1.mean()
    chk.append({"Item": "Mahalanobis detects largest change of every type (F1 at m=2)", "Result": big.round(3).to_dict().__str__() + (" PASS" if (big > 0.5).all() else " FAIL")})
nj = df.groupby("model").apply(lambda g: g[["seed", "sigma"]].drop_duplicates().shape[0], include_groups=False)
chk.append({"Item": "All (seed, sigma) jobs finished for every model", "Result": "PASS" if (nj == NSEEDS * df.sigma.nunique()).all() else "INCOMPLETE: " + str(nj.to_dict())})
CHK = pd.DataFrame(chk)
save(CHK, "checklist")

# ------------------------------------------------------------------ figures
types = ["mean", "variance", "frequency", "correlation", "drift"]
show = [m for m in ["QAE L=3", "AE h=2", "AE large", "QAE no entanglement", "QAE untrained", "Mahalanobis"] if m in MODELS]
cols = {"QAE L=3": "#1f77b4", "AE h=2": "#d62728", "AE large": "#7f7f7f", "QAE no entanglement": "#17becf",
        "QAE untrained": "#bcbd22", "Mahalanobis": "#2ca02c"}
fig, axs = plt.subplots(2, 3, figsize=(13, 7), sharey=True)
for ax, ty in zip(axs.ravel(), types):
    for m in show:
        sub = df[(df.model == m) & (df.type == ty)]
        g = sub.groupby(["seed", "size"]).F1.mean().unstack("size")
        mu = g.mean()
        h = stats.t.ppf(0.975, max(1, len(g) - 1)) * g.std(ddof=1) / np.sqrt(len(g)) if len(g) > 1 else mu * 0
        ax.errorbar(mu.index, mu.values, yerr=h.values, marker="o", ms=4, lw=1.5, capsize=2, label=m, color=cols[m])
    ax.set_title(ty); ax.set_xlabel("change size m"); ax.set_xscale("log", base=2); ax.set_xticks([0.25, 0.5, 1, 2]); ax.set_xticklabels(["0.25", "0.5", "1", "2"])
    ax.grid(alpha=.3)
axs[0, 0].set_ylabel("event F1"); axs[1, 0].set_ylabel("event F1")
ax = axs[1, 2]
for m in show:
    sub = df[df.model == m]
    g = sub.groupby(["seed", "size"]).F1.mean().unstack("size")
    mu = g.mean()
    ax.plot(mu.index, mu.values, marker="o", ms=4, label=m, color=cols[m])
ax.set_title("all types"); ax.set_xscale("log", base=2); ax.set_xticks([0.25, 0.5, 1, 2]); ax.set_xticklabels(["0.25", "0.5", "1", "2"]); ax.grid(alpha=.3); ax.set_xlabel("change size m")
axs[0, 0].legend(fontsize=7)
fig.suptitle("Stage 1: event F1 vs change size (mean and 95% CI over seeds)")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig_f1_vs_size.png"), dpi=170); plt.close(fig)

fig, ax = plt.subplots(figsize=(6, 4.2))
for fm, c, mk in (("QAE", "#1f77b4", "o"), ("AE", "#d62728", "s")):
    s = FAM[FAM.Family == fm].sort_values("Params")
    ax.errorbar(s.Params, s.F1, yerr=[s.F1 - s.lo, s.hi - s.F1], color=c, marker=mk, capsize=3, label=fm)
    for _, r in s.iterrows():
        ax.annotate(r.Model.replace("QAE ", "").replace("AE ", ""), (r.Params, r.F1), fontsize=7, xytext=(3, 3), textcoords="offset points")
if "Mahalanobis" in MODELS:
    ax.axhline(FAM.F1.max() * 0 + seed_level(df[df.model == "Mahalanobis"]).mean(), ls=":", color="#2ca02c", label="Mahalanobis")
ax.set_xscale("log"); ax.set_xlabel("trainable parameters (latent model)"); ax.set_ylabel("event F1"); ax.grid(alpha=.3); ax.legend()
ax.set_title("Stage 1: F1 vs trainable parameters")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig_f1_vs_params.png"), dpi=170); plt.close(fig)

# ------------------------------------------------------------------ one-sentence RQ answers (derived from the numbers above)
def get(lst, i=0):
    return lst[i] if lst and len(lst) > i else None
ans = []
r = get(rq1)
if r:
    ni = r["_lo"] > -0.02
    ans.append(f"RQ1: QAE L=3 minus AE h=2 event F1 = {r['_mean']:+.4f} (bootstrap 95% CI [{r['_lo']:+.4f}, {r['_hi']:+.4f}], Wilcoxon p={r['_p']:.3g}); non-inferiority (lower bound > -0.02) {'HOLDS' if ni else 'DOES NOT HOLD'}.")
for o in (rq1b or []):
    if o["Comparison"].startswith("QAE L=3 - AE large"):
        ans.append(f"RQ2 (partial): QAE L=3 (48 params) minus AE large (428 params) event F1 = {o['_mean']:+.4f} [{o['_lo']:+.4f}, {o['_hi']:+.4f}]; see rq2_f1_vs_params for the full parameter sweep.")
for o in (rq3 or []):
    if "no entanglement" in o["Comparison"] or "untrained" in o["Comparison"]:
        ans.append(f"RQ3: {o['Comparison']} = {o['_mean']:+.4f} [{o['_lo']:+.4f}, {o['_hi']:+.4f}], p={o['_p']:.3g}.")
    if "shots=1024" in o["Comparison"]:
        ans.append(f"RQ6 (shots): QAE L=3 minus QAE L=3 at 1,024 shots = {o['_mean']:+.4f} [{o['_lo']:+.4f}, {o['_hi']:+.4f}]; F1 drop {'below' if o['_mean'] < 0.03 else 'NOT below'} 0.03 (device noise model: not yet run, Section 8).")
open(os.path.join(OUT, "rq_answers.md"), "w", encoding="utf-8").write("\n\n".join(ans))
print(T1.to_markdown(index=False)); print()
for o in (rq1 or []) + (rq1b or []) + (rq3 or []):
    print({k: v for k, v in o.items() if not k.startswith("_")})
print(); print(CHK.to_markdown(index=False)); print(); print("\n".join(ans))
