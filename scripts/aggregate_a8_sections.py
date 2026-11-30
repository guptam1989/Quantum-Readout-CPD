"""Numbers, tables and figures of the quantum-register part of the paper (Amendments A8, A9 and A10) and of Part C, from the result files.
Writes <OUT>/numbers_q.tex (\\setR macros), <OUT>/tables/*.tex and <OUT>/figures/*.pdf. Nothing is typed by hand.
python -I scripts/aggregate_a8_sections.py [ROOT] [OUT]          (OUT defaults to ROOT/paper_q)
Figures need matplotlib; without it only numbers and tables are written (the local test machine cannot load matplotlib).
"""
import os, sys, json, glob, re
import numpy as np

ROOT = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(ROOT, "paper_q")
RES8 = os.path.join(ROOT, "results", "a8")
os.makedirs(os.path.join(OUT, "tables"), exist_ok=True)
os.makedirs(os.path.join(OUT, "figures"), exist_ok=True)
try:
    from scipy import stats
    TQ = lambda df: float(stats.t.ppf(0.975, df))
except Exception:
    TQ = lambda df: {19: 2.093, 18: 2.101, 9: 2.262, 4: 2.776}.get(df, 1.96)

NUM = {}
FAULTS = [f"{k}{s}" for k in "APD" for s in (2, 4, 8, 16)]
AP = FAULTS[:8]
DS = {"hwk": ("hw_kingston", "qhw", "kingston"), "hwf": ("hw_fez", "qhw", "fez"), "sk": ("sim_kingston", "qsim", "kingston"),
      "sf": ("sim_fez", "qsim", "fez")}
DSNAME = {"hwk": "ibm\\_kingston", "hwf": "ibm\\_fez", "sk": "FakeKingston", "sf": "FakeFez"}
PRETTY = {"rbc": "RBC", "rbc_zx": "RBC, $Z$+$X$", "prop": "Combined, three bases", "prop_mit": "Combined, three bases, mitigated",
          "zx": "Combined, $Z$+$X$", "pqf": "Per-qubit fidelity", "rf1_cusum": "Fidelity $k=1$, CUSUM", "rf1_comb": "Fidelity $k=1$, combined",
          "rf32_cusum": "Fidelity $k=32$, CUSUM", "rf32_comb": "Fidelity $k=32$, combined", "rf1_cusum_b50": "Fidelity $k=1$, CUSUM, $B=50$",
          "rf1_comb_b50": "Fidelity $k=1$, combined, $B=50$", "rf32_cusum_b50": "Fidelity $k=32$, CUSUM, $B=50$",
          "rf32_comb_b50": "Fidelity $k=32$, combined, $B=50$", "batch": "Periodic batch $T^2$", "bocpd": "BOCPD ($m=20$)", "oracle": "Oracle LLR CUSUM"}
COMPS = ("rf1_cusum", "rf1_comb", "rf32_cusum", "rf32_comb")


def setR(k, v):
    NUM[k] = v


def kslug(s):
    return re.sub(r"[^a-z0-9]+", "", s.lower())


def f3(x):
    return f"{x:.3f}"


def s3(x):
    return f"{0.0 if abs(x) < 5e-4 else x:+.3f}"


def ci(a, b):
    return f"[{s3(a)}, {s3(b)}]"


def F(tp, fp, fn):
    d = 2 * tp + fp + fn
    return 2 * tp / d if d else 0.0


def load(pattern):
    out = {}
    for p in sorted(glob.glob(os.path.join(RES8, pattern))):
        j = json.load(open(p))
        out[j["seed"]] = j
    return out


def merged(kind, name):
    """seed -> {n: models} with the A8 (…8) and A9 (…9) detectors of the same units."""
    r8, r9 = load(f"{kind}8_{name}_seed*.json"), load(f"{kind}9_{name}_seed*.json")
    runs = {}
    for s in sorted(set(r8) & set(r9)):
        runs[s] = {}
        for n in ("4", "1"):
            m = dict(r8[s]["budgets"][n]["models"])
            for d, v in r9[s]["budgets"][n]["models"].items():
                if d != "rf1_cusum":
                    m[d] = v
            runs[s][n] = m
    return runs


def pooled(runs, n, det, cfg, kind="all"):
    tp = fp = fn = 0
    dl = []
    dn = dok = qok = 0
    for s in runs:
        m = runs[s][n].get(det)
        if m is None or cfg not in m.get("events", {}) or kind not in m["events"][cfg]:
            return None
        e = m["events"][cfg][kind]
        tp += e["tp"]; fp += e["fp"]; fn += e["fn"]; dl += e["delays_shots"]
        dn += e.get("diag_n", 0); dok += e.get("diag_type_ok", 0); qok += e.get("diag_qubit_ok", 0)
    return {"f1": F(tp, fp, fn), "rec": tp / max(1, tp + fn), "med": float(np.median(dl)) if dl else None, "delays": dl,
            "diag": dok / dn if dn else None, "qdiag": qok / dn if dn else None}


def seed_f1(runs, n, det, cfg, kind="all"):
    v = []
    for s in sorted(runs):
        m = runs[s][n].get(det)
        if m is None or cfg not in m.get("events", {}):
            return None
        e = m["events"][cfg][kind]
        v.append(F(e["tp"], e["fp"], e["fn"]))
    return np.array(v)


def mean_ci(v):
    v = np.asarray(v, float)
    h = TQ(len(v) - 1) * v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else 0.0
    return float(v.mean()), float(v.mean() - h), float(v.mean() + h)


def free_fa(runs, n, det):
    fp = N = 0
    for s in runs:
        m = runs[s][n].get(det)
        if m is None or "free" not in m:
            return None
        fp += m["free"]["fp"]; N += m["free"]["n"]
    return 1000 * fp / N if N else None


def texminus(s):
    """typographic minus for negative numbers in text mode (a hyphen before a digit that is not inside a word or math)."""
    return re.sub(r"(?<![\w{$\\^])-(?=\d)", "$-$", str(s))


def save_tex(name, header, rows, colfmt):
    L = ["\\begin{tabular}{%s}" % colfmt, "\\toprule"] + header + ["\\midrule"]
    for r in rows:
        L.append("\\midrule" if r == "MIDRULE" else " & ".join(texminus(c) for c in r) + " \\\\")
    L += ["\\bottomrule", "\\end{tabular}"]
    open(os.path.join(OUT, "tables", name + ".tex"), "w", encoding="utf-8").write("\n".join(L) + "\n")


def num(x, fmt="{:.3f}"):
    return "--" if x is None else fmt.format(x)


# ===================================================================== data
REP8 = json.load(open(os.path.join(RES8, "a8_report.json")))
REP9 = json.load(open(os.path.join(RES8, "a9_report.json")))
REPC = json.load(open(os.path.join(RES8, "a8c_report.json")))
RUNS = {k: merged(kind, name) for k, (_, kind, name) in DS.items()}
for k in RUNS:
    setR(f"q-{k}-seeds", str(len(RUNS[k])))

# ===================================================================== hypotheses (registered analysis scripts' reports)
for k, (rk, _, _) in DS.items():
    h9 = REP9[rk]["hypotheses"]
    for n in ("4", "1"):
        r = h9.get(f"R1_n{n}")
        if not r:
            continue
        pc = r["per_competitor"]
        worst = min(pc, key=lambda c: pc[c]["diff"])
        setR(f"q-r1-{k}-n{n}-oc", "supported" if r["supported"] else "not supported")
        setR(f"q-r1-{k}-n{n}-d", s3(pc[worst]["diff"])); setR(f"q-r1-{k}-n{n}-ci", ci(*pc[worst]["ci"]))
        setR(f"q-r1-{k}-n{n}-comp", PRETTY[pc[worst]["version"]])
        for c, x in pc.items():
            setR(f"q-r1-{k}-n{n}-{kslug(c)}-d", s3(x["diff"])); setR(f"q-r1-{k}-n{n}-{kslug(c)}-ci", ci(*x["ci"]))
            setR(f"q-r1-{k}-n{n}-{kslug(c)}-ver", "warm-up 50" if x["version"].endswith("_b50") else "A8 warm-up")
    if "R2" in h9:
        setR(f"q-r2-{k}-d", s3(h9["R2"]["diff"])); setR(f"q-r2-{k}-ci", ci(*h9["R2"]["ci"]))
        setR(f"q-r2-{k}-oc", "supported" if h9["R2"]["supported"] else "not supported")
        r3 = h9["R3"]
        setR(f"q-r3-{k}-acc", f3(r3["accuracy"])); setR(f"q-r3-{k}-ci", f"[{r3['ci'][0]:.3f}, {r3['ci'][1]:.3f}]")
        setR(f"q-r3-{k}-cells", str(r3["cells"])); setR(f"q-r3-{k}-oc", "supported" if r3["supported"] else "not supported")
    h8 = REP8[rk]["hypotheses"]
    for n in ("4", "1"):
        r = h8.get(f"Q1_n{n}")
        if r:
            pc = r["per_competitor"]
            worst = min(pc, key=lambda c: pc[c]["diff"])
            setR(f"q-q1-{k}-n{n}-oc", "supported" if r["supported"] else "not supported")
            setR(f"q-q1-{k}-n{n}-d", s3(pc[worst]["diff"])); setR(f"q-q1-{k}-n{n}-ci", ci(*pc[worst]["ci"]))
            setR(f"q-q1-{k}-n{n}-comp", PRETTY[worst])
            for c, x in pc.items():
                setR(f"q-q1-{k}-n{n}-{kslug(c)}-d", s3(x["diff"])); setR(f"q-q1-{k}-n{n}-{kslug(c)}-ci", ci(*x["ci"]))
    for h in ("Q2", "Q3"):
        if h in h8:
            setR(f"q-{h.lower()}-{k}-d", s3(h8[h]["diff"])); setR(f"q-{h.lower()}-{k}-ci", ci(*h8[h]["ci"]))
            setR(f"q-{h.lower()}-{k}-oc", "supported" if h8[h]["supported"] else "not supported")
hi = REP8["sim_ideal"]["hypotheses"]
for n in ("4", "1"):
    pc = hi[f"Q1_n{n}"]["per_competitor"]
    setR(f"q-q1-ideal-n{n}-rf1cusum-d", s3(pc["rf1_cusum"]["diff"]))

# hypothesis table
def cell(d, lo, hi_, sup):
    t = f"${s3(d)}$ [${s3(lo)}$, ${s3(hi_)}$]"
    return "\\textbf{" + t + "}" if sup else t


rows = []
for lab, key in (("R1, $n=4$", "R1_n4"), ("R1, $n=1$", "R1_n1"), ("R2, $n=4$", "R2"), ("R3, $n=4$", "R3")):
    row = [lab]
    for k in ("hwk", "hwf", "sk", "sf"):
        h = REP9[DS[k][0]]["hypotheses"].get(key)
        if h is None:
            row.append("--"); continue
        if key.startswith("R1"):
            pc = h["per_competitor"]; w = min(pc, key=lambda c: pc[c]["diff"])
            row.append(cell(pc[w]["diff"], pc[w]["ci"][0], pc[w]["ci"][1], h["supported"]))
        elif key == "R3":
            t = f"${h['accuracy']:.3f}$ [${h['ci'][0]:.3f}$, ${h['ci'][1]:.3f}$]"
            row.append("\\textbf{" + t + "}" if h["supported"] else t)
        else:
            row.append(cell(h["diff"], h["ci"][0], h["ci"][1], h["supported"]))
    rows.append(row)
rows.append("MIDRULE")
for lab, key in (("Q1, $n=4$", "Q1_n4"), ("Q1, $n=1$", "Q1_n1"), ("Q2, $n=4$", "Q2"), ("Q3", "Q3")):
    row = [lab]
    for k in ("hwk", "hwf", "sk", "sf"):
        h = REP8[DS[k][0]]["hypotheses"].get(key)
        if h is None:
            row.append("--"); continue
        if key.startswith("Q1"):
            pc = h["per_competitor"]; w = min(pc, key=lambda c: pc[c]["diff"])
            row.append(cell(pc[w]["diff"], pc[w]["ci"][0], pc[w]["ci"][1], h["supported"]))
        else:
            row.append(cell(h["diff"], h["ci"][0], h["ci"][1], h["supported"]))
    rows.append(row)
save_tex("tab_q_hyp", ["Test & ibm\\_kingston & ibm\\_fez & FakeKingston & FakeFez \\\\"], rows, "lcccc")

# ===================================================================== per-configuration results
DETS_TXT = ("rbc", "rbc_zx", "prop", "prop_mit", "zx", "pqf", "rf1_cusum", "rf1_comb", "rf32_cusum", "rf32_comb", "rf1_cusum_b50",
            "rf1_comb_b50", "rf32_cusum_b50", "rf32_comb_b50", "batch", "bocpd", "oracle")
PC = {}
for k, runs in RUNS.items():
    for n in ("4", "1"):
        for det in DETS_TXT:
            for cfg in FAULTS:
                for kind in ("all", "single"):
                    p = pooled(runs, n, det, cfg, kind)
                    if p is None:
                        continue
                    PC[(k, n, det, cfg, kind)] = p
                    if kind == "all":
                        b = f"q-{k}-n{n}-{kslug(det)}-{cfg.lower()}"
                        setR(b + "-f1", f3(p["f1"])); setR(b + "-rec", f3(p["rec"]))
                        if p["med"] is not None:
                            setR(b + "-del", f"{p['med']:.0f}")
                        if p["diag"] is not None:
                            setR(b + "-diag", f3(p["diag"]))
            fa = free_fa(runs, n, det)
            if fa is not None:
                setR(f"q-{k}-n{n}-{kslug(det)}-fa", f"{fa:.2f}")
            ap = [PC[(k, n, det, c, "all")]["f1"] for c in AP if (k, n, det, c, "all") in PC]
            dd = [PC[(k, n, det, c, "all")]["f1"] for c in FAULTS[8:] if (k, n, det, c, "all") in PC]
            if ap:
                setR(f"q-{k}-n{n}-{kslug(det)}-apf1", f3(np.mean(ap)))
            if dd:
                setR(f"q-{k}-n{n}-{kslug(det)}-df1", f3(np.mean(dd)))


def best_fid(k, n, kk):
    """version of fidelity detector kk chosen for R1 (A8 warm-up or warm-up 50)."""
    vc = REP9[DS[k][0]]["version_choice"].get(f"n{n}|{kk}")
    return vc["chosen"] if vc else kk


for k in RUNS:
    for n in ("4", "1"):
        setR(f"q-{k}-n{n}-bestfid", PRETTY[best_fid(k, n, "rf1_cusum")])


def hw_table(k, n):
    f1k = best_fid(k, n, "rf1_cusum")
    f32 = best_fid(k, n, "rf32_cusum")
    hdr = ["Fault & \\multicolumn{3}{c}{RBC (proposed)} & \\multicolumn{3}{c}{" + PRETTY[f1k] + "} & " + PRETTY[f32].replace("$B=50$", "$B{=}50$")
           + " & Combined (A8) & " + ("RBC, $Z$+$X$ & " if n == "4" else "") + "Type \\\\",
           " & F1 & Recall & Delay & F1 & Recall & Delay & F1 & F1 & " + ("F1 & " if n == "4" else "") + "acc. \\\\"]
    rows = []
    for cfg in FAULTS:
        a = PC.get((k, n, "rbc", cfg, "all"))
        if a is None:
            continue
        b = PC[(k, n, f1k, cfg, "all")]
        c = PC[(k, n, f32, cfg, "all")]
        d = PC[(k, n, "prop", cfg, "all")]
        lab = {"A": "Amplitude", "P": "Phase", "D": "Delay"}[cfg[0]] + " " + cfg[1:] + ("\\%" if cfg[0] == "D" else "$^\\circ$")
        bold = lambda x, y: ("\\textbf{%.3f}" % x) if x > y + 1e-9 else "%.3f" % x
        r = [lab, bold(a["f1"], max(b["f1"], c["f1"], d["f1"])), f3(a["rec"]), num(a["med"], "{:.0f}"), bold(b["f1"], max(a["f1"], c["f1"], d["f1"])),
             f3(b["rec"]), num(b["med"], "{:.0f}"), f3(c["f1"]), f3(d["f1"])]
        if n == "4":
            r.append(f3(PC[(k, n, "rbc_zx", cfg, "all")]["f1"]))
        r.append(num(a["diag"]))
        rows.append(r)
    fa = ["FA/1000", num(free_fa(RUNS[k], n, "rbc"), "{:.2f}"), "", "", num(free_fa(RUNS[k], n, f1k), "{:.2f}"), "", "",
          num(free_fa(RUNS[k], n, f32), "{:.2f}"), num(free_fa(RUNS[k], n, "prop"), "{:.2f}")] + ([num(free_fa(RUNS[k], n, "rbc_zx"), "{:.2f}")] if n == "4" else []) + [""]
    rows += ["MIDRULE", fa]
    save_tex(f"tab_q_{k}_n{n}", hdr, rows, "l" + "c" * (len(rows[0]) - 1))


for k in ("hwk", "hwf"):
    for n in ("4", "1"):
        hw_table(k, n)

# summary over detectors: mean F1 over A and P, over D, and FA, for every data set and budget
rows = []
for det in ("rbc", "rbc_zx", "prop", "prop_mit", "zx", "pqf", "rf1_cusum", "rf1_cusum_b50", "rf1_comb", "rf1_comb_b50", "rf32_cusum",
            "rf32_cusum_b50", "rf32_comb", "rf32_comb_b50", "batch", "bocpd", "oracle"):
    r = [PRETTY[det]]
    for k in ("hwk", "hwf", "sk", "sf"):
        for n in ("4", "1"):
            ap = [PC[(k, n, det, c, "all")]["f1"] for c in AP if (k, n, det, c, "all") in PC]
            r.append(f3(np.mean(ap)) if ap else "--")
        fa = free_fa(RUNS[k], "4", det)
        r.append("--" if fa is None else f"{fa:.2f}")
    rows.append(r)
    if det in ("rbc_zx", "pqf", "rf32_comb_b50"):
        rows.append("MIDRULE")
hdr = ["Detector & \\multicolumn{3}{c}{ibm\\_kingston} & \\multicolumn{3}{c}{ibm\\_fez} & \\multicolumn{3}{c}{FakeKingston} & \\multicolumn{3}{c}{FakeFez} \\\\",
       " & $n=4$ & $n=1$ & FA & $n=4$ & $n=1$ & FA & $n=4$ & $n=1$ & FA & $n=4$ & $n=1$ & FA \\\\"]
save_tex("tab_q_summary", hdr, rows, "l" + "c" * 12)

# single-qubit faults (simulation, FakeKingston)
rows = []
for cfg in FAULTS:
    r = [cfg]
    for n in ("4", "1"):
        for det in ("rbc", best_fid("sk", n, "rf1_cusum"), "prop"):
            p = PC.get(("sk", n, det, cfg, "single"))
            r.append(num(p["f1"]) if p else "--")
        p = PC.get(("sk", n, "prop", cfg, "single"))
        r.append(num(p["qdiag"]) if p else "--")
    rows.append(r)
save_tex("tab_q_single", ["Fault & \\multicolumn{4}{c}{$n=4$} & \\multicolumn{4}{c}{$n=1$} \\\\",
                          " & RBC & Fidelity $k=1$ & Combined (A8) & Qubit acc. & RBC & Fidelity $k=1$ & Combined (A8) & Qubit acc. \\\\"], rows, "lcccccccc")
for n in ("4", "1"):
    for det in ("rbc", "prop"):
        v = [PC[("sk", n, det, c, "single")]["f1"] for c in FAULTS if ("sk", n, det, c, "single") in PC]
        setR(f"q-sk-n{n}-{kslug(det)}-single-f1", f3(np.mean(v)))
    v = [PC[("sk", n, best_fid("sk", n, "rf1_cusum"), c, "single")]["f1"] for c in FAULTS]
    setR(f"q-sk-n{n}-fid-single-f1", f3(np.mean(v)))
    v = [PC[("sk", n, "prop", c, "single")]["qdiag"] for c in FAULTS if PC[("sk", n, "prop", c, "single")]["qdiag"] is not None]
    setR(f"q-sk-n{n}-prop-single-qacc", f3(np.mean(v)))

# A8 failure analysis: oracle against the combined rule (FakeKingston, n = 4)
for cfg in ("A4", "A8", "P8"):
    for det in ("oracle", "prop", "rbc"):
        p = PC.get(("sk", "4", det, cfg, "all"))
        if p:
            setR(f"q-sk-n4-{det}-{cfg.lower()}-rec", f3(p["rec"]))
            setR(f"q-sk-n4-{det}-{cfg.lower()}-del", num(p["med"], "{:.0f}"))
bs = json.load(open(os.path.join(RES8, "bsel8_choice.json")))["choice"]
for key in ("n4:prop", "n1:prop", "n4:rf1_cusum", "n1:rf1_cusum"):
    setR(f"q-bsel-{kslug(key)}", str(bs[key]))

# drift (rerun)
dr = REP9.get("drift_kingston")
if dr:
    rows = []
    for det in ("rbc", "rbc_zx", "prop", "zx", "pqf", "rf1_cusum", "rf1_cusum_b50", "rf1_comb_b50", "rf32_cusum_b50", "rf32_comb_b50", "batch"):
        r = [PRETTY[det]]
        for n in ("4", "1"):
            v = dr[f"n{n}"].get(det)
            r += [num(v["main_fa_per_1000"], "{:.2f}"), num(v["rerun_fa_per_1000"], "{:.2f}")] if v else ["--", "--"]
            if v:
                setR(f"q-drift-n{n}-{kslug(det)}-main", f"{v['main_fa_per_1000']:.2f}")
                setR(f"q-drift-n{n}-{kslug(det)}-rerun", f"{v['rerun_fa_per_1000']:.2f}")
        rows.append(r)
    save_tex("tab_q_drift", ["Detector & \\multicolumn{2}{c}{$n=4$} & \\multicolumn{2}{c}{$n=1$} \\\\", " & Main run & Rerun & Main run & Rerun \\\\"],
             rows, "lcccc")
    mx = max(v["rerun_fa_per_1000"] - v["main_fa_per_1000"] for n in ("4", "1") for v in dr[f"n{n}"].values() if v["main_fa_per_1000"] is not None)
    setR("q-drift-maxrise", f"{mx:+.2f}")

# ===================================================================== hardware facts and cost
jobs = [json.load(open(p)) for p in sorted(glob.glob(os.path.join(RES8, "hw8_job_*.json")))]
jobs = [j for j in jobs if j.get("mode") == "real"]
RU_PER_S = None
rows, tot_s, tot_ru, tot_shots = [], 0.0, 0.0, 0
for run in ("pilot", "main", "fez", "rerun"):
    js = [j for j in jobs if j["run"] == run]
    if not js:
        continue
    s = sum(j["usage_s"] for j in js); ru = sum(j["metrics_usage"]["value"] for j in js); sh = sum(j["total_shots"] for j in js)
    wall = [j["wall_submit_to_result_s"] for j in js]
    tot_s += s; tot_ru += ru; tot_shots += sh
    lab = {"pilot": "Pilot (circuit check)", "main": "Main run", "fez": "Replicate", "rerun": "In-control rerun"}[run]
    rows.append([lab, js[0]["backend"].replace("_", "\\_"), str(len(js)), f"{sh:,}", f"{s:.0f}", f"{ru:.3f}", js[0]["calibration_date_now"][:10]])
    setR(f"q-cost-{run}-s", f"{s:.0f}"); setR(f"q-cost-{run}-ru", f"{ru:.2f}"); setR(f"q-cost-{run}-shots", f"{sh:,}")
    setR(f"q-cost-{run}-jobs", str(len(js))); setR(f"q-cost-{run}-wallmax", f"{max(wall):.0f}")
n8 = sum(1 for j in jobs if j["run"] in ("pilot", "main", "fez", "rerun"))
rows += ["MIDRULE", ["Total, A8 and A9", "", str(n8), f"{tot_shots:,}", f"{tot_s:.0f}", f"{tot_ru:.3f}", ""]]
a10 = [j for j in jobs if j["run"].startswith("day")]
if a10:
    rows.append("MIDRULE")
    for run in ("day1", "day2", "day3"):
        js = [j for j in a10 if j["run"] == run]
        if js:
            rows.append([f"Stability session, day {run[3:]}", ", ".join(j["backend"].replace("_", "\\_") for j in js), str(len(js)),
                         f"{sum(j['total_shots'] for j in js):,}", f"{sum(j['usage_s'] for j in js):.0f}",
                         f"{sum(j['metrics_usage']['value'] for j in js):.3f}", js[0]["calibration_date_now"][:10]])
    s10 = sum(j["usage_s"] for j in a10); ru10 = sum(j["metrics_usage"]["value"] for j in a10); sh10 = sum(j["total_shots"] for j in a10)
    rows += ["MIDRULE", ["Total, A10", "", str(len(a10)), f"{sh10:,}", f"{s10:.0f}", f"{ru10:.3f}", ""],
             ["Total, all", "", str(len(jobs)), f"{tot_shots + sh10:,}", f"{tot_s + s10:.0f}", f"{tot_ru + ru10:.3f}", ""]]
    setR("q-cost-a10-s", f"{s10:.0f}"); setR("q-cost-a10-ru", f"{ru10:.2f}"); setR("q-cost-a10-jobs", str(len(a10)))
    setR("q-cost-all-s", f"{tot_s + s10:.0f}"); setR("q-cost-all-ru", f"{tot_ru + ru10:.2f}"); setR("q-cost-all-shots", f"{tot_shots + sh10:,}")
save_tex("tab_q_cost", ["Run & Processor & Jobs & Shots & QPU s & RU & Calibration \\\\"], rows, "llrrrrl")
setR("q-cost-total-s", f"{tot_s:.0f}"); setR("q-cost-total-ru", f"{tot_ru:.2f}"); setR("q-cost-total-shots", f"{tot_shots:,}")
setR("q-cost-total-jobs", str(n8))
main = [j for j in jobs if j["run"] in ("main", "fez")]
rate_ms = 1000 * sum(j['usage_s'] for j in main) / sum(j['total_shots'] for j in main)
setR("q-cost-ms-per-shot", f"{rate_ms:.2f}")
setR("q-cost-ms-window12", f"{12 * rate_ms:.1f}"); setR("q-cost-ms-window3", f"{3 * rate_ms:.1f}")
for b in ("kingston", "fez"):
    lay = json.load(open(os.path.join(RES8, f"hw8_layout_{b}.json")))
    e = np.array(lay["readout_pairs"])
    setR(f"q-hw-{b}-caldate", lay["calibration_date"][:10]); setR(f"q-hw-{b}-ro", f"{100 * e.mean():.2f}")
    setR(f"q-hw-{b}-romax", f"{100 * e.mean(1).max():.2f}")
    setR(f"q-hw-{b}-t1", f"{np.median(lay['t1_us']):.0f}"); setR(f"q-hw-{b}-t2", f"{np.median(lay['t2_us']):.0f}")
    for c, d in lay["delays_dt"].items():
        setR(f"q-hw-{b}-delay{c}", f"{np.median(d) * lay['dt'] * 1e6:.1f}")
    pm = json.load(open(os.path.join(RES8, f"pools_{b}.json")))
    setR(f"q-hw-{b}-icx", f"{pm['shots']['IC_X']:,}"); setR(f"q-hw-{b}-icz", f"{pm['shots']['IC_Z']:,}")
    fz = [c for c in pm["configs"] if c != "IC"]
    setR(f"q-hw-{b}-faultx", f"{pm['shots'][fz[0] + '_X']:,}"); setR(f"q-hw-{b}-faultz", f"{pm['shots'][fz[0] + '_Z']:,}")
for b in ("kingston", "fez"):
    t = json.load(open(os.path.join(RES8, f"tab8_{b}.json")))
    e = np.array(t["readout_pairs"])
    setR(f"q-fake-{b}-ro", f"{100 * e.mean():.2f}"); setR(f"q-fake-{b}-caldate", t["calibration_date"][:10])
    setR(f"q-fake-{b}-t2", f"{np.median(t['t2_us']):.0f}")

# outcome frequencies on hardware (mechanism), ibm_kingston pools and pilot
POOL = {}
for b in ("kingston", "fez"):
    z = np.load(os.path.join(RES8, f"pools_{b}.npz"))
    POOL[b] = {k_: float(z[k_].mean()) for k_ in z.files}
    for k_, v in POOL[b].items():
        setR(f"q-p1-{b}-{k_.lower().replace('_', '-')}", f"{v:.3f}")
pil = glob.glob(os.path.join(RES8, "hw8_job_kingston_pilot_1of1_bits.npz"))
if pil:
    z = np.load(pil[0])
    for k_ in z.files:
        setR(f"q-pilot-{k_.lower().replace('_', '-')}", f"{float(z[k_].mean()):.3f}")
# theory: per-shot KL ratio of a signed Z readout to an X fidelity readout for an amplitude error eps (readout error e)
e_k = float(np.mean(json.load(open(os.path.join(RES8, "hw8_layout_kingston.json")))["readout_pairs"]))
setR("q-theory-e", f"{100 * e_k:.2f}")
for eps in (2, 4, 8, 16):
    r = 16 * e_k * (1 - e_k) / np.radians(eps) ** 2
    setR(f"q-theory-ratio-{eps}", f"{r:.0f}" if r >= 10 else f"{r:.1f}")

# ===================================================================== Part C
c6 = REPC["C6"]
for comp, key in (("Spectral QAE shots=2", "spec"), ("QAE L=1 shots=2", "qae")):
    r = c6[comp]
    setR(f"q-c6-{key}-d", s3(r["diff"])); setR(f"q-c6-{key}-ci", ci(*r["ci"])); setR(f"q-c6-{key}-oc", "supported" if r["supported"] else "not supported")
    setR(f"q-c6-{key}-npos", str(r["datasets_positive"])); setR(f"q-c6-{key}-nds", str(r["n_datasets"]))
    p = r["wilcoxon_p_over_datasets"]
    setR(f"q-c6-{key}-wp", f"{p:.3f}" if p is not None else "--"); setR(f"q-c6-{key}-cells", f"{r['cells']:,}")
NAMEC = {"cwru": "CWRU", "dsads": "DSADS", "har70plus": "HAR70+", "harth": "HARTH", "motionsense": "MotionSense", "paderborn": "Paderborn",
         "pamap2": "PAMAP2", "uschad": "USC-HAD", "wisdm": "WISDM"}
rows = []
fair = REPC["fairness"]["per_dataset"]
for ds in REPC["datasets"]:
    a, b = c6["Spectral QAE shots=2"]["per_dataset"][ds], c6["QAE L=1 shots=2"]["per_dataset"][ds]
    fr = fair[ds]
    rows.append([NAMEC[ds], num(fr["combined_1+1"]), num(fr["Spectral QAE shots=2"]), num(fr["QAE L=1 shots=2"]), f"{a['diff']:+.3f}",
                 f"{b['diff']:+.3f}", num(fr["LSTM-AE tuned"]), num(fr["NEWMA"])])
mean = lambda key: np.mean([fair[d][key] for d in REPC["datasets"]])
rows += ["MIDRULE", ["Mean", f3(mean("combined_1+1")), f3(mean("Spectral QAE shots=2")), f3(mean("QAE L=1 shots=2")),
                     s3(c6["Spectral QAE shots=2"]["diff"]), s3(c6["QAE L=1 shots=2"]["diff"]), f3(mean("LSTM-AE tuned")), f3(mean("NEWMA"))]]
save_tex("tab_c6", ["Dataset & Comb. $1{+}1$ & Spectral QAE, 2 shots & QAE $L=1$, 2 shots & $\\Delta$ spectral & $\\Delta$ QAE & LSTM-AE tuned & NEWMA \\\\"],
         rows, "lccccccc")
for key, lab in (("combined_1+1", "comb11"), ("Spectral QAE shots=2", "spec2"), ("QAE L=1 shots=2", "qae2"), ("LSTM-AE tuned", "lstm"), ("NEWMA", "newma")):
    setR(f"q-c-mean-{lab}", f3(mean(key)))
q3 = REPC["fairness"]["qae_L3"]
setR("q-c-l3-nL3", str(sum(v["chosen_L"]["3"] for v in q3.values()))); setR("q-c-l3-n", str(sum(sum(v["chosen_L"].values()) for v in q3.values())))
setR("q-c-l3-better", str(sum(v["QAE tuned L<=3"] > v["QAE tuned (A7, L<=2)"] for v in q3.values())))
setR("q-c-l3-nds", str(len(q3)))

# ===================================================================== Amendment A10 (spectral drift test, chart choice, chance level, days)
P10 = os.path.join(RES8, "a10_report.json")
SESSIONS_ = ("day1", "day2", "day3")
REP10 = json.load(open(P10)) if os.path.exists(P10) else None
PRETTY.update({"rbc_ewma": "RBC statistic, EWMA chart", "rbc_shew": "RBC statistic, Shewhart chart",
               **{f"sdd{f}{w}": f"Spectral drift test, {'per qubit' if f == 'q' else 'register mean'}, $W={w}$" for f in "qr" for w in (16, 32, 50)}})
SDDV = [f"sdd{f}{w}" for f in "qr" for w in (16, 32, 50)]
FIDV = [c + s for c in COMPS for s in ("", "_b50")]
Q10DETS = ["rbc", "rbc_ewma", "rbc_shew"] + SDDV + FIDV
RUNS10, PC10 = {}, {}
if REP10:
    for k, (_, kind, name) in DS.items():
        r10 = load(f"{kind}10_{name}_seed*.json")
        RUNS10[k] = {s: {n: j["budgets"][n]["models"] for n in ("4", "1")} for s, j in r10.items()}
        for n in ("4", "1"):
            for det in Q10DETS:
                for cfg in FAULTS + ["IC"]:
                    p = pooled(RUNS10[k], n, det, cfg)
                    if p is None:
                        continue
                    PC10[(k, n, det, cfg)] = p
                    if cfg != "IC" and det.startswith("sdd"):
                        b = f"q-{k}-n{n}-{kslug(det)}-{cfg.lower()}"
                        setR(b + "-f1", f3(p["f1"])); setR(b + "-rec", f3(p["rec"]))
                        if p["med"] is not None:
                            setR(b + "-del", f"{p['med']:.0f}")
    for k, (rk, _, _) in DS.items():
        R = REP10[rk]
        for n in ("4", "1"):
            h = R["hypotheses"][f"R4_n{n}"]
            setR(f"q-r4-{k}-n{n}-d", s3(h["diff"])); setR(f"q-r4-{k}-n{n}-ci", ci(*h["ci"]))
            setR(f"q-r4-{k}-n{n}-oc", "supported" if h["supported"] else "not supported"); setR(f"q-r4-{k}-n{n}-ver", PRETTY[h["version"]])
            setR(f"q-r4-{k}-n{n}-cells", str(h["cells"]))
            vc = R["version_choice"][f"n{n}"]
            setR(f"q-r4-{k}-n{n}-sddf1", f3(vc["mean_f1_ap"][h["version"]])); setR(f"q-r4-{k}-n{n}-rbcf1", f3(vc["rbc_mean_f1_ap"]))
            for ch_ in ("rbc_ewma", "rbc_shew"):
                c = R["chart"][f"n{n}|{ch_}"]
                setR(f"q-chart-{k}-n{n}-{ch_[4:]}-d", s3(c["rbc_minus_chart"])); setR(f"q-chart-{k}-n{n}-{ch_[4:]}-ci", ci(*c["ci"]))
            CH = R["chance"]
            for det in Q10DETS:
                c = CH.get(f"n{n}|{det}")
                if c:
                    b = f"q-ch-{k}-n{n}-{kslug(det)}"
                    setR(b + "-cf1", f3(c["chance_f1"])); setR(b + "-null", f3(c["null_alarm_share"])); setR(b + "-above", s3(c["above_chance_ap"]))
                    setR(b + "-apf1", f3(c["mean_f1_ap"]))
            bf = max(FIDV, key=lambda d: CH[f"n{n}|{d}"]["above_chance_ap"])
            bs = max(SDDV, key=lambda d: CH[f"n{n}|{d}"]["above_chance_ap"])
            setR(f"q-ch-{k}-n{n}-bestfid", PRETTY[bf]); setR(f"q-ch-{k}-n{n}-bestfid-above", s3(CH[f"n{n}|{bf}"]["above_chance_ap"]))
            setR(f"q-ch-{k}-n{n}-bestsdd", PRETTY[bs]); setR(f"q-ch-{k}-n{n}-bestsdd-above", s3(CH[f"n{n}|{bs}"]["above_chance_ap"]))
            ra = CH[f"n{n}|rbc"]["above_chance_ap"]
            setR(f"q-ch-{k}-n{n}-rbc-minus-bestfid", s3(ra - CH[f"n{n}|{bf}"]["above_chance_ap"]))
            setR(f"q-ch-{k}-n{n}-rbc-minus-bestsdd", s3(ra - CH[f"n{n}|{bs}"]["above_chance_ap"]))
            best_chart = max(("rbc", "rbc_ewma", "rbc_shew"), key=lambda d: CH[f"n{n}|{d}"]["above_chance_ap"])
            setR(f"q-ch-{k}-n{n}-bestchart", PRETTY[best_chart])
            # the registered R1 comparison (raw F1) split into the gap of the chance levels and the gap beyond chance
            r1 = REP9[rk]["hypotheses"][f"R1_n{n}"]["per_competitor"]
            w = min(r1, key=lambda c: r1[c]["diff"])
            v = r1[w]["version"]
            setR(f"q-ch-{k}-n{n}-r1comp-above", s3(CH[f"n{n}|{v}"]["above_chance_ap"]))
            setR(f"q-ch-{k}-n{n}-r1-chancegap", s3(CH[f"n{n}|rbc"]["chance_f1"] - CH[f"n{n}|{v}"]["chance_f1"]))
            setR(f"q-ch-{k}-n{n}-r1-beyond", s3(ra - CH[f"n{n}|{v}"]["above_chance_ap"]))
        for key, v in REP10[rk]["diagnosis"].items():
            n_, det = key.split("|")
            setR(f"q-dg-{k}-{n_}-{kslug(det)}-acc", f3(v["accuracy"]))
        for n in ("4", "1"):
            bsd = max(SDDV, key=lambda d: REP10[rk]["diagnosis"].get(f"n{n}|{d}", {"accuracy": -1})["accuracy"])
            setR(f"q-dg-{k}-n{n}-bestsdd-acc", f3(REP10[rk]["diagnosis"][f"n{n}|{bsd}"]["accuracy"]))
        ch = REP10[rk]["reproduction_check"]
        setR(f"q-a10-{k}-repro", f"{ch['identical']}/{ch['seeds']}"); setR(f"q-a10-{k}-reprofid", f"{ch['ref_identical']}/{ch['ref_records']}")
    CHk = lambda k: REP10[DS[k][0]]["chance"]
    for n in ("4", "1"):
        top = lambda k, dets: max(CHk(k)[f"n{n}|{d}"]["above_chance_ap"] for d in dets)
        setR(f"q-ch-n{n}-rbc-beats-fid", str(sum(CHk(k)[f"n{n}|rbc"]["above_chance_ap"] > top(k, FIDV) for k in DS)))
        setR(f"q-ch-n{n}-rbc-beats-sdd", str(sum(CHk(k)[f"n{n}|rbc"]["above_chance_ap"] > top(k, SDDV) for k in DS)))
        setR(f"q-ch-n{n}-cusum-best", str(sum(CHk(k)[f"n{n}|rbc"]["above_chance_ap"] >= top(k, ("rbc_ewma", "rbc_shew")) for k in DS)))
        setR(f"q-r4-n{n}-nsup", str(sum(REP10[DS[k][0]]["hypotheses"][f"R4_n{n}"]["supported"] for k in DS)))
        ds_ = [REP10[DS[k][0]]["hypotheses"][f"R4_n{n}"]["diff"] for k in DS]
        setR(f"q-r4-n{n}-min", s3(min(ds_))); setR(f"q-r4-n{n}-max", s3(max(ds_)))
        setR(f"q-r4-n{n}-minu", f3(min(ds_))); setR(f"q-r4-n{n}-maxu", f3(max(ds_)))
        sq = [CHk(k)[f"n{n}|{d}"]["above_chance_ap"] for k in DS for d in SDDV if d.startswith("sddq")]
        setR(f"q-ch-n{n}-sddq-above-max", s3(max(sq))); setR(f"q-ch-n{n}-sddq-above-min", s3(min(sq)))
        bfd = [CHk(k)[f"n{n}|rbc"]["above_chance_ap"] - top(k, FIDV) for k in DS]
        setR(f"q-ch-n{n}-rbcfid-min", s3(min(bfd))); setR(f"q-ch-n{n}-rbcfid-max", s3(max(bfd)))
        bsd = [CHk(k)[f"n{n}|rbc"]["above_chance_ap"] - top(k, SDDV) for k in DS]
        setR(f"q-ch-n{n}-rbcsdd-min", s3(min(bsd))); setR(f"q-ch-n{n}-rbcsdd-max", s3(max(bsd)))
    # table: R4 and the chart alternatives
    rows = []
    for lab, n in (("R4, $n=4$", "4"), ("R4, $n=1$", "1")):
        row = [lab]
        for k in ("hwk", "hwf", "sk", "sf"):
            h = REP10[DS[k][0]]["hypotheses"][f"R4_n{n}"]
            row.append(cell(h["diff"], h["ci"][0], h["ci"][1], h["supported"]))
        rows.append(row)
        rows.append(["\\quad best spectral version"] + [PRETTY[REP10[DS[k][0]]["hypotheses"][f"R4_n{n}"]["version"]].replace("Spectral drift test, ", "")
                                                        for k in ("hwk", "hwf", "sk", "sf")])
    rows.append("MIDRULE")
    for ch_, lab in (("rbc_ewma", "RBC $-$ EWMA"), ("rbc_shew", "RBC $-$ Shewhart")):
        for n in ("4", "1"):
            row = [f"{lab}, $n={n}$"]
            for k in ("hwk", "hwf", "sk", "sf"):
                c = REP10[DS[k][0]]["chart"][f"n{n}|{ch_}"]
                row.append(f"${s3(c['rbc_minus_chart'])}$ [${s3(c['ci'][0])}$, ${s3(c['ci'][1])}$]")
            rows.append(row)
    save_tex("tab_q_a10", ["Comparison & ibm\\_kingston & ibm\\_fez & FakeKingston & FakeFez \\\\"], rows, "lcccc")
    # table: F1 above the measured chance level (each family in its best version, which favours the competitors)
    rows = []
    groups = [("RBC (proposed)", ["rbc"]), ("RBC statistic, EWMA chart", ["rbc_ewma"]), ("RBC statistic, Shewhart chart", ["rbc_shew"]),
              ("Fidelity $k=1$, CUSUM", ["rf1_cusum", "rf1_cusum_b50"]), ("Fidelity $k=1$, combined", ["rf1_comb", "rf1_comb_b50"]),
              ("Fidelity $k=32$, CUSUM", ["rf32_cusum", "rf32_cusum_b50"]), ("Fidelity $k=32$, combined", ["rf32_comb", "rf32_comb_b50"]),
              ("Spectral test, per qubit", ["sddq16", "sddq32", "sddq50"]), ("Spectral test, register mean", ["sddr16", "sddr32", "sddr50"])]
    for lab, vers in groups:
        r = [lab]
        for k in ("hwk", "hwf", "sk", "sf"):
            for n in ("4", "1"):
                CH = REP10[DS[k][0]]["chance"]
                best = max(vers, key=lambda d: CH[f"n{n}|{d}"]["above_chance_ap"])
                tp_ = max(CH[f"n{n}|{d}"]["above_chance_ap"] for d in Q10DETS)
                v = CH[f"n{n}|{best}"]["above_chance_ap"]
                r.append(("\\textbf{%s}" % s3(v)) if v >= tp_ - 1e-12 else s3(v))
        rows.append(r)
        if lab.startswith("RBC statistic, Shew") or lab.startswith("Fidelity $k=32$, comb"):
            rows.append("MIDRULE")
    r = ["Chance F1 of RBC"]
    for k in ("hwk", "hwf", "sk", "sf"):
        for n in ("4", "1"):
            r.append(f3(REP10[DS[k][0]]["chance"][f"n{n}|rbc"]["chance_f1"]))
    rows += ["MIDRULE", r]
    save_tex("tab_q_chance", ["Detector & \\multicolumn{2}{c}{ibm\\_kingston} & \\multicolumn{2}{c}{ibm\\_fez} & \\multicolumn{2}{c}{FakeKingston} & \\multicolumn{2}{c}{FakeFez} \\\\",
                              " & $n=4$ & $n=1$ & $n=4$ & $n=1$ & $n=4$ & $n=1$ & $n=4$ & $n=1$ \\\\"], rows, "l" + "c" * 8)
    # Part 2: stability over days (only sessions already analysed)
    DAYS = {b: REP10.get(f"days_{b}") for b in ("kingston", "fez")}
    if any(DAYS.values()):
        rows = []
        for b, d in DAYS.items():
            if not d:
                continue
            ss = list(d["sessions"])
            setR(f"q-d1-{b}-nsess", str(len(ss)))
            for s_ in ss:
                setR(f"q-d1-{b}-{s_}-cal", d["sessions"][s_]["calibration_dates"][0][:16])
            for n in ("4", "1"):
                v = d["D1"][f"n{n}"]
                setR(f"q-d1-{b}-n{n}-rate", f"{1000 * v['rate']:.2f}"); setR(f"q-d1-{b}-n{n}-ci", f"[{1000 * v['ci'][0]:.2f}, {1000 * v['ci'][1]:.2f}]")
                setR(f"q-d1-{b}-n{n}-oc", "supported" if v["supported"] else "not supported"); setR(f"q-d1-{b}-n{n}-units", str(v["units"]))
            for det in ("rbc", "rbc_zx", "rf1_cusum_b50", "rf1_comb_b50", "rf32_cusum_b50", "prop", "sddr50", "sddq16"):
                for n in ("4", "1"):
                    v = d["D2"].get(f"n{n}|{det}")
                    if not v:
                        continue
                    b_ = f"q-d2-{b}-n{n}-{kslug(det)}"
                    if v["main_fa_per_1000"] is not None:
                        setR(b_ + "-mainfa", f"{v['main_fa_per_1000']:.2f}")
                    for s_, p in v["per_session"].items():
                        setR(f"{b_}-{s_}-fa", f"{p['fa_per_1000']:.2f}"); setR(f"{b_}-{s_}-nat", f3(p["nat_alarm_share"]))
                    fas = [p["fa_per_1000"] for p in v["per_session"].values()]
                    nats = [p["nat_alarm_share"] for p in v["per_session"].values()]
                    setR(b_ + "-famax", f"{max(fas):.2f}"); setR(b_ + "-natmax", f3(max(nats))); setR(b_ + "-natmin", f3(min(nats)))
                    if n == "4":
                        rows.append([("ibm\\_" + b) if det == "rbc" else "", PRETTY[det].replace("Spectral drift test, ", "Spectral, "),
                                     num(v["main_fa_per_1000"], "{:.2f}")]
                                    + [f"{v['per_session'][s_]['fa_per_1000']:.2f}" if s_ in v["per_session"] else "--" for s_ in ("day1", "day2", "day3")]
                                    + [f3(np.mean(nats))])
            for s_, sh in d["shifts"].items():
                for bb, v in sh.items():
                    setR(f"q-sh-{b}-{s_}-{bb.lower()}-max", f"{v['max_abs_shift']:.3f}"); setR(f"q-sh-{b}-{s_}-{bb.lower()}-z", f"{v['max_abs_z']:.1f}")
                    setR(f"q-sh-{b}-{s_}-{bb.lower()}-n2", str(v["n_regs_beyond_2se"]))
            allsh = [v["max_abs_shift"] for sh in d["shifts"].values() for v in sh.values()]
            setR(f"q-sh-{b}-max", f"{max(allsh):.3f}")
            setR(f"q-sh-{b}-n2", str(sum(v["n_regs_beyond_2se"] for sh in d["shifts"].values() for v in sh.values())))
            setR(f"q-sh-{b}-ntests", str(17 * sum(len(sh) for sh in d["shifts"].values())))
            rows.append("MIDRULE")
        save_tex("tab_q_days", ["Processor & Detector & Main run & Day 1 & Day 2 & Day 3 & Switch alarms \\\\"], rows[:-1], "llccccc")

# A10 note 7 (exploratory): changed registers, D1 without them, alarms after the switch, IBM calibration of the changed qubits
if REP10:
    for b in ("kingston", "fez"):
        x = REP10.get(f"explore_{b}")
        if not x:
            continue
        regs = sorted({r for c in x["changed"].values() for r in c["registers"]})
        qs = sorted({int(q) for c in x["changed"].values() for q in c["qubits"]})
        plist = lambda xs: "none" if not xs else (str(xs[0]) if len(xs) == 1 else ", ".join(str(v) for v in xs[:-1]) + " and " + str(xs[-1]))
        setR(f"q-ex-{b}-nchanged", str(len(regs))); setR(f"q-ex-{b}-regs", plist(regs))
        setR(f"q-ex-{b}-nqubits", str(len(qs)))
        # A10 note 9 (descriptive): changed registers per session, per-register false alarms, switch alarms per session
        for ss, c in x["changed"].items():
            setR(f"q-ex-{b}-{ss}-regs", plist(c["registers"])); setR(f"q-ex-{b}-{ss}-nregs", str(len(c["registers"])))
        fr4 = x["fa_by_reg"].get("n4|rbc", {})
        if fr4:
            accr = {}
            for k_, v in fr4.items():
                ss_, r_ = k_.split("|")
                accr.setdefault(int(r_), []).append(v)
                setR(f"q-ex-{b}-n4-rbc-fa-{ss_}-reg{r_}", f"{v:.1f}")
            for r_, vs in accr.items():
                setR(f"q-ex-{b}-n4-rbc-fa-reg{r_}", f"{np.mean(vs):.1f}")
            over = sorted(r_ for r_, vs in accr.items() if r_ not in regs and np.mean(vs) > 2.0)
            setR(f"q-ex-{b}-n4-rbc-over-unchanged", plist(over)); setR(f"q-ex-{b}-n4-rbc-nover-unchanged", str(len(over)))
            below = sorted(r_ for r_, vs in accr.items() if np.mean(vs) <= 2.0)
            setR(f"q-ex-{b}-n4-rbc-nbelow", str(len(below)))
        for n in ("4", "1"):
            for det in ("rbc", "rf1_cusum_b50", "sddr16"):
                for ss, g in x.get("nat_by_session", {}).get(f"n{n}|{det}", {}).items():
                    for grp, (sh, cnt) in g.items():
                        if sh is not None:
                            setR(f"q-ex-{b}-n{n}-{kslug(det)}-nat-{grp}-{ss}", f3(sh)); setR(f"q-ex-{b}-n{n}-nat-{grp}-{ss}-cnt", str(cnt))
        qrows = []
        for q in qs:
            setR(f"q-ex-{b}-q{q}-reg", str(q // 8))
            flagged = [ss for ss in SESSIONS_ if ss in x["changed"] and str(q) in x["changed"][ss]["max_change"]]
            if flagged:
                best = max(flagged, key=lambda s_: x["changed"][s_]["max_change"][str(q)])
                setR(f"q-ex-{b}-q{q}-dmax", f"{x['changed'][best]['max_change'][str(q)]:.2f}")
                if "max_basis" in x["changed"][best]:
                    setR(f"q-ex-{b}-q{q}-basis", x["changed"][best]["max_basis"][str(q)])
                setR(f"q-ex-{b}-q{q}-sessions", plist([s_.replace("day", "day ") for s_ in flagged]))
                setR(f"q-ex-{b}-q{q}-best", best.replace("day", "day "))
                # table row: physical qubit, register, sessions, basis, largest change, IBM readout error and T2 (main run -> that session)
                pr = x["props"].get(str(q), {})
                mrun = "main" if "main" in pr else ("fez" if "fez" in pr else None)
                def pair(key, fmt):
                    a, c = (pr.get(mrun) or {}).get(key), (pr.get(best) or {}).get(key)
                    return "--" if a is None or c is None else (fmt.format(a) + " $\\rightarrow$ " + fmt.format(c))
                qrows.append((SESSIONS_.index(flagged[0]), q // 8, q,
                              [str(pr.get("physical", "--")), str(q // 8), ", ".join(s_[-1] for s_ in flagged),
                               x["changed"][best].get("max_basis", {}).get(str(q), "--"), f"{x['changed'][best]['max_change'][str(q)]:.3f}",
                               pair("readout_error", "{:.3f}"), pair("t2_us", "{:.0f}")]))
        if qrows:
            save_tex(f"tab_q_changed_{b}", ["Physical qubit & Register & Sessions & Basis & Largest change & Readout error (IBM) & $T_2$ (IBM, \\si{\\micro\\second}) \\\\"],
                     [r_[3] for r_ in sorted(qrows)], "rrcccll")
        for n in ("4", "1"):
            v = x["D1_unchanged"].get(f"n{n}")
            if v:
                setR(f"q-ex-{b}-n{n}-d1u-rate", f"{1000 * v['rate']:.2f}"); setR(f"q-ex-{b}-n{n}-d1u-ci", f"[{1000 * v['ci'][0]:.2f}, {1000 * v['ci'][1]:.2f}]")
            for det in ("rbc", "rf1_cusum_b50", "rf1_comb_b50", "rf32_cusum_b50", "rf32_comb_b50", "sddr16"):
                g = x["nat_by_group"].get(f"n{n}|{det}")
                if not g:
                    continue
                for grp, (sh, cnt) in g.items():
                    if sh is not None:
                        setR(f"q-ex-{b}-n{n}-{kslug(det)}-nat-{grp}", f3(sh)); setR(f"q-ex-{b}-n{n}-nat-{grp}-cnt", str(cnt))
                fr = x["fa_by_reg"].get(f"n{n}|{det}", {})
                ch = [v for k_, v in fr.items() if int(k_.split("|")[1]) in regs]
                un = [v for k_, v in fr.items() if int(k_.split("|")[1]) not in regs]
                if ch:
                    setR(f"q-ex-{b}-n{n}-{kslug(det)}-fa-changed-max", f"{max(ch):.1f}")
                if un:
                    setR(f"q-ex-{b}-n{n}-{kslug(det)}-fa-unchanged-max", f"{max(un):.1f}")
        # the changed qubits: pool frequencies and IBM's published calibration at the main run and the sessions
        for q in qs:
            k_ = str(q)
            last = [ss for ss in SESSIONS_ if ss in x["changed"] and k_ in x["changed"][ss]["x_p1"]]
            if last:
                xp = x["changed"][last[0]]["x_p1"][k_]
                setR(f"q-ex-{b}-q{q}-xp1-main", f"{xp[0]:.3f}"); setR(f"q-ex-{b}-q{q}-xp1-sess", f"{xp[1]:.3f}")
                setR(f"q-ex-{b}-q{q}-sess", last[0].replace("day", "day "))
            pr = x["props"].get(k_)
            if pr:
                setR(f"q-ex-{b}-q{q}-phys", str(pr["physical"]))
                mainrun = "main" if "main" in pr else ("fez" if "fez" in pr else None)
                for run in [mainrun] + [ss for ss in SESSIONS_ if ss in pr]:
                    if run is None or not isinstance(pr.get(run), dict):
                        continue
                    lab = "main" if run == mainrun else run
                    d = pr[run]
                    if d.get("readout_error") is not None:
                        setR(f"q-ex-{b}-q{q}-{lab}-ro", f"{d['readout_error']:.3f}")
                    if d.get("t2_us") is not None:
                        setR(f"q-ex-{b}-q{q}-{lab}-t2", f"{d['t2_us']:.0f}")
                    if d.get("t1_us") is not None:
                        setR(f"q-ex-{b}-q{q}-{lab}-t1", f"{d['t1_us']:.0f}")

# ===================================================================== numbers file
with open(os.path.join(OUT, "numbers_q.tex"), "w", encoding="utf-8") as f:
    f.write("%% generated by scripts/aggregate_a8_sections.py from results/a8; do not edit\n")
    for k_ in sorted(NUM):
        f.write("\\setR{%s}{%s}\n" % (k_, texminus(NUM[k_])))
print(f"{len(NUM)} macros, tables in {os.path.join(OUT, 'tables')}")

# ===================================================================== figures
try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except Exception as ex:
    print("no matplotlib, figures skipped:", ex)
    sys.exit(0)

plt.rcParams.update({"font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6, "axes.grid": True,
                     "grid.color": "#e6e6e3", "grid.linewidth": 0.5, "legend.frameon": False, "pdf.fonttype": 42, "lines.linewidth": 2.0})
SER = {"rbc": ("#2a78d6", "o", "-"), "fid1": ("#eb6834", "s", "--"), "prop": ("#1baf7a", "^", "-."), "fid32": ("#eda100", "D", ":"),
       "rbczx": ("#e87ba4", "v", (0, (5, 1))), "sdd": ("#e87ba4", "v", (0, (5, 1)))}
INK, MUTED = "#0b0b0b", "#52514e"


def fig_f1(k, fname):
    fig, axs = plt.subplots(2, 3, figsize=(7.2, 4.4), sharey=True)
    for i, n in enumerate(("4", "1")):
        dets = [("rbc", "rbc", "RBC (proposed)"), (best_fid(k, n, "rf1_cusum"), "fid1", "Fidelity $k=1$, CUSUM"),
                (best_fid(k, n, "rf32_cusum"), "fid32", "Fidelity $k=32$, CUSUM"), ("prop", "prop", "Combined rule (A8)")]
        if REP10:
            dets.append(("SDD:" + REP10[DS[k][0]]["hypotheses"][f"R4_n{n}"]["version"], "sdd", "Spectral drift test (best version)"))
        for j, fam in enumerate("APD"):
            ax = axs[i, j]
            cfgs = [f"{fam}{s}" for s in (2, 4, 8, 16)]
            for det, ser, lab in dets:
                col, mk, ls = SER[ser]
                src_, det_ = (RUNS10[k], det[4:]) if det.startswith("SDD:") else (RUNS[k], det)
                m, lo, hi_ = zip(*[mean_ci(seed_f1(src_, n, det_, c)) for c in cfgs])
                x = np.arange(4)
                ax.fill_between(x, lo, hi_, color=col, alpha=0.15, linewidth=0)
                ax.plot(x, m, color=col, marker=mk, ms=5, ls=ls, label=lab)
            ax.set_xticks(range(4)); ax.set_xticklabels([f"{s}{'%' if fam == 'D' else chr(176)}" for s in (2, 4, 8, 16)])
            ax.set_ylim(0, 1.02)
            if i == 0:
                ax.set_title({"A": "Amplitude faults", "P": "Phase faults", "D": "Idle-delay faults"}[fam], fontsize=9, color=INK)
            if j == 0:
                ax.set_ylabel(f"Event F1 ($n={n}$)")
            if i == 1:
                ax.set_xlabel("Fault size")
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=3 if len(h) > 4 else 4, bbox_to_anchor=(0.5, -0.01), fontsize=7.5)
    fig.tight_layout(rect=(0, 0.11 if len(h) > 4 else 0.06, 1, 1))
    fig.savefig(os.path.join(OUT, "figures", fname)); plt.close(fig)


fig_f1("hwk", "fig_q_f1_kingston.pdf")
fig_f1("sk", "fig_q_f1_fakekingston.pdf")

# mechanism: change of the signed readout per basis against fault size, ibm_kingston, with the ideal first- and second-order curves
fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.6), sharey=False)
bser = {"Z": ("#2a78d6", "o", "-"), "Y": ("#eb6834", "s", "--"), "X": ("#1baf7a", "^", "-.")}
for j, fam in enumerate("APD"):
    ax = axs[j]
    sizes = [0, 2, 4, 8, 16]
    for b, (col, mk, ls) in bser.items():
        ic = 1 - 2 * POOL["kingston"][f"IC_{b}"]
        v = [0.0] + [abs((1 - 2 * POOL["kingston"][f"{fam}{s}_{b}"]) - ic) for s in sizes[1:]]
        ax.plot(range(5), v, color=col, marker=mk, ms=5, ls=ls, label=f"{b} basis")
    if fam in "AP":
        eps = np.radians(np.array(sizes, float))
        ax.plot(range(5), np.sin(eps), color=MUTED, lw=0.9, ls=":", label="ideal $\\sin\\epsilon$")
        ax.plot(range(5), 1 - np.cos(eps), color=MUTED, lw=0.9, ls=(0, (1, 3)), label="ideal $1-\\cos\\epsilon$")
    ax.set_xticks(range(5)); ax.set_xticklabels([f"{s}{'%' if fam == 'D' else chr(176)}" for s in sizes])
    ax.set_title({"A": "Amplitude faults", "P": "Phase faults", "D": "Idle-delay faults"}[fam], fontsize=9)
    ax.set_xlabel("Fault size")
    if j == 0:
        ax.set_ylabel("|change of mean signed readout|")
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=5, bbox_to_anchor=(0.5, -0.02))
fig.tight_layout(rect=(0, 0.1, 1, 1))
fig.savefig(os.path.join(OUT, "figures", "fig_q_response.pdf")); plt.close(fig)

# delays (ibm_kingston, n = 4)
fig, ax = plt.subplots(figsize=(7.2, 2.9))
cfgs = ["A4", "A8", "P4", "P8"]
dets = [("rbc", "rbc", "RBC"), (best_fid("hwk", "4", "rf1_cusum"), "fid1", "Fidelity $k=1$"), ("prop", "prop", "Combined (A8)")]
pos = 0
ticks = []
for c in cfgs:
    for i, (det, ser, lab) in enumerate(dets):
        d = PC[("hwk", "4", det, c, "all")]["delays"]
        bp = ax.boxplot([d if d else [np.nan]], positions=[pos], widths=0.6, patch_artist=True, showfliers=False,
                        medianprops=dict(color=INK, lw=1.2))
        for b_ in bp["boxes"]:
            b_.set(facecolor=SER[ser][0], alpha=0.8, edgecolor=INK, lw=0.5)
        ax.text(pos, -180, f"{len(d)}", ha="center", va="top", fontsize=6.5, color=MUTED)
        pos += 1
    ticks.append(pos - 2); pos += 1
ax.set_xticks(ticks); ax.set_xticklabels([("Amplitude " if c[0] == "A" else "Phase ") + f"{c[1:]}{chr(176)}" for c in cfgs])
ax.set_ylabel("Delay (shots)"); ax.set_ylim(-260, 3700)
from matplotlib.patches import Patch
fig.legend(handles=[Patch(facecolor=SER[s][0], edgecolor=INK, label=l) for _, s, l in dets], loc="lower center", ncol=3,
           bbox_to_anchor=(0.5, -0.01))
fig.tight_layout(rect=(0, 0.09, 1, 1)); fig.savefig(os.path.join(OUT, "figures", "fig_q_delay.pdf")); plt.close(fig)

# diagnosis accuracy of RBC (hardware), chance 1/3
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.4), sharey=True)
for j, n in enumerate(("4", "1")):
    ax = axs[j]
    cf = [c for c in FAULTS if ("hwk", n, "rbc", c, "all") in PC]
    v = [PC[("hwk", n, "rbc", c, "all")]["diag"] or 0 for c in cf]
    cols = ["#2a78d6" if c[0] == "A" else "#eb6834" if c[0] == "P" else "#1baf7a" for c in cf]
    ax.bar(range(len(cf)), v, color=cols, width=0.75, edgecolor="white", linewidth=1)
    ax.axhline(1 / 3, color=MUTED, lw=0.9, ls="--")
    ax.text(-0.45, 1 / 3 + 0.02, "chance", ha="left", fontsize=7, color=MUTED)
    ax.set_xticks(range(len(cf))); ax.set_xticklabels(cf, rotation=90, fontsize=7)
    ax.set_title(f"ibm\\_kingston, $n={n}$".replace("\\_", "_"), fontsize=9); ax.set_ylim(0, 1.05)
    if j == 0:
        ax.set_ylabel("Fault type correct at first alarm")
fig.legend(handles=[Patch(facecolor=c, label=l) for c, l in (("#2a78d6", "Amplitude (Z)"), ("#eb6834", "Phase (Y)"), ("#1baf7a", "Idle delay (X)"))],
           loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.02))
fig.tight_layout(rect=(0, 0.08, 1, 1)); fig.savefig(os.path.join(OUT, "figures", "fig_q_diag.pdf")); plt.close(fig)

# Amendment A10 figures: F1 above the measured chance level, and false alarms over the stability sessions
if REP10:
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.8), sharey=True)
    fams = [("RBC (proposed)", "#2a78d6", lambda CH, n: CH[f"n{n}|rbc"]["above_chance_ap"]),
            ("best fidelity detector", "#eb6834", lambda CH, n: max(CH[f"n{n}|{d}"]["above_chance_ap"] for d in FIDV)),
            ("best spectral drift test", "#e87ba4", lambda CH, n: max(CH[f"n{n}|{d}"]["above_chance_ap"] for d in SDDV)),
            ("RBC statistic, EWMA chart", "#1baf7a", lambda CH, n: CH[f"n{n}|rbc_ewma"]["above_chance_ap"])]
    keys = ("hwk", "hwf", "sk", "sf")
    for j, n in enumerate(("4", "1")):
        ax = axs[j]
        for i, (lab, col, fn) in enumerate(fams):
            v = [fn(REP10[DS[k][0]]["chance"], n) for k in keys]
            ax.bar(np.arange(4) + (i - 1.5) * 0.2, v, width=0.18, color=col, edgecolor="white", linewidth=0.8, label=lab)
        ax.axhline(0, color=INK, lw=0.6)
        ax.set_xticks(range(4)); ax.set_xticklabels(["ibm_kingston", "ibm_fez", "FakeKingston", "FakeFez"], fontsize=7.5)
        ax.set_title(f"{3 * int(n)} shots per window ($n={n}$)", fontsize=9)
        if j == 0:
            ax.set_ylabel("F1 above chance (A, P faults)")
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.02), fontsize=7.5)
    fig.tight_layout(rect=(0, 0.08, 1, 1)); fig.savefig(os.path.join(OUT, "figures", "fig_q_chance.pdf")); plt.close(fig)
    DAYS = {b: REP10.get(f"days_{b}") for b in ("kingston", "fez")}
    if any(DAYS.values()):
        fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.7), sharey=False)  # own scale per processor, so no line leaves the axes
        lines = [("rbc", "4", "#2a78d6", "o", "-", "RBC, $n=4$"), ("rbc", "1", "#2a78d6", "o", ":", "RBC, $n=1$"),
                 ("rf1_cusum_b50", "4", "#eb6834", "s", "-", "Fidelity $k=1$, CUSUM, $n=4$"), ("rf1_cusum_b50", "1", "#eb6834", "s", ":", "Fidelity $k=1$, CUSUM, $n=1$")]
        for j, b in enumerate(("kingston", "fez")):
            ax = axs[j]
            d = DAYS[b]
            ax.axhline(1.0, color=MUTED, lw=0.8, ls="--"); ax.axhline(2.0, color=MUTED, lw=0.8, ls=":")
            ax.text(0.02, 1.04, "design rate", fontsize=6.8, color=MUTED, transform=ax.get_yaxis_transform())
            ax.text(0.02, 2.04, "D1 limit", fontsize=6.8, color=MUTED, transform=ax.get_yaxis_transform())
            ymax = 2.6
            if d:
                ss = [s_ for s_ in ("day1", "day2", "day3") if s_ in d["sessions"]]
                for det, n, col, mk, ls, lab in lines:
                    v = d["D2"][f"n{n}|{det}"]
                    y = [v["main_fa_per_1000"]] + [v["per_session"][s_]["fa_per_1000"] for s_ in ss]
                    ax.plot(range(len(y)), y, color=col, marker=mk, ms=5, ls=ls, label=lab)
                    ymax = max(ymax, 1.1 * max(y))
                ax.set_xticks(range(len(ss) + 1)); ax.set_xticklabels(["main run"] + [s_.replace("day", "day ") for s_ in ss])
            ax.set_title("ibm_" + b, fontsize=9); ax.set_ylim(0, ymax)
            ax.set_ylabel("False alarms per 1,000 windows" if j == 0 else "")
        h, l = axs[0].get_legend_handles_labels()
        fig.legend(h, l, loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.02), fontsize=7.2)
        fig.tight_layout(rect=(0, 0.09, 1, 1)); fig.savefig(os.path.join(OUT, "figures", "fig_q_days.pdf")); plt.close(fig)

    # exploratory (A10 note 7): false alarms per register on the sessions, and alarms after the switch, ibm_fez
    xf = REP10.get("explore_fez")
    if xf and xf["fa_by_reg"]:
        regs = sorted({r for c in xf["changed"].values() for r in c["registers"]})
        fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.7), gridspec_kw={"width_ratios": [1.6, 1]})
        ax = axs[0]
        fr = xf["fa_by_reg"]["n4|rbc"]
        acc = {}
        for k_, v in fr.items():
            acc.setdefault(int(k_.split("|")[1]), []).append(v)
        rr = sorted(acc)
        ax.bar(range(len(rr)), [np.mean(acc[r]) for r in rr], color=["#eb6834" if r in regs else "#2a78d6" for r in rr], width=0.75,
               edgecolor="white", linewidth=0.8)
        ax.axhline(1.0, color=MUTED, lw=0.8, ls="--"); ax.axhline(2.0, color=MUTED, lw=0.8, ls=":")
        ax.set_xticks(range(len(rr))); ax.set_xticklabels([str(r) for r in rr], fontsize=7)
        ax.set_xlabel("Register (as test register)"); ax.set_ylabel("RBC false alarms per 1,000 windows")
        ax.set_title("Change-free session streams, $n=4$", fontsize=9)
        ax = axs[1]
        dets = [("rbc", "RBC"), ("rf1_cusum_b50", "Fidelity" + chr(10) + "$k=1$"), ("sddr16", "Spectral," + chr(10) + "reg. mean")]
        for i, (det, lab) in enumerate(dets):
            g = xf["nat_by_group"].get(f"n4|{det}")
            if not g:
                continue
            for j, grp in enumerate(("changed", "unchanged")):
                v = g[grp][0]
                if v is not None:
                    ax.bar(i + (j - 0.5) * 0.36, v, width=0.34, color="#eb6834" if grp == "changed" else "#2a78d6", edgecolor="white",
                           label=(f"{grp} registers" if i == 0 else None))
        ax.set_xticks(range(len(dets))); ax.set_xticklabels([l for _, l in dets], fontsize=7.2); ax.set_ylim(0, 1.05)
        ax.set_ylabel("Share of streams with an alarm"); ax.set_title("After the switch to session shots", fontsize=9)
        h, l = ax.get_legend_handles_labels()
        fig.legend(h, l, loc="lower center", ncol=2, bbox_to_anchor=(0.5, -0.02), fontsize=7.5)
        fig.tight_layout(rect=(0, 0.08, 1, 1)); fig.savefig(os.path.join(OUT, "figures", "fig_q_natural.pdf")); plt.close(fig)

# pipeline schematic
fig, ax = plt.subplots(figsize=(7.2, 2.7)); ax.set_axis_off(); ax.set_xlim(0, 100); ax.set_ylim(0, 36)
boxes = [(0.5, "Phase 1\nProbe and readout", "$R_Y(\\pi/2)$ on every qubit\nof an 8-qubit register,\n$n$ shots in each of $Z$, $Y$, $X$", "#dce9f9"),
         (34.5, "Phase 2\nRegister statistic", "signed means $m_Z$, $m_Y$, $m_X$,\ncentred on $B$ warm-up windows,\nstandardised", "#fde3d6"),
         (68.5, "Phase 3\nBasis CUSUMs", "six one-sided CUSUMs,\none threshold $h$ for $\\alpha$,\nalarm and fault type", "#d8f2e7")]
for x, t, s, c in boxes:
    ax.add_patch(plt.Rectangle((x, 6), 31, 25, facecolor=c, edgecolor=INK, lw=0.7))
    ax.text(x + 15.5, 26.3, t, ha="center", va="center", fontsize=8.4, weight="bold", color=INK, linespacing=1.3)
    ax.text(x + 15.5, 14.0, s, ha="center", va="center", fontsize=7.4, color=INK, linespacing=1.45)
for x in (31.5, 65.5):
    ax.annotate("", xy=(x + 3, 18.5), xytext=(x, 18.5), arrowprops=dict(arrowstyle="-|>", color=INK, lw=1))
ax.text(50, 2.0, "One window is $3n$ shots. All CUSUMs are reset after an alarm. The threshold is set on change-free streams of validation registers.",
        ha="center", fontsize=7.2, color=MUTED)
fig.savefig(os.path.join(OUT, "figures", "fig_q_pipeline.pdf"), bbox_inches="tight"); plt.close(fig)
print("figures written")
