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
