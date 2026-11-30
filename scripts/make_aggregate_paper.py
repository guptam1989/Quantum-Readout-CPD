"""Builds aggregate_paper.py from aggregate_a6.py: same A6 computations, plus the A7 (post hoc) analyses for the Elsevier revision.
python make_aggregate_paper.py   (run from the project root)"""
import re

src = open("aggregate_a6.py", encoding="utf-8").read()


def rep(a, b, count=1):
    global src
    assert a in src, a[:80]
    src = src.replace(a, b, count)


rep('"""NumPy/SciPy/Matplotlib aggregation for Amendment A6 -> results/a6_report/ and paper/ (tables, figures, numbers.tex).',
    '"""Master aggregation for the Elsevier revision (generated from aggregate_a6.py by scripts/make_aggregate_paper.py).\n'
    'A6 computations are unchanged; A7 (post hoc, reviewer-driven) analyses are added. Output: results/paper_report/ and paper_eswa/.')
rep('OUT = os.path.join(ROOT, "results", "a6_report")\nPAPER = os.path.join(ROOT, "paper")',
    'OUT = os.path.join(ROOT, "results", "paper_report")\nPAPER = os.path.join(ROOT, "paper_eswa")')
# new method labels
rep('       ("Trained QAE L=1, 1 shot", "QAE L=1 shots=1")]',
    '       ("Trained QAE L=1, 1 shot", "QAE L=1 shots=1"),\n'
    '       ("BOCPD (m=3, as registered)", "BOCPD"), ("BOCPD (m=20)", "BOCPD m=20"), ("RuLSIF", "RuLSIF"), ("LSTM autoencoder", "LSTM-AE"), ("SSA-AN-AE (earlier design)", "SSA-AN-AE"),\n'
    '       ("Spectral QAE (optimal), exact", "Spectral QAE"), ("Spectral QAE (optimal), 16 shots", "Spectral QAE shots=16"),\n'
    '       ("Exact Z+X, inflated covariance (1+1)", "Classical ZX Combined inflated n=1+1"), ("Exact Z+X, inflated covariance (8+8)", "Classical ZX Combined inflated n=8+8"),\n'
    '       ("Tuned QAE, exact", "QAE tuned"), ("Tuned QAE, 1,024 shots", "QAE tuned shots=1024"), ("Tuned QAE, 16 shots", "QAE tuned shots=16")]')
# minus signs and readable math in LaTeX tables
rep('def save_tex(name, rows, cols, colfmt=None, bold=None):',
    'def texnum(s):\n'
    '    """typographic minus for negative numbers (not inside exponents or words)."""\n'
    '    return re.sub(r"(?<![\\w{$\\\\^])-(?=\\d)", "$-$", str(s))\n\n\n'
    'TEXLAB = [(" T2", " $T^2$"), ("L=1", "$L=1$"), ("h=1", "$h=1$"), ("h=2", "$h=2$")]\n\n\n'
    'def texcell(s):\n'
    '    s = texnum(tex_escape(s))\n'
    '    for a, b in TEXLAB:\n'
    '        s = s.replace(a, b)\n'
    '    return s\n\n\n'
    'def save_tex(name, rows, cols, colfmt=None, bold=None):')
rep('            v = tex_escape(r.get(c, "--"))', '            v = texcell(r.get(c, "--"))')
rep('    L = ["\\\\begin{tabular}{%s}" % colfmt, "\\\\toprule", " & ".join(tex_escape(c) for c in cols) + " \\\\\\\\", "\\\\midrule"]',
    '    L = ["\\\\begin{tabular}{%s}" % colfmt, "\\\\toprule", " & ".join(texcell(c) for c in cols) + " \\\\\\\\", "\\\\midrule"]')
# load A7 results (noise7 names that coincide with A6 names get a suffix, so that the pre-registered C4 stays on seeds 0-4)
rep('DS_ALL = [d for d in REAL if d in R and PB in R[d]] + (["synthetic"] if "synthetic" in R else [])',
    'META7, NU, HW, HWSIM, HWX = {}, {}, [], [], []\n'
    'A6NAMES = lambda nm: (nm.startswith("ZX-") and "[" in nm and "contraction" not in nm) or (nm.startswith("QAE L=1") and "[brisbane]" in nm)\n'
    'for f in sorted(glob.glob(os.path.join(ROOT, "results", "a7", "*_fold0_*.json"))):\n'
    '    j = json.load(open(f))\n'
    '    if j["task"].startswith("hw7"):\n'
    '        (HW if j["task"] == "hw7" else HWSIM if j["task"] == "hw7sim" else\n'
    '         HWX if re.fullmatch(r"hw7x_[a-z]+", j["task"]) and j["hardware"].get("mode") == "real" else []).append(j)\n'
    '        continue\n'
    '    for nm, m in j["models"].items():\n'
    '        add(R, j["dataset"], j["B"], nm + " {A7}" if (j["task"] == "noise7" and A6NAMES(nm)) else nm, m, j["seed"])\n'
    '    META7.setdefault((j["dataset"], j["task"]), []).append(j)\n'
    '    if j.get("n_units"):\n'
    '        NU.setdefault(j["dataset"], []).append(j["n_units"])\n'
    'DS_ALL = [d for d in REAL if d in R and PB in R[d]] + (["synthetic"] if "synthetic" in R else [])')
# cross table, compact tables, natural, Friedman: distinct methods incl. the new baselines
rep('CROSS = ["ZX-Combined n=1+1", "ZX-Combined n=8+8", "ZX-MEWMA multi n=1+1", "ZX-T2->CUSUM n=1+1", "Z-MEWMA multi n=1", "Classical two-moment Combined",\n'
    '         "Classical MEWMA multi", "Classical T2->CUSUM", "AE h=1", "QAE L=1", "QAE L=1 shots=16", "QAE L=1 shots=1"]',
    'CROSS = ["ZX-Combined n=1+1", "ZX-Combined n=8+8", "ZX-MEWMA multi n=1+1", "ZX-T2->CUSUM n=1+1", "Z-MEWMA multi n=1", "Classical two-moment Combined",\n'
    '         "Classical Combined", "Classical MEWMA multi", "Classical T2->CUSUM", "Mahalanobis", "AE h=1", "AE h=2", "SSA-AN-AE", "LSTM-AE", "BOCPD", "BOCPD m=20", "RuLSIF",\n'
    '         "QAE L=1", "QAE L=1 shots=16", "QAE L=1 shots=1", "QAE tuned", "Spectral QAE"]\n'
    'NOCEIL = [d for d in REAL if d not in ("har70plus", "cwru")]')
rep('    r["Mean (real)"] = fmt3(np.mean(vals)) if len(vals) == len([d for d in REAL if d in DS_ALL]) and vals else "--"\n',
    '    r["Mean (real)"] = fmt3(np.mean(vals)) if len(vals) == len([d for d in REAL if d in DS_ALL]) and vals else "--"\n'
    '    v7 = [SUM[(ds, nm)]["f1"] for ds in NOCEIL if (ds, nm) in SUM]\n'
    '    r["Mean excl. ceiling"] = fmt3(np.mean(v7)) if len(v7) == len(NOCEIL) else "--"\n')
rep('ccols = ["Method"] + [NAME[d] for d in DS_ALL] + ["Mean (real)"]', 'ccols = ["Method"] + [NAME[d] for d in DS_ALL] + ["Mean (real)", "Mean excl. ceiling"]')
rep('    if r["Mean (real)"] != "--":\n        setR(f"mean-{kslug(r[\'_key\'])}", r["Mean (real)"])',
    '    if r["Mean (real)"] != "--":\n        setR(f"mean-{kslug(r[\'_key\'])}", r["Mean (real)"])\n'
    '    if r["Mean excl. ceiling"] != "--":\n        setR(f"meannc-{kslug(r[\'_key\'])}", r["Mean excl. ceiling"])')
rep('COMPACT = ["ZX-Combined n=1+1", "ZX-Combined n=8+8", "ZX-MEWMA multi n=1+1", "ZX-T2->CUSUM n=1+1", "Classical two-moment Combined", "Classical T2->CUSUM",\n'
    '           "AE h=1", "QAE L=1", "QAE L=1 shots=16"]',
    'COMPACT = ["ZX-Combined n=1+1", "ZX-Combined n=8+8", "ZX-MEWMA multi n=1+1", "ZX-T2->CUSUM n=1+1", "Classical two-moment Combined",\n'
    '           "AE h=1", "SSA-AN-AE", "LSTM-AE", "BOCPD m=20", "QAE L=1", "QAE tuned", "Spectral QAE"]')
rep('NATM = ["ZX-Combined n=1+1", "ZX-Combined n=8+8", "ZX-MEWMA multi n=8+8", "ZX-T2->CUSUM n=8+8", "Classical two-moment Combined", "Classical T2->CUSUM", "AE h=1", "QAE L=1"]',
    'NATM = ["ZX-Combined n=1+1", "ZX-Combined n=8+8", "ZX-MEWMA multi n=8+8", "ZX-T2->CUSUM n=8+8", "Classical two-moment Combined", "Classical T2->CUSUM", "AE h=1",\n'
    '        "SSA-AN-AE", "LSTM-AE", "BOCPD m=20", "QAE L=1"]')
rep('CD_M = ["ZX-Combined n=1+1", "ZX-Combined n=8+8", "ZX-MEWMA multi n=8+8", "ZX-T2->CUSUM n=1+1", "Z-MEWMA multi n=1", "Classical two-moment Combined",\n'
    '        "Classical T2->CUSUM", "AE h=1", "QAE L=1", "QAE L=1 shots=16"]\n'
    'Q05 = {2: 1.960, 3: 2.343, 4: 2.569, 5: 2.728, 6: 2.850, 7: 2.949, 8: 3.031, 9: 3.102, 10: 3.164}',
    'CD_M = ["ZX-Combined n=8+8", "Classical two-moment Combined", "Classical MEWMA multi", "Classical T2->CUSUM", "Mahalanobis", "AE h=1", "SSA-AN-AE",\n'
    '        "LSTM-AE", "BOCPD m=20", "RuLSIF", "QAE L=1", "Spectral QAE"]          # one configuration per distinct method\n'
    'Q05 = {2: 1.960, 3: 2.343, 4: 2.569, 5: 2.728, 6: 2.850, 7: 2.949, 8: 3.031, 9: 3.102, 10: 3.164, 11: 3.219, 12: 3.268}')
rep('    rrows = [{"Method": LAB[m], "Mean rank": f"{a:.2f}", "Mean F1": fmt3(M[:, i].mean())} for i, (m, a) in sorted(enumerate(zip(CD_M, avg)), key=lambda t: t[1][1])]\n'
    '    save("table_ranks", rrows, ["Method", "Mean rank", "Mean F1"])\n'
    '    save_tex("tab_ranks", rrows, ["Method", "Mean rank", "Mean F1"], "lcc")',
    '    # pairwise Wilcoxon over datasets against the proposed rule, Holm-adjusted (Benavoli et al. 2016)\n'
    '    ip = CD_M.index("ZX-Combined n=8+8")\n'
    '    praw = {m: (stats.wilcoxon(M[:, ip] - M[:, i]).pvalue if np.any(M[:, ip] != M[:, i]) else 1.0) for i, m in enumerate(CD_M) if i != ip}\n'
    '    order_p = sorted(praw, key=lambda m: praw[m]); padj, run = {}, 0.0\n'
    '    for r_, m in enumerate(order_p):\n'
    '        run = max(run, min(1.0, (len(order_p) - r_) * praw[m])); padj[m] = run\n'
    '    for m in praw:\n'
    '        setR(f"wxh-{kslug(m)}", ptex(padj[m]))\n'
    '    setR("wxh-min", ptex(min(padj.values()))); setR("cd-nmethods", str(len(CD_M)))\n'
    '    rrows = [{"Method": LAB[m], "Mean rank": f"{a:.2f}", "Mean F1": fmt3(M[:, i].mean()), "Holm $p$ vs proposed": (ptex(padj[m]) if m in padj else "--")}\n'
    '             for i, (m, a) in sorted(enumerate(zip(CD_M, avg)), key=lambda t: t[1][1])]\n'
    '    save("table_ranks", rrows, ["Method", "Mean rank", "Mean F1", "Holm $p$ vs proposed"])\n'
    '    save_tex("tab_ranks", rrows, ["Method", "Mean rank", "Mean F1", "Holm $p$ vs proposed"], "lccc")')
rep('        quantum = CD_M[idx].startswith(("ZX", "Z-", "QAE"))', '        quantum = CD_M[idx].startswith(("ZX", "Z-", "QAE", "Spectral"))')
# remove the sn-jnl abbreviation pass (elsarticle can scale tables)
i0 = src.index("# ---------------------------------------------------------------- compact labels for the journal tables only")
i1 = src.index('print(open(os.path.join(OUT, "completeness.md")).read())')
src = src[:i0] + src[i1:]
# numbers.tex with typographic minus
rep('        f.write("\\\\setR{%s}{%s}\\n" % (k, str(NUM[k]).replace("%", "\\\\%")))',
    '        f.write("\\\\setR{%s}{%s}\\n" % (k, texnum(str(NUM[k]).replace("%", "\\\\%"))))')
rep('    f.write("% generated by aggregate_a6.py from results/ -- do not edit\\n")', '    f.write("% generated by aggregate_paper.py from results/ -- do not edit\\n")')
# A7 sections before the dataset summary
a7 = open("scripts/aggregate_a7_sections.py", encoding="utf-8").read()
rep("# ---------------------------------------------------------------- dataset summary + run metadata", a7 + "\n# ---------------------------------------------------------------- dataset summary + run metadata")
open("aggregate_paper.py", "w", encoding="utf-8").write(src)
print("aggregate_paper.py written", len(src.splitlines()), "lines")
