"""Amendment A10 analysis: hypothesis R4 (register basis CUSUM against the spectral drift detector of Proctor et al.), the chart alternatives,
the chance reference (A10 implementation note 2), and Part 2 (D1 calibration over days, D2 recalibration between sessions).
Reads the A8, A9 and A10 files of the same seeds (qsim8/9/10_<model>_seed*, qhw8/9/10_<backend>_seed*), merged per seed, and the session files
drift10_<backend>_<session>_seed* with the pools; writes results/a8/a10_report.json.
python -I scripts/analyse_a10.py
"""
import os, sys, json, glob
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyse_a8 as A8
import analyse_a9 as A9

Q = A8.Q
RES8 = A8.RES8
AP = A8.AP
SESSIONS = ("day1", "day2", "day3")
D1_LIMIT = 2e-3


def _strip(m):
    """a detector record without the null configuration (A10 note 4), for the reproduction check."""
    m = json.loads(json.dumps(m))
    m.get("events", {}).pop("IC", None)
    return json.dumps(m, sort_keys=True)


def load3(p8, p9, p10):
    """seed -> A8 file with the A9 and A10 detectors merged in. Reproduction check: rbc and the reference fidelity detectors of the A10 file
    equal their A9/A8 records (apart from the added null configuration); the A10 records (with the null configuration) are kept."""
    runs, check9 = A9.load_pair(p8, p9)
    r10 = A8.load(p10)
    check = {"seeds": 0, "identical": 0, "ref_records": 0, "ref_identical": 0, "a9_check": check9}
    for s in sorted(set(runs) & set(r10)):
        for n, b in r10[s]["budgets"].items():
            m = runs[s]["budgets"][n]["models"]
            check["seeds"] += 1
            check["identical"] += int(_strip(m["rbc"]) == _strip(b["models"]["rbc"]))
            for d in Q.DETS10_REF:
                if d in b["models"] and d in m:
                    check["ref_records"] += 1
                    check["ref_identical"] += int(_strip(m[d]) == _strip(b["models"][d]))
            for d, v in b["models"].items():
                m[d] = v
    runs = {s: j for s, j in runs.items() if s in r10}
    check["missing_a10"] = sorted(set(A8.load(p8)) - set(r10))
    return runs, check


def analyse(runs, label, check):
    rep = {"label": label, "seeds": len(runs), "reproduction_check": check, "hypotheses": {}, "version_choice": {}, "chart": {},
           "per_config": {}, "free_fa_per_1000": {}, "chance": {}, "diagnosis": {}}
    if not runs:
        return rep
    some = runs[min(runs)]
    for n in (4, 1):
        mods = some["budgets"][str(n)]["models"]
        if "sddq16" not in mods:
            continue
        cfgs = [c for c in Q.FAULTS if c in mods["rbc"]["events"]]
        ap = [c for c in AP if c in cfgs]
        base = A8.cells(runs, n, "rbc", ap)
        means = {v: float(A8.cells(runs, n, v, ap).mean()) for v in Q.SDD_VERSIONS}
        best = max(Q.SDD_VERSIONS, key=lambda v: means[v])
        rep["version_choice"][f"n{n}"] = {"chosen": best, "mean_f1_ap": means, "rbc_mean_f1_ap": float(base.mean())}
        m, lo, hi = A8.boot(base - A8.cells(runs, n, best, ap))
        rep["hypotheses"][f"R4_n{n}"] = {"version": best, "diff": m, "ci": [lo, hi], "cells": int(len(base)), "supported": lo > 0}
        for v in Q.SDD_VERSIONS:
            m, lo, hi = A8.boot(base - A8.cells(runs, n, v, ap))
            rep["version_choice"][f"n{n}"].setdefault("diff_each", {})[v] = {"diff": m, "ci": [lo, hi]}
        for ch in ("rbc_ewma", "rbc_shew"):
            m, lo, hi = A8.boot(base - A8.cells(runs, n, ch, ap))
            rep["chart"][f"n{n}|{ch}"] = {"rbc_minus_chart": m, "ci": [lo, hi], "chart_mean_f1_ap": float(A8.cells(runs, n, ch, ap).mean())}
        dets = [d for d in mods if d != "oracle"]
        for det in dets + (["oracle"] if "oracle" in mods else []):
            for c in cfgs:
                for kind in ("all", "single"):
                    if kind in mods[det].get("events", {}).get(c, {}):
                        s = A8.summary(runs, n, det, c, kind)
                        if s and (det in Q.DETS10 or kind == "all"):
                            rep["per_config"][f"n{n}|{det}|{c}|{kind}"] = s
            if det == "oracle":
                continue
            rep["free_fa_per_1000"][f"n{n}|{det}"] = A8.free_fa(runs, n, det)
            if "IC" in mods[det].get("events", {}):                       # empirical chance level (A10 notes 2 and 4)
                nul = A8.summary(runs, n, det, "IC")
                f = A8.cells(runs, n, det, ap)
                rep["chance"][f"n{n}|{det}"] = {"chance_f1": nul["f1"], "null_alarm_share": nul["det_rate"], "mean_f1_ap": float(f.mean()),
                                                "above_chance_ap": float(f.mean() - nul["f1"])}
        for det in ("rbc",) + tuple(d for d in Q.DETS10 if d != "rbc"):
            acc = A9.diag_cells(runs, n, det, ap)
            if len(acc):
                m, lo, hi = A8.boot(acc)
                rep["diagnosis"][f"n{n}|{det}"] = {"accuracy": m, "ci": [lo, hi], "cells": int(len(acc))}
    return rep


def sessions(backend):
    """Part 2: D1 (registered) and D2 (reported without criterion) for one backend."""
    out = {"sessions": {}, "D1": {}, "D2": {}, "shifts": {}}
    files = {ss: A8.load(f"drift10_{backend}_{ss}_seed*.json") for ss in SESSIONS}
    files = {ss: f for ss, f in files.items() if f}
    if not files:
        return None
    main8, main9, main10 = (A8.load(f"qhw{k}_{backend}_seed*.json") for k in (8, 9, 10))
    for ss, f in files.items():
        j = f[min(f)]
        out["sessions"][ss] = {"seeds": len(f), "jobs": j["session_jobs"], "calibration_dates": j["session_calibration_dates"]}
    for n in ("4", "1"):
        units = [(ss, s) for ss in files for s in sorted(files[ss])]
        dets = sorted(files[next(iter(files))][min(files[next(iter(files))])]["budgets"][n]["models"])
        for det in dets:
            per = {}
            for ss in files:
                fp = sum(files[ss][s]["budgets"][n]["models"][det]["free"]["fp"] for s in files[ss])
                N = sum(files[ss][s]["budgets"][n]["models"][det]["free"]["n"] for s in files[ss])
                ev = [files[ss][s]["budgets"][n]["models"][det]["events"]["NAT"]["all"] for s in files[ss]]
                tp, fn, pfp = sum(e["tp"] for e in ev), sum(e["fn"] for e in ev), sum(e["fp"] for e in ev)
                per[ss] = {"fa_per_1000": 1000 * fp / N, "nat_alarm_share": tp / max(1, tp + fn), "nat_pre_fp": pfp,
                           "nat_median_delay_shots": float(np.median(sum((e["delays_shots"] for e in ev), []))) if tp else None}
            src = main10 if det in Q.DETS10 else (main9 if det in Q.DETS9 and det != "rf1_cusum" else main8)
            mfp = sum(src[s]["budgets"][n]["models"][det]["free"]["fp"] for s in src) if src else 0
            mN = sum(src[s]["budgets"][n]["models"][det]["free"]["n"] for s in src) if src else 0
            out["D2"][f"n{n}|{det}"] = {"main_fa_per_1000": 1000 * mfp / mN if mN else None, "per_session": per}
        fp = np.array([files[ss][s]["budgets"][n]["models"]["rbc"]["free"]["fp"] for ss, s in units], float)
        N = np.array([files[ss][s]["budgets"][n]["models"]["rbc"]["free"]["n"] for ss, s in units], float)
        r = np.random.default_rng(0)
        idx = r.integers(0, len(units), (A8.NBOOT, len(units)))
        rates = fp[idx].sum(1) / N[idx].sum(1)
        lo, hi = float(np.percentile(rates, 2.5)), float(np.percentile(rates, 97.5))
        out["D1"][f"n{n}"] = {"rate": float(fp.sum() / N.sum()), "ci": [lo, hi], "units": len(units), "limit": D1_LIMIT,
                              "supported": hi <= D1_LIMIT}
    return out


def shifts(backend):
    """D2: shift of each basis register mean between the main run's in-control pool and each session's pool (difference and its SE)."""
    res = {}
    mp = os.path.join(RES8, f"pools_{backend}.npz")
    if not os.path.exists(mp):
        return res
    main = np.load(mp)
    for ss in SESSIONS:
        sp = os.path.join(RES8, f"pools_{backend}_{ss}.npz")
        if not os.path.exists(sp):
            continue
        sz = np.load(sp)
        res[ss] = {}
        for b in Q.BASES:
            a = (1 - 2 * main[f"IC_{b}"].astype(np.float64)).reshape(-1, Q.NREG, Q.NQ).mean(-1)
            c = (1 - 2 * sz[f"IC_{b}"].astype(np.float64)).reshape(-1, Q.NREG, Q.NQ).mean(-1)
            d = c.mean(0) - a.mean(0)
            se = np.sqrt(c.var(0) / len(c) + a.var(0) / len(a))
            res[ss][b] = {"shift": d.tolist(), "se": se.tolist(), "max_abs_shift": float(np.abs(d).max()),
                          "max_abs_z": float(np.abs(d / se).max()), "n_regs_beyond_2se": int((np.abs(d / se) > 2).sum())}
    return res


CHANGE_P = 0.1        # A10 note 7(b): a register is changed in a session if a qubit's in-control outcome-1 probability moved by more than this


def explore(backend):
    """A10 note 7 (exploratory): changed registers, false alarms per register, D1 without the changed registers, D2 alarm shares on changed
    and unchanged registers, and IBM's published calibration of the changed qubits."""
    out = {"changed": {}, "fa_by_reg": {}, "D1_unchanged": {}, "nat_by_group": {}, "nat_by_session": {}, "props": {}}
    mp = os.path.join(RES8, f"pools_{backend}.npz")
    if not os.path.exists(mp):
        return None
    main = np.load(mp)
    sess = [ss for ss in SESSIONS if os.path.exists(os.path.join(RES8, f"pools_{backend}_{ss}.npz"))]
    for ss in sess:
        z = np.load(os.path.join(RES8, f"pools_{backend}_{ss}.npz"))
        dqb = np.array([np.abs(z[f"IC_{b}"].mean(0) - main[f"IC_{b}"].mean(0)) for b in Q.BASES])      # (3, 136)
        dq = dqb.max(0)                                                                                     # (136,)
        regs = sorted({int(q) // Q.NQ for q in np.where(dq > CHANGE_P)[0]})
        out["changed"][ss] = {"registers": regs, "qubits": [int(q) for q in np.where(dq > CHANGE_P)[0]],
                              "max_change": {str(int(q)): float(dq[q]) for q in np.where(dq > CHANGE_P)[0]},
                              "max_basis": {str(int(q)): Q.BASES[int(dqb[:, q].argmax())] for q in np.where(dq > CHANGE_P)[0]},
                              "x_p1": {str(int(q)): [float(main["IC_X"][:, q].mean()), float(z["IC_X"][:, q].mean())] for q in np.where(dq > CHANGE_P)[0]}}
    files = {ss: A8.load(f"drift10r_{backend}_{ss}_seed*.json") for ss in sess}
    files = {ss: f for ss, f in files.items() if f}
    if files:
        some = files[next(iter(files))]
        dets = sorted(some[min(some)]["budgets"]["4"]["models"])
        for n in ("4", "1"):
            for det in dets:
                acc = {}
                for ss, f in files.items():
                    for s_, j in f.items():
                        for r, (fp, N) in j["budgets"][n]["models"][det]["free_by_reg"].items():
                            a = acc.setdefault((ss, r), [0, 0]); a[0] += fp; a[1] += N
                out["fa_by_reg"][f"n{n}|{det}"] = {f"{ss}|{r}": 1000 * fp / N for (ss, r), (fp, N) in sorted(acc.items())}
                grp = {"changed": [0, 0], "unchanged": [0, 0]}
                for ss, f in files.items():
                    ch = set(out["changed"][ss]["registers"])
                    for s_, j in f.items():
                        for r, (tp, fn_, fp) in j["budgets"][n]["models"][det]["events"]["NAT"]["all"]["by_reg"].items():
                            g = grp["changed" if int(r) in ch else "unchanged"]; g[0] += tp; g[1] += tp + fn_
                out["nat_by_group"][f"n{n}|{det}"] = {k: (v[0] / v[1] if v[1] else None, v[1]) for k, v in grp.items()}
                # A10 note 9 (descriptive): the same shares per session
                per = {}
                for ss, f in files.items():
                    ch = set(out["changed"][ss]["registers"])
                    g2 = {"changed": [0, 0], "unchanged": [0, 0]}
                    for s_, j in f.items():
                        for r, (tp, fn_, fp) in j["budgets"][n]["models"][det]["events"]["NAT"]["all"]["by_reg"].items():
                            g = g2["changed" if int(r) in ch else "unchanged"]; g[0] += tp; g[1] += tp + fn_
                    per[ss] = {k: (v[0] / v[1] if v[1] else None, v[1]) for k, v in g2.items()}
                out["nat_by_session"][f"n{n}|{det}"] = per
            units = []
            for ss, f in files.items():
                ch = set(out["changed"][ss]["registers"])
                for s_, j in f.items():
                    br = j["budgets"][n]["models"]["rbc"]["free_by_reg"]
                    units.append((sum(v[0] for r, v in br.items() if int(r) not in ch), sum(v[1] for r, v in br.items() if int(r) not in ch)))
            fp = np.array([u[0] for u in units], float); N = np.array([u[1] for u in units], float)
            r_ = np.random.default_rng(0)
            idx = r_.integers(0, len(units), (A8.NBOOT, len(units)))
            rates = fp[idx].sum(1) / np.maximum(1, N[idx].sum(1))
            out["D1_unchanged"][f"n{n}"] = {"rate": float(fp.sum() / max(1, N.sum())), "ci": [float(np.percentile(rates, 2.5)), float(np.percentile(rates, 97.5))],
                                           "units": len(units), "windows": int(N.sum())}
    pp = os.path.join(RES8, f"props10_{backend}.json")
    if os.path.exists(pp):
        pr = json.load(open(pp))
        qs = sorted({int(q) for c in out["changed"].values() for q in c["qubits"]})
        for q in qs:
            out["props"][str(q)] = {"physical": pr["layout"][q], **{run: {k: v[q] for k, v in d.items() if isinstance(v, list)} | {"last_update": d["last_update"]}
                                                                     for run, d in pr["runs"].items()}}
    return out


def main():
    out = {}
    for model in ("kingston", "fez"):
        runs, check = load3(f"qsim8_{model}_seed*.json", f"qsim9_{model}_seed*.json", f"qsim10_{model}_seed*.json")
        out[f"sim_{model}"] = analyse(runs, f"Stage S {model}", check)
    for tag in ("kingston", "fez"):
        runs, check = load3(f"qhw8_{tag}_seed*.json", f"qhw9_{tag}_seed*.json", f"qhw10_{tag}_seed*.json")
        out[f"hw_{tag}"] = analyse(runs, f"Stage H {tag}", check)
    for b in ("kingston", "fez"):
        s = sessions(b)
        if s:
            s["shifts"] = shifts(b)
            out[f"days_{b}"] = s
    for b in ("kingston", "fez"):
        x = explore(b)
        if x:
            out[f"explore_{b}"] = x
    json.dump(out, open(os.path.join(RES8, "a10_report.json"), "w"), indent=1)
    for k, r in out.items():
        if k.startswith("explore_"):
            print(f"== {k} (exploratory, A10 note 7): changed registers " + "; ".join(f"{ss} {v['registers']}" for ss, v in r["changed"].items()))
            for n, v in r["D1_unchanged"].items():
                print(f"  D1 without changed registers {n}: RBC {1000 * v['rate']:.2f} per 1,000 [{1000 * v['ci'][0]:.2f}, {1000 * v['ci'][1]:.2f}]")
            for key in ("n4|rbc", "n4|rf1_cusum_b50", "n1|rbc"):
                if key in r["nat_by_group"]:
                    print(f"  switch alarms {key}: " + ", ".join(f"{g} {v[0]:.2f} of {v[1]}" for g, v in r["nat_by_group"][key].items() if v[0] is not None))
            for q, v in r["props"].items():
                print(f"  qubit {q} (physical {v['physical']}): " + "; ".join(f"{run} T2 {d.get('t2_us')} ro {d.get('readout_error')} f {d.get('freq_ghz')}"
                                                                          for run, d in v.items() if isinstance(d, dict)))
            continue
        if k.startswith("days_"):
            print(f"== {k}: sessions {list(r['sessions'])}")
            for n, v in r["D1"].items():
                print(f"  D1 {n}: RBC false alarms {1000 * v['rate']:.2f} per 1,000 [{1000 * v['ci'][0]:.2f}, {1000 * v['ci'][1]:.2f}] over "
                      f"{v['units']} units, limit 2: {'SUPPORTED' if v['supported'] else 'NOT SUPPORTED'}")
            for ss, sh in r["shifts"].items():
                print(f"  shifts {ss}: " + ", ".join(f"{b} max {v['max_abs_shift']:.4f} (max |z| {v['max_abs_z']:.1f}, "
                                                    f"{v['n_regs_beyond_2se']} regs > 2 SE)" for b, v in sh.items()))
            for key in ("n4|rbc", "n4|rf1_cusum_b50", "n4|sddq16", "n1|rbc"):
                if key in r["D2"]:
                    v = r["D2"][key]
                    print(f"  D2 {key}: main FA {v['main_fa_per_1000']}, " + "; ".join(
                        f"{ss} FA {p['fa_per_1000']:.2f} NAT {p['nat_alarm_share']:.2f}" for ss, p in v["per_session"].items()))
            continue
        if not r.get("seeds"):
            print(f"== {k}: no A10 files yet")
            continue
        ch = r["reproduction_check"]
        print(f"== {r['label']} ({r['seeds']} seeds; rbc reproduced in {ch['identical']}/{ch['seeds']} seed-budget units, reference "
              f"detectors in {ch['ref_identical']}/{ch['ref_records']} records)")
        for h, v in r["hypotheses"].items():
            print(f"  {h}: {'SUPPORTED' if v['supported'] else 'NOT SUPPORTED'}; best SDD {v['version']}: RBC - SDD {v['diff']:+.3f} "
                  f"[{v['ci'][0]:+.3f}, {v['ci'][1]:+.3f}] over {v['cells']} cells")
        for key, v in r["chart"].items():
            print(f"  chart {key}: RBC - chart {v['rbc_minus_chart']:+.3f} [{v['ci'][0]:+.3f}, {v['ci'][1]:+.3f}]")
        for n in (4, 1):
            row = [(d, r["chance"].get(f"n{n}|{d}")) for d in ("rbc", "rf1_cusum", "rf1_cusum_b50", "rf1_comb_b50", "prop", "sddq16", "sddr50")]
            print(f"  n={n} mean F1 (A,P) / chance / above chance: " +
                  ", ".join(f"{d} {v['mean_f1_ap']:.3f}/{v['chance_f1']:.3f}/{v['above_chance_ap']:+.3f}" for d, v in row if v))


if __name__ == "__main__":
    main()
