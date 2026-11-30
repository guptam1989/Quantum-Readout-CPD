"""Amendment A8 analysis (Part Q): registered hypotheses Q1-Q3 and the quantities reported without criterion.
Reads results/a8/qsim8_<model>_seed*.json (Stage S) and results/a8/qhw8_<backend><tag>_seed*.json (Stage H); writes results/a8/a8_report.json.
python -I scripts/analyse_a8.py
"""
import os, sys, json, glob
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))
import qmon8 as Q

RES8 = os.path.join(ROOT, "results", "a8")
NBOOT = 5000
MARGIN = 0.02
COMP_Q1 = ("rf1_cusum", "rf1_comb", "rf32_cusum", "rf32_comb")
AP = [c for c in Q.FAULTS if c[0] in "AP"]


def f1(e):
    return 2 * e["tp"] / max(1, 2 * e["tp"] + e["fp"] + e["fn"])


def boot(d, seed=0):
    d = np.asarray(d, float)
    r = np.random.default_rng(seed)
    m = d[r.integers(0, len(d), (NBOOT, len(d)))].mean(1)
    return float(d.mean()), float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))


def load(pattern):
    out = {}
    for p in sorted(glob.glob(os.path.join(RES8, pattern))):
        j = json.load(open(p))
        out[j["seed"]] = j
    return out


def cells(runs, n, det, cfgs, kind="all"):
    """F1 per seed x configuration cell, in a fixed order (seed, cfg)."""
    v = []
    for s in sorted(runs):
        ev = runs[s]["budgets"][str(n)]["models"][det]["events"]
        v += [f1(ev[c][kind]) for c in cfgs if c in ev]
    return np.array(v)


def summary(runs, n, det, cfg, kind="all"):
    tp = fp = fn = 0
    delays, miss = [], 0
    dn = dt = dq = 0
    for s in sorted(runs):
        m = runs[s]["budgets"][str(n)]["models"].get(det)
        if m is None or cfg not in m.get("events", {}):
            return None
        e = m["events"][cfg][kind]
        tp += e["tp"]; fp += e["fp"]; fn += e["fn"]
        delays += e["delays_shots"]; miss += e["fn"]
        dn += e.get("diag_n", 0); dt += e.get("diag_type_ok", 0); dq += e.get("diag_qubit_ok", 0)
    pen = delays + [Q.EV_SHOTS] * miss
    out = {"f1": 2 * tp / max(1, 2 * tp + fp + fn), "tp": tp, "fp": fp, "fn": fn, "det_rate": tp / max(1, tp + fn),
           "median_delay_shots": float(np.median(delays)) if delays else None, "mean_delay_pen_shots": float(np.mean(pen)) if pen else None}
    if dn:
        out.update(diag_n=dn, diag_type_acc=dt / dn)
        if kind == "single":
            out["diag_qubit_acc"] = dq / dn
    return out


def free_fa(runs, n, det):
    fp = N = 0
    for s in runs:
        m = runs[s]["budgets"][str(n)]["models"].get(det)
        if m is None:
            return None
        fp += m["free"]["fp"]; N += m["free"]["n"]
    return 1000 * fp / N


def analyse(runs, label, hw=False):
    rep = {"label": label, "seeds": len(runs), "hypotheses": {}, "per_config": {}, "free_fa_per_1000": {}, "diagnosis": {}, "shot_ratio": {}}
    if not runs:
        return rep
    some = runs[min(runs)]
    for n in (4, 1):
        if str(n) not in some["budgets"]:
            continue
        mods = sorted(set(some["budgets"][str(n)]["models"]))
        cfgs_here = [c for c in Q.FAULTS if c in some["budgets"][str(n)]["models"]["prop"]["events"]]
        ap = [c for c in AP if c in cfgs_here]
        # Q1
        q1 = {}
        base = cells(runs, n, "prop", ap)
        for comp in COMP_Q1:
            m, lo, hi = boot(base - cells(runs, n, comp, ap))
            q1[comp] = {"diff": m, "ci": [lo, hi], "cells": int(len(base)), "supported": lo > 0}
        rep["hypotheses"][f"Q1_n{n}"] = {"per_competitor": q1, "supported": all(v["supported"] for v in q1.values())}
        # Q2 (n = 4 only)
        if n == 4 and "zx" in mods:
            pc = [c for c in cfgs_here if c[0] == "P"]
            m, lo, hi = boot(cells(runs, n, "prop", pc) - cells(runs, n, "zx", pc))
            rep["hypotheses"]["Q2"] = {"diff": m, "ci": [lo, hi], "cells": len(pc) * len(runs), "supported": lo > 0}
        # tables
        for det in mods:
            for c in cfgs_here:
                for kind in ("all", "single"):
                    if det == "oracle" and kind == "single":
                        continue
                    if kind not in some["budgets"][str(n)]["models"][det]["events"].get(c, {}):
                        continue
                    s = summary(runs, n, det, c, kind)
                    if s:
                        rep["per_config"][f"n{n}|{det}|{c}|{kind}"] = s
            if det != "oracle":
                rep["free_fa_per_1000"][f"n{n}|{det}"] = free_fa(runs, n, det)
        # shot ratio: median delay of rf1_cusum over that of prop, where both detect at least half
        for c in ap:
            a, b = summary(runs, n, "rf1_cusum", c), summary(runs, n, "prop", c)
            if a and b and a["det_rate"] >= 0.5 and b["det_rate"] >= 0.5:
                rep["shot_ratio"][f"n{n}|{c}"] = a["median_delay_shots"] / max(1.0, b["median_delay_shots"])
    # Q3 (mitigation equivalence): all configurations, both budgets
    d = []
    for n in (4, 1):
        if str(n) in some["budgets"]:
            cf = [c for c in Q.FAULTS if c in some["budgets"][str(n)]["models"]["prop"]["events"]]
            d.append(cells(runs, n, "prop_mit", cf) - cells(runs, n, "prop", cf))
    m, lo, hi = boot(np.concatenate(d))
    rep["hypotheses"]["Q3"] = {"diff": m, "ci": [lo, hi], "supported": lo > -MARGIN and hi < MARGIN}
    return rep


def main():
    out = {}
    for model in ("kingston", "fez", "ideal"):
        out[f"sim_{model}"] = analyse(load(f"qsim8_{model}_seed*.json"), f"Stage S {model}")
    for p in sorted(glob.glob(os.path.join(RES8, "pools_*.json"))):
        tag = os.path.basename(p)[6:-5]
        out[f"hw_{tag}"] = analyse(load(f"qhw8_{tag}_seed*.json"), f"Stage H {tag}", hw=True)
    ch = os.path.join(RES8, "bsel8_choice.json")
    if os.path.exists(ch):
        out["B_choice"] = json.load(open(ch))["choice"]
    json.dump(out, open(os.path.join(RES8, "a8_report.json"), "w"), indent=1)
    for k, r in out.items():
        if k == "B_choice" or not r.get("seeds"):
            continue
        print(f"== {r['label']} ({r['seeds']} seeds)")
        for h, v in r["hypotheses"].items():
            if "per_competitor" in v:
                print(f"  {h}: {'SUPPORTED' if v['supported'] else 'NOT SUPPORTED'}; " +
                      "; ".join(f"{c} {x['diff']:+.3f} [{x['ci'][0]:+.3f}, {x['ci'][1]:+.3f}]" for c, x in v["per_competitor"].items()))
            else:
                print(f"  {h}: {v['diff']:+.4f} [{v['ci'][0]:+.4f}, {v['ci'][1]:+.4f}] {'SUPPORTED' if v['supported'] else 'NOT SUPPORTED'}")


if __name__ == "__main__":
    main()
