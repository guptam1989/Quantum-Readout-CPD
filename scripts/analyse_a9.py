"""Amendment A9 analysis: hypotheses R1-R3 for the register basis CUSUM (RBC) and the quantities reported without criterion.
Reads the A8 files (qsim8_*, qhw8_*: the A8 detectors) and the A9 files (qsim9_*, qhw9_*: RBC, RBC-ZX, warm-up-50 fidelity detectors and the
A8 fidelity CUSUM k = 1 as a reproduction check) of the same seeds, merged per seed; writes results/a8/a9_report.json.
python -I scripts/analyse_a9.py
"""
import os, sys, json, glob
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyse_a8 as A8

Q = A8.Q
RES8 = A8.RES8
COMP = ("rf1_cusum", "rf1_comb", "rf32_cusum", "rf32_comb")
AP = A8.AP
CH = 1.0 / 3.0


def load_pair(p8, p9):
    """seed -> A8 file with the A9 detectors merged in; plus the reproduction check of rf1_cusum (A8 warm-up)."""
    r8, r9 = A8.load(p8), A8.load(p9)
    runs, check = {}, {"seeds": 0, "identical": 0}
    for s in sorted(set(r8) & set(r9)):
        j = r8[s]
        for n, b in r9[s]["budgets"].items():
            m8, m9 = j["budgets"][n]["models"], b["models"]
            check["seeds"] += 1
            check["identical"] += int(json.dumps(m8["rf1_cusum"], sort_keys=True) == json.dumps(m9["rf1_cusum"], sort_keys=True))
            for d, v in m9.items():
                if d != "rf1_cusum":
                    m8[d] = v
        runs[s] = j
    check["only_a8"], check["only_a9"] = sorted(set(r8) - set(r9)), sorted(set(r9) - set(r8))
    return runs, check


def diag_cells(runs, n, det, cfgs):
    """fault-type accuracy per seed x configuration cell (cells with at least one diagnosed detection)."""
    v = []
    for s in sorted(runs):
        ev = runs[s]["budgets"][str(n)]["models"][det]["events"]
        for c in cfgs:
            e = ev[c]["all"]
            if e.get("diag_n", 0) > 0:
                v.append(e["diag_type_ok"] / e["diag_n"])
    return np.array(v)


def analyse(runs, label, check):
    rep = {"label": label, "seeds": len(runs), "reproduction_check": check, "hypotheses": {}, "per_config": {}, "free_fa_per_1000": {},
           "shot_ratio": {}, "version_choice": {}}
    if not runs:
        return rep
    some = runs[min(runs)]
    for n in (4, 1):
        if str(n) not in some["budgets"] or "rbc" not in some["budgets"][str(n)]["models"]:
            continue
        mods = some["budgets"][str(n)]["models"]
        cfgs = [c for c in Q.FAULTS if c in mods["rbc"]["events"]]
        ap = [c for c in AP if c in cfgs]
        base = A8.cells(runs, n, "rbc", ap)
        r1 = {}
        for comp in COMP:
            vers = [v for v in (comp, comp + "_b50") if v in mods]
            means = {v: float(A8.cells(runs, n, v, ap).mean()) for v in vers}
            best = max(vers, key=lambda v: (means[v], v == comp))
            rep["version_choice"][f"n{n}|{comp}"] = {"chosen": best, "mean_f1_ap": means}
            m, lo, hi = A8.boot(base - A8.cells(runs, n, best, ap))
            r1[comp] = {"version": best, "diff": m, "ci": [lo, hi], "cells": int(len(base)), "supported": lo > 0}
        rep["hypotheses"][f"R1_n{n}"] = {"per_competitor": r1, "supported": all(v["supported"] for v in r1.values())}
        if n == 4 and "rbc_zx" in mods:
            pc = [c for c in cfgs if c[0] == "P"]
            m, lo, hi = A8.boot(A8.cells(runs, n, "rbc", pc) - A8.cells(runs, n, "rbc_zx", pc))
            rep["hypotheses"]["R2"] = {"diff": m, "ci": [lo, hi], "cells": len(pc) * len(runs), "supported": lo > 0}
            acc = diag_cells(runs, n, "rbc", ap)
            m, lo, hi = A8.boot(acc)
            rep["hypotheses"]["R3"] = {"accuracy": m, "ci": [lo, hi], "cells": int(len(acc)), "chance": CH, "supported": lo > CH}
        for det in [d for d in mods if d in Q.DETS9 or d in Q.DETS or d == "oracle"]:
            for c in cfgs:
                for kind in ("all", "single"):
                    if kind not in mods[det].get("events", {}).get(c, {}):
                        continue
                    s = A8.summary(runs, n, det, c, kind)
                    if s:
                        rep["per_config"][f"n{n}|{det}|{c}|{kind}"] = s
            if det != "oracle":
                rep["free_fa_per_1000"][f"n{n}|{det}"] = A8.free_fa(runs, n, det)
        for c in ap:
            a, b = A8.summary(runs, n, "rf1_cusum", c), A8.summary(runs, n, "rbc", c)
            if a and b and a["det_rate"] >= 0.5 and b["det_rate"] >= 0.5:
                rep["shot_ratio"][f"n{n}|{c}"] = a["median_delay_shots"] / max(1.0, b["median_delay_shots"])
    return rep


def drift(backend):
    """A8 exploratory drift check: false alarms per 1,000 windows with the main-run thresholds, on change-free test streams of the main run
    (qhw8/qhw9 'free') and of the later in-control rerun (drift8)."""
    d8 = A8.load(f"drift8_{backend}_seed*.json")
    if not d8:
        return None
    m8, m9 = A8.load(f"qhw8_{backend}_seed*.json"), A8.load(f"qhw9_{backend}_seed*.json")
    out = {"seeds": len(d8)}
    for n in ("4", "1"):
        acc = {}
        for s, j in d8.items():
            for det, m in j["budgets"][n]["models"].items():
                a = acc.setdefault(det, [0, 0, 0, 0])
                a[2] += m["free"]["fp"]; a[3] += m["free"]["n"]
                src = (m9 if det in Q.DETS9 and det != "rf1_cusum" else m8).get(s)
                if src:
                    f = src["budgets"][n]["models"][det]["free"]
                    a[0] += f["fp"]; a[1] += f["n"]
        out[f"n{n}"] = {det: {"main_fa_per_1000": 1000 * a[0] / a[1] if a[1] else None, "rerun_fa_per_1000": 1000 * a[2] / a[3]}
                        for det, a in acc.items()}
    return out


def main():
    out = {}
    for model in ("kingston", "fez"):
        runs, check = load_pair(f"qsim8_{model}_seed*.json", f"qsim9_{model}_seed*.json")
        out[f"sim_{model}"] = analyse(runs, f"Stage S {model}", check)
    for p in sorted(glob.glob(os.path.join(RES8, "pools_*.json"))):
        tag = os.path.basename(p)[6:-5]
        runs, check = load_pair(f"qhw8_{tag}_seed*.json", f"qhw9_{tag}_seed*.json")
        out[f"hw_{tag}"] = analyse(runs, f"Stage H {tag}", check)
    dr = drift("kingston")
    if dr:
        out["drift_kingston"] = dr
        for n in ("4", "1"):
            print(f"== drift (kingston, {dr['seeds']} seeds, n={n}): FA/1000 main -> rerun: " +
                  ", ".join(f"{d} {v['main_fa_per_1000']:.2f}->{v['rerun_fa_per_1000']:.2f}" for d, v in dr[f"n{n}"].items()
                            if v["main_fa_per_1000"] is not None))
    json.dump(out, open(os.path.join(RES8, "a9_report.json"), "w"), indent=1)
    for k, r in out.items():
        if not r.get("seeds"):
            continue
        ch = r["reproduction_check"]
        print(f"== {r['label']} ({r['seeds']} seeds; rf1_cusum reproduced in {ch['identical']}/{ch['seeds']} seed-budget units)")
        for h, v in r["hypotheses"].items():
            if "per_competitor" in v:
                print(f"  {h}: {'SUPPORTED' if v['supported'] else 'NOT SUPPORTED'}; " +
                      "; ".join(f"{c}[{x['version'][len(c):] or 'A8'}] {x['diff']:+.3f} [{x['ci'][0]:+.3f}, {x['ci'][1]:+.3f}]"
                                for c, x in v["per_competitor"].items()))
            elif h == "R3":
                print(f"  R3: accuracy {v['accuracy']:.3f} [{v['ci'][0]:.3f}, {v['ci'][1]:.3f}] over {v['cells']} cells, chance 1/3: "
                      f"{'SUPPORTED' if v['supported'] else 'NOT SUPPORTED'}")
            else:
                print(f"  {h}: {v['diff']:+.4f} [{v['ci'][0]:+.4f}, {v['ci'][1]:+.4f}] {'SUPPORTED' if v['supported'] else 'NOT SUPPORTED'}")


if __name__ == "__main__":
    main()
