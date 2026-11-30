"""A7 sanity check of the BOCPD baseline on synthetic streams (no evaluation data): 8-dimensional Gaussian streams of 51 windows,
warm-up 10, change after window 29 (mean shift of 0.5 or 1 standard deviation in every dimension), i.i.d. or AR(1) with lag-1
correlation 0.5. Thresholds calibrated to 1e-3 alarms per window on 400 change-free streams; recall on 200 change streams.
-> results/a7/bocpd_sanity.json      python -I scripts/bocpd_sanity.py"""
import os, sys, json
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, "src"))
import numpy as np
import run_a7 as A7, detect

r = np.random.default_rng(1)


def gen(n, rho, shift):
    e = r.normal(size=(n, 51, 8)); x = np.zeros_like(e)
    for t in range(51):
        x[:, t] = (rho * x[:, t - 1] if t else 0) + np.sqrt(1 - rho ** 2) * e[:, t]
    x[:, 30:] += shift
    return x


out = []
for rho in (0.0, 0.5):
    tr = gen(100, rho, 0)[:, 10:].reshape(-1, 8); val = gen(400, rho, 0)
    for shift in (1.0, 0.5):
        te = gen(200, rho, shift)
        for m in (3, 10, 20):
            bo = A7.BOCPD(tr, m=m, refractory=m + 1)
            h, rate = A7.bisect(lambda h: bo.short_mass_alarms(val, h, 10)[:, 10:].mean(), 1e-3, 0, 1, 25, grow=False)
            ev = detect.event_eval(bo.short_mass_alarms(te, h, 10)[:, 10:], np.full(200, 19), 20)
            out.append({"rho": rho, "shift": shift, "m": m, "recall": ev["tp"] / 200, "fp": ev["fp"], "val_rate": rate})
            print(out[-1], flush=True)
json.dump(out, open(os.path.join(A7.RES7, "bocpd_sanity.json"), "w"), indent=1)
