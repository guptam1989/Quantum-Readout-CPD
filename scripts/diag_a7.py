"""A7 diagnostics (post hoc): (1) lag-1 autocorrelation of the encoded angles on change-free validation streams, seed 0, all nine datasets
-> results/a7/acf.json; (2) per-window compute time of each detector's alarm layer, one stream at a time on one core (HARTH, seed 0)
-> results/a7/cost.json.   python -I scripts/diag_a7.py"""
import os, sys, json, time, platform
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, "src"))
import numpy as np
import run_a6 as A6, run_a7 as A7, run_a4 as R4
import charts as C, charts2 as C2, charts6 as C6, detect, qsim, models
import stage1_lib as S

out = {}
for ds in A6.NEW + A6.OLD:
    av = A6.dataset(ds, A6.BW, 0)["a_va"][:, A6.BW:]                    # (n, T, 8)
    x = av - av.mean(1, keepdims=True)
    num = (x[:, 1:] * x[:, :-1]).sum((0, 1)); den = (x ** 2).sum((0, 1))
    r1 = num / den
    out[ds] = {"median_lag1": float(np.median(r1)), "per_angle": r1.tolist()}
    print(ds, out[ds]["median_lag1"], flush=True)
json.dump(out, open(os.path.join(A7.RES7, "acf.json"), "w"), indent=1)

# ---------------------------------------------------------------- compute cost per window (latency of the alarm layer, one stream at a time)
cx = A7.Ctx7("harth", A6.BW, 0, "cost")
rng = np.random.default_rng(0)
W = cx.windows()
flat = lambda v: v.reshape(-1, v.shape[-1])
ZX = lambda v, n: np.concatenate([A6.readout(v, n, 0.0, rng), A6.readout(v, n, np.pi / 2, rng)], -1)
NS = 60
te = cx.at[:NS]; tf = cx.d["a_te"][:NS]
rows = []


def timeit(fn):
    t0 = time.perf_counter()
    for i in range(NS):
        fn(i)
    return 1000 * (time.perf_counter() - t0) / (NS * cx.T)


# combined rule (readout sampling + statistics), fitted and calibrated as in the paper
F8 = tuple(None if v is None else ZX(v, 8) for v in W)
t2 = C.T2().fit(F8[0])
zv = (t2.score(flat(F8[1])).reshape(cx.nv, cx.T))
m0, s0 = zv.mean(), zv.std()
hs, hc, kap, _ = C6.calibrate_union(F8[1], (zv - m0) / s0, t2.mu, t2.P, R4.MULTI, A6.TARGET, 0.5)
ms = timeit(lambda i: C6.union_alarms(ZX(te[i:i + 1], 8), t2.mu, t2.P, R4.MULTI, hs, (t2.score(flat(ZX(te[i:i + 1], 8))).reshape(1, -1) - m0) / s0, hc, 0.5))
rows.append({"key": "combined", "method": "Z+X combined rule (proposed)", "params": "0", "training": "moments only", "shots": "2 or 16", "ms_per_window": ms})
X2 = lambda v: np.concatenate([v, (v - np.pi / 2) ** 2], -1)
t2c = C.T2().fit(X2(W[0]))
ms = timeit(lambda i: C6.union_alarms(X2(te[i:i + 1]), t2c.mu, t2c.P, R4.MULTI, hs, (t2c.score(flat(X2(te[i:i + 1]))).reshape(1, -1) - m0) / s0, hc, 0.5))
rows.append({"key": "twomoment", "method": "Classical two-moment combined", "params": "0", "training": "moments only", "shots": "n/a", "ms_per_window": ms})
cfg = dict(R4.BASE)
ae = S.fit_best_ae(cfg, "AE h=1", cx.atr, flat(cx.av), 0, R4.AE_HP["lr"], R4.AE_HP["epochs"], cfg["restarts"])[0]
ms = timeit(lambda i: detect.cusum_alarms(ae.mse(flat(te[i:i + 1]) - np.pi / 2).reshape(1, -1), 5.0, 0.5))
rows.append({"key": "aeh1", "method": "Classical autoencoder, h=1", "params": str(ae.n_params()), "training": "gradient descent", "shots": "n/a", "ms_per_window": ms})
th = A7.qae_theta("harth", 0)
ms = timeit(lambda i: detect.cusum_alarms(qsim.score(flat(te[i:i + 1]), th).reshape(1, -1), 5.0, 0.5))
rows.append({"key": "qae", "method": "Trained QAE, L=1 (classical simulation of the score)", "params": "16", "training": "variational", "shots": "16 to 1,024 (here exact)", "ms_per_window": ms})
bo = A7.BOCPD(cx.atr)
ms = timeit(lambda i: bo.short_mass_alarms(tf[i:i + 1], 0.5, cx.B))
rows.append({"key": "bocpd", "method": "BOCPD", "params": "0", "training": "prior moments", "shots": "n/a", "ms_per_window": ms})
ms = timeit(lambda i: A7.rulsif_scores(tf[i:i + 1], 0.5))
rows.append({"key": "rulsif", "method": "RuLSIF", "params": "0", "training": "kernel width", "shots": "n/a", "ms_per_window": ms})
sc, ex = A7.lstm_ae_scores(cx, 7)                                       # trains the network once; timing below is inference
import torch
ctx = lambda a: torch.tensor(np.stack([a[:, t - 7: t + 1] for t in range(cx.B, a.shape[1])], 1).reshape(-1, 8, 8) - np.pi / 2, dtype=torch.float32)
rows.append({"key": "lstmae", "method": "LSTM autoencoder", "params": str(ex["n_params"]), "training": "gradient descent", "shots": "n/a", "ms_per_window": float("nan")})
json.dump({"rows": [r for r in rows if r["key"] != "lstmae"], "cpu": "AMD EPYC 9354, one core", "streams": NS, "host": platform.node()},
          open(os.path.join(A7.RES7, "cost.json"), "w"), indent=1)
# LSTM inference time with a freshly built network of the same size (weights do not affect the cost)
net = torch.nn.LSTM(8, 16, batch_first=True); dec = torch.nn.LSTM(16, 16, batch_first=True); lin = torch.nn.Linear(16, 8)
torch.set_num_threads(1)


def lstm_step(i):
    with torch.no_grad():
        z = ctx(tf[i:i + 1]); _, (h, _) = net(z); y, _ = dec(h[-1].unsqueeze(1).repeat(1, 8, 1)); lin(y)
rows[-1]["ms_per_window"] = timeit(lstm_step)
json.dump({"rows": rows, "cpu": "AMD EPYC 9354, one core", "streams": NS, "host": platform.node()}, open(os.path.join(A7.RES7, "cost.json"), "w"), indent=1)
for r in rows:
    print(r["method"], f"{r['ms_per_window']:.3f} ms")
