"""Stage 2/3 on real data (Amendment A3): USC-HAD activity transitions and MIT-BIH AFDB atrial-fibrillation onsets.

Same 8-angle compressor output for every model, same false-alarm target, MEWMA r = 0.05 fixed from Stage 1.
Tasks per (dataset, seed): 'closed' (all closed-form models and small classical AEs), 'qae_l1', 'qae_l3'.
Resumable: one JSON per task in results/real/.   python -I run_real.py
"""
import os, sys, json, time
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(ROOT, "src"))
import yaml
import numpy as np
from concurrent.futures import ProcessPoolExecutor, as_completed
import multiprocessing as mp
import stage1_lib as S, qsim, models, detect, charts as C, data_real as DR

BASE = yaml.safe_load(open(os.path.join(ROOT, "configs", "stage1.yaml")))
RES = os.path.join(ROOT, "results", "real")
DATA = os.path.join(ROOT, "results", "real_data")
SEEDS = [0, 1, 2, 3, 4]
DATASETS = {"uschad": DR.HAD_TOL, "afdb": DR.AF_TOL}
R_EWMA = 0.05
QAE_HP = {"lr": 0.03, "epochs": 40}      # plan defaults; no per-dataset tuning for either family
AE_HP = {"lr": 0.01, "epochs": 40}
READOUT_ERR = (0.01, 0.03)               # assumed P(read 1 | 0), P(read 0 | 1); generic values, not a named backend


def dataset(name, seed):
    p = os.path.join(DATA, f"{name}_seed{seed}.npz")
    if os.path.exists(p):
        z = np.load(p, allow_pickle=False)
        return {k: z[k] for k in z.files}
    if name == "uschad":
        d = DR.load_uschad(os.path.join(ROOT, "data", "uschad", "USC-HAD"), seed)
    else:
        d = DR.load_afdb(os.path.join(ROOT, "data", "afdb"), os.path.join(ROOT, "data", "afdb_cache"), seed)
    os.makedirs(DATA, exist_ok=True)
    tmp = p + f".{os.getpid()}.tmp.npz"
    np.savez_compressed(tmp, **d)
    os.replace(tmp, p)
    return d


def prep(name, seed):
    d = dataset(name, seed)
    return name, seed, d["info"].tolist()


def job(name, seed, task):
    t0 = time.time()
    cfg = dict(BASE, tolerance_windows=DATASETS[name])
    d = dataset(name, seed)
    atr = d["a_tr"]; av = d["a_va"]; at = d["a_te"]; c = d["c_te"]; cond = d["cond"]
    nv, T, _ = av.shape; nt = at.shape[0]
    avf, atf = av.reshape(-1, 8), at.reshape(-1, 8)
    out = {"dataset": name, "seed": seed, "task": task, "n_train_windows": int(len(atr)), "n_val_streams": int(nv),
           "n_test_streams": int(nt), "stream_windows": int(T), "models": {}}
    rng = np.random.default_rng([seed, 900 + len(name), len(task)])

    def per_cond(al):
        return {str(cd): detect.event_eval(al[cond == cd], c[cond == cd], cfg["tolerance_windows"]) for cd in dict.fromkeys(cond)}

    def rule_mewma(nm, xtr, xv, xt, extra=None):
        t2 = C.T2().fit(xtr)
        h, fa = C.calibrate_mewma(xv.reshape(nv, T, -1), t2.mu, t2.P, cfg["fa_target_per_window"], R_EWMA)
        al = C.mewma_alarms(xt.reshape(nt, T, -1), t2.mu, t2.P, h, R_EWMA)
        out["models"][nm] = {"rule": "MEWMA", "threshold_h": float(h), "val_fa_rate": float(fa), "conditions": per_cond(al), **(extra or {})}

    def rule_cusum(nm, sv, st, extra=None):
        r = S.evaluate_scores(cfg, sv.reshape(nv, T), st.reshape(nt, T), c, cond)
        out["models"][nm] = {"rule": "score->CUSUM", "threshold_h": r["threshold_h"], "val_fa_rate": r["val_fa_rate"],
                             "conditions": {str(k): v for k, v in r["conditions"].items()}, **(extra or {})}

    def shots(s, n):
        return s if n is None else rng.binomial(n, np.clip(s, 0, 1)) / n

    if task == "closed":
        rule_mewma("Classical MEWMA (8 angles)", atr, avf, atf)
        m = C.T2().fit(atr)
        rule_cusum("Classical T2->CUSUM (8 angles)", m.score(avf), m.score(atf))
        mh = models.Mahalanobis().fit(atr)
        rule_cusum("Mahalanobis", mh.score(avf), mh.score(atf))

        def zread(a, n, err=None):
            p1 = np.sin(a / 2) ** 2
            if err:
                p1 = p1 * (1 - err[1]) + (1 - p1) * err[0]
            return (1 - 2 * p1) if n is None else 1.0 - 2.0 * rng.binomial(n, p1) / n

        for n in (1, 4, 16, 64, None):
            rule_mewma(f"Z-MEWMA n={'exact' if n is None else n}", zread(atr, n), zread(avf, n), zread(atf, n), {"shots": n})
        for n in (1, 16):
            rule_mewma(f"Z-MEWMA n={n} + readout error", zread(atr, n, READOUT_ERR), zread(avf, n, READOUT_ERR),
                       zread(atf, n, READOUT_ERR), {"shots": n, "readout_error": READOUT_ERR})
        xe = np.cos(atr); t2 = C.T2().fit(xe)
        rule_cusum("Z-T2->CUSUM n=exact", t2.score(np.cos(avf)), t2.score(np.cos(atf)))
        F = qsim.encode(atr).real
        w, V = np.linalg.eigh(F.T @ F / len(F)); w = w[::-1]; V = V[:, ::-1]
        out["optimal_loss_by_trash"] = {str(k): float(1 - w[: 2 ** (8 - k)].sum()) for k in range(1, 9)}
        for k, dim in ((3, 32), (8, 1)):
            f = lambda a: np.clip(1 - ((qsim.encode(a).real @ V[:, :dim]) ** 2).sum(1), 0, 1)
            sv, st = f(avf), f(atf)
            for n in (None, 16, 1):
                rule_cusum(f"Spectral QAE k={k} CUSUM n={'exact' if n is None else n}", shots(sv, n), shots(st, n),
                           {"shots": n, "val_loss": float(sv.mean())})
        for nm in ("AE h=1", "AE h=2", "AE large"):
            ae, hist, br, runs = S.fit_best_ae(cfg, nm, atr, avf, seed, AE_HP["lr"], AE_HP["epochs"], cfg["restarts"])
            rule_cusum(nm, ae.mse(avf - np.pi / 2), ae.mse(atf - np.pi / 2), {"n_params": ae.n_params(), "val_loss": hist["val"][-1]})
    else:
        L = {"qae_l1": 1, "qae_l3": 3}[task]
        th, hist, br, runs = S.fit_best_qae(cfg, atr, avf, L, True, seed, QAE_HP["lr"], QAE_HP["epochs"], cfg["restarts"])
        sv, st = qsim.score(avf, th), qsim.score(atf, th)
        for n in (None, 1024, 16, 1):
            rule_cusum(f"QAE L={L}" + ("" if n is None else f" shots={n}"), shots(sv, n), shots(st, n),
                       {"shots": n, "n_params": 16 * L, "val_loss": hist["val"][-1], "train_hist": hist["train"]})
    out["wall_s"] = time.time() - t0
    os.makedirs(RES, exist_ok=True)
    p = os.path.join(RES, f"{name}_seed{seed}_{task}.json")
    json.dump(out, open(p + ".tmp", "w"))
    os.replace(p + ".tmp", p)
    return name, seed, task, out["wall_s"]


if __name__ == "__main__":
    mp.freeze_support()
    names = sys.argv[sys.argv.index("--datasets") + 1].split(",") if "--datasets" in sys.argv else list(DATASETS)
    todo = [(n, s, t) for t in ("qae_l3", "qae_l1", "closed") for n in names for s in SEEDS
            if not os.path.exists(os.path.join(RES, f"{n}_seed{s}_{t}.json"))]
    print(len(todo), "tasks", flush=True)
    with ProcessPoolExecutor(BASE["workers"], mp_context=mp.get_context("spawn")) as ex:
        for f in as_completed([ex.submit(prep, n, s) for n in names for s in SEEDS]):
            print("dataset %s seed %d: train streams, val streams, test streams, skipped = %s" % f.result(), flush=True)
        for f in as_completed([ex.submit(job, *z) for z in todo]):
            print("done %s seed=%d %s %.0fs" % f.result(), flush=True)
