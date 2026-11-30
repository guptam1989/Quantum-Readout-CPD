"""Amendment A4: stream-baseline reference, multi-rate MEWMA, RR-interval ECG compressor.

Units: USC-HAD (seed), AFDB (seed, fold of a record-wise 5-fold CV). Each unit is run for the stream baseline (B > 0)
and the population reference (B = 0). Tasks per unit: 'closed', 'qae_l1', 'qae_l3'. Resumable: one JSON per task in results/a4/.

python -I run_a4.py [--datasets uschad,afdb]
"""
import os, sys, json, time
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(ROOT, "src"))
import yaml
import numpy as np
from concurrent.futures import ProcessPoolExecutor, as_completed
import multiprocessing as mp
import stage1_lib as S, qsim, models, detect, charts as C, charts2 as C2, data_a4 as D4, data_real as DR

BASE = yaml.safe_load(open(os.path.join(ROOT, "configs", "stage1.yaml")))
if os.environ.get("QAE_WORKERS"):                      # e.g. on a cluster node: export QAE_WORKERS=$SLURM_CPUS_PER_TASK
    BASE["workers"] = int(os.environ["QAE_WORKERS"])
RES = os.path.join(ROOT, "results", "a4")
DATA = os.path.join(ROOT, "results", "a4_data")
SEEDS = [0, 1, 2, 3, 4]
DS = {"uschad": {"tol": DR.HAD_TOL, "B": (D4.HAD_B, 0), "folds": 1}, "afdb": {"tol": D4.AF_TOL, "B": (D4.AF_B, 0), "folds": 5}}
MULTI = (0.05, 0.2, 0.8)
R_GRID = (0.05, 0.1, 0.2, 0.4, 0.7, 1.0)
K_GRID = (0.25, 0.5, 1.0, 2.0)
QAE_HP = {"lr": 0.03, "epochs": 40}
AE_HP = {"lr": 0.01, "epochs": 40}
READOUT_ERR = (0.01, 0.03)


def tag(name, B, seed, fold):
    return f"{name}_B{B}_seed{seed}_fold{fold}"


def dataset(name, B, seed, fold):
    p = os.path.join(DATA, tag(name, B, seed, fold) + ".npz")
    if os.path.exists(p):
        z = np.load(p, allow_pickle=False)
        return {k: z[k] for k in z.files}
    if name == "uschad":
        d = D4.load_uschad(os.path.join(ROOT, "data", "uschad", "USC-HAD"), seed, B)
    else:
        d = D4.load_afdb_rr(os.path.join(ROOT, "data", "afdb"), seed, fold, B)
    os.makedirs(DATA, exist_ok=True)
    tmp = p + f".{os.getpid()}.tmp.npz"
    np.savez_compressed(tmp, **d)
    os.replace(tmp, p)
    return d


def prep(name, B, seed, fold):
    d = dataset(name, B, seed, fold)
    return tag(name, B, seed, fold), len(d["a_tr"]), d["a_va"].shape[0], d["a_te"].shape[0], d["a_fa"].shape[0]


def job(name, B, seed, fold, task):
    t0 = time.time()
    tol, target = DS[name]["tol"], BASE["fa_target_per_window"]
    d = dataset(name, B, seed, fold)
    atr, c, cond = d["a_tr"], d["c_te"], d["cond"]
    av, at, af = d["a_va"][:, B:], d["a_te"][:, B:], d["a_fa"][:, B:]        # monitored windows only
    cm = c - B
    nv, T, _ = av.shape
    nt, nf = at.shape[0], af.shape[0]
    flat = lambda x: x.reshape(-1, x.shape[-1])
    cfg = dict(BASE, tolerance_windows=tol)
    out = {"dataset": name, "B": int(B), "seed": seed, "fold": fold, "task": task, "n_train_windows": int(len(atr)), "n_val_streams": int(nv),
           "n_test_streams": int(nt), "n_free_streams": int(nf), "monitored_windows": int(T), "models": {}}
    if "filled" in d:
        out["rr_windows_filled"] = d["filled"].tolist()
    rng = np.random.default_rng([seed, fold, B, 900 + len(name), len(task)])

    def per_cond(al):
        return {str(cd): detect.event_eval(al[cond == cd], cm[cond == cd], tol) for cd in dict.fromkeys(cond)} if nt else {}

    def rule_mewma(nm, x, rs, extra=None):
        xtr, xv, xt, xf = x
        t2 = C.T2().fit(xtr)
        hs, fa = C2.calibrate_multi(xv, t2.mu, t2.P, rs, target)
        m = {"rule": "MEWMA", "rates": list(rs), "val_fa_rate": float(fa), **(extra or {}),
             "conditions": per_cond(C2.multi_alarms(xt, t2.mu, t2.P, rs, hs)) if nt else {}}
        if nf:
            m["free"] = {"fp": int(C2.multi_alarms(xf, t2.mu, t2.P, rs, hs).sum()), "n": int(nf * T)}
            hm, fam = C2.calibrate_multi(xf, t2.mu, t2.P, rs, target)
            m["matched"] = {"cal_fa_rate": float(fam), "conditions": per_cond(C2.multi_alarms(xt, t2.mu, t2.P, rs, hm)) if nt else {}}
        out["models"][nm] = m

    def rule_cusum(nm, s, k=0.5, extra=None):
        sv, st, sf = (np.asarray(v).reshape(n, T) for v, n in zip(s, (nv, nt, nf)))
        mu, sd = sv.mean(), sv.std() + 1e-12
        zv, zt, zf = (sv - mu) / sd, (st - mu) / sd, (sf - mu) / sd
        h, fa = detect.calibrate_threshold(zv, target, k)
        m = {"rule": "score->CUSUM", "k": k, "val_fa_rate": float(fa), **(extra or {}),
             "conditions": per_cond(detect.cusum_alarms(zt, h, k)) if nt else {}}
        if nf:
            m["free"] = {"fp": int(detect.cusum_alarms(zf, h, k).sum()), "n": int(nf * T)}
            hm, fam = detect.calibrate_threshold(zf, target, k)
            m["matched"] = {"cal_fa_rate": float(fam), "conditions": per_cond(detect.cusum_alarms(zt, hm, k)) if nt else {}}
        out["models"][nm] = m

    def shots(s, n):
        return s if n is None else rng.binomial(n, np.clip(s, 0, 1)) / n

    if task == "closed":
        X = (atr, av, at, af)
        rule_mewma("Classical MEWMA multi", X, MULTI)
        for r in R_GRID:
            rule_mewma(f"Classical MEWMA r={r}", X, (r,))
        t2c = C.T2().fit(atr)
        sc = lambda f: [f(flat(v)) for v in (av, at, af)]
        for k in K_GRID:
            rule_cusum("Classical T2->CUSUM" + ("" if k == 0.5 else f" k={k}"), sc(t2c.score), k)
        mh = models.Mahalanobis().fit(atr)
        rule_cusum("Mahalanobis", sc(mh.score))

        def zread(a, n, err=None):
            p1 = np.sin(a / 2) ** 2
            if err:
                p1 = p1 * (1 - err[1]) + (1 - p1) * err[0]
            return (1 - 2 * p1) if n is None else 1.0 - 2.0 * rng.binomial(n, p1) / n

        for n in (1, 4, 16, 64, None):
            lab = "exact" if n is None else n
            Z = tuple(zread(v, n) for v in X)
            rule_mewma(f"Z-MEWMA multi n={lab}", Z, MULTI, {"shots": n})
            for r in (R_GRID if n in (1, 16, None) else (0.05,)):
                rule_mewma(f"Z-MEWMA r={r} n={lab}", Z, (r,), {"shots": n})
            if n in (1, 16, None):
                t2z = C.T2().fit(Z[0])
                rule_cusum(f"Z-T2->CUSUM n={lab}", [t2z.score(flat(v)) for v in Z[1:]], 0.5, {"shots": n})
        for n in (1, 16):
            Z = tuple(zread(v, n, READOUT_ERR) for v in X)
            rule_mewma(f"Z-MEWMA multi n={n} + readout error", Z, MULTI, {"shots": n, "readout_error": READOUT_ERR})
        F = qsim.encode(atr).real
        w, V = np.linalg.eigh(F.T @ F / len(F)); w = w[::-1]; V = V[:, ::-1]
        out["optimal_loss_by_trash"] = {str(k): float(1 - w[: 2 ** (8 - k)].sum()) for k in range(1, 9)}
        f = lambda a: np.clip(1 - ((qsim.encode(a).real @ V[:, :32]) ** 2).sum(1), 0, 1)
        s0 = sc(f)
        for n in (None, 16, 1):
            rule_cusum(f"Spectral QAE k=3 n={'exact' if n is None else n}", [shots(v, n) for v in s0], 0.5,
                       {"shots": n, "val_loss": float(s0[0].mean())})
        for nm in ("AE h=1", "AE h=2", "AE large"):
            ae, hist, br, runs = S.fit_best_ae(cfg, nm, atr, flat(av), seed * 10 + fold, AE_HP["lr"], AE_HP["epochs"], cfg["restarts"])
            rule_cusum(nm, sc(lambda a: ae.mse(a - np.pi / 2)), 0.5, {"n_params": ae.n_params(), "val_loss": hist["val"][-1]})
    else:
        L = {"qae_l1": 1, "qae_l3": 3}[task]
        th, hist, br, runs = S.fit_best_qae(cfg, atr, flat(av), L, True, seed * 10 + fold, QAE_HP["lr"], QAE_HP["epochs"], cfg["restarts"])
        s0 = [qsim.score(flat(v), th) if len(v) else np.zeros(0) for v in (av, at, af)]
        ex = {"n_params": 16 * L, "val_loss": hist["val"][-1]}
        for k in K_GRID:
            rule_cusum(f"QAE L={L}" + ("" if k == 0.5 else f" k={k}"), s0, k, {"shots": None, **ex})
        for n in (1024, 16, 1):
            rule_cusum(f"QAE L={L} shots={n}", [shots(v, n) for v in s0], 0.5, {"shots": n, **ex})
    out["wall_s"] = time.time() - t0
    os.makedirs(RES, exist_ok=True)
    p = os.path.join(RES, f"{tag(name, B, seed, fold)}_{task}.json")
    json.dump(out, open(p + ".tmp", "w"))
    os.replace(p + ".tmp", p)
    return tag(name, B, seed, fold), task, out["wall_s"]


if __name__ == "__main__":
    mp.freeze_support()
    names = sys.argv[sys.argv.index("--datasets") + 1].split(",") if "--datasets" in sys.argv else list(DS)
    tasks = sys.argv[sys.argv.index("--tasks") + 1].split(",") if "--tasks" in sys.argv else ["qae_l3", "qae_l1", "closed"]
    units = [(n, B, s, f) for n in names for B in DS[n]["B"] for s in SEEDS for f in range(DS[n]["folds"])]
    todo = [(*u, t) for t in tasks for u in units if not os.path.exists(os.path.join(RES, f"{tag(*u)}_{t}.json"))]
    print(len(units), "units,", len(todo), "tasks", flush=True)
    with ProcessPoolExecutor(BASE["workers"], mp_context=mp.get_context("spawn")) as ex:
        for f in as_completed([ex.submit(prep, *u) for u in units]):
            print("data %s: train windows %d, val streams %d, test streams %d, change-free test streams %d" % f.result(), flush=True)
        for f in as_completed([ex.submit(job, *z) for z in todo]):
            print("done %s %s %.0fs" % f.result(), flush=True)
