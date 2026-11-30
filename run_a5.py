"""Amendment A5: the A4 pipeline, unchanged, on further sensor datasets, plus the two-basis (Z and X) signed readout.

Tasks per unit (dataset, warm-up B, seed):
  closed, qae_l1, qae_l3   exactly the A4 tasks (run_a4.job); the QAE tasks are run for the stream baseline only.
  closed2                  two-basis readout + multi-rate chart, its per-window control, and a classical two-moment chart.
USC-HAD is included for 'closed2' only (its A4 results stay in results/a4). One JSON per task in results/a5/. Resumable.

python -I run_a5.py [--datasets motionsense,wisdm,cwru,pamap2,uschad] [--tasks qae_l3,qae_l1,closed,closed2]
"""
import os, sys, json, time
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "src"))
import numpy as np
from concurrent.futures import ProcessPoolExecutor, as_completed
import multiprocessing as mp
import run_a4 as R4
import data_a5 as D5, charts as C, charts2 as C2, detect, pool

RES = os.path.join(ROOT, "results", "a5")
DATA = os.path.join(ROOT, "results", "a5_data")
A4DATA = R4.DATA
NEW = list(D5.SETS)
R4.DS.update({n: {"tol": D5.TOL, "B": (D5.B_WARM, 0), "folds": 1} for n in NEW})
MULTI = R4.MULTI
ZX_SHOTS = (1, 2, 8, 32, None)                 # shots per basis: total budget 2, 4, 16, 64 shots per window, and exact


def dataset(name, B, seed, fold):
    p = os.path.join(A4DATA if name == "uschad" else DATA, R4.tag(name, B, seed, fold) + ".npz")
    if os.path.exists(p):
        z = np.load(p, allow_pickle=False)
        return {k: z[k] for k in z.files}
    d = D5.load_switch(name, seed, B)
    os.makedirs(DATA, exist_ok=True)
    tmp = p + f".{os.getpid()}.tmp.npz"
    np.savez_compressed(tmp, **d)
    os.replace(tmp, p)
    return d


R4.dataset = dataset                            # run_a4.job / prep now read the A5 datasets and write to results/a5
R4.RES = RES


def prep(*u):
    return R4.prep(*u)


def job2(name, B, seed, fold):
    t0 = time.time()
    tol, target = R4.DS[name]["tol"], R4.BASE["fa_target_per_window"]
    d = dataset(name, B, seed, fold)
    atr, c, cond = d["a_tr"], d["c_te"], d["cond"]
    av, at, af = d["a_va"][:, B:], d["a_te"][:, B:], d["a_fa"][:, B:]
    cm = c - B
    nv, T, _ = av.shape
    nt, nf = at.shape[0], af.shape[0]
    flat = lambda x: x.reshape(-1, x.shape[-1])
    out = {"dataset": name, "B": int(B), "seed": seed, "fold": fold, "task": "closed2", "n_train_windows": int(len(atr)), "n_val_streams": int(nv),
           "n_test_streams": int(nt), "n_free_streams": int(nf), "monitored_windows": int(T), "models": {}}
    rng = np.random.default_rng([seed, fold, B, 950 + len(name)])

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

    def read(a, n, th, err=None):               # signed readout along the axis at angle th from Z: mean cos(a - th)
        p1 = np.sin((a - th) / 2) ** 2
        if err:
            p1 = p1 * (1 - err[1]) + (1 - p1) * err[0]
        return (1 - 2 * p1) if n is None else 1.0 - 2.0 * rng.binomial(n, p1) / n

    X = (atr, av, at, af)
    zx = lambda n, err=None: tuple(np.concatenate([read(v, n, 0.0, err), read(v, n, np.pi / 2, err)], axis=-1) for v in X)
    for n in ZX_SHOTS:
        lab = "exact" if n is None else f"{n}+{n}"
        Fz = zx(n)
        rule_mewma(f"ZX-MEWMA multi n={lab}", Fz, MULTI, {"shots": None if n is None else 2 * n})
        if n in (1, 8, None):
            t2 = C.T2().fit(Fz[0])
            rule_cusum(f"ZX-T2->CUSUM n={lab}", [t2.score(flat(v)) for v in Fz[1:]], 0.5, {"shots": None if n is None else 2 * n})
    for n in (1, 8):
        rule_mewma(f"ZX-MEWMA multi n={n}+{n} + readout error", zx(n, R4.READOUT_ERR), MULTI, {"shots": 2 * n, "readout_error": R4.READOUT_ERR})
    rule_mewma("Z-MEWMA multi n=2", tuple(read(v, 2, 0.0) for v in X), MULTI, {"shots": 2})
    X2 = tuple(np.concatenate([v, (v - np.pi / 2) ** 2], axis=-1) for v in X)
    rule_mewma("Classical two-moment MEWMA multi", X2, MULTI)
    t2 = C.T2().fit(X2[0])
    rule_cusum("Classical two-moment T2->CUSUM", [t2.score(flat(v)) for v in X2[1:]])
    out["wall_s"] = time.time() - t0
    os.makedirs(RES, exist_ok=True)
    p = os.path.join(RES, f"{R4.tag(name, B, seed, fold)}_closed2.json")
    json.dump(out, open(p + ".tmp", "w"))
    os.replace(p + ".tmp", p)
    return R4.tag(name, B, seed, fold), "closed2", out["wall_s"]


def job(name, B, seed, fold, task):
    return job2(name, B, seed, fold) if task == "closed2" else R4.job(name, B, seed, fold, task)


if __name__ == "__main__":
    mp.freeze_support()
    names = sys.argv[sys.argv.index("--datasets") + 1].split(",") if "--datasets" in sys.argv else NEW + ["uschad"]
    tasks = sys.argv[sys.argv.index("--tasks") + 1].split(",") if "--tasks" in sys.argv else ["qae_l3", "qae_l1", "closed", "closed2"]
    units = [(n, B, s, 0) for n in names for B in R4.DS[n]["B"] for s in R4.SEEDS]
    keep = lambda u, t: not ((t.startswith("qae") and u[1] == 0) or (u[0] == "uschad" and t != "closed2"))
    todo = [(*u, t) for t in tasks for u in units if keep(u, t) and not os.path.exists(os.path.join(RES, f"{R4.tag(*u)}_{t}.json"))]
    print(len(units), "units,", len(todo), "tasks", flush=True)
    W = R4.BASE["workers"]
    pool.run(prep, [u for u in units if u[0] != "uschad"], W, lambda u: os.path.exists(os.path.join(DATA, R4.tag(*u) + ".npz")),
             lambda r: "data %s: train windows %d, val streams %d, test streams %d, change-free test streams %d" % r)
    pool.run(job, todo, W, lambda z: os.path.exists(os.path.join(RES, f"{R4.tag(*z[:4])}_{z[4]}.json")), lambda r: "done %s %s %.0fs" % r)
