"""Amendment A6: combined alarm rule, four untouched datasets (HARTH, HAR70+, DSADS, Paderborn), 20 seeds, shrinkage covariance,
named-backend device-noise model. Protocol, compressor, hyperparameters and false-alarm target are those of A4/A5.

Units: (dataset, B, seed), seeds 0-19 (A4/A5 used 0-4; seeds 5-19 are new splits of the same units for the five A5 datasets).
Tasks:
  tables   once per backend: device-noise readout tables + validation (results/a6/noise_tables_<backend>.npz / .json)
  closed6  every closed-form method (B = 10 and B = 0)
  qae_l1   trained QAE L=1 (B = 10), trained parameters stored
  noise    device-noise model (B = 10, seeds 0-4): signed readout on two IBM backends, trained QAE L=1 on one
One JSON per task in results/a6/. Resumable. Sharding for several PBS jobs: --shard i/n.

python -I run_a6.py --tasks tables,closed6,qae_l1,noise [--datasets ...] [--seeds 0-19] [--shard 0/4]
"""
import os, sys, json, time, platform
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "src"))
import numpy as np
import run_a4 as R4
import data_a4 as D4, data_a5 as D5, data_a6 as D6, charts as C, charts2 as C2, charts6 as C6, detect, models, qsim, pool
import stage1_lib as S

RES = os.path.join(ROOT, "results", "a6")
DATA = os.path.join(ROOT, "results", "a6_data")
OLD = ["uschad", "motionsense", "wisdm", "cwru", "pamap2"]
NEW = D6.NEW6
TOL, BW = D5.TOL, D5.B_WARM                                  # 20 windows, warm-up 10 (USC-HAD and every A5 dataset)
MULTI = R4.MULTI
TARGET = R4.BASE["fa_target_per_window"]
NOISE_SEEDS = (0, 1, 2, 3, 4)
BACKENDS = ("brisbane", "torino")
QAE_BACKEND = "brisbane"
tag = R4.tag


def dataset(name, B, seed):
    p = os.path.join(DATA, tag(name, B, seed, 0) + ".npz")
    if os.path.exists(p):
        z = np.load(p, allow_pickle=False)
        return {k: z[k] for k in z.files}
    if name == "uschad":
        d = D4.load_uschad(os.path.join(ROOT, "data", "uschad", "USC-HAD"), seed, B)
    elif name in NEW:
        d = D6.load_a6(name, seed, B)
    else:
        d = D5.load_switch(name, seed, B)
    os.makedirs(DATA, exist_ok=True)
    tmp = p + f".{os.getpid()}.tmp.npz"
    np.savez_compressed(tmp, **d)
    os.replace(tmp, p)
    return d


def prep(name, B, seed):
    d = dataset(name, B, seed)
    return tag(name, B, seed, 0), len(d["a_tr"]), d["a_va"].shape[0], d["a_te"].shape[0], d["a_fa"].shape[0], (d["a_nat"].shape[0] if "a_nat" in d else 0)


def env_info():
    import scipy
    v = {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__, "host": platform.node(), "cpu": platform.processor()}
    try:
        import qiskit, qiskit_aer, qiskit_ibm_runtime
        v.update(qiskit=qiskit.__version__, qiskit_aer=qiskit_aer.__version__, qiskit_ibm_runtime=qiskit_ibm_runtime.__version__)
    except Exception:
        pass
    return v


class Ctx:
    """Shared evaluation of one unit: monitored windows, rules with validation calibration, test, change-free test, matched, natural."""
    def __init__(self, name, B, seed, task):
        self.d = d = dataset(name, B, seed)
        self.B = B
        self.av, self.at, self.af = d["a_va"][:, B:], d["a_te"][:, B:], d["a_fa"][:, B:]
        self.an = d["a_nat"][:, B:] if "a_nat" in d and len(d["a_nat"]) else None
        self.atr = d["a_tr"]
        self.cm, self.cond = d["c_te"] - B, d["cond"]
        self.cn = d["c_nat"] - B if self.an is not None else None
        self.cond_nat = d["cond_nat"] if self.an is not None else None
        self.nv, self.T, _ = self.av.shape
        self.nt, self.nf = self.at.shape[0], self.af.shape[0]
        self.nn = 0 if self.an is None else self.an.shape[0]
        self.out = {"dataset": name, "B": int(B), "seed": seed, "task": task, "n_train_windows": int(len(self.atr)), "n_val_streams": int(self.nv),
                    "n_test_streams": int(self.nt), "n_free_streams": int(self.nf), "n_natural_streams": int(self.nn),
                    "monitored_windows": int(self.T), "env": env_info(), "models": {}}
        self.windows = lambda: (self.atr, self.av, self.at, self.af, self.an)

    def per_cond(self, al, natural=False):
        c, cond = (self.cn, self.cond_nat) if natural else (self.cm, self.cond)
        return {str(cd): detect.event_eval(al[cond == cd], c[cond == cd], TOL) for cd in dict.fromkeys(cond)}

    def _finish(self, nm, m, alarm_fn, cal_fn, x):
        """x = (val, test, free, natural) inputs of alarm_fn; cal_fn(cal_input) -> (params, rate)."""
        xv, xt, xf, xn = x
        prm, fa = cal_fn(xv)
        m["val_fa_rate"] = float(fa)
        m["conditions"] = self.per_cond(alarm_fn(xt, prm)) if self.nt else {}
        if self.nn:
            m["natural"] = self.per_cond(alarm_fn(xn, prm), natural=True)
        if self.nf:
            m["free"] = {"fp": int(alarm_fn(xf, prm).sum()), "n": int(self.nf * self.T)}
            pm, fam = cal_fn(xf)
            m["matched"] = {"cal_fa_rate": float(fam), "conditions": self.per_cond(alarm_fn(xt, pm)) if self.nt else {}}
        self.out["models"][nm] = m

    def mewma(self, nm, X, rs=MULTI, extra=None, t2cls=C.T2):
        xtr, xv, xt, xf, xn = X
        t2 = t2cls().fit(xtr)
        m = {"rule": "MEWMA", "rates": list(rs), **(extra or {})}
        if hasattr(t2, "shrinkage"):
            m["shrinkage"] = t2.shrinkage
        self._finish(nm, m, lambda x, h: C2.multi_alarms(x, t2.mu, t2.P, rs, h), lambda x: C2.calibrate_multi(x, t2.mu, t2.P, rs, TARGET), (xv, xt, xf, xn))

    def _std(self, s):
        """s = scores (val, test, free, natural) as flat arrays -> standardised (n, T) arrays with validation mean / sd."""
        sv = np.asarray(s[0]).reshape(self.nv, self.T)
        mu, sd = sv.mean(), sv.std() + 1e-12
        shp = (self.nv, self.nt, self.nf, self.nn)
        return [None if v is None else (np.asarray(v).reshape(n, self.T) - mu) / sd for v, n in zip(s, shp)]

    def cusum(self, nm, s, k=0.5, extra=None):
        z = self._std(s)
        m = {"rule": "score->CUSUM", "k": k, **(extra or {})}
        self._finish(nm, m, lambda x, h: detect.cusum_alarms(x, h, k), lambda x: detect.calibrate_threshold(x, TARGET, k), z)

    def combined(self, nm, X, rs=MULTI, k=0.5, extra=None, t2cls=C.T2):
        xtr, xv, xt, xf, xn = X
        t2 = t2cls().fit(xtr)
        flat = lambda v: None if v is None else t2.score(v.reshape(-1, v.shape[-1]))
        z = self._std([flat(v) for v in (xv, xt, xf, xn)])
        pair = lambda a, b: None if a is None else (a, b)
        m = {"rule": "combined MEWMA + T2->CUSUM", "rates": list(rs), "k": k, **(extra or {})}
        if hasattr(t2, "shrinkage"):
            m["shrinkage"] = t2.shrinkage
        kap = {}

        def cal(p):
            hs, hc, kappa, rate = C6.calibrate_union(p[0], p[1], t2.mu, t2.P, rs, TARGET, k)
            kap.setdefault("kappa", kappa)
            return (hs, hc), rate
        al = lambda p, h: C6.union_alarms(p[0], t2.mu, t2.P, rs, h[0], p[1], h[1], k)
        self._finish(nm, m, al, cal, (pair(xv, z[0]), pair(xt, z[1]), pair(xf, z[2]), pair(xn, z[3])))
        m["kappa"] = kap.get("kappa")

    def save(self, t0, suffix):
        self.out["wall_s"] = time.time() - t0
        os.makedirs(RES, exist_ok=True)
        p = os.path.join(RES, f"{tag(self.out['dataset'], self.B, self.out['seed'], 0)}_{suffix}.json")
        json.dump(self.out, open(p + ".tmp", "w"))
        os.replace(p + ".tmp", p)
        return tag(self.out["dataset"], self.B, self.out["seed"], 0), suffix, self.out["wall_s"]


def readout(a, n, th, rng, p1=None):
    """Signed readout of the encoded product state along the axis at angle th from Z (th = 0: Z, th = pi/2: X).
    p1: optional noisy outcome probabilities (device-noise model) replacing the ideal sin^2((a - th) / 2)."""
    if a is None:
        return None
    if p1 is None:
        p1 = np.sin((a - th) / 2) ** 2
    return (1 - 2 * p1) if n is None else 1.0 - 2.0 * rng.binomial(n, p1) / n


def job_closed(name, B, seed):
    t0 = time.time()
    cx = Ctx(name, B, seed, "closed6")
    rng = np.random.default_rng([seed, B, 1600 + len(name)])
    W = cx.windows()
    flat = lambda v: None if v is None else v.reshape(-1, v.shape[-1])
    cat = lambda f, g: tuple(None if v is None else np.concatenate([f(v), g(v)], axis=-1) for v in W)
    # signed readout, Z basis only (A4 method)
    for n in (1, 16, None):
        cx.mewma(f"Z-MEWMA multi n={'exact' if n is None else n}", tuple(readout(v, n, 0.0, rng) for v in W), extra={"shots": n})
    # two-basis readout: chart, per-window score, combined rule (the A6 method) on the SAME sampled features
    for n in (1, 8, None):
        lab = "exact" if n is None else f"{n}+{n}"
        F = cat(lambda v: readout(v, n, 0.0, rng), lambda v: readout(v, n, np.pi / 2, rng))
        ex = {"shots": None if n is None else 2 * n}
        cx.mewma(f"ZX-MEWMA multi n={lab}", F, extra=ex)
        t2 = C.T2().fit(F[0])
        cx.cusum(f"ZX-T2->CUSUM n={lab}", [None if v is None else t2.score(flat(v)) for v in F[1:]], extra=ex)
        cx.combined(f"ZX-Combined n={lab}", F, extra=ex)
    # classical references on the exact angles: sample and Ledoit-Wolf covariance
    X1 = W
    X2 = cat(lambda v: v, lambda v: (v - np.pi / 2) ** 2)
    for cov, cls in (("", C.T2), (" LW", C6.T2LW)):
        cx.mewma("Classical MEWMA multi" + cov, X1, t2cls=cls)
        cx.mewma("Classical two-moment MEWMA multi" + cov, X2, t2cls=cls)
        for lab, X in (("Classical T2->CUSUM", X1), ("Classical two-moment T2->CUSUM", X2)):
            t2 = cls().fit(X[0])
            cx.cusum(lab + cov, [None if v is None else t2.score(flat(v)) for v in X[1:]])
        cx.combined("Classical two-moment Combined" + cov, X2, t2cls=cls)
        cx.combined("Classical Combined" + cov, X1, t2cls=cls)
    mh = models.Mahalanobis().fit(cx.atr)
    cx.cusum("Mahalanobis", [None if v is None else mh.score(flat(v)) for v in W[1:]])
    cfg = dict(R4.BASE, tolerance_windows=TOL)
    for nm in ("AE h=1", "AE h=2"):
        ae, hist, br, runs = S.fit_best_ae(cfg, nm, cx.atr, flat(cx.av), seed * 10, R4.AE_HP["lr"], R4.AE_HP["epochs"], cfg["restarts"])
        cx.cusum(nm, [None if v is None else ae.mse(flat(v) - np.pi / 2) for v in W[1:]], extra={"n_params": ae.n_params(), "val_loss": hist["val"][-1]})
    return cx.save(t0, "closed6")


def job_qae(name, B, seed):
    t0 = time.time()
    cx = Ctx(name, B, seed, "qae_l1")
    cfg = dict(R4.BASE, tolerance_windows=TOL)
    flat = lambda v: v.reshape(-1, v.shape[-1])
    th, hist, br, runs = S.fit_best_qae(cfg, cx.atr, flat(cx.av), 1, True, seed * 10, R4.QAE_HP["lr"], R4.QAE_HP["epochs"], cfg["restarts"])
    cx.out.update(theta=th.tolist(), val_loss=hist["val"][-1], best_restart=int(br), restarts=runs)
    s0 = [None if v is None else (qsim.score(flat(v), th) if len(v) else np.zeros(0)) for v in cx.windows()[1:]]
    rng = np.random.default_rng([seed, B, 1700 + len(name)])
    ex = {"n_params": 16, "val_loss": hist["val"][-1]}
    cx.cusum("QAE L=1", s0, extra={"shots": None, **ex})
    for n in (1024, 16, 1):
        cx.cusum(f"QAE L=1 shots={n}", [None if v is None else rng.binomial(n, np.clip(v, 0, 1)) / n for v in s0], extra={"shots": n, **ex})
    return cx.save(t0, "qae_l1")


def tables_path(b):
    return os.path.join(RES, f"noise_tables_{b}")


def job_tables(b):
    import noise_a6 as NZ
    t0 = time.time()
    be = NZ.get_backend(b)
    lay = NZ.best_qubits(be)
    tabs, info = NZ.readout_tables(be, lay)
    a = dataset("uschad", BW, 0)["a_tr"]
    sel = a[np.random.default_rng(7).permutation(len(a))[:200]]
    val = NZ.validate_tables(be, lay, tabs, sel)
    os.makedirs(RES, exist_ok=True)
    np.savez(tables_path(b) + ".npz", Z=tabs["Z"], X=tabs["X"], grid=NZ.GRID)
    json.dump({**NZ.backend_info(be), "layout": lay, "transpiled": info, "validation": val, "env": env_info(), "wall_s": time.time() - t0},
              open(tables_path(b) + ".json", "w"), indent=1)
    return b, "tables", time.time() - t0


def job_noise(name, B, seed):
    import noise_a6 as NZ
    t0 = time.time()
    cx = Ctx(name, B, seed, "noise")
    W = cx.windows()
    rng = np.random.default_rng([seed, B, 1800 + len(name)])
    for b in BACKENDS:
        tz = np.load(tables_path(b) + ".npz")
        e = json.load(open(tables_path(b) + ".json"))["transpiled"]
        p1 = lambda v, basis: None if v is None else NZ.p1_from_table(tz[basis], v)
        for n in (1, 8):
            lab = f"{n}+{n}"
            P = [(p1(v, "Z"), p1(v, "X")) for v in W]
            F = tuple(None if v is None else np.concatenate([readout(v, n, 0.0, rng, pz), readout(v, n, np.pi / 2, rng, px)], axis=-1)
                      for v, (pz, px) in zip(W, P))
            ex = {"shots": 2 * n, "backend": b}
            cx.combined(f"ZX-Combined n={lab} [{b}]", F, extra=ex)
            cx.mewma(f"ZX-MEWMA multi n={lab} [{b}]", F, extra=ex)
            t2 = C.T2().fit(F[0])
            cx.cusum(f"ZX-T2->CUSUM n={lab} [{b}]", [None if v is None else t2.score(v.reshape(-1, 16)) for v in F[1:]], extra=ex)
            if n == 8:                       # readout-error mitigation (per-qubit assignment-matrix inversion; affine in each feature)
                ez = np.array([e["Z"]["readout_p1_given_0"], e["Z"]["readout_p0_given_1"]])
                exx = np.array([e["X"]["readout_p1_given_0"], e["X"]["readout_p0_given_1"]])
                mit = lambda f, E: 1 - 2 * (((1 - f) / 2 - E[0]) / (1 - E[0] - E[1]))
                Fm = tuple(None if v is None else np.concatenate([mit(v[..., :8], ez), mit(v[..., 8:], exx)], axis=-1) for v in F)
                cx.combined(f"ZX-Combined n={lab} [{b}] mitigated", Fm, extra=ex)
    q = json.load(open(os.path.join(RES, f"{tag(name, B, seed, 0)}_qae_l1.json")))
    th = np.array(q["theta"])
    be = NZ.get_backend(QAE_BACKEND)
    nq = NZ.NoisyQAE(be, th, seed=seed)
    cx.out["qae_transpiled"] = {**nq.info, "backend": QAE_BACKEND, "gate_order_check_max_abs_diff": NZ.check_qae_matches_qsim(th, cx.atr[:20])}
    tl = time.time()
    s0 = [None if v is None else 1 - nq.fidelity_read(v.reshape(-1, 8)) for v in W[1:]]
    cx.out["qae_noisy_sim_s_per_window"] = (time.time() - tl) / sum(0 if v is None else v[..., 0].size for v in W[1:])
    ex = {"n_params": 16, "backend": QAE_BACKEND}
    cx.cusum(f"QAE L=1 [{QAE_BACKEND}]", s0, extra={"shots": None, **ex})
    for n in (1024, 16):
        cx.cusum(f"QAE L=1 shots={n} [{QAE_BACKEND}]", [None if v is None else rng.binomial(n, np.clip(v, 0, 1)) / n for v in s0], extra={"shots": n, **ex})
    return cx.save(t0, "noise")


def job(*z):
    if z[-1] == "tables":
        return job_tables(z[0])
    name, B, seed, task = z
    return {"closed6": job_closed, "qae_l1": job_qae, "noise": job_noise}[task](name, B, seed)


def done(z):
    if z[-1] == "tables":
        return os.path.exists(tables_path(z[0]) + ".json")
    return os.path.exists(os.path.join(RES, f"{tag(z[0], z[1], z[2], 0)}_{z[3]}.json"))


def arg(flag, default):
    return sys.argv[sys.argv.index(flag) + 1] if flag in sys.argv else default


def seeds_arg(s):
    a, b = s.split("-") if "-" in s else (s, s)
    return list(range(int(a), int(b) + 1))


if __name__ == "__main__":
    import multiprocessing as mp
    mp.freeze_support()
    names = arg("--datasets", ",".join(NEW + OLD)).split(",")
    tasks = arg("--tasks", "tables,closed6,qae_l1,noise").split(",")
    seeds = seeds_arg(arg("--seeds", "0-19"))
    i, n = map(int, arg("--shard", "0/1").split("/"))
    W = int(os.environ.get("QAE_WORKERS", R4.BASE["workers"]))
    units = [(nm, B, s) for nm in names for B in (BW, 0) for s in seeds]
    todo = []
    if "tables" in tasks:
        todo += [(b, "tables") for b in BACKENDS]
    for t in ("qae_l1", "closed6", "noise"):                 # longest tasks first
        if t in tasks:
            todo += [(*u, t) for u in units if not (t != "closed6" and u[1] == 0) and not (t == "noise" and u[2] not in NOISE_SEEDS)]
    import zlib                                         # stable assignment of a task to a shard, independent of what is already done
    todo = [z for z in todo if zlib.crc32(repr(z).encode()) % n == i and not done(z)]
    print(f"shard {i}/{n}: {len(todo)} tasks, {W} workers", flush=True)
    need = sorted({(z[0], z[1], z[2]) for z in todo if z[-1] != "tables"} | ({("uschad", BW, 0)} if any(z[-1] == "tables" for z in todo) else set()))
    pool.run(prep, need, W, lambda u: os.path.exists(os.path.join(DATA, tag(*u, 0) + ".npz")),
             lambda r: "data %s: train windows %d, val streams %d, test streams %d, change-free test streams %d, natural streams %d" % r)
    # noise tasks need their unit's qae_l1 result and the backend tables: run them after everything else of this shard
    first = [z for z in todo if z[-1] != "noise"]
    pool.run(job, first, W, done, lambda r: "done %s %s %.0fs" % r)
    rest = [z for z in todo if z[-1] == "noise" and os.path.exists(os.path.join(RES, f"{tag(z[0], z[1], z[2], 0)}_qae_l1.json"))
            and all(os.path.exists(tables_path(b) + ".json") for b in BACKENDS)]
    pool.run(job, rest, W, done, lambda r: "done %s %s %.0fs" % r)
    if len(rest) < sum(z[-1] == "noise" for z in todo):
        print("some noise tasks wait for qae_l1 results or tables; rerun this command later", flush=True)
