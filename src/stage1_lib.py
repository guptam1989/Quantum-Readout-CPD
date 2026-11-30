"""Stage 1 data preparation and per-model tasks (shared by run_stage1.py and tune_stage1.py)."""
import os, sys, json, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import data_synth as ds
import compress, qsim, models, detect

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

TASKS = ["qae_l4", "qae_l3", "qae_l2", "qae_l1", "qae_noent", "qae_untrained",
         "ae_large", "ae_h8", "ae_h4", "ae_h2", "ae_h1", "mahalanobis"]
QAE_TASKS = {"qae_l1": 1, "qae_l2": 2, "qae_l3": 3, "qae_l4": 4, "qae_noent": 3}
AE_TASKS = {"ae_h1": "AE h=1", "ae_h2": "AE h=2", "ae_h4": "AE h=4", "ae_h8": "AE h=8", "ae_large": "AE large"}
DISPLAY = {"qae_l1": "QAE L=1", "qae_l2": "QAE L=2", "qae_l3": "QAE L=3", "qae_l4": "QAE L=4",
           "qae_noent": "QAE no entanglement", "qae_untrained": "QAE untrained", **AE_TASKS,
           "mahalanobis": "Mahalanobis", "pca_k2": "PCA-residual k=2", "pca_k5": "PCA-residual k=5"}
TASKS += ["pca_k2", "pca_k5"]  # closed-form baselines added in amendment A1 (see EXPERIMENT_PLAN.md)


def sigma_tag(s):
    return f"s{s:g}"


def prep_path(cfg, seed, sigma, root=ROOT):
    return os.path.join(root, "results", "stage1_data", f"seed{seed}_{sigma_tag(sigma)}.npz")


def build_dataset(cfg, seed, sigma):
    """Generate streams -> descriptors -> fit compressor on train -> angles for all splits."""
    si = cfg["sigmas"].index(sigma) if sigma in cfg["sigmas"] else 7
    n_tr, n_va, n_te = cfg["n_train_streams"], cfg["n_val_streams"], cfg["n_test_per_condition"]
    r_tr = np.random.default_rng([seed, si, 1])
    r_va = np.random.default_rng([seed, si, 2])
    r_te = np.random.default_rng([seed, si, 3])
    d_tr = ds.descriptors(ds.make_streams(r_tr, n_tr, sigma))
    d_va = ds.descriptors(ds.make_streams(r_va, n_va, sigma))
    comp = compress.DescriptorPCACompressor(8).fit(d_tr.reshape(-1, d_tr.shape[-1]))
    a_tr = comp.angles(d_tr.reshape(-1, d_tr.shape[-1]))
    a_va = comp.angles(d_va.reshape(-1, d_va.shape[-1])).reshape(n_va, ds.NWIN, 8)
    a_te, c_te, cond = [], [], []
    for ty in cfg["change_types"]:
        for m in cfg["sizes"]:
            c = r_te.integers(ds.C_LO, ds.C_HI, n_te)
            x = ds.make_streams(r_te, n_te, sigma, ty, m, c)
            d = ds.descriptors(x)
            a_te.append(comp.angles(d.reshape(-1, d.shape[-1])).reshape(n_te, ds.NWIN, 8))
            c_te.append(c)
            cond += [f"{ty}|{m:g}"] * n_te
    return dict(a_tr=a_tr.reshape(n_tr, ds.NWIN, 8), a_va=a_va, a_te=np.concatenate(a_te), c_te=np.concatenate(c_te),
                cond=np.array(cond), comp_s=comp.s, pca_var=comp.explained_variance_ratio)


def get_dataset(cfg, seed, sigma, root=ROOT):
    p = prep_path(cfg, seed, sigma, root)
    if os.path.exists(p):
        z = np.load(p, allow_pickle=False)
        return {k: z[k] for k in z.files}
    d = build_dataset(cfg, seed, sigma)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    tmp = p + f".{os.getpid()}.tmp.npz"
    np.savez_compressed(tmp, **d)
    os.replace(tmp, p)
    return d


def hp(cfg, family, key, sigma):
    """Tuned hyperparameters if available, else the default."""
    p = os.path.join(ROOT, "results", "tuning", f"{sigma_tag(sigma)}_{key}.json")
    if os.path.exists(p):
        j = json.load(open(p))
        return {"lr": j["best"]["lr"], "epochs": j["best"]["epochs"], "source": "tuned"}
    base = cfg["qae_default"] if family == "qae" else cfg["ae_default"]
    return {"lr": base["lr"], "epochs": base["epochs"], "source": "default"}


def fit_best_qae(cfg, a_tr, a_va, L, entangle, seed, lr, epochs, restarts):
    best = None
    runs = []
    for r in range(restarts):
        rng = np.random.default_rng([seed, 100 + L, r, int(entangle)])
        th0 = qsim.init_params(rng, L)
        th, hist = qsim.train_qae(a_tr, th0, a_va, lr=lr, epochs=epochs, batch=cfg["batch"],
                                  seed=int(rng.integers(1 << 30)), entangle=entangle)
        vl = hist["val"][-1]
        runs.append({"restart": r, "final_val": vl, "final_train": hist["train"][-1]})
        if best is None or vl < best[0]:
            best = (vl, th, hist, r)
    return best[1], best[2], best[3], runs


def fit_best_ae(cfg, name, a_tr, a_va, seed, lr, epochs, restarts):
    xtr, xva = a_tr - np.pi / 2, a_va - np.pi / 2
    best, runs = None, []
    for r in range(restarts):
        rng = np.random.default_rng([seed, 200 + len(models.AE_ARCH[name]) + models.AE_ARCH[name][1], r])
        m = models.AE(models.AE_ARCH[name], rng)
        hist = models.train_ae(m, xtr, xva, lr=lr, epochs=epochs, batch=cfg["batch"], seed=int(rng.integers(1 << 30)))
        vl = hist["val"][-1]
        runs.append({"restart": r, "final_val": vl, "final_train": hist["train"][-1]})
        if best is None or vl < best[0]:
            best = (vl, m, hist, r)
    return best[1], best[2], best[3], runs


def evaluate_scores(cfg, sc_val, sc_te, c_te, cond):
    """sc_val (nv,T), sc_te (nt,T) -> calibrated threshold, per-condition event stats, validation FA rate."""
    zv, zt = detect.standardise(sc_val, sc_te)
    h, fa = detect.calibrate_threshold(zv, cfg["fa_target_per_window"], cfg["cusum_k"])
    al = detect.cusum_alarms(zt, h, cfg["cusum_k"])
    per = {}
    for cd in dict.fromkeys(cond):  # preserve order
        mk = cond == cd
        per[cd] = detect.event_eval(al[mk], c_te[mk], cfg["tolerance_windows"])
    return {"threshold_h": float(h), "val_fa_rate": float(fa), "val_score_mean": float(sc_val.mean()),
            "val_score_std": float(sc_val.std()), "conditions": per}


def latency_ms(fn, a, n=200):
    t = time.perf_counter()
    for i in range(n):
        fn(a[i:i + 1])
    return (time.perf_counter() - t) / n * 1000


def run_model_task(cfg, seed, sigma, task, quick=False):
    t0 = time.time()
    d = get_dataset(cfg, seed, sigma)
    a_tr, a_va = d["a_tr"].reshape(-1, 8), d["a_va"].reshape(-1, 8)
    nv, T, _ = d["a_va"].shape
    a_te = d["a_te"]
    nt = a_te.shape[0]
    c_te, cond = d["c_te"], d["cond"]
    flat_te = a_te.reshape(-1, 8)
    restarts = cfg["restarts"]
    out = {"task": task, "seed": seed, "sigma": sigma, "models": {}}

    def finish(name, sc_val, sc_te, extra):
        r = evaluate_scores(cfg, sc_val.reshape(nv, T), sc_te.reshape(nt, T), c_te, cond)
        r.update(extra)
        out["models"][name] = r

    if task in QAE_TASKS or task == "qae_untrained":
        if task == "qae_untrained":
            L, ent = 3, True
            rng = np.random.default_rng([seed, 300])
            th = rng.uniform(-np.pi, np.pi, (L, 2, 8))
            extra = {"n_params": 16 * L, "trained": False, "hp": None, "history": None}
        else:
            L, ent = QAE_TASKS[task], task != "qae_noent"
            h = hp(cfg, "qae", task, sigma)
            th, hist, br, runs = fit_best_qae(cfg, a_tr, a_va, L, ent, seed, h["lr"],
                                              h["epochs"] if not quick else 2, restarts)
            extra = {"n_params": 16 * L, "trained": True, "hp": h, "history": hist, "restarts": runs,
                     "best_restart": br}
        extra.update({"two_qubit_gates": qsim.count_two_qubit_gates(L, ent),
                      "latency_ms": latency_ms(lambda x: qsim.score(x, th, ent), flat_te)})
        sv = qsim.score(a_va, th, ent)
        st = qsim.score(flat_te, th, ent)
        finish(DISPLAY[task], sv, st, extra)
        if task == "qae_l3":
            rs = np.random.default_rng([seed, 400])
            for sh in cfg["shots"]:
                sv2 = qsim.score(a_va, th, ent, shots=sh, rng=rs)
                st2 = qsim.score(flat_te, th, ent, shots=sh, rng=rs)
                finish(f"QAE L=3 shots={sh}", sv2, st2, {**extra, "shots": sh, "history": None, "restarts": None})
    elif task in AE_TASKS:
        name = AE_TASKS[task]
        h = hp(cfg, "ae", task, sigma)
        m, hist, br, runs = fit_best_ae(cfg, name, a_tr, a_va, seed, h["lr"], h["epochs"] if not quick else 2, restarts)
        sv = m.mse(a_va - np.pi / 2)
        st = m.mse(flat_te - np.pi / 2)
        finish(name, sv, st, {"n_params": m.n_params(), "trained": True, "hp": h, "history": hist,
                              "restarts": runs, "best_restart": br,
                              "latency_ms": latency_ms(lambda x: m.mse(x - np.pi / 2), flat_te)})
    elif task.startswith("pca_k"):
        k = int(task[5:])
        mu = a_tr.mean(0)
        _, _, Vt = np.linalg.svd(a_tr - mu, full_matrices=False)
        Vk = Vt[:k]
        sc = lambda x: (((x - mu) - ((x - mu) @ Vk.T) @ Vk) ** 2).sum(1)
        finish(DISPLAY[task], sc(a_va), sc(flat_te),
               {"n_params": 0, "trained": False, "hp": None, "history": None, "latent_dim": k,
                "latency_ms": latency_ms(sc, flat_te)})
    elif task == "mahalanobis":
        mh = models.Mahalanobis().fit(a_tr)
        finish("Mahalanobis", mh.score(a_va), mh.score(flat_te),
               {"n_params": 0, "trained": False, "hp": None, "history": None,
                "latency_ms": latency_ms(mh.score, flat_te)})
    out["wall_s"] = time.time() - t0
    return out
