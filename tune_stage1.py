"""Hyperparameter tuning on validation data only (30 random trials per model, EXPERIMENT_PLAN.md Section 3).

Uses a separate synthetic dataset (tuning_seed), never the evaluation seeds or any test stream.
Objective: final validation loss on change-free validation windows (QAE: 1 - P(trash=0); AE: MSE).
Same search space for both families. Resumable per trial: results/tuning/trials/<sigma>_<key>_<i>.json;
merged into results/tuning/<sigma>_<key>.json once all trials exist.
"""
import os, sys, json, time
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))
import yaml
import numpy as np
from concurrent.futures import ProcessPoolExecutor, as_completed
import multiprocessing as mp
import stage1_lib as S

CFG = yaml.safe_load(open(os.path.join(S.ROOT, "configs", "stage1.yaml")))
TUNE_KEYS = ["qae_l4", "qae_l3", "qae_l2", "qae_l1", "qae_noent", "ae_large", "ae_h8", "ae_h4", "ae_h2", "ae_h1"]
TD = os.path.join(S.ROOT, "results", "tuning")


def out_path(sigma, key):
    return os.path.join(TD, f"{S.sigma_tag(sigma)}_{key}.json")


def trial_path(sigma, key, i):
    return os.path.join(TD, "trials", f"{S.sigma_tag(sigma)}_{key}_{i}.json")


def draw_trials(key):
    sp = CFG["tuning_space"]
    rng = np.random.default_rng([CFG["tuning_seed"], sum(map(ord, key))])
    out = []
    for i in range(CFG["tuning_trials"]):
        lr = float(np.exp(rng.uniform(np.log(sp["lr_min"]), np.log(sp["lr_max"]))))
        out.append((lr, int(rng.choice(sp["epochs"]))))
    return out


def run_trial(sigma, key, i):
    p = trial_path(sigma, key, i)
    if os.path.exists(p):
        return sigma, key, i
    cfg = CFG
    d = S.get_dataset(cfg, cfg["tuning_seed"], sigma)
    a_tr, a_va = d["a_tr"].reshape(-1, 8), d["a_va"].reshape(-1, 8)
    lr, ep = draw_trials(key)[i]
    t = time.time()
    if key in S.QAE_TASKS:
        L, ent = S.QAE_TASKS[key], key != "qae_noent"
        th0 = S.qsim.init_params(np.random.default_rng([i, 7, L]), L)
        _, hist = S.qsim.train_qae(a_tr, th0, a_va, lr=lr, epochs=ep, batch=cfg["batch"], seed=i, entangle=ent)
    else:
        name = S.AE_TASKS[key]
        m = S.models.AE(S.models.AE_ARCH[name], np.random.default_rng([i, 8, len(name)]))
        hist = S.models.train_ae(m, a_tr - np.pi / 2, a_va - np.pi / 2, lr=lr, epochs=ep, batch=cfg["batch"], seed=i)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    json.dump({"trial": i, "lr": lr, "epochs": ep, "val_loss": float(hist["val"][-1]),
               "train_loss": float(hist["train"][-1]), "sec": time.time() - t}, open(p + ".tmp", "w"))
    os.replace(p + ".tmp", p)
    return sigma, key, i


def merge(sigma, key):
    n = CFG["tuning_trials"]
    ps = [trial_path(sigma, key, i) for i in range(n)]
    if not all(os.path.exists(p) for p in ps) or os.path.exists(out_path(sigma, key)):
        return None
    trials = [json.load(open(p)) for p in ps]
    best = min(trials, key=lambda z: z["val_loss"])
    res = {"sigma": sigma, "model": key, "tuning_seed": CFG["tuning_seed"], "n_trials": n,
           "objective": "final validation loss (change-free validation windows)", "best": best, "trials": trials}
    json.dump(res, open(out_path(sigma, key), "w"), indent=1)
    return best


def prep(sigma):
    S.get_dataset(CFG, CFG["tuning_seed"], sigma)
    return sigma


if __name__ == "__main__":
    mp.freeze_support()
    keys = [(s, k) for k in TUNE_KEYS for s in CFG["sigmas"] if not os.path.exists(out_path(s, k))]
    todo = [(s, k, i) for i in range(CFG["tuning_trials"]) for s, k in keys if not os.path.exists(trial_path(s, k, i))]
    # costliest models first
    todo.sort(key=lambda z: -S.QAE_TASKS.get(z[1], 0))
    print(f"{len(keys)} models, {len(todo)} trials to run", flush=True)
    ctx = mp.get_context("spawn")
    with ProcessPoolExecutor(CFG["workers"], mp_context=ctx) as ex:
        list(ex.map(prep, CFG["sigmas"]))
        futs = [ex.submit(run_trial, *z) for z in todo]
        for n, f in enumerate(as_completed(futs), 1):
            s, k, i = f.result()
            if n % 10 == 0:
                print(f"{n}/{len(futs)} trials", flush=True)
    for s, k in keys:
        b = merge(s, k)
        print(f"done sigma={s} {k}: best lr={b['lr']:.4f} epochs={b['epochs']} val={b['val_loss']:.5f}", flush=True)
