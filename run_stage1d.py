"""Stage 1D (Amendment A2): few-shot signed readout with sequential accumulation vs QAE trash readout.

Confirmatory run on the evaluation seeds. All design choices (MEWMA r = 0.05, 1-body Z readout, method list)
were fixed on the tuning seed (9000) only. No training: every model here is closed-form.
One JSON per (seed, sigma) in results/stage1d/.   python run_stage1d.py
"""
import os, sys, json, time
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))
import yaml
import numpy as np
from concurrent.futures import ProcessPoolExecutor, as_completed
import multiprocessing as mp
import stage1_lib as S, qsim, detect, charts as C

CFG = yaml.safe_load(open(os.path.join(S.ROOT, "configs", "stage1.yaml")))
RES = os.path.join(S.ROOT, "results", "stage1d")
R_EWMA = 0.05
Z_SHOTS = [1, 2, 4, 16, 64, 256, 1024, None]
QAE_SHOTS = [1, 4, 16, 64, 256, 1024, None]


def tag(n):
    return "exact" if n is None else str(n)


def job(seed, sigma):
    t0 = time.time()
    cfg = CFG
    d = S.get_dataset(cfg, seed, sigma)
    atr = d["a_tr"].reshape(-1, 8); av = d["a_va"]; at = d["a_te"]; c = d["c_te"]; cond = d["cond"]
    nv, T, _ = av.shape; nt = at.shape[0]
    avf, atf = av.reshape(-1, 8), at.reshape(-1, 8)
    out = {"seed": seed, "sigma": sigma, "r_ewma": R_EWMA, "models": {}}

    def per_cond(al):
        return {cd: detect.event_eval(al[cond == cd], c[cond == cd], cfg["tolerance_windows"]) for cd in dict.fromkeys(cond)}

    def rule_mewma(name, xtr, xv, xt, extra=None):
        t2 = C.T2().fit(xtr)
        h, fa = C.calibrate_mewma(xv.reshape(nv, T, -1), t2.mu, t2.P, cfg["fa_target_per_window"], R_EWMA)
        al = C.mewma_alarms(xt.reshape(nt, T, -1), t2.mu, t2.P, h, R_EWMA)
        out["models"][name] = {"rule": "MEWMA", "threshold_h": float(h), "val_fa_rate": float(fa),
                               "conditions": per_cond(al), **(extra or {})}

    def rule_cusum(name, sv, st, extra=None):
        r = S.evaluate_scores(cfg, sv.reshape(nv, T), st.reshape(nt, T), c, cond)
        out["models"][name] = {"rule": "score->CUSUM", "threshold_h": r["threshold_h"], "val_fa_rate": r["val_fa_rate"],
                               "conditions": r["conditions"], **(extra or {})}

    # ---- classical twin / ceiling on the same 8 angles
    rule_mewma("Classical MEWMA (8 angles)", atr, avf, atf, {"shots": None, "n_params": 0})
    m = C.T2().fit(atr)
    rule_cusum("Classical T2->CUSUM (8 angles)", m.score(avf), m.score(atf), {"shots": None, "n_params": 0})

    # ---- signed Z readout of the encoded state (no trained circuit): <Z_i> = cos(a_i), P(bit=1) = sin^2(a_i/2)
    rng = np.random.default_rng([seed, int(sigma * 10), 77])

    def zread(a, n):
        if n is None:
            return np.cos(a)
        return 1.0 - 2.0 * rng.binomial(n, np.sin(a / 2) ** 2) / n

    ztr_exact = np.cos(atr)
    sw2 = ztr_exact.var(0)                      # between-window variance per qubit
    v = (1 - ztr_exact ** 2).mean(0)            # mean single-shot variance per qubit
    out["shot_law"] = {"sigma_w2": sw2.tolist(), "shot_var": v.tolist(), "n_star": (v / sw2).tolist()}
    for n in Z_SHOTS:
        xtr, xv, xt = zread(atr, n), zread(avf, n), zread(atf, n)
        rule_mewma(f"Z-MEWMA n={tag(n)}", xtr, xv, xt, {"shots": n, "n_params": 0, "two_qubit_gates": 0})
        if n in (1, 16, None):
            t2 = C.T2().fit(xtr)
            rule_cusum(f"Z-T2->CUSUM n={tag(n)}", t2.score(xv), t2.score(xt), {"shots": n, "n_params": 0})

    # ---- spectral (closed-form optimal) QAE: projector on top eigenvectors of the training density matrix
    F = qsim.encode(atr).real
    w, V = np.linalg.eigh(F.T @ F / len(F)); w = w[::-1]; V = V[:, ::-1]
    out["spectral"] = {"eigenvalues_top40": w[:40].tolist(),
                       "optimal_loss_by_trash": {str(k): float(1 - w[: 2 ** (8 - k)].sum()) for k in range(1, 9)}}

    def infid(a, dim):
        res = []
        for i in range(0, len(a), 8192):
            res.append(1 - ((qsim.encode(a[i:i + 8192]).real @ V[:, :dim]) ** 2).sum(1))
        return np.clip(np.concatenate(res), 0, 1)

    for k, dim in ((3, 32), (8, 1)):
        s_tr, s_v, s_t = infid(atr, dim), infid(avf, dim), infid(atf, dim)
        for n in (QAE_SHOTS if k == 3 else [1, 16, None]):
            samp = (lambda s: s) if n is None else (lambda s: rng.binomial(n, s) / n)
            ftr, fv, ft = samp(s_tr), samp(s_v), samp(s_t)
            rule_cusum(f"Spectral QAE k={k} CUSUM n={tag(n)}", fv, ft, {"shots": n, "val_loss": float(s_v.mean())})
            if k == 3 and n in (1, 16, None):
                rule_mewma(f"Spectral QAE k=3 EWMA n={tag(n)}", ftr[:, None], fv[:, None], ft[:, None], {"shots": n})
    out["wall_s"] = time.time() - t0
    os.makedirs(RES, exist_ok=True)
    p = os.path.join(RES, f"seed{seed}_{S.sigma_tag(sigma)}.json")
    json.dump(out, open(p + ".tmp", "w"))
    os.replace(p + ".tmp", p)
    return seed, sigma, out["wall_s"]


if __name__ == "__main__":
    mp.freeze_support()
    todo = [(s, g) for s in CFG["seeds"] for g in CFG["sigmas"]
            if not os.path.exists(os.path.join(RES, f"seed{s}_{S.sigma_tag(g)}.json"))]
    print(len(todo), "jobs", flush=True)
    with ProcessPoolExecutor(min(len(todo) or 1, CFG["workers"]), mp_context=mp.get_context("spawn")) as ex:
        for f in as_completed([ex.submit(job, s, g) for s, g in todo]):
            print("done seed=%d sigma=%s %.0fs" % f.result(), flush=True)
