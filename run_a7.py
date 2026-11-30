"""Amendment A7 (2026-11-20): reviewer-driven additions, POST HOC with respect to A6 (see EXPERIMENT_PLAN.md, Amendment A7).
Same compressor angles, unit splits, false-alarm target and evaluation as A6 (run_a6.Ctx); results in results/a7/.
Tasks:
  base7     new baselines (BOCPD, RuLSIF, LSTM autoencoder, SSA-AN-AE, spectral QAE, classical emulation control), 9 datasets, seeds 0-19
  sens7     one-factor sensitivity of the combined rule (+ detection-versus-false-alarm curves for three baselines), 4 A6 datasets
  qaetune7  trained QAE with a tuning budget (L x learning rate, chosen by validation loss), 4 A6 datasets
  noise7    device noise: seeds 5-9 added, trained QAE on FakeTorino, classical contraction control
python -I run_a7.py --tasks base7,sens7,qaetune7,noise7 [--datasets ...] [--seeds 0-19] [--shard i/n]
"""
import os, sys, json, time, zlib
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "src"))
import numpy as np
from scipy.special import gammaln
import run_a6 as A6
import run_a4 as R4
import charts as C, models, qsim, detect, pool
import stage1_lib as S

RES7 = os.path.join(ROOT, "results", "a7")
NEW, OLD, BW = A6.NEW, A6.OLD, A6.BW
USCHAD_SPLIT = [5, 5, 4]                       # USC-HAD loader (A3/A4): 14 subjects, 5 : 5 : 4
flat = lambda v: None if v is None else v.reshape(-1, v.shape[-1])


class Ctx7(A6.Ctx):
    def __init__(self, name, B, seed, task):
        super().__init__(name, B, seed, task)
        d = self.d
        self.full = (d["a_va"], d["a_te"], d["a_fa"], d["a_nat"] if self.an is not None else None)   # with warm-up windows
        self.out["n_units"] = d["n_units"].tolist() if "n_units" in d else (USCHAD_SPLIT if name == "uschad" else None)
        self.out["test_units"] = d["test_units"].tolist() if "test_units" in d else None
        self.out["amendment"] = "A7 (post hoc)"

    def chunks(self):
        """training windows as contiguous chunks (n_chunks, T, d) (B > 0: chunks of T monitored windows)."""
        a = self.atr
        assert len(a) % self.T == 0, (len(a), self.T)
        return a.reshape(-1, self.T, a.shape[-1])

    def native(self, nm, alarm_full, cal_full, extra=None):
        """detector with its own decision rule on full streams; alarms evaluated on monitored windows only."""
        B = self.B
        al = lambda x, h: alarm_full(x, h)[:, B:]
        self._finish(nm, {"rule": "native", **(extra or {})}, al, cal_full, self.full)

    def save(self, t0, suffix):
        self.out["wall_s"] = time.time() - t0
        os.makedirs(RES7, exist_ok=True)
        p = os.path.join(RES7, f"{A6.tag(self.out['dataset'], self.B, self.out['seed'], 0)}_{suffix}.json")
        json.dump(self.out, open(p + ".tmp", "w"))
        os.replace(p + ".tmp", p)
        return A6.tag(self.out["dataset"], self.B, self.out["seed"], 0), suffix, self.out["wall_s"]


def bisect(rate_fn, target, lo=0.0, hi=1.0, iters=30, grow=True):
    """smallest threshold h with rate_fn(h) <= target (rate decreasing in h)."""
    if grow:
        while rate_fn(hi) > target and hi < 1e7:
            hi *= 2
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        if rate_fn(mid) > target:
            lo = mid
        else:
            hi = mid
    return hi, rate_fn(hi)


# ------------------------------------------------------------------------------------------------ BOCPD
class BOCPD:
    """Adams and MacKay (2007), independent normal-gamma model per feature, constant hazard. Vectorised over streams."""
    def __init__(self, xtr, lam=100.0, m=3, refractory=4):
        self.mu0, self.var0 = xtr.mean(0), xtr.var(0) + 1e-9
        self.k0, self.a0 = 1.0, 2.0
        self.b0 = self.var0 * (self.a0 - 1.0)
        self.lH, self.l1H = np.log(1.0 / lam), np.log(1.0 - 1.0 / lam)
        self.m, self.ref = m, refractory

    def short_mass_alarms(self, x, h, B):
        n, T, d = x.shape
        R = T + 1
        mu = np.broadcast_to(self.mu0, (n, R, d)).copy()
        kap = np.full((n, R), self.k0)
        alp = np.full((n, R), self.a0)
        bet = np.broadcast_to(self.b0, (n, R, d)).copy()
        logr = np.full((n, R), -np.inf); logr[:, 0] = 0.0
        since = np.zeros(n, int)
        al = np.zeros((n, T), bool)
        for t in range(T):
            xt = x[:, t][:, None, :]
            nu = 2 * alp
            sc2 = bet * (kap + 1)[..., None] / (alp * kap)[..., None]
            lp = (gammaln((nu + 1) / 2) - gammaln(nu / 2))[..., None] - 0.5 * np.log(nu[..., None] * np.pi * sc2) \
                 - (nu[..., None] + 1) / 2 * np.log1p((xt - mu) ** 2 / (nu[..., None] * sc2))
            lp = lp.sum(-1)                                               # (n, R)
            a = logr + lp
            grow = a[:, :-1] + self.l1H
            mx = np.max(a, 1, keepdims=True)
            cp = (mx + np.log(np.exp(a - mx).sum(1, keepdims=True))) + self.lH
            new = np.concatenate([cp, grow], 1)
            new -= (np.max(new, 1, keepdims=True) + np.log(np.exp(new - np.max(new, 1, keepdims=True)).sum(1, keepdims=True)))
            # parameter update: run length r+1 from r with x_t, r = 0 gets the prior
            mu_u = (kap[..., None] * mu + xt) / (kap + 1)[..., None]
            bet_u = bet + kap[..., None] * (xt - mu) ** 2 / (2 * (kap + 1))[..., None]
            mu = np.concatenate([np.broadcast_to(self.mu0, (n, 1, d)), mu_u[:, :-1]], 1)
            bet = np.concatenate([np.broadcast_to(self.b0, (n, 1, d)), bet_u[:, :-1]], 1)
            kap = np.concatenate([np.full((n, 1), self.k0), (kap + 1)[:, :-1]], 1)
            alp = np.concatenate([np.full((n, 1), self.a0), (alp + 0.5)[:, :-1]], 1)
            logr = new
            since += 1
            s = np.exp(logr[:, : self.m + 1]).sum(1)
            hit = (s > h) & (since > self.ref) & (t >= B)
            al[:, t] = hit
            if hit.any():                                                 # restart the detector after an alarm
                logr[hit] = -np.inf; logr[hit, 0] = 0.0
                mu[hit] = self.mu0; bet[hit] = self.b0; kap[hit] = self.k0; alp[hit] = self.a0
                since[hit] = 0
        return al


# ------------------------------------------------------------------------------------------------ RuLSIF
def rulsif_scores(x, sigma, k=5, alpha=0.1, lam=0.1):
    """symmetric alpha-relative Pearson divergence between the k windows before and the k most recent windows. x (n, T, d) -> (n, T)."""
    n, T, d = x.shape
    out = np.zeros((n, T))

    def pe(Yp, Yq):                                                       # samples from P (centres) and P'
        K = lambda A, Bm: np.exp(-((A[:, :, None, :] - Bm[:, None, :, :]) ** 2).sum(-1) / (2 * sigma ** 2))
        Kp, Kq = K(Yp, Yp), K(Yq, Yp)                                     # (m, k, k): phi(Y_i) over centres
        H = alpha / k * np.einsum("mik,mil->mkl", Kp, Kp) + (1 - alpha) / k * np.einsum("mik,mil->mkl", Kq, Kq)
        hv = Kp.mean(1)
        th = np.linalg.solve(H + lam * np.eye(k)[None], hv[..., None])[..., 0]
        gp, gq = np.einsum("mik,mk->mi", Kp, th), np.einsum("mik,mk->mi", Kq, th)
        return -alpha / 2 * (gp ** 2).mean(1) - (1 - alpha) / 2 * (gq ** 2).mean(1) + gp.mean(1) - 0.5
    ts = np.arange(2 * k - 1, T)
    ref = np.stack([x[:, t - 2 * k + 1: t - k + 1] for t in ts], 1).reshape(-1, k, d)
    tst = np.stack([x[:, t - k + 1: t + 1] for t in ts], 1).reshape(-1, k, d)
    sc = pe(ref, tst) + pe(tst, ref)
    out[:, ts] = sc.reshape(n, len(ts))
    return out


# ------------------------------------------------------------------------------------------------ LSTM autoencoder
def lstm_ae_scores(cx, seed, L=8, hidden=16, epochs=40, lr=1e-3, batch=256):
    import torch
    torch.set_num_threads(1)
    torch.manual_seed(seed)
    ctx = lambda a: np.stack([a[:, t - L + 1: t + 1] for t in range(L - 1, a.shape[1])], 1).reshape(-1, L, a.shape[-1])
    xtr = torch.tensor(ctx(cx.chunks() - np.pi / 2), dtype=torch.float32)
    xva = torch.tensor(ctx(cx.av - np.pi / 2), dtype=torch.float32)

    class Net(torch.nn.Module):
        def __init__(self):
            super().__init__()
            self.enc = torch.nn.LSTM(8, hidden, batch_first=True)
            self.dec = torch.nn.LSTM(hidden, hidden, batch_first=True)
            self.out = torch.nn.Linear(hidden, 8)

        def forward(self, x):
            _, (h, _) = self.enc(x)
            y, _ = self.dec(h[-1].unsqueeze(1).repeat(1, x.shape[1], 1))
            return self.out(y)
    net = Net()
    opt = torch.optim.Adam(net.parameters(), lr=lr)
    g = torch.Generator().manual_seed(seed)
    best, state, hist = np.inf, None, []
    for ep in range(epochs):
        net.train()
        for idx in torch.randperm(len(xtr), generator=g).split(batch):
            opt.zero_grad()
            loss = ((net(xtr[idx]) - xtr[idx]) ** 2).mean()
            loss.backward()
            opt.step()
        net.eval()
        with torch.no_grad():
            vl = float(((net(xva) - xva) ** 2).mean())
        hist.append(vl)
        if vl < best:
            best, state = vl, {k: v.clone() for k, v in net.state_dict().items()}
    net.load_state_dict(state)
    net.eval()
    B = cx.B

    def score(a):                                                         # a (n, T_full, 8) full streams -> (n * T_monitored,)
        if a is None:
            return None
        z = torch.tensor(np.stack([a[:, t - L + 1: t + 1] for t in range(B, a.shape[1])], 1).reshape(-1, L, 8) - np.pi / 2, dtype=torch.float32)
        with torch.no_grad():
            s = ((net(z) - z) ** 2).mean((1, 2)).numpy()
        return s.astype(float)
    n_par = sum(p.numel() for p in net.parameters())
    return [score(a) for a in cx.full], {"n_params": int(n_par), "best_val_loss": best, "epochs": epochs}


# ------------------------------------------------------------------------------------------------ SSA - adaptive normalisation - AE
def ssa_an_ae_scores(cx, seed, L=8, r=2, w=20, floor=0.5):
    ch = cx.chunks() - np.pi / 2                                          # (C, T, 8)
    U = []
    for j in range(8):
        H = np.stack([ch[:, t - L + 1: t + 1, j] for t in range(L - 1, ch.shape[1])], 1).reshape(-1, L)
        U.append(np.linalg.svd(H - 0.0, full_matrices=False)[2][:r].T)    # (L, r)
    var_g = ch.reshape(-1, 8).var(0)

    def pipe(a):                                                          # a (n, T, 8) centred -> normalised (n, T, 8)
        n, T, _ = a.shape
        den = a.copy()
        for t in range(L - 1, T):
            for j in range(8):
                lag = a[:, t - L + 1: t + 1, j]
                den[:, t, j] = (lag @ U[j] @ U[j].T)[:, -1]
        z = np.zeros_like(den)
        for t in range(T):
            past = den[:, max(0, t - w): t]
            m = past.mean(1) if t > 0 else np.zeros((n, 8))
            v = past.var(1) if t > 1 else np.broadcast_to(var_g, (n, 8))
            z[:, t] = (den[:, t] - m) / np.sqrt(v + floor * var_g)
        return z
    ztr = pipe(ch)[:, 1:].reshape(-1, 8)
    zva = pipe(cx.av - np.pi / 2)[:, 1:].reshape(-1, 8)
    cfg = dict(R4.BASE)
    rng = np.random.default_rng([seed, 909])
    best = None
    for rr in range(cfg["restarts"]):
        m = models.AE([8, 4, 8], np.random.default_rng([seed, 910, rr]))
        hist = models.train_ae(m, ztr, zva, lr=R4.AE_HP["lr"], epochs=R4.AE_HP["epochs"], batch=cfg["batch"], seed=int(rng.integers(1 << 30)))
        if best is None or hist["val"][-1] < best[0]:
            best = (hist["val"][-1], m)
    ae = best[1]
    B = cx.B
    sc = [None if a is None else ae.mse(pipe(a - np.pi / 2)[:, B:].reshape(-1, 8)) for a in cx.full]
    return sc, {"n_params": int(ae.n_params()), "ssa_lag": L, "ssa_rank": r, "norm_window": w}


# ------------------------------------------------------------------------------------------------ jobs
def job_base(name, B, seed):
    t0 = time.time()
    cx = Ctx7(name, B, seed, "base7")
    tr = cx.atr
    # BOCPD (native rule)
    bo = BOCPD(tr)
    cal = lambda x: bisect(lambda h: bo.short_mass_alarms(x, h, cx.B)[:, cx.B:].mean(), A6.TARGET, 0.0, 1.0, 25, grow=False)
    cx.native("BOCPD", lambda x, h: bo.short_mass_alarms(x, h, cx.B), cal, {"hazard": 1 / 100, "m": 3})
    # RuLSIF score -> CUSUM
    sub = tr[np.random.default_rng([seed, 911]).permutation(len(tr))[:500]]
    sig = float(np.median(np.sqrt(((sub[:, None] - sub[None]) ** 2).sum(-1))[np.triu_indices(len(sub), 1)]))
    cx.cusum("RuLSIF", [None if a is None else rulsif_scores(a, sig)[:, cx.B:].reshape(-1) for a in cx.full], extra={"sigma": sig, "k": 5})
    # LSTM autoencoder -> CUSUM
    sc, ex = lstm_ae_scores(cx, seed * 10 + 7)
    cx.cusum("LSTM-AE", sc, extra=ex)
    # SSA - adaptive normalisation - AE -> CUSUM (design of the earlier real-time pipelines)
    sc, ex = ssa_an_ae_scores(cx, seed * 10 + 8)
    cx.cusum("SSA-AN-AE", sc, extra=ex)
    # spectral (optimal) QAE, 3 trash qubits: projector on the top 32 eigenvectors of the training density matrix
    F = qsim.encode(tr).real
    w, V = np.linalg.eigh(F.T @ F / len(F)); V = V[:, ::-1][:, :32]

    def infid(a):
        a = flat(a)
        return np.clip(np.concatenate([1 - ((qsim.encode(a[i:i + 8192]).real @ V) ** 2).sum(1) for i in range(0, len(a), 8192)]), 0, 1)
    s0 = [None if v is None else infid(v) for v in cx.windows()[1:]]
    rng = np.random.default_rng([seed, 912])
    cx.cusum("Spectral QAE", s0, extra={"shots": None, "trash": 3})
    cx.cusum("Spectral QAE shots=16", [None if v is None else rng.binomial(16, v) / 16 for v in s0], extra={"shots": 16, "trash": 3})
    # classical emulation control: exact two-basis features with the expected shot-noise covariance added
    W = cx.windows()
    Fx = tuple(None if v is None else np.concatenate([np.cos(v), np.sin(v)], -1) for v in W)
    for n in (1, 8):
        class T2I(C.T2):
            def fit(self, x, n=n):
                super().fit(x)
                add = np.concatenate([(1 - x[:, :8] ** 2).mean(0), (1 - x[:, 8:] ** 2).mean(0)]) / n
                self.cov = self.cov + np.diag(add)
                self.P = np.linalg.pinv(self.cov, rcond=1e-8)
                return self
        cx.combined(f"Classical ZX Combined inflated n={n}+{n}", Fx, t2cls=T2I, extra={"inflation_shots": n})
    return cx.save(t0, "base7")


def qae_theta(name, seed):
    return np.array(json.load(open(os.path.join(A6.RES, f"{A6.tag(name, BW, seed, 0)}_qae_l1.json")))["theta"])


def job_sens(name, B, seed):
    t0 = time.time()
    cx = Ctx7(name, B, seed, "sens7")
    W = cx.windows()
    rng = np.random.default_rng([seed, 1950 + len(name)])
    cat = lambda Wx, f, g: tuple(None if v is None else np.concatenate([f(v), g(v)], -1) for v in Wx)
    feats = {n: cat(W, lambda v: A6.readout(v, n, 0.0, rng), lambda v: A6.readout(v, n, np.pi / 2, rng)) for n in (1, 8)}
    lab = {1: "1+1", 8: "8+8"}
    base_target, base_tol = A6.TARGET, A6.TOL
    for n in (1, 8):
        cx.combined(f"ZX-Combined n={lab[n]} [default]", feats[n])
    # baselines for the detection-versus-false-alarm curves and the W sensitivity
    cfg = dict(R4.BASE, tolerance_windows=A6.TOL)
    ae = S.fit_best_ae(cfg, "AE h=1", cx.atr, flat(cx.av), seed * 10, R4.AE_HP["lr"], R4.AE_HP["epochs"], cfg["restarts"])[0]
    s_ae = [None if v is None else ae.mse(flat(v) - np.pi / 2) for v in W[1:]]
    th = qae_theta(name, seed)
    s_q = [None if v is None else qsim.score(flat(v), th) for v in W[1:]]
    X2 = cat(W, lambda v: v, lambda v: (v - np.pi / 2) ** 2)

    def baselines(sfx):
        cx.cusum(f"AE h=1 {sfx}", s_ae)
        cx.cusum(f"QAE L=1 {sfx}", s_q)
        cx.combined(f"Classical two-moment Combined {sfx}", X2)
    for a in (2.5e-4, 5e-4, 1e-3, 2e-3, 4e-3):
        A6.TARGET = a
        for n in (1, 8):
            cx.combined(f"ZX-Combined n={lab[n]} [alpha={a:g}]", feats[n])
        baselines(f"[alpha={a:g}]")
    A6.TARGET = base_target
    for k in (0.25, 1.0):
        for n in (1, 8):
            cx.combined(f"ZX-Combined n={lab[n]} [k={k:g}]", feats[n], k=k)
    for rs in ((0.05,), (0.2,), (0.8,), (0.02, 0.1, 0.5)):
        for n in (1, 8):
            cx.combined(f"ZX-Combined n={lab[n]} [rates={','.join(f'{r:g}' for r in rs)}]", feats[n], rs=rs)
    A6.TOL = 10
    for n in (1, 8):
        cx.combined(f"ZX-Combined n={lab[n]} [W=10]", feats[n])
    baselines("[W=10]")
    A6.TOL = base_tol
    for dd in (2, 4, 6):
        Wd = tuple(None if v is None else v[..., :dd] for v in W)
        for n in (1, 8):
            cx.combined(f"ZX-Combined n={lab[n]} [d={dd}]", cat(Wd, lambda v: A6.readout(v, n, 0.0, rng), lambda v: A6.readout(v, n, np.pi / 2, rng)))
    for c in (0.5, 2.0):
        Wc = tuple(None if v is None else np.pi / 2 + np.arctan(np.tan(v - np.pi / 2) / c) for v in W)
        for n in (1, 8):
            cx.combined(f"ZX-Combined n={lab[n]} [s x{c:g}]", cat(Wc, lambda v: A6.readout(v, n, 0.0, rng), lambda v: A6.readout(v, n, np.pi / 2, rng)))
    for Bv in (5, 20):                                                    # other warm-up lengths: separate data (re-centred streams)
        cb = Ctx7(name, Bv, seed, "sens7")
        Wb = cb.windows()
        for n in (1, 8):
            Fb = cat(Wb, lambda v: A6.readout(v, n, 0.0, rng), lambda v: A6.readout(v, n, np.pi / 2, rng))
            cb.combined(f"ZX-Combined n={lab[n]} [B={Bv}]", Fb)
            cx.out["models"][f"ZX-Combined n={lab[n]} [B={Bv}]"] = cb.out["models"][f"ZX-Combined n={lab[n]} [B={Bv}]"]
    return cx.save(t0, "sens7")


def job_qaetune(name, B, seed):
    t0 = time.time()
    cx = Ctx7(name, B, seed, "qaetune7")
    cfg = dict(R4.BASE, tolerance_windows=A6.TOL)
    grid = []
    best = None
    for L in (1, 2):
        for lr in (0.01, 0.03, 0.1):
            th, hist, br, runs = S.fit_best_qae(cfg, cx.atr, flat(cx.av), L, True, seed * 10 + 31, lr, 80, cfg["restarts"])
            vl = float(hist["val"][-1])
            grid.append({"L": L, "lr": lr, "val_loss": vl})
            if best is None or vl < best[0]:
                best = (vl, th, L, lr)
    vl, th, L, lr = best
    cx.out.update(grid=grid, chosen={"L": L, "lr": lr, "val_loss": vl}, theta=th.tolist())
    s0 = [None if v is None else qsim.score(flat(v), th) for v in cx.windows()[1:]]
    rng = np.random.default_rng([seed, 1960])
    ex = {"n_params": int(th.size), "L": L, "lr": lr}
    cx.cusum("QAE tuned", s0, extra={"shots": None, **ex})
    for n in (1024, 16):
        cx.cusum(f"QAE tuned shots={n}", [None if v is None else rng.binomial(n, np.clip(v, 0, 1)) / n for v in s0], extra={"shots": n, **ex})
    return cx.save(t0, "qaetune7")


def job_noise(name, B, seed):
    import noise_a6 as NZ
    t0 = time.time()
    cx = Ctx7(name, B, seed, "noise7")
    W = cx.windows()
    rng = np.random.default_rng([seed, B, 1970 + len(name)])
    for b in A6.BACKENDS:
        tz = np.load(A6.tables_path(b) + ".npz")
        e = json.load(open(A6.tables_path(b) + ".json"))["transpiled"]
        p1 = lambda v, basis: None if v is None else NZ.p1_from_table(tz[basis], v)
        if seed >= 5:                                                     # seeds 0-4 were run in A6
            for n in (1, 8):
                lab = f"{n}+{n}"
                P = [(p1(v, "Z"), p1(v, "X")) for v in W]
                F = tuple(None if v is None else np.concatenate([A6.readout(v, n, 0.0, rng, pz), A6.readout(v, n, np.pi / 2, rng, px)], -1)
                          for v, (pz, px) in zip(W, P))
                ex = {"shots": 2 * n, "backend": b}
                cx.combined(f"ZX-Combined n={lab} [{b}]", F, extra=ex)
                if n == 8:
                    ez = np.array([e["Z"]["readout_p1_given_0"], e["Z"]["readout_p0_given_1"]])
                    exx = np.array([e["X"]["readout_p1_given_0"], e["X"]["readout_p0_given_1"]])
                    mit = lambda f, E: 1 - 2 * (((1 - f) / 2 - E[0]) / (1 - E[0] - E[1]))
                    Fm = tuple(None if v is None else np.concatenate([mit(v[..., :8], ez), mit(v[..., 8:], exx)], -1) for v in F)
                    cx.combined(f"ZX-Combined n={lab} [{b}] mitigated", Fm, extra=ex)
        # classical contraction control: ideal probabilities contracted per qubit, no gate noise
        lz = np.array(e["Z"]["readout_p1_given_0"]) + np.array(e["Z"]["readout_p0_given_1"])
        lx = np.array(e["X"]["readout_p1_given_0"]) + np.array(e["X"]["readout_p0_given_1"])
        con = lambda p, lam: lam / 2 + (1 - lam) * p
        F = tuple(None if v is None else np.concatenate([A6.readout(v, 8, 0.0, rng, con(np.sin(v / 2) ** 2, lz)),
                                                          A6.readout(v, 8, np.pi / 2, rng, con(np.sin((v - np.pi / 2) / 2) ** 2, lx))], -1) for v in W)
        cx.combined(f"ZX-Combined n=8+8 [contraction {b}]", F, extra={"shots": 16, "control": "contraction", "backend": b})
    th = qae_theta(name, seed)
    for b in (("brisbane", "torino") if seed >= 5 else ("torino",)):
        nq = NZ.NoisyQAE(NZ.get_backend(b), th, seed=seed)
        cx.out[f"qae_transpiled_{b}"] = {**nq.info, "backend": b}
        s0 = [None if v is None else 1 - nq.fidelity_read(v.reshape(-1, 8)) for v in W[1:]]
        ex = {"n_params": 16, "backend": b}
        cx.cusum(f"QAE L=1 [{b}]", s0, extra={"shots": None, **ex})
        for n in (1024, 16):
            cx.cusum(f"QAE L=1 shots={n} [{b}]", [None if v is None else rng.binomial(n, np.clip(v, 0, 1)) / n for v in s0], extra={"shots": n, **ex})
    return cx.save(t0, "noise7")


def job_bocpd(name, B, seed):
    """BOCPD with the run-length window m = 20 (= tolerance), chosen on synthetic i.i.d. streams only after the registered m = 3 detected
    21% of 1-sigma shifts there (sanity check unrelated to the evaluation data; see EXPERIMENT_PLAN.md, A7 deviation)."""
    t0 = time.time()
    cx = Ctx7(name, B, seed, "bocpd7")
    bo = BOCPD(cx.atr, m=20, refractory=21)
    cal = lambda x: bisect(lambda h: bo.short_mass_alarms(x, h, cx.B)[:, cx.B:].mean(), A6.TARGET, 0.0, 1.0, 25, grow=False)
    cx.native("BOCPD m=20", lambda x, h: bo.short_mass_alarms(x, h, cx.B), cal, {"hazard": 1 / 100, "m": 20})
    return cx.save(t0, "bocpd7")


JOBS = {"base7": job_base, "sens7": job_sens, "qaetune7": job_qaetune, "noise7": job_noise, "bocpd7": job_bocpd}


def job(*z):
    return JOBS[z[3]](*z[:3])


def done(z):
    return os.path.exists(os.path.join(RES7, f"{A6.tag(z[0], z[1], z[2], 0)}_{z[3]}.json"))


if __name__ == "__main__":
    arg = A6.arg
    tasks = arg("--tasks", "base7").split(",")
    names = arg("--datasets", ",".join(NEW + OLD)).split(",")
    seeds = A6.seeds_arg(arg("--seeds", "0-19"))
    i, n = map(int, arg("--shard", "0/1").split("/"))
    todo = []
    for t in tasks:
        ds = names if t in ("base7", "noise7", "bocpd7") else [x for x in names if x in NEW]
        ss = [s for s in seeds if s < 10] if t == "noise7" else seeds
        todo += [(nm, BW, s, t) for nm in ds for s in ss]
    todo = [z for z in todo if zlib.crc32(repr(z).encode()) % n == i and not done(z)]
    print(f"shard {i}/{n}: {len(todo)} tasks", flush=True)
    pool.run(job, todo, 1, done, lambda r: "done %s %s %.0fs" % r)
