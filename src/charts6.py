"""Amendment A6: combined alarm rule and shrinkage covariance.

Combined rule on one feature stream x_t (d features per window):
  (a) multi-rate MEWMA on x_t (rates rs; statistics q_j,t)            -- accumulate-then-test, suits small persistent changes
  (b) per-window Hotelling T2 of x_t, standardised with change-free validation mean/sd, one-sided CUSUM g_t (k = 0.5)
                                                                      -- score-then-accumulate, suits large abrupt changes
Alarm at t when  max( max_j q_j,t / (kappa h_j),  g_t / (kappa h_c) ) > 1;  every recursion restarts after an alarm.
h_j and h_c are each component's own threshold at the target rate on change-free validation streams; kappa >= 1 is then set by
bisection so that the UNION meets the target. Same construction as the A4 multi-rate chart; no change examples are used.
"""
import numpy as np
import charts as C
import detect


def ledoit_wolf(x):
    """Ledoit-Wolf (2004) shrinkage of the sample covariance towards mu * I. Returns (cov, shrinkage)."""
    x = x - x.mean(0)
    n, d = x.shape
    S = x.T @ x / n
    mu = np.trace(S) / d
    F = mu * np.eye(d)
    d2 = ((S - F) ** 2).sum()
    b2 = ((x ** 2).sum(1) ** 2).sum() - n * (S ** 2).sum()            # sum_k ||x_k x_k' - S||_F^2 (closed form)
    b2 = min(b2 / n ** 2, d2)
    s = b2 / d2 if d2 > 0 else 1.0
    return s * F + (1 - s) * S, float(s)


class T2LW(C.T2):
    def fit(self, x):
        self.mu = x.mean(0)
        self.cov, self.shrinkage = ledoit_wolf(x)
        self.P = np.linalg.pinv(self.cov, rcond=1e-8)
        return self


def union_alarms(x, mu, P, rs, hs, zs, hc, k=0.5):
    """x (n, T, d) features; zs (n, T) standardised per-window scores; hs (J,) MEWMA thresholds; hc CUSUM threshold (all already
    multiplied by kappa). Returns bool alarms (n, T)."""
    n, T, d = x.shape
    rs = np.asarray(rs, float)
    cj = (2 - rs) / rs / np.asarray(hs, float)
    w = np.zeros((n, len(rs), d))
    g = np.zeros(n)
    al = np.zeros((n, T), dtype=bool)
    for t in range(T):
        w = (1 - rs)[None, :, None] * w + rs[None, :, None] * (x[:, t] - mu)[:, None, :]
        q = np.einsum("nji,ik,njk->nj", w, P, w) * cj
        g = np.maximum(0.0, g + zs[:, t] - k)
        hit = (q > 1.0).any(1) | (g > hc)
        al[:, t] = hit
        w[hit] = 0.0
        g[hit] = 0.0
    return al


def calibrate_union(xcal, zcal, mu, P, rs, target=1e-3, k=0.5, iters=40):
    """Returns (hs, hc, kappa, calibration alarm rate)."""
    h0 = np.array([C.calibrate_mewma(xcal, mu, P, target, r)[0] for r in rs])
    c0 = detect.calibrate_threshold(zcal, target, k)[0]
    total = xcal.shape[0] * xcal.shape[1]
    rate = lambda kap: union_alarms(xcal, mu, P, rs, kap * h0, zcal, kap * c0, k).sum() / total
    lo, hi = 0.0, 1.0
    while rate(hi) > target and hi < 1e6:
        hi *= 2
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        if rate(mid) > target:
            lo = mid
        else:
            hi = mid
    return hi * h0, hi * c0, float(hi), rate(hi)
