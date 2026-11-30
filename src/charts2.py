"""Amendment A4 charts: multi-rate MEWMA with one joint false-alarm calibration, and calibration helpers.

A single-rate MEWMA is the special case of one rate. The multi-rate chart runs J MEWMA recursions in parallel and
alarms when any normalised statistic q_j / h_j exceeds kappa; all recursions restart after an alarm. h_j is each
chart's own threshold at the target rate, kappa >= 1 is then set so that the UNION meets the target.
No change examples are needed to set it.
"""
import numpy as np
import charts as C
import detect


def multi_alarms(x, mu, P, rs, hs):
    """x (n, T, d); rs, hs sequences of length J. Returns bool alarms (n, T)."""
    n, T, d = x.shape
    rs = np.asarray(rs, float)
    cj = (2 - rs) / rs / np.asarray(hs, float)
    w = np.zeros((n, len(rs), d))
    al = np.zeros((n, T), dtype=bool)
    for t in range(T):
        w = (1 - rs)[None, :, None] * w + rs[None, :, None] * (x[:, t] - mu)[:, None, :]
        q = np.einsum("nji,ik,njk->nj", w, P, w) * cj
        hit = (q > 1.0).any(1)
        al[:, t] = hit
        w[hit] = 0.0
    return al


def calibrate_multi(xcal, mu, P, rs, target=1e-3, iters=40):
    """Thresholds hs (already multiplied by kappa) and the calibration alarm rate."""
    h0 = np.array([C.calibrate_mewma(xcal, mu, P, target, r)[0] for r in rs])
    if len(rs) == 1:
        return h0, multi_alarms(xcal, mu, P, rs, h0).sum() / (xcal.shape[0] * xcal.shape[1])
    total = xcal.shape[0] * xcal.shape[1]
    rate = lambda k: multi_alarms(xcal, mu, P, rs, k * h0).sum() / total
    lo, hi = 0.0, 1.0
    while rate(hi) > target and hi < 1e6:
        hi *= 2
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        if rate(mid) > target:
            lo = mid
        else:
            hi = mid
    return hi * h0, rate(hi)


def ev(al, c, tol, start=0):
    """Event statistics when monitoring starts at window `start` (earlier windows are warm-up and ignored)."""
    return detect.event_eval(al[:, start:], np.asarray(c) - start, tol)
