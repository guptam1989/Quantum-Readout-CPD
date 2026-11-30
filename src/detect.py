"""CUSUM alarm rule, threshold calibration, event-level evaluation."""
import numpy as np

K_CUSUM = 0.5


def cusum_alarms(z, h, k=K_CUSUM):
    """z (n_streams, T) standardised scores -> boolean alarms (n_streams, T). g reset to 0 after an alarm."""
    n, T = z.shape
    g = np.zeros(n)
    al = np.zeros((n, T), dtype=bool)
    for t in range(T):
        g = np.maximum(0.0, g + z[:, t] - k)
        hit = g > h
        al[:, t] = hit
        g[hit] = 0.0
    return al


def calibrate_threshold(zval, target=1e-3, k=K_CUSUM, iters=50):
    """Smallest h (by bisection) such that alarms per window on change-free validation streams <= target."""
    total = zval.size
    def rate(h):
        return cusum_alarms(zval, h, k).sum() / total
    lo, hi = 0.0, 1.0
    while rate(hi) > target:
        hi *= 2
        if hi > 1e7:
            break
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        if rate(mid) > target:
            lo = mid
        else:
            hi = mid
    return hi, rate(hi)


def standardise(sc_val, sc_other):
    mu, sd = sc_val.mean(), sc_val.std() + 1e-12
    return (sc_val - mu) / sd, (sc_other - mu) / sd


def event_eval(alarms, c, tol=30):
    """alarms (n, T) bool; c (n,) change window. FP: alarms at t <= c (before the change).
    TP: first alarm in (c, c+tol]. Returns dict of tp, fp, fn, delays (windows), n_prewin."""
    n, T = alarms.shape
    t = np.arange(T)[None, :]
    c = np.asarray(c)[:, None]
    pre = alarms & (t <= c)
    inw = alarms & (t > c) & (t <= c + tol)
    detected = inw.any(1)
    first = np.argmax(inw, axis=1)
    delays = (first - c[:, 0])[detected]
    return {"tp": int(detected.sum()), "fp": int(pre.sum()), "fn": int((~detected).sum()),
            "delays": [int(d) for d in delays], "n_prewin": int((c + 1).sum())}
