"""Multivariate monitoring: band (nested trash) readout, T2 scores, MEWMA chart with calibrated threshold."""
import numpy as np

BAND_EDGES = np.array([0, 1, 2, 4, 8, 16, 32, 64, 128])  # rank bands: {0},{1},{2,3},{4..7},...,{128..255}
NB = len(BAND_EDGES)


def band_sums(p_ranked):
    """p_ranked (N, 256): outcome probabilities ordered by rank (rank 0 = all qubits zero / top eigenvector).
    Returns (N, 9) band probabilities. Band b >= 1 holds ranks [2^(b-1), 2^b)."""
    return np.add.reduceat(p_ranked, BAND_EDGES, axis=1)


def sample_freq(p, n, rng):
    """p (N, d) categorical probabilities -> empirical frequencies from n shots per row (exact if n is None)."""
    if n is None:
        return p
    p = np.clip(p, 0, None)
    p = p / p.sum(1, keepdims=True)
    return rng.multinomial(n, p) / n


class T2:
    """Hotelling T2 of a feature vector against change-free training mean/covariance (pseudo-inverse)."""
    def fit(self, x):
        self.mu = x.mean(0)
        self.cov = np.atleast_2d(np.cov(x.T))
        self.P = np.linalg.pinv(self.cov, rcond=1e-8)
        return self

    def score(self, x):
        d = x - self.mu
        return np.einsum("ni,ij,nj->n", d, self.P, d)


def mewma_alarms(x, mu, P, h, r=0.1):
    """x (n_streams, T, d). MEWMA w_t=(1-r)w_{t-1}+r(x_t-mu); alarm when w'Pw*(2-r)/r > h; reset w after alarm."""
    n, T, d = x.shape
    w = np.zeros((n, d))
    al = np.zeros((n, T), dtype=bool)
    c = (2 - r) / r
    for t in range(T):
        w = (1 - r) * w + r * (x[:, t] - mu)
        q = c * np.einsum("ni,ij,nj->n", w, P, w)
        hit = q > h
        al[:, t] = hit
        w[hit] = 0.0
    return al


def calibrate_mewma(xval, mu, P, target=1e-3, r=0.1, iters=40):
    total = xval.shape[0] * xval.shape[1]
    rate = lambda h: mewma_alarms(xval, mu, P, h, r).sum() / total
    lo, hi = 0.0, 1.0
    while rate(hi) > target and hi < 1e9:
        hi *= 2
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        if rate(mid) > target:
            lo = mid
        else:
            hi = mid
    return hi, rate(hi)
