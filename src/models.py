"""Classical autoencoders (NumPy, tanh hidden, linear output, MSE) and the Mahalanobis baseline.

Inputs are the shared 8 angles, centred by pi/2 (a fixed shift; equal to arctan(z/s)).
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import numpy as np

AE_ARCH = {
    "AE h=1": [8, 1, 8],
    "AE h=2": [8, 2, 8],
    "AE h=4": [8, 4, 8],
    "AE h=8": [8, 8, 8],
    "AE large": [8, 16, 4, 16, 8],
}


def n_params(sizes):
    return sum(a * b + b for a, b in zip(sizes[:-1], sizes[1:]))


class AE:
    def __init__(self, sizes, rng):
        self.sizes = sizes
        self.W, self.b = [], []
        for a, b in zip(sizes[:-1], sizes[1:]):
            lim = np.sqrt(6.0 / (a + b))
            self.W.append(rng.uniform(-lim, lim, (a, b)))
            self.b.append(np.zeros(b))

    def params(self):
        return self.W + self.b

    def forward(self, x, keep=False):
        acts = [x]
        h = x
        nl = len(self.W)
        for i in range(nl):
            h = h @ self.W[i] + self.b[i]
            if i < nl - 1:
                h = np.tanh(h)
            acts.append(h)
        return (h, acts) if keep else h

    def loss_grad(self, x):
        out, acts = self.forward(x, keep=True)
        n, d = x.shape
        diff = out - x
        loss = float((diff ** 2).mean())
        delta = 2 * diff / (n * d)
        gW, gb = [None] * len(self.W), [None] * len(self.W)
        for i in reversed(range(len(self.W))):
            gW[i] = acts[i].T @ delta
            gb[i] = delta.sum(0)
            if i > 0:
                delta = (delta @ self.W[i].T) * (1 - acts[i] ** 2)
        return loss, gW + gb

    def mse(self, x):
        return ((self.forward(x) - x) ** 2).mean(1)

    def n_params(self):
        return n_params(self.sizes)


def train_ae(model, x, xval, lr=0.01, epochs=40, batch=256, seed=0):
    rng = np.random.default_rng(seed)
    P = model.params()
    m = [np.zeros_like(p) for p in P]
    v = [np.zeros_like(p) for p in P]
    b1, b2, eps = 0.9, 0.999, 1e-8
    t = 0
    n = len(x)
    hist = {"train": [], "val": []}
    for ep in range(epochs):
        perm = rng.permutation(n)
        tot = 0.0
        for i in range(0, n, batch):
            xb = x[perm[i:i + batch]]
            loss, g = model.loss_grad(xb)
            t += 1
            for j, p in enumerate(P):
                m[j] = b1 * m[j] + (1 - b1) * g[j]
                v[j] = b2 * v[j] + (1 - b2) * g[j] ** 2
                p -= lr * (m[j] / (1 - b1 ** t)) / (np.sqrt(v[j] / (1 - b2 ** t)) + eps)
            tot += loss * len(xb)
        hist["train"].append(tot / n)
        hist["val"].append(float(model.mse(xval).mean()))
    return hist


class Mahalanobis:
    def fit(self, x):
        self.mu = x.mean(0)
        c = np.cov(x.T) + 1e-9 * np.eye(x.shape[1])
        self.P = np.linalg.inv(c)
        return self

    def score(self, x):
        d = x - self.mu
        return np.sqrt(np.einsum("ni,ij,nj->n", d, self.P, d))
