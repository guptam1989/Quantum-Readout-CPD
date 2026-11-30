"""Batched exact-statevector 8-qubit quantum autoencoder (NumPy, CPU, single thread).

Circuit: RY angle encoding (one feature per qubit) -> L x [RY(q), RZ(q) on every qubit, ring of CNOTs].
Trainable parameters: theta[L, 2, n] (RY then RZ) = 16 L.  Last K qubits are trash qubits.
f = P(all trash qubits in |0>); loss = 1 - f; change score = 1 - f.
Qubit 0 is the most significant bit of the basis index.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import numpy as np

N = 8
K = 3
DIM = 1 << N
IDX = np.arange(DIM)
# z_q[b] = +1 if bit of qubit q in basis state b is 0 else -1
Z = np.stack([1 - 2 * ((IDX >> (N - 1 - q)) & 1) for q in range(N)]).astype(np.float64)  # (N, DIM)
TRASH_MASK = ((IDX & ((1 << K) - 1)) == 0).astype(np.float64)  # trash = last K qubits all zero


def _ring_perm():
    """Permutation p s.t. new_state[p[b]] = old_state[b] for the CNOT ring (0->1, 1->2, ..., 7->0)."""
    out = np.zeros(DIM, dtype=np.int64)
    for b in range(DIM):
        bits = [(b >> (N - 1 - q)) & 1 for q in range(N)]
        for q in range(N):
            t = (q + 1) % N
            bits[t] ^= bits[q]
        out[b] = sum(bit << (N - 1 - q) for q, bit in enumerate(bits))
    return out


PERM = _ring_perm()
INV = np.argsort(PERM)


def encode(angles):
    """angles (B, N) -> product state (B, DIM) complex128. RY(a)|0> = cos(a/2)|0> + sin(a/2)|1>."""
    B = angles.shape[0]
    psi = np.ones((B, 1), dtype=np.float64)
    for q in range(N):
        c = np.cos(angles[:, q] / 2)[:, None]
        s = np.sin(angles[:, q] / 2)[:, None]
        psi = np.concatenate([psi * c, psi * s], axis=1) if False else (
            np.stack([psi * c, psi * s], axis=2).reshape(B, -1))
    return psi.astype(np.complex128)


def _ry(psi, q, th, sign=1.0):
    """Apply RY(sign*th) on qubit q. psi (B, DIM)."""
    B = psi.shape[0]
    v = psi.reshape(B, 1 << q, 2, 1 << (N - 1 - q))
    c, s = np.cos(th / 2), sign * np.sin(th / 2)
    a, b = v[:, :, 0, :], v[:, :, 1, :]
    out = np.empty_like(v)
    out[:, :, 0, :] = c * a - s * b
    out[:, :, 1, :] = s * a + c * b
    return out.reshape(B, DIM)


def _y(psi, q):
    """Apply Pauli Y on qubit q."""
    B = psi.shape[0]
    v = psi.reshape(B, 1 << q, 2, 1 << (N - 1 - q))
    out = np.empty_like(v)
    out[:, :, 0, :] = -1j * v[:, :, 1, :]
    out[:, :, 1, :] = 1j * v[:, :, 0, :]
    return out.reshape(B, DIM)


def _rz_phase(thz, sign=1.0):
    """Diagonal of prod_q RZ(thz_q): exp(-i/2 sum_q thz_q z_q)."""
    return np.exp(-0.5j * sign * (thz @ Z))


def forward_state(angles, theta, entangle=True):
    psi = encode(angles)
    L = theta.shape[0]
    for l in range(L):
        for q in range(N):
            psi = _ry(psi, q, theta[l, 0, q])
        psi = psi * _rz_phase(theta[l, 1])
        if entangle:
            out = np.empty_like(psi)
            out[:, PERM] = psi
            psi = out
    return psi


def fidelity(angles, theta, entangle=True):
    """f = P(trash all |0>) per window, shape (B,)."""
    if angles.shape[0] > 4096:  # chunk to bound memory
        return np.concatenate([fidelity(angles[i:i + 4096], theta, entangle) for i in range(0, angles.shape[0], 4096)])
    psi = forward_state(angles, theta, entangle)
    return (np.abs(psi) ** 2) @ TRASH_MASK


def loss_and_grad(angles, theta, entangle=True):
    """Mean loss 1-f over the batch and its gradient w.r.t. theta via the adjoint method."""
    B = angles.shape[0]
    L = theta.shape[0]
    psi = forward_state(angles, theta, entangle)
    f = (np.abs(psi) ** 2) @ TRASH_MASK
    lam = psi * TRASH_MASK  # P|psi_N>
    grad = np.zeros_like(theta)
    for l in reversed(range(L)):
        if entangle:  # undo ring: new[b]=old[INV... ] ; old = new[PERM]
            psi = psi[:, PERM]
            lam = lam[:, PERM]
        # RZ block: df/dthz_q = Im sum conj(lam) z_q psi   (summed over batch)
        x = np.conj(lam) * psi
        grad[l, 1] = np.imag(x.sum(axis=0) @ Z.T)
        ph = _rz_phase(theta[l, 1], sign=-1.0)
        psi = psi * ph
        lam = lam * ph
        # RY gates (commute); df/dth = Im sum conj(lam) Y psi_after_gate  (G=Y, real-part form)
        for q in range(N):
            yp = _y(psi, q)
            grad[l, 0, q] = np.imag(np.sum(np.conj(lam) * yp))
            psi = _ry(psi, q, theta[l, 0, q], sign=-1.0)
            lam = _ry(lam, q, theta[l, 0, q], sign=-1.0)
    # f = <psi|P|psi>; df/dtheta = 2 Re<lam|(-i/2)G|psi> = Im<lam|G|psi>. Loss = 1-f, averaged.
    return 1.0 - f.mean(), -grad / B


def init_params(rng, L, scale=0.1):
    return rng.uniform(-scale, scale, size=(L, 2, N))


def train_qae(angles, theta0, val_angles, lr=0.03, epochs=40, batch=256, seed=0,
              entangle=True, track_val=True):
    """Adam on loss 1-f. Returns (final theta, history dict). Final params are used (as specified)."""
    rng = np.random.default_rng(seed)
    theta = theta0.copy()
    m = np.zeros_like(theta)
    v = np.zeros_like(theta)
    b1, b2, eps = 0.9, 0.999, 1e-8
    t = 0
    n = angles.shape[0]
    hist = {"train": [], "val": []}
    for ep in range(epochs):
        perm = rng.permutation(n)
        tot = 0.0
        for i in range(0, n, batch):
            xb = angles[perm[i:i + batch]]
            loss, g = loss_and_grad(xb, theta, entangle)
            t += 1
            m = b1 * m + (1 - b1) * g
            v = b2 * v + (1 - b2) * g * g
            theta = theta - lr * (m / (1 - b1 ** t)) / (np.sqrt(v / (1 - b2 ** t)) + eps)
            tot += loss * len(xb)
        hist["train"].append(tot / n)
        if track_val:
            hist["val"].append(float(1.0 - fidelity(val_angles, theta, entangle).mean()))
    return theta, hist


def score(angles, theta, entangle=True, shots=None, rng=None):
    f = fidelity(angles, theta, entangle)
    if shots is None:
        return 1.0 - f
    f = np.clip(f, 0.0, 1.0)
    return 1.0 - rng.binomial(shots, f) / shots


def count_two_qubit_gates(L, entangle=True):
    return L * N if entangle else 0
