"""Checklist item 1: gradient check vs finite differences, and cross-check scores vs PennyLane (100 windows)."""
import json, sys, os, time
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import qsim

rng = np.random.default_rng(0)
out = {}
for entangle in (True, False):
    for L in (1, 3, 4):
        ang = rng.uniform(0, np.pi, (64, 8))
        th = rng.uniform(-np.pi, np.pi, (L, 2, 8))
        loss, g = qsim.loss_and_grad(ang, th, entangle)
        gn = np.zeros_like(th)
        h = 1e-6
        for idx in np.ndindex(*th.shape):
            tp, tm = th.copy(), th.copy()
            tp[idx] += h; tm[idx] -= h
            lp = 1 - qsim.fidelity(ang, tp, entangle).mean()
            lm = 1 - qsim.fidelity(ang, tm, entangle).mean()
            gn[idx] = (lp - lm) / (2 * h)
        err = float(np.abs(g - gn).max())
        out[f"grad_maxerr_L{L}_ent{int(entangle)}"] = err
        print(f"L={L} entangle={entangle}: max |adjoint - finite diff| = {err:.2e}")
        assert err < 1e-4

# PennyLane cross-check
import pennylane as qml
dev = qml.device("default.qubit", wires=8)  # lightning.qubit DLL is blocked by Windows Application Control

def make(L, entangle):
    @qml.qnode(dev)
    def circ(a, th):
        for q in range(8):
            qml.RY(a[q], wires=q)
        for l in range(L):
            for q in range(8):
                qml.RY(th[l, 0, q], wires=q)
            for q in range(8):
                qml.RZ(th[l, 1, q], wires=q)
            if entangle:
                for q in range(8):
                    qml.CNOT(wires=[q, (q + 1) % 8])
        return qml.probs(wires=[5, 6, 7])
    return circ

for entangle in (True, False):
    L = 3
    circ = make(L, entangle)
    ang = rng.uniform(0, np.pi, (100, 8))
    th = rng.uniform(-np.pi, np.pi, (L, 2, 8))
    mine = qsim.fidelity(ang, th, entangle)
    pl = np.array([circ(a, th)[0] for a in ang])
    d = float(np.abs(mine - pl).max())
    out[f"pennylane_maxdiff_ent{int(entangle)}"] = d
    print(f"PennyLane cross-check (100 windows, entangle={entangle}): max |diff| = {d:.2e}")
    assert d < 1e-9

# timing
ang = rng.uniform(0, np.pi, (256, 8)); th = rng.uniform(-.1, .1, (3, 2, 8))
t = time.time()
for _ in range(50): qsim.loss_and_grad(ang, th)
out["ms_per_train_step_L3_b256"] = (time.time() - t) / 50 * 1000
print("train step ms (L=3, batch 256):", out["ms_per_train_step_L3_b256"])
os.makedirs("results", exist_ok=True)
json.dump(out, open("results/checks_qsim.json", "w"), indent=1)
print("ALL CHECKS PASSED")
