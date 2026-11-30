"""Amendment A6: named-backend device-noise model (IBM calibration snapshots shipped as fake backends in qiskit-ibm-runtime),
simulated with Qiskit Aer (density matrix, exact outcome probabilities) and the backend's own noise model
(NoiseModel.from_backend: depolarising + thermal-relaxation gate errors, per-qubit readout assignment errors).

Signed readout (product state, no two-qubit gate). With a local noise model, the 8 qubits stay independent, so the outcome
probability of qubit i depends only on its own angle: p1_i(a) is tabulated on a fine grid per physical qubit and basis
(gate noise from Aer, then the readout assignment matrix) and interpolated. `validate_tables` checks the tables and the
independence assumption against full 8-qubit Aer runs with sampled shots.

Trained QAE (L layers, CNOT ring): transpiled onto the backend (Sabre layout/routing, fixed seed); exact noisy marginal of the
3 trash qubits from Aer; readout assignment errors applied analytically; score = 1 - P(trash read as 000).
"""
import os
import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit.circuit import ParameterVector
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel

NQ = 8
TRASH = (5, 6, 7)                      # qsim: last K = 3 qubits (least significant bits) are the trash qubits
GRID = np.linspace(0.0, np.pi, 1441)   # 0.125 degree steps; angles of the compressor lie in (0, pi)


def get_backend(name):
    from qiskit_ibm_runtime import fake_provider as fp
    return {"brisbane": fp.FakeBrisbane, "torino": fp.FakeTorino}[name]()


def _sim(be):
    nm = NoiseModel.from_backend(be)
    return AerSimulator(method="density_matrix", noise_model=nm, max_parallel_threads=1, max_parallel_experiments=1), nm


def readout_errors(be, q):
    """(P(read 1 | prepared 0), P(read 0 | prepared 1)) of physical qubit q from the backend calibration."""
    p = be.properties()
    try:
        return float(p.qubit_property(q, "prob_meas1_prep0")[0]), float(p.qubit_property(q, "prob_meas0_prep1")[0])
    except Exception:
        e = float(p.readout_error(q))
        return e, e


def best_qubits(be, n=NQ):
    """The n physical qubits with the lowest readout error (no connectivity is needed for the product-state readout)."""
    p = be.properties()
    err = np.array([p.readout_error(q) if p.is_qubit_operational(q) else 1.0 for q in range(be.num_qubits)])
    return [int(q) for q in np.argsort(err)[:n]]


def backend_info(be):
    p = be.properties()
    return {"backend": be.name, "num_qubits": int(be.num_qubits), "calibration_date": str(p.last_update_date),
            "basis_gates": sorted(be.target.operation_names)}


def _readout_circuit(basis):
    a = ParameterVector("a", NQ)
    qc = QuantumCircuit(NQ)
    for q in range(NQ):
        qc.ry(a[q], q)
    if basis == "X":
        qc.h(range(NQ))
    return qc, a


def readout_tables(be, layout):
    """p1[basis] (NQ, len(GRID)): probability of reading 1 on logical qubit i at encoding angle GRID, including gate noise of the
    transpiled single-qubit gates and the readout assignment error of physical qubit layout[i]."""
    sim, _ = _sim(be)
    out, info = {}, {}
    for basis in ("Z", "X"):
        qc, a = _readout_circuit(basis)
        tq = transpile(qc, be, initial_layout=layout, optimization_level=1, seed_transpiler=0)
        phys = [tq.layout.initial_layout[qc.qubits[i]] for i in range(NQ)]
        for i, p in enumerate(phys):
            tq.save_probabilities(qubits=[p], label=f"p{i}")
        res = sim.run(tq, parameter_binds=[{a[q]: GRID for q in range(NQ)}]).result()
        p1 = np.array([[res.data(k)[f"p{i}"][1] for k in range(len(GRID))] for i in range(NQ)])
        e10 = np.array([readout_errors(be, p) for p in phys])           # (NQ, 2): P(1|0), P(0|1)
        out[basis] = p1 * (1 - e10[:, 1:2]) + (1 - p1) * e10[:, 0:1]
        info[basis] = {"physical_qubits": [int(p) for p in phys], "ops": dict(tq.count_ops()), "depth": int(tq.depth()),
                       "readout_p1_given_0": e10[:, 0].tolist(), "readout_p0_given_1": e10[:, 1].tolist()}
    return out, info


def p1_from_table(tab, a):
    """a (..., NQ) angles -> (..., NQ) probabilities of reading 1."""
    flat = a.reshape(-1, NQ)
    out = np.stack([np.interp(flat[:, i], GRID, tab[i]) for i in range(NQ)], axis=1)
    return out.reshape(a.shape)


def validate_tables(be, layout, tabs, angles, shots=4096, seed=0):
    """Full 8-qubit noisy Aer runs (sampled shots, readout error sampled by Aer) on `angles` (m, NQ) against the tables.
    Returns the largest |z| of the per-qubit frequencies and the largest |correlation| between two qubits' outcomes."""
    sim = AerSimulator(noise_model=NoiseModel.from_backend(be), max_parallel_threads=1, seed_simulator=seed)
    rep = {}
    for basis in ("Z", "X"):
        qc, a = _readout_circuit(basis)
        qc.measure_all()
        tq = transpile(qc, be, initial_layout=layout, optimization_level=1, seed_transpiler=0)
        res = sim.run(tq, shots=shots, memory=True, parameter_binds=[{a[q]: angles[:, q] for q in range(NQ)}]).result()
        zmax, cmax = 0.0, 0.0
        pred = p1_from_table(tabs[basis], angles)
        for k in range(len(angles)):
            bits = np.array([[int(s[NQ - 1 - i]) for i in range(NQ)] for s in res.get_memory(k)], float)   # qiskit little-endian
            f = bits.mean(0)
            se = np.sqrt(pred[k] * (1 - pred[k]) / shots) + 1e-12
            zmax = max(zmax, float(np.abs((f - pred[k]) / se).max()))
            c = np.corrcoef(bits.T)
            np.fill_diagonal(c, 0.0)
            cmax = max(cmax, float(np.nanmax(np.abs(c))))
        rep[basis] = {"n_windows": int(len(angles)), "shots": shots, "max_abs_z": zmax, "max_abs_pair_corr": cmax,
                      "corr_bound_3se": float(3 / np.sqrt(shots))}
    return rep


def qae_circuit(theta):
    """The qsim QAE: RY(a_q) encoding; per layer RY(theta[l,0,q]), RZ(theta[l,1,q]) on every qubit, then CNOT q -> q+1 (mod 8)
    applied sequentially for q = 0..7."""
    a = ParameterVector("a", NQ)
    qc = QuantumCircuit(NQ)
    for q in range(NQ):
        qc.ry(a[q], q)
    for l in range(theta.shape[0]):
        for q in range(NQ):
            qc.ry(float(theta[l, 0, q]), q)
            qc.rz(float(theta[l, 1, q]), q)
        for q in range(NQ):
            qc.cx(q, (q + 1) % NQ)
    return qc, a


def best_path(be, n=NQ):
    """The simple path of n physical qubits with the lowest sum of two-qubit gate errors (edges) and readout errors (nodes).
    Restricting routing to this path keeps the simulated register at n qubits (no routing ancillas)."""
    tgt, p = be.target, be.properties()
    g2 = [k for k in ("ecr", "cz", "cx") if k in tgt.operation_names][0]
    err = {}
    for (a, b), prop in tgt[g2].items():
        e = prop.error if prop is not None and prop.error is not None else 1.0
        err[frozenset((a, b))] = min(e, err.get(frozenset((a, b)), 1.0))
    adj = {}
    for e in err:
        a, b = tuple(e)
        adj.setdefault(a, set()).add(b)
        adj.setdefault(b, set()).add(a)
    ro = {q: p.readout_error(q) for q in adj}
    best = (np.inf, None)

    def dfs(path, cost):
        nonlocal best
        if cost >= best[0]:
            return
        if len(path) == n:
            best = (cost, list(path))
            return
        for nb in sorted(adj[path[-1]]):
            if nb not in path and err[frozenset((path[-1], nb))] < 0.5:
                path.append(nb)
                dfs(path, cost + err[frozenset((path[-2], nb))] + ro[nb])
                path.pop()
    for q in sorted(adj):
        if ro[q] < 0.5:
            dfs([q], ro[q])
    return best[1], g2


class NoisyQAE:
    def __init__(self, be, theta, seed=0):
        from qiskit.transpiler import CouplingMap
        self.be = be
        qc, self.a = qae_circuit(theta)
        path, g2 = best_path(be)
        loc = {q: i for i, q in enumerate(path)}
        edges = [[loc[a], loc[b]] for (a, b) in be.target[g2] if a in loc and b in loc]      # native directions only
        tl = transpile(qc, basis_gates=[g2, "rz", "sx", "x"], coupling_map=CouplingMap(edges), optimization_level=3, seed_transpiler=seed)
        fl = tl.layout.final_index_layout()                          # routing permutes qubits: trash read where they end up
        self.phys = [int(path[fl[i]]) for i in TRASH]
        self.tq = QuantumCircuit(be.num_qubits)
        self.tq.compose(tl, qubits=path, inplace=True)
        self.tq.save_probabilities(qubits=self.phys, label="trash")
        self.path = path
        self.sim, _ = _sim(be)
        e = np.array([readout_errors(be, p) for p in self.phys])
        # P(read 0 | true bit b) per trash qubit
        self.r0 = np.stack([1 - e[:, 0], e[:, 1]], axis=1)          # (3, 2)
        ops = dict(self.tq.count_ops())
        self.info = {"physical_path": [int(q) for q in path], "physical_trash_qubits": self.phys, "ops": {k: int(v) for k, v in ops.items()}, "depth": int(self.tq.depth()),
                     "two_qubit_gates": int(sum(v for k, v in ops.items() if k in ("ecr", "cz", "cx"))),
                     "active_qubits": int(len({self.tq.find_bit(q).index for inst in self.tq.data for q in inst.qubits}))}

    def fidelity_ideal(self, angles):
        """P(trash = 000) of the routed physical circuit WITHOUT noise (must equal qsim.fidelity)."""
        sim = AerSimulator(method="statevector", max_parallel_threads=1)
        res = sim.run(self.tq, parameter_binds=[{self.a[q]: angles[:, q] for q in range(NQ)}]).result()
        return np.array([res.data(k)["trash"][0] for k in range(len(angles))])

    def fidelity_read(self, angles, chunk=2000):
        """P(trash qubits read as 000) under gate + readout noise, exact (infinite shots). angles (m, NQ)."""
        out = []
        for i in range(0, len(angles), chunk):
            A = angles[i:i + chunk]
            res = self.sim.run(self.tq, parameter_binds=[{self.a[q]: A[:, q] for q in range(NQ)}]).result()
            P = np.array([res.data(k)["trash"] for k in range(len(A))])      # (m, 8), index bit j <-> self.phys[j] (little-endian)
            idx = np.arange(8)
            w = np.ones(8)
            for j in range(3):
                w = w * self.r0[j, (idx >> j) & 1]
            out.append(P @ w)
        return np.concatenate(out) if out else np.zeros(0)


def check_qae_matches_qsim(theta, angles):
    """Noiseless Aer statevector of qae_circuit against qsim.fidelity (sanity check of the gate order)."""
    import qsim
    from qiskit.quantum_info import Statevector
    qc, a = qae_circuit(theta)
    f = []
    for v in angles:
        sv = Statevector(qc.assign_parameters({a[q]: v[q] for q in range(NQ)}))
        f.append(float(sv.probabilities(qargs=list(TRASH))[0]))
    return float(np.abs(np.array(f) - qsim.fidelity(angles, theta)).max())
