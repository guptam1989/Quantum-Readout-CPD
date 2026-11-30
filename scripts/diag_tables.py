"""Diagnostic (post hoc, simulator check only): locate the windows/qubits where the per-qubit noise table disagrees with the
full 8-qubit sampled Aer run, and compare against an exact density-matrix marginal of the same measured circuit.
Writes results/a6/diag_tables_<backend>.json. Does not touch detection results."""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import noise_a6 as NZ
import run_a6 as RA
from qiskit import transpile
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel

b = sys.argv[1]
be = NZ.get_backend(b)
meta = json.load(open(RA.tables_path(b) + ".json"))
lay = meta["layout"]
tz = np.load(RA.tables_path(b) + ".npz")
a = RA.dataset("uschad", RA.BW, 0)["a_tr"]
sel = a[np.random.default_rng(7).permutation(len(a))[:200]]
nm = NoiseModel.from_backend(be)
out = {"backend": b, "layout": lay}
for basis in ("X", "Z"):
    qc, par = NZ._readout_circuit(basis)
    qc.measure_all()
    tq = transpile(qc, be, initial_layout=lay, optimization_level=1, seed_transpiler=0)
    out[basis + "_ops"] = dict(tq.count_ops())
    out[basis + "_measured_phys"] = [int(tq.layout.initial_layout[qc.qubits[i]]) for i in range(NZ.NQ)]
    sim = AerSimulator(noise_model=nm, max_parallel_threads=1, seed_simulator=0)
    res = sim.run(tq, shots=4096, memory=True, parameter_binds=[{par[q]: sel[:, q] for q in range(NZ.NQ)}]).result()
    pred = NZ.p1_from_table(tz[basis], sel)
    Z = np.zeros((len(sel), NZ.NQ))
    F = np.zeros((len(sel), NZ.NQ))
    for k in range(len(sel)):
        bits = np.array([[int(s[NZ.NQ - 1 - i]) for i in range(NZ.NQ)] for s in res.get_memory(k)], float)
        F[k] = bits.mean(0)
        Z[k] = (F[k] - pred[k]) / (np.sqrt(pred[k] * (1 - pred[k]) / 4096) + 1e-12)
    out[basis + "_maxabsz_per_qubit"] = np.abs(Z).max(0).round(2).tolist()
    out[basis + "_mean_z_per_qubit"] = Z.mean(0).round(2).tolist()
    out[basis + "_n_absz_gt4"] = int((np.abs(Z) > 4).sum())
    worst = np.argsort(-np.abs(Z).max(1))[:5]
    # exact marginals of the measured circuit for the worst windows: high-shot run with a different seed
    sim2 = AerSimulator(noise_model=nm, max_parallel_threads=1, seed_simulator=123)
    res2 = sim2.run(tq, shots=200000, parameter_binds=[{par[q]: sel[worst, q] for q in range(NZ.NQ)}]).result()
    rows = []
    for j, k in enumerate(worst):
        cnt = res2.get_counts(j)
        tot = sum(cnt.values())
        hi = np.array([sum(v for s, v in cnt.items() if s[NZ.NQ - 1 - i] == "1") / tot for i in range(NZ.NQ)])
        q = int(np.abs(Z[k]).argmax())
        rows.append({"window": int(k), "qubit": q, "angle": float(sel[k, q]), "table": float(pred[k, q]),
                     "freq_4096": float(F[k, q]), "freq_200000": float(hi[q]), "z": float(Z[k, q])})
    out[basis + "_worst"] = rows
os.makedirs(RA.RES, exist_ok=True)
json.dump(out, open(os.path.join(RA.RES, f"diag_tables_{b}.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
