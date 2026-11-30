"""A6 design check (no dataset): device-noise readout tables, their validation, and the cost of the noisy trained-QAE simulation.
python -I src/bench_noise_a6.py   (writes results/a6/bench_noise.json)"""
import os, sys, time, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import noise_a6 as NZ, qsim

out = {}
be = NZ.get_backend("brisbane")
lay = NZ.best_qubits(be)
print("layout", lay, flush=True)
t = time.time()
tabs, info = NZ.readout_tables(be, lay)
out["tables_s"] = time.time() - t
print("tables %.1fs" % out["tables_s"], info["Z"]["ops"], np.round(info["Z"]["readout_p1_given_0"], 4), flush=True)
i = len(NZ.GRID) // 2
print("Z p1 at pi/2:", tabs["Z"][:, i].round(4), " at 0:", tabs["Z"][:, 0].round(4), flush=True)
ang = np.random.default_rng(0).uniform(0.3, 2.8, (20, 8))
t = time.time()
out["validation"] = NZ.validate_tables(be, lay, tabs, ang, shots=4096)
print(out["validation"], "val %.1fs" % (time.time() - t), flush=True)
th = qsim.init_params(np.random.default_rng(1), 1) * 10
out["gate_order_diff"] = NZ.check_qae_matches_qsim(th, ang)
print("gate order diff", out["gate_order_diff"], flush=True)
t = time.time()
nq = NZ.NoisyQAE(be, th, seed=0)
out["qae"] = nq.info
print(nq.info, "transpile %.1fs" % (time.time() - t), flush=True)
A = np.random.default_rng(2).uniform(0.3, 2.8, (200, 8))
t = time.time()
f = nq.fidelity_read(A)
out["qae_s_per_window"] = (time.time() - t) / 200
print("noisy qae s/window %.4f" % out["qae_s_per_window"], flush=True)
out["routed_vs_qsim_max_abs_diff"] = float(np.abs(nq.fidelity_ideal(A[:50]) - qsim.fidelity(A[:50], th)).max())
print("routed circuit without noise vs qsim:", out["routed_vs_qsim_max_abs_diff"], flush=True)
print("noisy vs ideal", np.c_[f[:5], qsim.fidelity(A[:5], th)].round(4), flush=True)
os.makedirs(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "a6"), exist_ok=True)
json.dump(out, open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "a6", "bench_noise.json"), "w"), indent=1, default=str)
