"""Amendment A7, task hw7: two-basis readout on an IBM quantum processor (post hoc, see EXPERIMENT_PLAN.md, Amendment A7).

One dataset and seed. Training, validation, change-free test and test windows are all measured; the combined rule is then fitted,
calibrated and evaluated exactly as in A6. Windows are packed SLOTS per circuit on disjoint groups of 8 qubits (product states, no
two-qubit gate); every circuit is run with SHOTS shots in the Z basis and SHOTS shots in the X basis.

DEFAULT IS THE LOCAL SIMULATOR: a fake IBM backend (FakeKingston) with its Aer noise model, matrix-product-state method. Real hardware is
used only with --real. The account must already be saved on this machine (QiskitRuntimeService.save_account); no credential is read
from or written to the project. Every real job id is printed and appended to results/a7/hw7_jobs.log; results are fetched later with
"collect", never by resubmitting. Quantum time used is printed after collection.

  python -I hw7.py run [--dry]                         simulator: build, simulate, evaluate   -> results/a7/<tag>_hw7sim.json
  python -I hw7.py submit --real [--dry] [--backend ibm_kingston]   real QPU: submit only    -> results/a7/hw7_job.json, hw7_jobs.log
  python -I hw7.py collect                             real QPU: fetch result, print usage, evaluate -> results/a7/<tag>_hw7.json

A7 hardware extension (several datasets per job, datasets joined with "+"):
  python -I hw7.py runx [--dry] --datasets dsads+cwru                     simulator check of the batched path (suffix hw7xsimtest)
  python -I hw7.py submitx --real --backend ibm_fez --datasets a+b+c --part 1 [--cap-s 60]   -> results/a7/hw7x_job_fez_1.json
  python -I hw7.py collectx --job results/a7/hw7x_job_fez_1.json          -> results/a7/<tag>_hw7x_fez.json for every dataset of the job
"""
import os, sys, json, time
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "src"))
import numpy as np
import run_a6 as A6
import run_a7 as A7

JOBF = os.path.join(A7.RES7, "hw7_job.json")
LOGF = os.path.join(A7.RES7, "hw7_jobs.log")
NQ, SHOTS = 8, 8
FULL = {"train": 600, "val": 150, "free": 60, "test": None}            # None: every test stream
DRY = {"train": 100, "val": 10, "free": 6, "test": 12}


def sample(name, seed, sizes):
    d = A6.dataset(name, A6.BW, seed)
    B = A6.BW
    r = np.random.default_rng([seed, 2026])
    pick = lambda n, k: np.sort(r.permutation(n)[:k]) if k is not None else np.arange(n)
    idx = {"train": pick(len(d["a_tr"]), sizes["train"]), "val": pick(len(d["a_va"]), sizes["val"]),
           "free": pick(len(d["a_fa"]), sizes["free"]), "test": pick(len(d["a_te"]), sizes["test"])}
    blocks = {"train": d["a_tr"][idx["train"]], "val": d["a_va"][idx["val"]][:, B:].reshape(-1, NQ),
              "free": d["a_fa"][idx["free"]][:, B:].reshape(-1, NQ), "test": d["a_te"][idx["test"]][:, B:].reshape(-1, NQ)}
    return {k: v.tolist() for k, v in idx.items()}, blocks


def build(be, name, seed, sizes):
    """ISA circuits (Z and X) and parameter arrays for every window, packed SLOTS windows per circuit."""
    from qiskit import QuantumCircuit
    from qiskit.circuit import ParameterVector
    from qiskit.transpiler import generate_preset_pass_manager
    props = be.properties()
    err = sorted((props.readout_error(q), q) for q in range(be.num_qubits) if props.is_qubit_operational(q))
    slots = min(17, int(0.9 * len(err)) // NQ)
    layout = [q for _, q in err[: slots * NQ]]
    idx, blocks = sample(name, seed, sizes)
    allw = np.concatenate([blocks[k] for k in ("train", "val", "free", "test")])
    n_win = len(allw)
    n_circ = int(np.ceil(n_win / slots))
    vals = np.concatenate([allw, np.full((n_circ * slots - n_win, NQ), np.pi / 2)]).reshape(n_circ, slots * NQ)
    p = ParameterVector("a", slots * NQ)
    pm = generate_preset_pass_manager(backend=be, optimization_level=1, initial_layout=layout, seed_transpiler=0)
    pubs = []
    pos = {pp.name: i for i, pp in enumerate(p)}
    for basis in ("Z", "X"):
        qc = QuantumCircuit(slots * NQ)
        for q in range(slots * NQ):
            qc.ry(p[q], q)
        if basis == "X":
            qc.h(range(slots * NQ))
        qc.measure_all()
        isa = pm.run(qc)
        pubs.append((isa, vals[:, [pos[pp.name] for pp in isa.parameters]], SHOTS))
    info = {"backend": be.name, "layout": layout, "slots": slots, "dataset": name, "seed": seed, "n_windows": int(n_win), "n_circuits_per_basis": n_circ,
            "shots": SHOTS, "total_shots": 2 * n_circ * SHOTS, "sizes": {k: int(len(v)) for k, v in blocks.items()}, "sample_idx": idx,
            "calibration_date": str(props.last_update_date), "readout_error_mean": float(np.mean([e for e, _ in err[: slots * NQ]]))}
    return pubs, info


def bits(pub_result, n_win, slots):
    """BitArray (n_circ, shots) of the measured register -> per window (n_win, shots, NQ) outcome bits (qubit j = bit j)."""
    ba = pub_result.data.meas
    arr = np.unpackbits(ba.array, axis=-1, bitorder="big")[..., -ba.num_bits:][..., ::-1]
    n_circ, shots, _ = arr.shape
    return arr[..., : slots * NQ].reshape(n_circ, shots, slots, NQ).transpose(0, 2, 1, 3).reshape(n_circ * slots, shots, NQ)[:n_win]


def evaluate(info, bz, bx, suffix, extra=None):
    sizes = info["sizes"]
    order = ("train", "val", "free", "test")
    cut = np.cumsum([0] + [sizes[k] for k in order])
    sl = lambda k, a: a[cut[order.index(k)]: cut[order.index(k) + 1]]
    name, seed, idx = info["dataset"], info["seed"], info["sample_idx"]
    cx = A7.Ctx7(name, A6.BW, seed, suffix)
    T = cx.T
    cx.atr = cx.atr[idx["train"]]
    cx.av = cx.av[idx["val"]]; cx.nv = len(idx["val"])
    cx.af = cx.af[idx["free"]]; cx.nf = len(idx["free"])
    cx.at = cx.at[idx["test"]]; cx.nt = len(idx["test"])
    cx.cm, cx.cond = cx.cm[idx["test"]], cx.cond[idx["test"]]
    cx.an, cx.nn = None, 0
    tagb = "hardware" if (extra or {}).get("mode") == "real" else "simulated device"

    def feats(ns):
        f = np.concatenate([1 - 2 * bz[:, :ns].mean(1), 1 - 2 * bx[:, :ns].mean(1)], -1)
        return (sl("train", f), sl("val", f).reshape(-1, T, 16), sl("test", f).reshape(-1, T, 16), sl("free", f).reshape(-1, T, 16), None)
    for ns in (1, SHOTS):
        cx.combined(f"ZX-Combined n={ns}+{ns} [{tagb}]", feats(ns), extra={"shots": 2 * ns, "backend": info["backend"]})
    rng = np.random.default_rng([seed, 2027])                         # same windows, ideal sampling (paired reference)
    W = cx.windows()
    for ns in (1, SHOTS):
        F = tuple(None if v is None else np.concatenate([A6.readout(v, ns, 0.0, rng), A6.readout(v, ns, np.pi / 2, rng)], -1) for v in W)
        cx.combined(f"ZX-Combined n={ns}+{ns} [ideal, same windows]", F, extra={"shots": 2 * ns})
    allw = np.concatenate([cx.atr, cx.av.reshape(-1, 8), cx.af.reshape(-1, 8), cx.at.reshape(-1, 8)])
    pz, px = np.sin(allw / 2) ** 2, np.sin((allw - np.pi / 2) / 2) ** 2
    fz, fx = bz.mean(1), bx.mean(1)
    cx.out["hardware"] = {k: v for k, v in info.items() if k != "sample_idx"}
    cx.out["hardware"].update(extra or {})
    cx.out["hardware"].update(mean_abs_freq_minus_ideal_Z=float(np.abs(fz - pz).mean()), mean_abs_freq_minus_ideal_X=float(np.abs(fx - px).mean()),
                              mean_freq_minus_ideal_Z=float((fz - pz).mean()), mean_freq_minus_ideal_X=float((fx - px).mean()))
    np.savez_compressed(os.path.join(A7.RES7, f"{A6.tag(name, A6.BW, seed, 0)}_{suffix}_bits.npz"), bz=bz, bx=bx)
    print(cx.save(time.time(), suffix))
    for nm, m in cx.out["models"].items():
        V = list(m["conditions"].values())
        tp = sum(v["tp"] for v in V); fp = sum(v["fp"] for v in V); fn = sum(v["fn"] for v in V)
        print(f"{nm:45s} F1 {2 * tp / max(1, 2 * tp + fp + fn):.3f}  free FA/1000 {1000 * m['free']['fp'] / m['free']['n']:.2f}")


def run_sim(sizes):
    from qiskit_ibm_runtime.fake_provider import FakeKingston
    from qiskit_aer.noise import NoiseModel
    from qiskit_aer.primitives import SamplerV2
    be = FakeKingston()
    pubs, info = build(be, A6.arg("--dataset", "dsads"), int(A6.arg("--seed", "0")), sizes)
    print(json.dumps({k: v for k, v in info.items() if k not in ("sample_idx", "layout")}, indent=1), flush=True)
    sampler = SamplerV2(seed=7, options={"backend_options": {"method": "matrix_product_state", "noise_model": NoiseModel.from_backend(be),
                                                             "max_parallel_threads": 1}})
    t0 = time.time()
    res = sampler.run(pubs).result()
    n = info["n_windows"]
    evaluate(info, bits(res[0], n, info["slots"]), bits(res[1], n, info["slots"]), "hw7sim", {"simulator_wall_s": time.time() - t0, "mode": "simulator"})


def submit(sizes, backend_name):
    from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2
    svc = QiskitRuntimeService()
    be = svc.backend(backend_name) if backend_name else svc.least_busy(operational=True, simulator=False, min_num_qubits=136)
    pubs, info = build(be, A6.arg("--dataset", "dsads"), int(A6.arg("--seed", "0")), sizes)
    print(f"submitting to {be.name}: {info['n_circuits_per_basis']} circuits per basis x 2 bases x {SHOTS} shots = {info['total_shots']} shots", flush=True)
    t_sub = time.time()
    job = SamplerV2(mode=be).run(pubs)
    info.update(job_id=job.job_id(), submitted_unix=t_sub, mode="real", dry=sizes is DRY)
    os.makedirs(A7.RES7, exist_ok=True)
    json.dump(info, open(JOBF, "w"), indent=1)
    with open(LOGF, "a") as f:
        f.write(f"{time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime(t_sub))} job {job.job_id()} backend {be.name} windows {info['n_windows']} "
                f"circuits/basis {info['n_circuits_per_basis']} shots {info['total_shots']} dry {sizes is DRY}\n")
    print("job id:", job.job_id(), "(saved to", LOGF + ")")


def collect():
    from qiskit_ibm_runtime import QiskitRuntimeService
    info = json.load(open(JOBF))
    job = QiskitRuntimeService().job(info["job_id"])
    print("status:", job.status(), flush=True)
    res = job.result()
    t_done = time.time()
    usage = None
    try:
        usage = job.usage()
    except Exception:
        pass
    met = job.metrics() if hasattr(job, "metrics") else {}
    print("quantum time used (job.usage):", usage, "s; metrics usage:", met.get("usage"))
    with open(LOGF, "a") as f:
        f.write(f"{time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime(t_done))} collected {info['job_id']} usage_s {usage} metrics_usage {met.get('usage')}\n")
    n = info["n_windows"]
    suffix = "hw7" if not info.get("dry") else "hw7dry"
    evaluate(info, bits(res[0], n, info["slots"]), bits(res[1], n, info["slots"]), suffix,
             {"usage_s": usage, "metrics_usage": met.get("usage"), "timestamps": {k: str(v) for k, v in (met.get("timestamps") or {}).items()},
              "wall_submit_to_result_s": t_done - info["submitted_unix"], "job_id": info["job_id"], "mode": "real"})


# ------------------------------------------------------------------ A7 hardware extension: several datasets per job, several devices
QPU_A, QPU_B, RU_PER_S = 2.6, 0.0028, 0.0147        # from the two hw7 jobs: QPU seconds ~ a + b * circuits (both bases); RU per QPU second


def jobfile_x(backend, part, dry):
    return os.path.join(A7.RES7, f"hw7x_job_{backend.replace('ibm_', '')}_{part}{'_dry' if dry else ''}.json")


def pubs_x(be, names, seed, sizes):
    pubs, infos = [], []
    for nm in names:
        p, info = build(be, nm, seed, sizes)
        pubs += p
        infos.append(info)
    return pubs, infos


def evaluate_x(res, infos, suffix, extra):
    for i, info in enumerate(infos):
        n = info["n_windows"]
        evaluate(info, bits(res[2 * i], n, info["slots"]), bits(res[2 * i + 1], n, info["slots"]), suffix, extra)


def run_sim_x(sizes, names):
    """simulator check of the batched path (FakeKingston noise model); output suffix hw7xsimtest, not used by the aggregation."""
    from qiskit_ibm_runtime.fake_provider import FakeKingston
    from qiskit_aer.noise import NoiseModel
    from qiskit_aer.primitives import SamplerV2
    be = FakeKingston()
    pubs, infos = pubs_x(be, names, int(A6.arg("--seed", "0")), sizes)
    sampler = SamplerV2(seed=7, options={"backend_options": {"method": "matrix_product_state", "noise_model": NoiseModel.from_backend(be),
                                                             "max_parallel_threads": 1}})
    res = sampler.run(pubs).result()
    evaluate_x(res, infos, "hw7xsimtest", {"mode": "simulator"})


def submit_x(sizes, backend_name, names, part, cap_s):
    from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2
    be = QiskitRuntimeService().backend(backend_name)
    pubs, infos = pubs_x(be, names, int(A6.arg("--seed", "0")), sizes)
    ncirc = 2 * sum(i["n_circuits_per_basis"] for i in infos)
    nwin = sum(i["n_windows"] for i in infos)
    est = QPU_A + QPU_B * ncirc
    print(f"{be.name} part {part}: {names}, {nwin} windows, {ncirc} circuits, estimated {est:.0f} QPU s ({RU_PER_S * est:.2f} RU)", flush=True)
    if est > cap_s:
        sys.exit(f"estimate {est:.0f} s exceeds the cap of {cap_s:.0f} s, nothing submitted")
    t_sub = time.time()
    job = SamplerV2(mode=be).run(pubs)
    rec = {"job_id": job.job_id(), "backend": be.name, "part": part, "datasets": names, "submitted_unix": t_sub, "mode": "real",
           "dry": sizes is DRY, "n_circuits_total": ncirc, "n_windows_total": nwin, "estimated_qpu_s": est, "infos": infos}
    os.makedirs(A7.RES7, exist_ok=True)
    json.dump(rec, open(jobfile_x(be.name, part, sizes is DRY), "w"), indent=1)
    with open(LOGF, "a") as f:
        f.write(f"{time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime(t_sub))} job {job.job_id()} backend {be.name} part {part} datasets "
                f"{'+'.join(names)} windows {nwin} circuits {ncirc} estimated_s {est:.0f} dry {sizes is DRY}\n")
    print("job id:", job.job_id(), "(saved to", LOGF + ")")


def collect_x(path):
    from qiskit_ibm_runtime import QiskitRuntimeService
    rec = json.load(open(path))
    job = QiskitRuntimeService().job(rec["job_id"])
    print("status:", job.status(), flush=True)
    res = job.result()
    t_done = time.time()
    usage = None
    try:
        usage = job.usage()
    except Exception:
        pass
    met = job.metrics() if hasattr(job, "metrics") else {}
    print("quantum time used (job.usage):", usage, "s; metrics usage:", met.get("usage"))
    with open(LOGF, "a") as f:
        f.write(f"{time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime(t_done))} collected {rec['job_id']} usage_s {usage} metrics_usage {met.get('usage')}\n")
    suffix = "hw7x_" + rec["backend"].replace("ibm_", "") + ("dry" if rec["dry"] else "")
    evaluate_x(res, rec["infos"], suffix,
               {"usage_s": usage, "metrics_usage": met.get("usage"), "timestamps": {k: str(v) for k, v in (met.get("timestamps") or {}).items()},
                "wall_submit_to_result_s": t_done - rec["submitted_unix"], "job_id": rec["job_id"], "mode": "real", "job_part": rec["part"],
                "job_datasets": rec["datasets"], "job_circuits_total": rec["n_circuits_total"]})


if __name__ == "__main__":
    sizes = DRY if "--dry" in sys.argv else FULL
    cmd = sys.argv[1]
    names = A6.arg("--datasets", "dsads").split("+")
    if cmd == "runx":
        run_sim_x(sizes, names)
    elif cmd == "submitx":
        if "--real" not in sys.argv:
            sys.exit("submitx needs --real (real hardware is used only when chosen explicitly); use 'runx' for the simulator")
        submit_x(sizes, A6.arg("--backend", "ibm_kingston"), names, int(A6.arg("--part", "1")), float(A6.arg("--cap-s", "60")))
    elif cmd == "collectx":
        collect_x(A6.arg("--job", None))
    elif cmd == "run":
        run_sim(sizes)
    elif cmd == "submit":
        if "--real" not in sys.argv:
            sys.exit("submit needs --real (real hardware is used only when chosen explicitly); use 'run' for the simulator")
        submit(sizes, A6.arg("--backend", None))
    elif cmd == "collect":
        collect()
