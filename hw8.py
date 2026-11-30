"""Amendment A8, Stage H: shot pools of 8-qubit registers on IBM processors (see EXPERIMENT_PLAN.md, Amendment A8).

All 17 registers (136 qubits) are measured in parallel; one shot gives one outcome per register. Circuits: one parameterised template per basis
(RY(th), RZ(ph); in control th = pi/2, ph = 0; A and P faults are parameter values) and one template per D size and basis (per-qubit idle delay
set from the reported T2, th and ph bound to the in-control values). Circuits are scheduled ALAP with no barrier. Dynamical decoupling and
twirling are off. Shots are taken in rounds; each round holds an equal slice of every configuration of the run, in a fixed order.

DEFAULT IS THE LOCAL SIMULATOR (FakeKingston noise model, matrix-product-state method, few shots): it checks circuits, job layout and bit
extraction. Real hardware only with --real. The IBM account must already be saved on this machine (QiskitRuntimeService.save_account); no
credential is read from or written to the project. Every real job id is printed and appended to results/a8/hw8_jobs.log; results are fetched
later with "collect" (service.job(id).result()), never by resubmitting. Quantum time used is printed after collection.

  python -I hw8.py sim [--run pilot|main|fez|rerun]                    simulator check of the run's first round (tiny shots)
  python -I hw8.py submit --real --run pilot --backend ibm_kingston     pilot job (not used in the evaluation)
  python -I hw8.py submit --real --run main --backend ibm_kingston --part 1 --of 3 [--fault-rounds 12]
  python -I hw8.py submit --real --run fez --backend ibm_fez --part 1 --of 1
  python -I hw8.py submit --real --run rerun --backend ibm_kingston --part 1 --of 1   (at least 2 h after the last main job)
  python -I hw8.py submit --real --run day1 --backend ibm_fez --part 1 --of 1         (Amendment A10 sessions day1-day3, kingston or fez)
  python -I hw8.py collect --job results/a8/hw8_job_<...>.json          fetch, print usage, save outcome bits
  python -I hw8.py pools --backend ibm_kingston --run main              merge the collected jobs of a run into results/a8/pools_<backend><tag>.npz
  python -I hw8.py ledger                                               quantum seconds used and estimated by A8 jobs
  python -I hw8.py props --backend ibm_fez                              published calibration data at every job time (A10 note 7, no QPU)
"""
import os, sys, json, time, glob
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "src"))
import numpy as np
import qmon8 as Q

RES8 = os.path.join(ROOT, "results", "a8")
LOGF = os.path.join(RES8, "hw8_jobs.log")
CAP_JOB_S = 60.0                     # a job whose estimate exceeds this is not sent
CAP_TOTAL_S = 3.5 * 60.0             # 3.5 resource units for A8 (1 RU taken as 60 quantum seconds, the conservative reading)
CAP_A10_S = 1.5 * 60.0               # Amendment A10 (sessions day1-day3): 1.5 resource units, counted separately from A8
EST_A, EST_B = 2.6, 0.35e-3          # quantum seconds per job and per shot (A7 jobs) until the pilot gives the rate per shot
ROUNDS = 12
S_ZY, S_X = 400, 1200                # shots per binding and round (Z, Y) and (X)


def arg(flag, default):
    return sys.argv[sys.argv.index(flag) + 1] if flag in sys.argv else default


def run_spec(run):
    """configurations of a run: (parametric configs with multiplicity per round, D sizes, shots per binding (Z/Y, X), rounds, tag)."""
    if run == "pilot":
        return {"param": ["IC", "A16", "P16"], "D": [16], "s_zy": 500, "s_x": 500, "rounds": 1, "tag": "_pilot"}
    if run == "main":
        return {"param": ["IC", "IC", "IC"] + [f"{k}{s}" for k in "AP" for s in Q.SIZES], "D": list(Q.SIZES), "s_zy": S_ZY, "s_x": S_X,
                "rounds": ROUNDS, "tag": ""}
    if run == "fez":
        return {"param": ["IC", "IC", "IC", "A4", "P4"], "D": [4], "s_zy": S_ZY, "s_x": S_X, "rounds": ROUNDS, "tag": ""}
    if run == "rerun":
        return {"param": ["IC"], "D": [], "s_zy": S_ZY, "s_x": S_X, "rounds": ROUNDS, "tag": "_rerun"}
    if run in ("day1", "day2", "day3"):                                   # Amendment A10, Part 2: the rerun specification, once per day
        return {"param": ["IC"], "D": [], "s_zy": S_ZY, "s_x": S_X, "rounds": ROUNDS, "tag": f"_{run}"}
    raise SystemExit("unknown run " + run)


def layout_file(backend):
    return os.path.join(RES8, f"hw8_layout_{backend.replace('ibm_', '')}.json")


def fixed_layout(be, create):
    """the register layout and D delays are fixed at the first main (or fez) job of a backend and reused by every later job."""
    p = layout_file(be.name)
    if os.path.exists(p):
        d = json.load(open(p))
        props = be.properties()
        bad = [q for q in d["layout"] if not props.is_qubit_operational(q)]
        if bad:
            sys.exit(f"qubits {bad} of the fixed layout are not operational now; nothing submitted")
        return d
    lay = Q.select_layout(be)
    d = {**Q.device_info(be, lay), "fixed_unix": time.time()}
    if create:
        os.makedirs(RES8, exist_ok=True)
        json.dump(d, open(p, "w"), indent=1)
    return d


def build(be, spec, info, fault_rounds):
    """ISA templates and the pub list of every round. Returns pubs, and the round map: for every pub its (config list per binding, basis)."""
    from qiskit.transpiler import generate_preset_pass_manager
    lay = info["layout"]
    nq = len(lay)
    pm = generate_preset_pass_manager(backend=be, optimization_level=1, initial_layout=lay, seed_transpiler=0, scheduling_method="alap")
    tmpl = {}
    for b in Q.BASES:
        qc, th, ph = Q.register_circuit(nq, b)
        tmpl[("param", b)] = pm.run(qc)
        for c in spec["D"]:
            qc, th, ph = Q.register_circuit(nq, b, np.array(info["delays_dt"][str(c)]))
            tmpl[(f"D{c}", b)] = pm.run(qc)
    pubs, pmap = plan_pubs(spec, tmpl, fault_rounds)
    ops = {f"{k[0]}:{k[1]}": {kk: int(v) for kk, v in t.count_ops().items()} for k, t in tmpl.items()}
    return pubs, pmap, ops


def plan_pubs(spec, tmpl, fault_rounds):
    """pub list and round map. Every pub of a job has the same number of shots (s_zy; required by qiskit-ibm-runtime 0.52): the X shots of a
    configuration and round (s_x = rep * s_zy) are taken as rep bindings of s_zy shots of the same circuit, in the order all configurations,
    then all again (A8 implementation note 8). The round map lists the configuration of every binding, so repeated bindings are concatenated."""
    rep = spec["s_x"] // spec["s_zy"]
    assert rep * spec["s_zy"] == spec["s_x"], "s_x must be a multiple of s_zy"
    s = spec["s_zy"]

    def vals(isa, cfgs):
        names = [p.name for p in isa.parameters]
        a = np.array([Q.angles(c) for c in cfgs])
        return np.stack([a[:, 0] if n == "th" else a[:, 1] for n in names], 1)
    pubs, pmap = [], []
    for r in range(spec["rounds"]):
        faults_on = r < fault_rounds
        par = [c for c in spec["param"] if c == "IC" or faults_on]
        for b in Q.BASES:
            k = rep if b == "X" else 1
            cf = par * k
            pubs.append((tmpl[("param", b)], vals(tmpl[("param", b)], cf), s))
            pmap.append({"round": r, "basis": b, "configs": cf, "shots": s})
            if faults_on:
                for c in spec["D"]:
                    t = tmpl[(f"D{c}", b)]
                    pubs.append((t, vals(t, ["IC"] * k), s))
                    pmap.append({"round": r, "basis": b, "configs": [f"D{c}"] * k, "shots": s})
    return pubs, pmap


def shots_of(pmap):
    return sum(len(m["configs"]) * m["shots"] for m in pmap)


def rate_per_shot():
    """(seconds per shot, seconds per job): from the collected pilot, the job overhead EST_A is subtracted from its usage, but at least half of
    the usage is charged to the shots (conservative); before the pilot, the A7 values."""
    for p in glob.glob(os.path.join(RES8, "hw8_job_*_pilot_*.json")):
        j = json.load(open(p))
        if j.get("usage_s"):
            u = float(j["usage_s"])
            return max(u - EST_A, 0.5 * u) / j["total_shots"], EST_A
    return EST_B, EST_A


def is_a10(run):
    return run.startswith("day")


def ledger(verbose=True, group=None):
    """quantum seconds used and pending; group 'a8' (pilot, main, fez, rerun) or 'a10' (day sessions) restricts the sums (None: both shown)."""
    used, pending = {"a8": 0.0, "a10": 0.0}, {"a8": 0.0, "a10": 0.0}
    rows = []
    for p in sorted(glob.glob(os.path.join(RES8, "hw8_job_*.json"))):
        j = json.load(open(p))
        if j.get("mode") != "real":
            continue
        g = "a10" if is_a10(j["run"]) else "a8"
        if j.get("usage_s") is not None:
            used[g] += float(j["usage_s"])
        else:
            pending[g] += float(j["estimated_s"])
        rows.append((os.path.basename(p), j["job_id"], j.get("usage_s"), round(j["estimated_s"], 1)))
    if verbose:
        for r in rows:
            print(*r)
        print(f"A8 quantum seconds used {used['a8']:.1f}, pending (estimated) {pending['a8']:.1f}, cap {CAP_TOTAL_S:.0f}")
        print(f"A10 quantum seconds used {used['a10']:.1f}, pending (estimated) {pending['a10']:.1f}, cap {CAP_A10_S:.0f}")
    if group is None:
        return used["a8"] + used["a10"], pending["a8"] + pending["a10"]
    return used[group], pending[group]


def slice_rounds(spec, part, of):
    r = np.array_split(np.arange(spec["rounds"]), of)[part - 1]
    return int(r[0]), int(r[-1]) + 1


def bits_of(pub_result):
    """BitArray (bindings, shots) of register c -> uint8 (bindings, shots, n_bits), bit j = clbit j."""
    ba = pub_result.data.c
    arr = np.unpackbits(ba.array, axis=-1, bitorder="big")[..., -ba.num_bits:][..., ::-1]
    return arr.reshape(*ba.shape, ba.num_shots, ba.num_bits)


def save_bits(res, rec, path):
    out = {}
    for i, m in enumerate(rec["pmap"]):
        a = bits_of(res[i])
        for k, c in enumerate(m["configs"]):
            key = f"{c}_{m['basis']}"
            out.setdefault(key, []).append(a[k])
    np.savez_compressed(path, **{k: np.concatenate(v) for k, v in out.items()})
    return {k: int(sum(len(x) for x in v)) for k, v in out.items()}


def simulate(run):
    """simulator check: first round of the run with 8 shots per binding on FakeKingston (MPS), bit extraction and per-config frequencies."""
    from qiskit_ibm_runtime.fake_provider import FakeKingston
    from qiskit_aer.noise import NoiseModel
    from qiskit_aer.primitives import SamplerV2
    be = FakeKingston()
    sp = run_spec(run)
    spec = dict(sp, rounds=1, s_zy=8, s_x=8 * (sp["s_x"] // sp["s_zy"]))    # same binding structure as the real run, tiny shots
    info = fixed_layout(be, create=False)
    pubs, pmap, ops = build(be, spec, info, 1)
    print(f"{len(pubs)} pubs, {shots_of(pmap)} shots in the round; ops {json.dumps(ops)[:400]}", flush=True)
    sampler = SamplerV2(seed=7, options={"backend_options": {"method": "matrix_product_state", "noise_model": NoiseModel.from_backend(be),
                                                             "max_parallel_threads": 1}})
    t0 = time.time()
    res = sampler.run(pubs).result()
    rec = {"pmap": pmap}
    path = os.path.join(RES8, f"hw8_simcheck_{run}.npz")
    counts = save_bits(res, rec, path)
    z = np.load(path)
    for k in sorted(z.files):
        print(k, z[k].shape, "mean P(1) over qubits", round(float(z[k].mean()), 4))
    print(f"simulated in {time.time() - t0:.0f} s; saved {path}")


def submit(run, backend_name, part, of, fault_rounds):
    from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2
    if run in ("main", "rerun") and backend_name != "ibm_kingston":
        sys.exit("main and rerun are registered on ibm_kingston")
    if run == "fez" and backend_name != "ibm_fez":
        sys.exit("the replicate is registered on ibm_fez")
    if is_a10(run) and backend_name not in ("ibm_kingston", "ibm_fez"):
        sys.exit("the A10 sessions are registered on ibm_kingston and ibm_fez")
    if run != "pilot" and not any(json.load(open(p)).get("usage_s") for p in glob.glob(os.path.join(RES8, "hw8_job_*_pilot_*.json"))):
        sys.exit("collect the pilot first (its rate per shot sets the estimates)")
    be = QiskitRuntimeService().backend(backend_name)
    spec = run_spec(run)
    info = fixed_layout(be, create=run in ("main", "fez"))
    r0, r1 = slice_rounds(spec, part, of)
    spec_part = dict(spec, rounds=r1)
    pubs, pmap, ops = build(be, spec_part, info, fault_rounds)
    keep = [i for i, m in enumerate(pmap) if m["round"] >= r0]
    pubs, pmap = [pubs[i] for i in keep], [pmap[i] for i in keep]
    shots = shots_of(pmap)
    b, a = rate_per_shot()
    est = a + b * shots
    grp, cap = ("a10", CAP_A10_S) if is_a10(run) else ("a8", CAP_TOTAL_S)
    used, pending = ledger(verbose=False, group=grp)
    print(f"{be.name} run {run} part {part}/{of} (rounds {r0}-{r1 - 1}): {len(pubs)} pubs, {shots} shots, estimated {est:.1f} quantum s; "
          f"{grp.upper()} used {used:.1f} s + pending {pending:.1f} s, cap {cap:.0f} s", flush=True)
    if est > CAP_JOB_S:
        sys.exit(f"estimate {est:.1f} s exceeds the per-job cap of {CAP_JOB_S:.0f} s; nothing submitted")
    if used + pending + est > cap:
        sys.exit(f"the {grp.upper()} budget cap would be exceeded; nothing submitted")
    if "--dry" in sys.argv:
        print("dry run: nothing submitted")
        return
    sampler = SamplerV2(mode=be)
    sampler.options.dynamical_decoupling.enable = False
    sampler.options.twirling.enable_gates = False
    sampler.options.twirling.enable_measure = False
    t_sub = time.time()
    job = sampler.run(pubs)
    props = be.properties()
    rec = {"job_id": job.job_id(), "backend": be.name, "run": run, "part": part, "of": of, "rounds": [r0, r1], "fault_rounds": fault_rounds,
           "submitted_unix": t_sub, "mode": "real", "total_shots": shots, "estimated_s": est, "pmap": pmap, "template_ops": ops,
           "layout": info["layout"], "delays_dt": info["delays_dt"], "readout_pairs_now": Q.readout_pairs(be, info["layout"]).tolist(),
           "calibration_date_now": str(props.last_update_date)}
    os.makedirs(RES8, exist_ok=True)
    path = os.path.join(RES8, f"hw8_job_{be.name.replace('ibm_', '')}_{run}_{part}of{of}.json")
    json.dump(rec, open(path, "w"))
    with open(LOGF, "a") as f:
        f.write(f"{time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime(t_sub))} job {job.job_id()} backend {be.name} run {run} part {part}/{of} "
                f"rounds {r0}-{r1 - 1} pubs {len(pubs)} shots {shots} estimated_s {est:.1f}\n")
    print("job id:", job.job_id(), "(saved to", LOGF + ")")


def collect(path):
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
    counts = save_bits(res, rec, path.replace(".json", "_bits.npz"))
    rec.update(usage_s=usage, metrics_usage=met.get("usage"), timestamps={k: str(v) for k, v in (met.get("timestamps") or {}).items()},
               wall_submit_to_result_s=t_done - rec["submitted_unix"], shot_counts=counts)
    json.dump(rec, open(path, "w"))
    z = np.load(path.replace(".json", "_bits.npz"))
    for k in sorted(z.files):
        print(k, z[k].shape, "mean P(1)", round(float(z[k].mean()), 4))
    if usage:
        print(f"rate {usage / rec['total_shots'] * 1e3:.3f} ms per shot (overhead included)")


def pools(backend_name, run):
    spec = run_spec(run)
    tag = spec["tag"]
    files = sorted(glob.glob(os.path.join(RES8, f"hw8_job_{backend_name.replace('ibm_', '')}_{run}_*of*.json")))
    recs = [json.load(open(p)) for p in files]
    if not recs or any(r.get("usage_s") is None for r in recs):
        sys.exit("every job of the run must be collected first")
    acc = {}
    for p in files:
        z = np.load(p.replace(".json", "_bits.npz"))
        for k in z.files:
            acc.setdefault(k, []).append(z[k])
    out = {k: np.concatenate(v).astype(np.uint8) for k, v in acc.items()}
    cfgs = sorted({k.split("_")[0] for k in out}, key=Q.CONFIGS.index)
    name = backend_name.replace("ibm_", "")
    np.savez_compressed(os.path.join(RES8, f"pools_{name}{tag}.npz"), **out)
    meta = {"backend": backend_name, "run": run, "configs": cfgs, "jobs": [r["job_id"] for r in recs], "layout": recs[0]["layout"],
            "readout_pairs": recs[0]["readout_pairs_now"], "shots": {k: int(len(v)) for k, v in out.items()},
            "usage_s": [r["usage_s"] for r in recs], "calibration_dates": [r["calibration_date_now"] for r in recs]}
    json.dump(meta, open(os.path.join(RES8, f"pools_{name}{tag}.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in meta.items() if k not in ("layout", "readout_pairs")}, indent=1))


def props(backend_name):
    """A10 note 7(c): calibration data that IBM published for the qubits of the fixed layout at the submission time of every real job of the
    backend (backend.properties at that time; no circuit is run and no quantum time is used). Writes results/a8/props10_<backend>.json."""
    from qiskit_ibm_runtime import QiskitRuntimeService
    from datetime import datetime, timezone
    be = QiskitRuntimeService().backend(backend_name)
    b = backend_name.replace("ibm_", "")
    lay = json.load(open(layout_file(backend_name)))["layout"]
    out = {"backend": backend_name, "layout": lay, "runs": {}}

    def get(f, q, scale=1.0):
        try:
            v = f(q)
            return None if v is None else float(v) * scale
        except Exception:
            return None
    for p in sorted(glob.glob(os.path.join(RES8, f"hw8_job_{b}_*.json"))):
        j = json.load(open(p))
        if j.get("mode") != "real" or j["run"] in out["runs"]:
            continue
        when = datetime.fromtimestamp(j["submitted_unix"], tz=timezone.utc)
        pr = be.properties(datetime=when)
        out["runs"][j["run"]] = {"submitted_utc": when.isoformat(), "last_update": str(pr.last_update_date),
                                 "t1_us": [get(pr.t1, q, 1e6) for q in lay], "t2_us": [get(pr.t2, q, 1e6) for q in lay],
                                 "readout_error": [get(pr.readout_error, q) for q in lay], "freq_ghz": [get(pr.frequency, q, 1e-9) for q in lay]}
        print(backend_name, j["run"], when.isoformat(), "calibration", pr.last_update_date, flush=True)
    json.dump(out, open(os.path.join(RES8, f"props10_{b}.json"), "w"), indent=1)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "sim":
        simulate(arg("--run", "pilot"))
    elif cmd == "submit":
        if "--real" not in sys.argv:
            sys.exit("submit needs --real (real hardware is used only when chosen explicitly); use 'sim' for the simulator")
        submit(arg("--run", "pilot"), arg("--backend", "ibm_kingston"), int(arg("--part", "1")), int(arg("--of", "1")),
               int(arg("--fault-rounds", str(ROUNDS))))
    elif cmd == "collect":
        collect(arg("--job", None))
    elif cmd == "pools":
        pools(arg("--backend", "ibm_kingston"), arg("--run", "main"))
    elif cmd == "ledger":
        ledger()
    elif cmd == "props":
        props(arg("--backend", "ibm_kingston"))
