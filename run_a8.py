"""Amendment A8 (registered 2026-11-20, see EXPERIMENT_PLAN.md, Amendment A8 and its implementation notes). Results in results/a8/.
Tasks:
  tab8    once per noise model (kingston, fez): register layout, per-qubit outcome probabilities of every configuration (Aer density matrix)
  bsel8   warm-up selection, per seed (FakeKingston, in-control data only); then "python -I run_a8.py --choose" writes bsel8_choice.json
  qsim8   Stage S, per noise model (ideal, kingston, fez) and seed: every detector at n = 4 and n = 1
  cls8    Part C, nine datasets x seeds 0-19: C6 (2-shot QAE scores), NEWMA, LSTM-AE grid, alpha sweep
  qae3    Part C, four A6 datasets x seeds 0-19: QAE grid extended to L = 3
  qhw8    Stage H evaluation from hardware shot pools (after hw8.py collect), per backend and seed
  qsim9   Amendment A9 (registered 2026-11-21): the A8 Stage S units (same streams) with the register basis CUSUM and the warm-up-50 variants
  qhw9    Amendment A9 on the A8 hardware pools (same cuts as qhw8)
  drift8  A8 note 9: false alarms with the main-run thresholds on the ibm_kingston rerun pools
  qsim10  Amendment A10 (registered 2026-11-22): the A9 Stage S units (same streams) with the spectral drift detector and the chart alternatives
  qhw10   Amendment A10 on the A8 hardware pools of ibm_kingston and ibm_fez (same cuts as qhw8/qhw9)
  drift10 Amendment A10, Part 2: main-run thresholds on the day1-day3 session pools (D1) and main-to-session streams (D2)
  drift10r A10 note 7 (exploratory): drift10 for a subset of detectors, with false alarms and switch alarms per register
python -I run_a8.py --tasks tab8,bsel8 [--seeds 0-19] [--shard i/n]
"""
import os, sys, json, time, zlib
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "src"))
import numpy as np
import qmon8 as Q

RES8 = os.path.join(ROOT, "results", "a8")
MODELS = ("ideal", "kingston", "fez")
PER_REG_SIM = {"train": 20, "val": 20, "free": 20, "event": 20}
PER_REG_HW = {"train": 9, "val": 9, "free": 9, "event": 4}


def arg(flag, default):
    return sys.argv[sys.argv.index(flag) + 1] if flag in sys.argv else default


def seeds_arg(s):
    a, b = s.split("-") if "-" in s else (s, s)
    return list(range(int(a), int(b) + 1))


def env_info():
    import platform
    v = {"python": platform.python_version(), "numpy": np.__version__, "host": platform.node()}
    try:
        import scipy
        v["scipy"] = scipy.__version__
    except Exception:
        pass
    try:
        import qiskit, qiskit_aer, qiskit_ibm_runtime
        v.update(qiskit=qiskit.__version__, qiskit_aer=qiskit_aer.__version__, qiskit_ibm_runtime=qiskit_ibm_runtime.__version__)
    except Exception:
        pass
    return v


def save(obj, name):
    os.makedirs(RES8, exist_ok=True)
    p = os.path.join(RES8, name)
    tmp = f"{p}.{os.getpid()}.tmp"
    json.dump(obj, open(tmp, "w"))
    os.replace(tmp, p)


def fake_backend(name):
    from qiskit_ibm_runtime.fake_provider import FakeKingston, FakeFez
    return {"kingston": FakeKingston, "fez": FakeFez}[name]()


def tab_path(model):
    return os.path.join(RES8, f"tab8_{model}.npz")


def load_tab(model):
    if model == "ideal":
        return Q.tabulate_ideal()
    z = np.load(tab_path(model))
    tab = {c: {b: z[f"{c}_{b}"] for b in Q.BASES} for c in Q.CONFIGS}
    return tab, z["readout"]


# ------------------------------------------------------------------------------------------------ Stage S
def job_tab(model):
    t0 = time.time()
    be = fake_backend(model)
    lay = Q.select_layout(be)
    tab, e, ops = Q.tabulate(be, lay)
    os.makedirs(RES8, exist_ok=True)
    np.savez(tab_path(model), readout=e, **{f"{c}_{b}": tab[c][b] for c in Q.CONFIGS for b in Q.BASES})
    save({**Q.device_info(be, lay), "transpiled_ops_register0": ops, "env": env_info(), "wall_s": time.time() - t0,
          "mean_p1": {c: {b: float(tab[c][b].mean()) for b in Q.BASES} for c in Q.CONFIGS}}, f"tab8_{model}.json")
    return model, "tab8", time.time() - t0


def job_bsel(seed):
    """warm-up selection (FakeKingston, in-control data only): for every candidate B the same streams (same source seed) are used."""
    t0 = time.time()
    tab, e = load_tab("kingston")
    split = Q.split_registers(seed)
    out = {"seed": seed, "model": "kingston", "env": env_info(), "runs": {}}
    for n in (4, 1):
        dets = [d for d in Q.det_list(n) if d not in Q.BASE_OF]
        for B in Q.B_CAND:
            src = Q.SimSource(tab, np.random.default_rng([seed, n, 8100]))
            r = Q.run_unit(src, tab, e, n, split, {d: B for d in dets}, PER_REG_SIM, np.random.default_rng([seed, 8101]), dets,
                           faults=[], free_fresh_train=True)
            out["runs"][f"n{n}_B{B}"] = r
            print(f"bsel8 seed {seed} n={n} B={B} {time.time() - t0:.0f}s", flush=True)
    out["wall_s"] = time.time() - t0
    save(out, f"bsel8_seed{seed}.json")
    return seed, "bsel8", out["wall_s"]


def choose_B():
    """B with the smallest |log(realised rate / alpha)| on the fresh change-free streams of the training registers, pooled over seeds
    (a zero count counts as 0.5 alarms; ties to the smaller B)."""
    import glob
    files = sorted(glob.glob(os.path.join(RES8, "bsel8_seed*.json")))
    acc = {}
    for p in files:
        j = json.load(open(p))
        for key, r in j["runs"].items():
            n, B = key[1:].split("_B")
            for d, m in r["models"].items():
                a = acc.setdefault((int(n), d, int(B)), [0, 0])
                a[0] += m["fresh_train_free"]["fp"]
                a[1] += m["fresh_train_free"]["n"]
    choice, table = {}, []
    for (n, d, B), (fp, N) in sorted(acc.items()):
        rate = max(fp, 0.5) / N
        table.append({"n": n, "det": d, "B": B, "fp": fp, "windows": N, "rate": fp / N, "score": abs(np.log(rate / Q.ALPHA))})
    for n in (4, 1):
        for d in {t["det"] for t in table if t["n"] == n}:
            rows = sorted([t for t in table if t["n"] == n and t["det"] == d], key=lambda t: (round(t["score"], 12), t["B"]))
            choice[f"n{n}:{d}"] = rows[0]["B"]
        for d, b in Q.BASE_OF.items():
            choice[f"n{n}:{d}"] = choice[f"n{n}:{b}"]
    save({"seeds": len(files), "choice": choice, "table": table}, "bsel8_choice.json")
    print(json.dumps(choice, indent=1))


def Bmap(n):
    p = os.path.join(RES8, "bsel8_choice.json")
    if not os.path.exists(p):
        import glob
        if len(glob.glob(os.path.join(RES8, "bsel8_seed*.json"))) < 20:
            raise SystemExit("warm-up selection incomplete (bsel8 needs all 20 seeds)")
        choose_B()
    ch = json.load(open(p))["choice"]
    return {d: ch[f"n{n}:{d}"] for d in Q.det_list(n)}


def job_qsim(model, seed):
    t0 = time.time()
    tab, e = load_tab(model)
    split = Q.split_registers(seed)
    out = {"seed": seed, "model": model, "env": env_info(), "budgets": {}}
    for n in (4, 1):
        src = Q.SimSource(tab, np.random.default_rng([seed, n, 8200 + Q.NREG * MODELS.index(model)]))
        out["budgets"][str(n)] = Q.run_unit(src, tab, e, n, split, Bmap(n), PER_REG_SIM, np.random.default_rng([seed, n, 8201]), Q.det_list(n))
        print(f"qsim8 {model} seed {seed} n={n} {time.time() - t0:.0f}s", flush=True)
    out["wall_s"] = time.time() - t0
    save(out, f"qsim8_{model}_seed{seed}.json")
    return f"{model} {seed}", "qsim8", out["wall_s"]


# ------------------------------------------------------------------------------------------------ Stage H evaluation (pools from hw8.py)
def job_qhw(backend, seed, tag=""):
    t0 = time.time()
    z = np.load(os.path.join(RES8, f"pools_{backend}{tag}.npz"))
    meta = json.load(open(os.path.join(RES8, f"pools_{backend}{tag}.json")))
    cfgs = meta["configs"]
    pools = {c: {b: z[f"{c}_{b}"] for b in Q.BASES} for c in cfgs}
    e = np.array(meta["readout_pairs"])
    tab = {c: {b: pools[c][b].mean(0) for b in Q.BASES} for c in cfgs}            # pool frequencies (oracle)
    split = Q.split_registers(seed)
    out = {"seed": seed, "backend": backend, "pool_tag": tag, "env": env_info(), "budgets": {}}
    faults = [c for c in Q.FAULTS if c in cfgs]
    for n in (4, 1):
        src = Q.PoolSource(pools, np.random.default_rng([seed, n, 8300]))
        out["budgets"][str(n)] = Q.run_unit(src, tab, e, n, split, Bmap(n), PER_REG_HW, np.random.default_rng([seed, n, 8301]), Q.det_list(n),
                                            faults=faults, single=False)
        print(f"qhw8 {backend} seed {seed} n={n} {time.time() - t0:.0f}s", flush=True)
    out["wall_s"] = time.time() - t0
    save(out, f"qhw8_{backend}{tag}_seed{seed}.json")
    return f"{backend}{tag} {seed}", "qhw8", out["wall_s"]


# ------------------------------------------------------------------------------------------------ Amendment A9 (same streams as A8)
def Bmap9(n):
    """warm-up 50 for the A9 detectors; the A8 fidelity CUSUM k = 1 keeps its A8 warm-up (reproduction check)."""
    b8 = Bmap(n)
    return {d: (b8[d] if d == "rf1_cusum" else Q.B9) for d in Q.det_list9(n)}


def job_qsim9(model, seed):
    """the A8 Stage S unit with the A9 detectors: identical random seeds and order of stream generation as job_qsim, so the streams are the
    A8 streams (checked by rf1_cusum, which must reproduce its qsim8 numbers); the oracle is not recomputed."""
    t0 = time.time()
    tab, e = load_tab(model)
    split = Q.split_registers(seed)
    out = {"seed": seed, "model": model, "env": env_info(), "budgets": {}}
    for n in (4, 1):
        src = Q.SimSource(tab, np.random.default_rng([seed, n, 8200 + Q.NREG * MODELS.index(model)]))
        out["budgets"][str(n)] = Q.run_unit(src, tab, e, n, split, Bmap9(n), PER_REG_SIM, np.random.default_rng([seed, n, 8201]),
                                            Q.det_list9(n), oracle=False)
        print(f"qsim9 {model} seed {seed} n={n} {time.time() - t0:.0f}s", flush=True)
    out["wall_s"] = time.time() - t0
    save(out, f"qsim9_{model}_seed{seed}.json")
    return f"{model} {seed}", "qsim9", out["wall_s"]


def job_qhw9(backend, seed, tag=""):
    """the A8 Stage H unit with the A9 detectors (same pools, same random seeds, so the same cuts as qhw8)."""
    t0 = time.time()
    z = np.load(os.path.join(RES8, f"pools_{backend}{tag}.npz"))
    meta = json.load(open(os.path.join(RES8, f"pools_{backend}{tag}.json")))
    cfgs = meta["configs"]
    pools = {c: {b: z[f"{c}_{b}"] for b in Q.BASES} for c in cfgs}
    e = np.array(meta["readout_pairs"])
    tab = {c: {b: pools[c][b].mean(0) for b in Q.BASES} for c in cfgs}
    split = Q.split_registers(seed)
    out = {"seed": seed, "backend": backend, "pool_tag": tag, "env": env_info(), "budgets": {}}
    faults = [c for c in Q.FAULTS if c in cfgs]
    for n in (4, 1):
        src = Q.PoolSource(pools, np.random.default_rng([seed, n, 8300]))
        out["budgets"][str(n)] = Q.run_unit(src, tab, e, n, split, Bmap9(n), PER_REG_HW, np.random.default_rng([seed, n, 8301]),
                                            Q.det_list9(n), faults=faults, single=False, oracle=False)
        print(f"qhw9 {backend} seed {seed} n={n} {time.time() - t0:.0f}s", flush=True)
    out["wall_s"] = time.time() - t0
    save(out, f"qhw9_{backend}{tag}_seed{seed}.json")
    return f"{backend}{tag} {seed}", "qhw9", out["wall_s"]


# ------------------------------------------------------------------------------------------------ Amendment A10 (same streams as A8/A9)
SESSIONS = ("day1", "day2", "day3")


def Bmap10(n):
    """warm-up 50 for RBC and the chart alternatives (as RBC); 0 for the spectral detectors, which remove the window mean themselves; the
    reference fidelity detectors keep their A8 warm-up or 50 (suffix _b50), as in A9."""
    b8 = Bmap(n)
    return {d: (0 if d.startswith("sdd") else Q.B9 if d.endswith("_b50") or d in Q.DETS10 else b8[d]) for d in Q.det_list10(n, ref=True)}


def job_qsim10(model, seed):
    """the A8/A9 Stage S unit with the A10 detectors: identical random seeds and order of stream generation as job_qsim9, so the streams are the
    A9 streams (checked by rbc, which must reproduce its qsim9 numbers)."""
    t0 = time.time()
    tab, e = load_tab(model)
    split = Q.split_registers(seed)
    out = {"seed": seed, "model": model, "env": env_info(), "budgets": {}}
    for n in (4, 1):
        src = Q.SimSource(tab, np.random.default_rng([seed, n, 8200 + Q.NREG * MODELS.index(model)]))
        out["budgets"][str(n)] = Q.run_unit(src, tab, e, n, split, Bmap10(n), PER_REG_SIM, np.random.default_rng([seed, n, 8201]),
                                            Q.det_list10(n, ref=True), oracle=False, null=True)
        print(f"qsim10 {model} seed {seed} n={n} {time.time() - t0:.0f}s", flush=True)
    out["wall_s"] = time.time() - t0
    save(out, f"qsim10_{model}_seed{seed}.json")
    return f"{model} {seed}", "qsim10", out["wall_s"]


def job_qhw10(backend, seed, tag=""):
    """the A8/A9 Stage H unit with the A10 detectors (same pools and random seeds, so the same cuts as qhw8/qhw9)."""
    t0 = time.time()
    pools, meta = load_pools(backend, tag)
    e = np.array(meta["readout_pairs"])
    tab = {c: {b: pools[c][b].mean(0) for b in Q.BASES} for c in pools}
    split = Q.split_registers(seed)
    out = {"seed": seed, "backend": backend, "pool_tag": tag, "env": env_info(), "budgets": {}}
    faults = [c for c in Q.FAULTS if c in pools]
    for n in (4, 1):
        src = Q.PoolSource(pools, np.random.default_rng([seed, n, 8300]))
        out["budgets"][str(n)] = Q.run_unit(src, tab, e, n, split, Bmap10(n), PER_REG_HW, np.random.default_rng([seed, n, 8301]),
                                            Q.det_list10(n, ref=True), faults=faults, single=False, oracle=False, null=True)
        print(f"qhw10 {backend} seed {seed} n={n} {time.time() - t0:.0f}s", flush=True)
    out["wall_s"] = time.time() - t0
    save(out, f"qhw10_{backend}{tag}_seed{seed}.json")
    return f"{backend}{tag} {seed}", "qhw10", out["wall_s"]


DETS10R = ("rbc", "rf1_cusum_b50", "rf1_comb_b50", "rf32_cusum_b50", "rf32_comb_b50", "sddr16")


def job_drift10(backend, sess, seed, by_reg=False):
    """Amendment A10, Part 2. Every detector of qhw8 (without BOCPD), qhw9 and qhw10 is fitted and calibrated on the main run's pools with the
    qhw8/qhw9/qhw10 draws (main-run thresholds). D1: false alarms on 9 change-free streams per test register cut from the session's in-control
    pool (own draws). D2: event streams 'NAT' with 1,200 in-control shots of the main run followed by 3,600 in-control shots of the session."""
    t0 = time.time()
    pools, meta = load_pools(backend)
    spools, smeta = load_pools(backend, "_" + sess)
    e = np.array(meta["readout_pairs"])
    tab = {c: {b: pools[c][b].mean(0) for b in Q.BASES} for c in pools}
    split = Q.split_registers(seed)
    out = {"seed": seed, "backend": backend, "session": sess, "session_jobs": smeta["jobs"],
           "session_calibration_dates": smeta["calibration_dates"], "env": env_info(), "budgets": {}}
    for n in (4, 1):
        res = {}
        groups = ((Q.det_list(n, with_bocpd=False), Bmap(n)), (Q.det_list9(n), Bmap9(n)),
                  ([d for d in Q.det_list10(n) if d != "rbc"], Bmap10(n)))
        if by_reg:                                                        # A10 note 7: the same draws, a subset of detectors
            groups = tuple(([d for d in dets if d in DETS10R], bm) for dets, bm in groups)
        for dets, bm in groups:
            if not dets:
                continue
            merged = dict(pools, NAT=spools["IC"])
            src = Q.PoolSource(merged, np.random.default_rng([seed, n, 8300]))
            fsrc = Q.PoolSource(spools, np.random.default_rng([seed, n, 8500 + SESSIONS.index(sess)]))
            r = Q.run_unit(src, tab, e, n, split, {d: bm[d] for d in dets}, PER_REG_HW, np.random.default_rng([seed, n, 8301]), dets,
                           faults=["NAT"], single=False, oracle=False, free_src=fsrc, by_reg=by_reg)
            res.update(r["models"])
        out["budgets"][str(n)] = {"models": res}
        print(f"drift10{'r' if by_reg else ''} {backend} {sess} seed {seed} n={n} {time.time() - t0:.0f}s", flush=True)
    out["wall_s"] = time.time() - t0
    t = "drift10r" if by_reg else "drift10"
    save(out, f"{t}_{backend}_{sess}_seed{seed}.json")
    return f"{backend} {sess} {seed}", t, out["wall_s"]


def load_pools(backend, tag=""):
    z = np.load(os.path.join(RES8, f"pools_{backend}{tag}.npz"))
    meta = json.load(open(os.path.join(RES8, f"pools_{backend}{tag}.json")))
    return {c: {b: z[f"{c}_{b}"] for b in Q.BASES} for c in meta["configs"]}, meta


def job_drift(backend, seed):
    """A8 exploratory drift check (implementation note 9): every detector of qhw8 (without BOCPD) and qhw9 is fitted and calibrated on the main
    run's pools with the same random draws as qhw8/qhw9 (so the thresholds are the main-run thresholds), and its false alarms are counted on
    change-free streams of the test registers cut from the in-control pools measured at least 2 h later (pools_<backend>_rerun)."""
    t0 = time.time()
    pools, meta = load_pools(backend)
    rpools, rmeta = load_pools(backend, "_rerun")
    e = np.array(meta["readout_pairs"])
    tab = {c: {b: pools[c][b].mean(0) for b in Q.BASES} for c in pools}
    split = Q.split_registers(seed)
    out = {"seed": seed, "backend": backend, "env": env_info(), "rerun_jobs": rmeta["jobs"], "budgets": {}}
    for n in (4, 1):
        res = {}
        for dets, bm, key in ((Q.det_list(n, with_bocpd=False), Bmap(n), 8300), (Q.det_list9(n), Bmap9(n), 8300)):
            src = Q.PoolSource(pools, np.random.default_rng([seed, n, key]))
            fsrc = Q.PoolSource(rpools, np.random.default_rng([seed, n, 8400]))
            r = Q.run_unit(src, tab, e, n, split, {d: bm[d] for d in dets}, PER_REG_HW, np.random.default_rng([seed, n, 8301]), dets,
                           faults=[], single=False, oracle=False, free_src=fsrc)
            res.update(r["models"])
        out["budgets"][str(n)] = {"models": res}
        print(f"drift8 {backend} seed {seed} n={n} {time.time() - t0:.0f}s", flush=True)
    out["wall_s"] = time.time() - t0
    save(out, f"drift8_{backend}_seed{seed}.json")
    return f"{backend} {seed}", "drift8", out["wall_s"]


# ------------------------------------------------------------------------------------------------ Part C (classical data)
def lstm_scores(cx, seed, L, hidden, epochs=40, lr=1e-3, batch=256):
    """the A7 LSTM autoencoder with context L and width hidden; contexts that reach before the stream start are padded with the first window."""
    import torch
    torch.set_num_threads(1)
    torch.manual_seed(seed)
    pad = lambda a: np.concatenate([np.repeat(a[:, :1], L - 1, 1), a], 1)
    ctx = lambda a, t0: np.stack([a[:, t: t + L] for t in range(t0, a.shape[1] - L + 1)], 1).reshape(-1, L, a.shape[-1])
    xtr = torch.tensor(ctx(cx.chunks() - np.pi / 2, 0), dtype=torch.float32)
    xva = torch.tensor(ctx(cx.av - np.pi / 2, 0), dtype=torch.float32)

    class Net(torch.nn.Module):
        def __init__(self):
            super().__init__()
            self.enc = torch.nn.LSTM(8, hidden, batch_first=True)
            self.dec = torch.nn.LSTM(hidden, hidden, batch_first=True)
            self.out = torch.nn.Linear(hidden, 8)

        def forward(self, x):
            _, (h, _) = self.enc(x)
            y, _ = self.dec(h[-1].unsqueeze(1).repeat(1, x.shape[1], 1))
            return self.out(y)
    net = Net()
    opt = torch.optim.Adam(net.parameters(), lr=lr)
    g = torch.Generator().manual_seed(seed)
    best, state = np.inf, None
    for ep in range(epochs):
        net.train()
        for idx in torch.randperm(len(xtr), generator=g).split(batch):
            opt.zero_grad()
            loss = ((net(xtr[idx]) - xtr[idx]) ** 2).mean()
            loss.backward()
            opt.step()
        net.eval()
        with torch.no_grad():
            vl = float(((net(xva) - xva) ** 2).mean())
        if vl < best:
            best, state = vl, {k: v.clone() for k, v in net.state_dict().items()}
    net.load_state_dict(state)
    net.eval()
    B = cx.B

    def score(a):                                                         # full streams -> monitored windows' scores
        if a is None:
            return None
        ap = pad(a) - np.pi / 2                                           # window t of a is window t + L - 1 of ap
        z = torch.tensor(np.stack([ap[:, t: t + L] for t in range(B, a.shape[1])], 1).reshape(-1, L, 8), dtype=torch.float32)
        with torch.no_grad():
            return ((net(z) - z) ** 2).mean((1, 2)).numpy().astype(float)
    return [score(a) for a in cx.full], {"n_params": int(sum(p.numel() for p in net.parameters())), "best_val_loss": best,
                                          "context": L, "hidden": hidden}


def newma(cx, seed, m=64, lf=0.2, ls=0.05):
    import run_a7 as A7, run_a6 as A6
    tr = cx.atr
    sub = tr[np.random.default_rng([seed, 921]).permutation(len(tr))[:500]]
    sig = float(np.median(np.sqrt(((sub[:, None] - sub[None]) ** 2).sum(-1))[np.triu_indices(len(sub), 1)]))
    r = np.random.default_rng([seed, 922])
    Wr, br = r.normal(0, 1 / sig, (tr.shape[1], m)), r.uniform(0, 2 * np.pi, m)
    psi = lambda a: None if a is None else np.sqrt(2 / m) * np.cos(a @ Wr + br)
    mu = psi(tr).mean(0)

    def alarms(p, h):
        S, T, _ = p.shape
        zf = np.broadcast_to(mu, (S, m)).copy()
        zs = zf.copy()
        al = np.zeros((S, T), bool)
        for t in range(T):
            zf = (1 - lf) * zf + lf * p[:, t]
            zs = (1 - ls) * zs + ls * p[:, t]
            hit = ((zf - zs) ** 2).sum(1) > h
            al[:, t] = hit
            zf[hit] = mu
            zs[hit] = mu
        return al
    cal = lambda p: A7.bisect(lambda h: alarms(p, h).mean(), A6.TARGET, 0.0, 1.0, 30)
    W = cx.windows()
    cx._finish("NEWMA", {"rule": "native", "rff": m, "sigma": sig, "forgetting": [lf, ls]}, alarms, cal, tuple(psi(v) for v in W[1:]))


def job_cls(name, B, seed):
    import run_a6 as A6, run_a7 as A7, run_a4 as R4, qsim, charts as C
    import stage1_lib as S
    t0 = time.time()
    cx = A7.Ctx7(name, B, seed, "cls8")
    cx.out["amendment"] = "A8 Part C"
    flat = lambda v: v.reshape(-1, v.shape[-1])
    W = cx.windows()
    tr = cx.atr
    # C6: 2-shot readings of the spectral QAE (top 32, as base7) and of the trained QAE L=1 (A6 parameters)
    F = qsim.encode(tr).real
    w, V = np.linalg.eigh(F.T @ F / len(F))
    V = V[:, ::-1][:, :32]
    infid = lambda a: np.clip(np.concatenate([1 - ((qsim.encode(flat(a)[i:i + 8192]).real @ V) ** 2).sum(1) for i in range(0, len(flat(a)), 8192)]), 0, 1)
    s_sp = [None if v is None else infid(v) for v in W[1:]]
    th = A7.qae_theta(name, seed)
    s_q = [None if v is None else np.clip(qsim.score(flat(v), th), 0, 1) for v in W[1:]]
    rng = np.random.default_rng([seed, 8400])
    cx.cusum("Spectral QAE shots=2", [None if v is None else rng.binomial(2, v) / 2 for v in s_sp], extra={"shots": 2, "trash": 3})
    cx.cusum("QAE L=1 shots=2", [None if v is None else rng.binomial(2, v) / 2 for v in s_q], extra={"shots": 2})
    # NEWMA
    newma(cx, seed)
    # LSTM autoencoder grid, chosen by validation loss
    best = None
    grid = []
    for h in (16, 32, 64):
        for L in (8, 16):
            sc, ex = lstm_scores(cx, seed * 10 + 7, L, h)
            grid.append({k: ex[k] for k in ("hidden", "context", "best_val_loss", "n_params")})
            if best is None or ex["best_val_loss"] < best[1]["best_val_loss"]:
                best = (sc, ex)
    cx.cusum("LSTM-AE tuned", best[0], extra={**best[1], "grid": grid})
    # alpha sweep: combined 1+1 and 8+8, spectral QAE (exact), AE h=1, BOCPD m=20
    cfg = dict(R4.BASE, tolerance_windows=A6.TOL)
    ae = S.fit_best_ae(cfg, "AE h=1", tr, flat(cx.av), seed * 10, R4.AE_HP["lr"], R4.AE_HP["epochs"], cfg["restarts"])[0]
    s_ae = [None if v is None else ae.mse(flat(v) - np.pi / 2) for v in W[1:]]
    rr = np.random.default_rng([seed, 8401])
    feats = {n: tuple(None if v is None else np.concatenate([A6.readout(v, n, 0.0, rr), A6.readout(v, n, np.pi / 2, rr)], -1) for v in W)
             for n in (1, 8)}
    bo = A7.BOCPD(tr, m=20, refractory=21)
    base = A6.TARGET
    for a in (2.5e-4, 5e-4, 1e-3, 2e-3, 4e-3):
        A6.TARGET = a
        sfx = f"[alpha={a:g}]"
        for n in (1, 8):
            cx.combined(f"ZX-Combined n={n}+{n} {sfx}", feats[n])
        cx.cusum(f"Spectral QAE {sfx}", s_sp)
        cx.cusum(f"AE h=1 {sfx}", s_ae)
        cal = lambda x: A7.bisect(lambda h: bo.short_mass_alarms(x, h, cx.B)[:, cx.B:].mean(), A6.TARGET, 0.0, 1.0, 25, grow=False)
        cx.native(f"BOCPD m=20 {sfx}", lambda x, h: bo.short_mass_alarms(x, h, cx.B), cal, {"m": 20})
    A6.TARGET = base
    cx.out["env"] = env_info()
    cx.out["wall_s"] = time.time() - t0
    save(cx.out, f"{A6.tag(name, B, seed, 0)}_cls8.json")
    return f"{name} {seed}", "cls8", time.time() - t0


def job_qae3(name, B, seed):
    import run_a6 as A6, run_a7 as A7, run_a4 as R4, qsim
    import stage1_lib as S
    t0 = time.time()
    cx = A7.Ctx7(name, B, seed, "qae3")
    flat = lambda v: v.reshape(-1, v.shape[-1])
    prev = json.load(open(os.path.join(A7.RES7, f"{A6.tag(name, B, seed, 0)}_qaetune7.json")))
    grid = list(prev["grid"])
    best = (prev["chosen"]["val_loss"], np.array(prev["theta"]), prev["chosen"]["L"], prev["chosen"]["lr"])
    cfg = dict(R4.BASE, tolerance_windows=A6.TOL)
    for lr in (0.01, 0.03, 0.1):
        th, hist, br, runs = S.fit_best_qae(cfg, cx.atr, flat(cx.av), 3, True, seed * 10 + 31, lr, 80, cfg["restarts"])
        vl = float(hist["val"][-1])
        grid.append({"L": 3, "lr": lr, "val_loss": vl})
        if vl < best[0]:
            best = (vl, th, 3, lr)
    vl, th, L, lr = best
    cx.out.update(grid=grid, chosen={"L": L, "lr": lr, "val_loss": vl}, theta=np.asarray(th).tolist())
    s0 = [None if v is None else qsim.score(flat(v), th) for v in cx.windows()[1:]]
    rng = np.random.default_rng([seed, 8402])
    ex = {"n_params": int(np.asarray(th).size), "L": L, "lr": lr}
    cx.cusum("QAE tuned L<=3", s0, extra={"shots": None, **ex})
    cx.cusum("QAE tuned L<=3 shots=16", [None if v is None else rng.binomial(16, np.clip(v, 0, 1)) / 16 for v in s0], extra={"shots": 16, **ex})
    cx.out["env"] = env_info()
    cx.out["wall_s"] = time.time() - t0
    save(cx.out, f"{A6.tag(name, B, seed, 0)}_qae3.json")
    return f"{name} {seed}", "qae3", time.time() - t0


# ------------------------------------------------------------------------------------------------ driver
def out_name(z):
    t = z[-1]
    if t == "tab8":
        return f"tab8_{z[0]}.json"
    if t == "bsel8":
        return f"bsel8_seed{z[0]}.json"
    if t == "qsim8":
        return f"qsim8_{z[0]}_seed{z[1]}.json"
    if t == "qhw8":
        return f"qhw8_{z[0]}{z[2]}_seed{z[1]}.json"
    if t == "qsim9":
        return f"qsim9_{z[0]}_seed{z[1]}.json"
    if t == "qhw9":
        return f"qhw9_{z[0]}{z[2]}_seed{z[1]}.json"
    if t == "drift8":
        return f"drift8_{z[0]}_seed{z[1]}.json"
    if t == "qsim10":
        return f"qsim10_{z[0]}_seed{z[1]}.json"
    if t == "qhw10":
        return f"qhw10_{z[0]}{z[2]}_seed{z[1]}.json"
    if t in ("drift10", "drift10r"):
        return f"{t}_{z[0]}_{z[1]}_seed{z[2]}.json"
    import run_a6 as A6
    return f"{A6.tag(z[0], z[1], z[2], 0)}_{t}.json"


def done(z):
    return os.path.exists(os.path.join(RES8, out_name(z)))


def job(*z):
    t = z[-1]
    if t == "tab8":
        return job_tab(z[0])
    if t == "bsel8":
        return job_bsel(z[0])
    if t == "qsim8":
        return job_qsim(z[0], z[1])
    if t == "qhw8":
        return job_qhw(z[0], z[1], z[2])
    if t == "qsim9":
        return job_qsim9(z[0], z[1])
    if t == "qhw9":
        return job_qhw9(z[0], z[1], z[2])
    if t == "drift8":
        return job_drift(z[0], z[1])
    if t == "qsim10":
        return job_qsim10(z[0], z[1])
    if t == "qhw10":
        return job_qhw10(z[0], z[1], z[2])
    if t == "drift10":
        return job_drift10(z[0], z[1], z[2])
    if t == "drift10r":
        return job_drift10(z[0], z[1], z[2], by_reg=True)
    if t == "cls8":
        return job_cls(*z[:3])
    if t == "qae3":
        return job_qae3(*z[:3])


if __name__ == "__main__":
    if "--choose" in sys.argv:
        choose_B()
        sys.exit()
    tasks = arg("--tasks", "tab8").split(",")
    seeds = seeds_arg(arg("--seeds", "0-19"))
    i, nsh = map(int, arg("--shard", "0/1").split("/"))
    todo = []
    for t in tasks:
        if t == "tab8":
            todo += [(m, "tab8") for m in ("kingston", "fez")]
        elif t == "bsel8":
            todo += [(s, "bsel8") for s in seeds]
        elif t == "qsim8":
            todo += [(m, s, "qsim8") for m in arg("--models", ",".join(MODELS)).split(",") for s in seeds]
        elif t == "qhw8":
            todo += [(b, s, arg("--pool-tag", ""), "qhw8") for b in arg("--backends", "kingston").split(",") for s in seeds]
        elif t == "qsim9":
            todo += [(m, s, "qsim9") for m in arg("--models", "kingston,fez").split(",") for s in seeds]
        elif t == "qhw9":
            todo += [(b, s, arg("--pool-tag", ""), "qhw9") for b in arg("--backends", "kingston").split(",") for s in seeds]
        elif t == "drift8":
            todo += [(b, s, "drift8") for b in arg("--backends", "kingston").split(",") for s in seeds]
        elif t == "qsim10":
            todo += [(m, s, "qsim10") for m in arg("--models", "kingston,fez").split(",") for s in seeds]
        elif t == "qhw10":
            todo += [(b, s, arg("--pool-tag", ""), "qhw10") for b in arg("--backends", "kingston,fez").split(",") for s in seeds]
        elif t in ("drift10", "drift10r"):                                # only sessions whose pools exist (a lost session is skipped)
            todo += [(b, ss, s, t) for b in arg("--backends", "kingston,fez").split(",")
                     for ss in arg("--sessions", ",".join(SESSIONS)).split(",")
                     if os.path.exists(os.path.join(RES8, f"pools_{b}_{ss}.npz")) for s in seeds]
        elif t in ("cls8", "qae3"):
            import run_a6 as A6
            names = arg("--datasets", ",".join(A6.NEW + A6.OLD) if t == "cls8" else ",".join(A6.NEW)).split(",")
            todo += [(nm, A6.BW, s, t) for nm in names for s in seeds]
    todo = [z for z in todo if zlib.crc32(repr(z).encode()) % nsh == i and not done(z)]
    print(f"shard {i}/{nsh}: {len(todo)} tasks", flush=True)
    for z in todo:
        if not done(z):
            print("done %s %s %.0fs" % job(*z), flush=True)
