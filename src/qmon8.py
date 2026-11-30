"""Amendment A8, Part Q: online monitoring of quantum registers (see EXPERIMENT_PLAN.md, Amendment A8 and its implementation notes).

Shared by run_a8.py (simulation tasks tab8, bsel8, qsim8 and the hardware evaluation qhw8) and hw8.py (circuits and jobs).

Units are 8-qubit registers: the 136 operational qubits with the lowest reported readout error, sorted by that error, form 17 registers of 8
consecutive qubits. In-control state |+> = RY(pi/2)|0>. Fault configurations: A (RY(pi/2 + eps)), P (RZ(phi) after preparation), D (idle delay
between preparation and basis change, X contrast down by c). Per window the proposed monitor takes n shots in each of the Z, Y and X bases.

Streams are built from a shot source: SimSource samples each qubit independently from tabulated outcome probabilities (product state, local
noise), PoolSource cuts hardware outcomes from per-register shot pools. Every detector is fitted on change-free streams of the training registers,
calibrated on change-free streams of the validation registers (alpha per window) and evaluated on the test registers. All detectors are scored on
the same windows: from window SCORE_FROM on (the largest warm-up candidate); a detector with warm-up B < SCORE_FROM runs from window B.
"""
import math
import numpy as np
import charts as C
import detect

NQ, NREG = 8, 17
DEG = np.pi / 180
SIZES = (2, 4, 8, 16)                                  # degrees for A and P, percent contrast loss for D
CONFIGS = ["IC"] + [f"{k}{s}" for k in "APD" for s in SIZES]
FAULTS = CONFIGS[1:]
BASES = ("Z", "Y", "X")
ALPHA = 1e-3
RATES = (0.05, 0.2, 0.8)
KC = 0.5
IC_SHOTS, EV_SHOTS, FREE_SHOTS = 1200, 3600, 4800
SCORE_FROM = 50
B_CAND = (0, 10, 20, 50)
BATCH = 50
SPLIT = (6, 6, 5)


# ------------------------------------------------------------------------------------------------ configurations and circuits
def angles(cfg):
    """(theta, phi) of the parameterised preparation; D uses the in-control angles (its fault is the delay)."""
    if cfg[0] == "A":
        return np.pi / 2 + int(cfg[1:]) * DEG, 0.0
    if cfg[0] == "P":
        return np.pi / 2, int(cfg[1:]) * DEG
    return np.pi / 2, 0.0


def select_layout(be):
    p = be.properties()
    err = sorted((p.readout_error(q), q) for q in range(be.num_qubits) if p.is_qubit_operational(q))
    return [int(q) for _, q in err[: NQ * NREG]]


def readout_pairs(be, layout):
    """(n, 2): P(read 1 | prepared 0), P(read 0 | prepared 1) per qubit from the backend calibration."""
    p = be.properties()
    out = []
    for q in layout:
        try:
            out.append((float(p.qubit_property(q, "prob_meas1_prep0")[0]), float(p.qubit_property(q, "prob_meas0_prep1")[0])))
        except Exception:
            e = float(p.readout_error(q))
            out.append((e, e))
    return np.array(out)


def delays_dt(be, layout, c):
    """idle delay per qubit (in dt, multiple of 16) giving an expected X contrast loss c under the reported T2."""
    p = be.properties()
    t = np.array([-p.t2(q) * np.log(1 - c) for q in layout])
    return (np.round(t / be.dt / 16) * 16).astype(int)


def register_circuit(nq, basis, delays=None, measure=True):
    from qiskit import QuantumCircuit
    from qiskit.circuit import Parameter
    th, ph = Parameter("th"), Parameter("ph")
    qc = QuantumCircuit(nq, nq if measure else 0)
    for i in range(nq):
        qc.ry(th, i)
        qc.rz(ph, i)
        if delays is not None and delays[i] > 0:
            qc.delay(int(delays[i]), i, unit="dt")
        if basis == "Y":
            qc.sdg(i)
        if basis in ("X", "Y"):
            qc.h(i)
    if measure:
        qc.measure(range(nq), range(nq))                  # no barrier: with ALAP scheduling each qubit idles in |0> before its preparation
    return qc, th, ph


def device_info(be, layout):
    p = be.properties()
    return {"backend": be.name, "calibration_date": str(p.last_update_date), "layout": [int(q) for q in layout],
            "readout_pairs": readout_pairs(be, layout).tolist(), "t1_us": [p.t1(q) * 1e6 for q in layout],
            "t2_us": [p.t2(q) * 1e6 for q in layout], "dt": be.dt,
            "delays_dt": {str(c): delays_dt(be, layout, c / 100).tolist() for c in SIZES}}


def tabulate(be, layout):
    """P(read 1) per configuration, basis and selected qubit: Aer density matrix with the backend noise model (gate errors, thermal relaxation
    during delays), then the reported asymmetric readout errors applied analytically (as in A6)."""
    from qiskit import transpile
    from qiskit_aer import AerSimulator
    from qiskit_aer.noise import NoiseModel
    sim = AerSimulator(method="density_matrix", noise_model=NoiseModel.from_backend(be), max_parallel_threads=1, max_parallel_experiments=1)
    e = readout_pairs(be, layout)
    pc = [c for c in CONFIGS if c[0] != "D"]
    out = {c: {b: np.zeros(len(layout)) for b in BASES} for c in CONFIGS}
    ops = {}
    for r in range(NREG):
        lay = layout[r * NQ:(r + 1) * NQ]
        for b in BASES:
            groups = [(pc, None)] + [([f"D{c}"], delays_dt(be, lay, c / 100)) for c in SIZES]
            for cfgs, dl in groups:
                qc, th, ph = register_circuit(NQ, b, dl, measure=False)
                tq = transpile(qc, be, initial_layout=lay, optimization_level=1, seed_transpiler=0)
                phys = [tq.layout.initial_layout[qc.qubits[i]] for i in range(NQ)]
                for i, q in enumerate(phys):
                    tq.save_probabilities(qubits=[q], label=f"p{i}")
                ang = np.array([angles(c) for c in cfgs])
                res = sim.run(tq, parameter_binds=[{th: ang[:, 0].tolist(), ph: ang[:, 1].tolist()}]).result()
                for k, c in enumerate(cfgs):
                    p1 = np.array([res.data(k)[f"p{i}"][1] for i in range(NQ)])
                    ee = e[r * NQ:(r + 1) * NQ]
                    out[c][b][r * NQ:(r + 1) * NQ] = p1 * (1 - ee[:, 1]) + (1 - p1) * ee[:, 0]
                if r == 0:
                    ops[f"{b}:{cfgs[0]}"] = {k: int(v) for k, v in tq.count_ops().items()}
    return out, e, ops


def tabulate_ideal():
    """noise-free gates and readout; D = pure dephasing by the target contrast loss."""
    out = {}
    for c in CONFIGS:
        th, ph = angles(c)
        shrink = 1 - int(c[1:]) / 100 if c[0] == "D" else 1.0
        x, y, z = np.sin(th) * np.cos(ph) * shrink, np.sin(th) * np.sin(ph) * shrink, np.cos(th)
        out[c] = {"Z": np.full(NQ * NREG, (1 - z) / 2), "Y": np.full(NQ * NREG, (1 - y) / 2), "X": np.full(NQ * NREG, (1 - x) / 2)}
    return out, np.zeros((NQ * NREG, 2))


# ------------------------------------------------------------------------------------------------ shot sources
class SimSource:
    """independent Bernoulli outcomes per qubit from tabulated probabilities; fresh shots on every draw."""
    def __init__(self, tab, rng):
        self.tab, self.rng = tab, rng

    def draw(self, reg, cfg, basis, S, m, fq=None, key="main"):
        """(S, m, NQ) uint8 outcomes; fq (S,) faulty qubit per stream (-1: fault on all qubits) for single-qubit faults."""
        sl = slice(reg * NQ, (reg + 1) * NQ)
        if fq is None:
            p = np.broadcast_to(self.tab[cfg][basis][sl], (S, NQ))
        else:
            p = np.broadcast_to(self.tab["IC"][basis][sl], (S, NQ)).copy()
            p[np.arange(S), fq] = self.tab[cfg][basis][sl][fq]
        return (self.rng.random((S, m, NQ)) < p[:, None, :]).astype(np.uint8)


class PoolSource:
    """hardware outcomes: pools[cfg][basis] (N, 136) uint8. Per register, pool and key a permutation is cut in order; a stream that does not fit
    in the rest of the permutation starts a new one, so no stream reuses a shot (streams may share shots once a pool is exhausted)."""
    def __init__(self, pools, rng):
        self.pools, self.rng, self.ptr = pools, rng, {}

    def draw(self, reg, cfg, basis, S, m, fq=None, key="main"):
        assert fq is None
        arr = self.pools[cfg][basis]
        N = len(arr)
        assert m <= N, (cfg, basis, m, N)
        k = (reg, cfg, basis, key)
        out = np.zeros((S, m, NQ), np.uint8)
        for s in range(S):
            perm, pos = self.ptr.get(k, (None, N))
            if pos + m > N:
                perm, pos = self.rng.permutation(N), 0
            out[s] = arr[perm[pos:pos + m], reg * NQ:(reg + 1) * NQ]
            self.ptr[k] = (perm, pos + m)
        return out


def shots_per_window(n):
    """shots per basis drawn for every window: Z main n (+ n/2 extra for the Z+X monitor at n = 4), Y n, X 3n."""
    return {"Z": n, "Zx": n // 2 if n == 4 else 0, "Y": n, "X": 3 * n}


def streams(src, regs, n, per_reg, cfg=None, single=False, rng=None):
    """change-free streams (cfg None, FREE_SHOTS) or event streams (IC_SHOTS in control, then EV_SHOTS of cfg).
    Returns dict Z (S, T, 1.5n or n, 8), Y, X, reg (S,), fq (S,) and T_ic (in-control windows)."""
    T = 3 * n
    spw = shots_per_window(n)
    out = {b: [] for b in ("Z", "Y", "X")}
    regv, fqv = [], []
    T_ic, T_f, T_free = IC_SHOTS // T, EV_SHOTS // T, FREE_SHOTS // T
    for r in regs:
        fq = rng.integers(0, NQ, per_reg) if single else None
        parts = {}
        for b, key in (("Z", "main"), ("Zx", "extra"), ("Y", "main"), ("X", "main")):
            m = spw[b]
            if m == 0:
                continue
            bb = b[0]
            if cfg is None:
                a = src.draw(r, "IC", bb, per_reg, T_free * m, key=key).reshape(per_reg, T_free, m, NQ)
            else:
                pre = src.draw(r, "IC", bb, per_reg, T_ic * m, key=key).reshape(per_reg, T_ic, m, NQ)
                post = src.draw(r, cfg, bb, per_reg, T_f * m, fq=fq, key=key).reshape(per_reg, T_f, m, NQ)
                a = np.concatenate([pre, post], 1)
            parts[b] = a
        z = parts["Z"] if "Zx" not in parts else np.concatenate([parts["Z"], parts["Zx"]], 2)
        out["Z"].append(z); out["Y"].append(parts["Y"]); out["X"].append(parts["X"])
        regv += [r] * per_reg
        fqv += list(fq) if single else [-1] * per_reg
    res = {b: np.concatenate(v) for b, v in out.items()}
    res.update(reg=np.array(regv), fq=np.array(fqv), T_ic=T_ic if cfg is not None else None, n=n)
    return res


# ------------------------------------------------------------------------------------------------ features
def signed(bits, m):
    return 1.0 - 2.0 * bits[:, :, :m].mean(2)


def f_prop(st):
    n = st["n"]
    return np.concatenate([signed(st["Z"], n), signed(st["Y"], n), signed(st["X"], n)], -1)


def f_zx(st):
    m = 3 * st["n"] // 2
    return np.concatenate([signed(st["Z"], m), signed(st["X"], m)], -1)


def f_pqf(st):
    return signed(st["X"], 3 * st["n"])


def codes(bits):
    return (bits.astype(np.int64) << np.arange(NQ)).sum(-1)


def topk_codes(xbits, k):
    """the k most frequent 8-bit X outcomes (ties: fewer ones first, then smaller code)."""
    cnt = np.bincount(codes(xbits).ravel(), minlength=256)
    ones = np.array([bin(c).count("1") for c in range(256)])
    order = sorted(range(256), key=lambda c: (-cnt[c], ones[c], c))
    return np.array(order[:k])


def f_regfid(st, top):
    return (~np.isin(codes(st["X"]), top)).mean(2)[..., None]          # (S, T, 1)


def mitigate(x, e, regs):
    """per-qubit readout mitigation of signed features x (S, T, 8 * nb); e (136, 2) = P(1|0), P(0|1)."""
    S, T, d = x.shape
    nb = d // NQ
    ee = e.reshape(NREG, NQ, 2)[regs]                                     # (S, 8, 2)
    e10, e01 = np.tile(ee[:, :, 0], nb), np.tile(ee[:, :, 1], nb)
    f = (1 - x) / 2
    fm = (f - e10[:, None, :]) / (1 - e10 - e01)[:, None, :]
    return 1 - 2 * fm


def centre(x, B):
    """subtract the mean of the first B windows; returns the monitored windows (from window B)."""
    if B == 0:
        return x
    return x[:, B:] - x[:, :B].mean(1, keepdims=True)


# ------------------------------------------------------------------------------------------------ alarm rules
def bisect(rate_fn, target=ALPHA, lo=0.0, hi=1.0, iters=30):
    while rate_fn(hi) > target and hi < 1e9:
        hi *= 2
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        if rate_fn(mid) > target:
            lo = mid
        else:
            hi = mid
    return hi


def union_run(x, mu, P, hs, z, hc, rs=RATES, k=KC, diag_from=None, tol=None):
    """C6.union_alarms with an optional diagnosis: for each stream, the contributions w_i (P w)_i of the MEWMA member with the largest ratio to
    its threshold at the first alarm in (diag_from, diag_from + tol] (monitored coordinates, per stream). Returns alarms (S, T) and contributions."""
    S, T, d = x.shape
    rs = np.asarray(rs, float)
    cj = (2 - rs) / rs / np.asarray(hs, float)
    w = np.zeros((S, len(rs), d))
    g = np.zeros(S)
    al = np.zeros((S, T), dtype=bool)
    con = np.full((S, d), np.nan) if diag_from is not None else None
    for t in range(T):
        w = (1 - rs)[None, :, None] * w + rs[None, :, None] * (x[:, t] - mu)[:, None, :]
        Pw = np.einsum("ik,njk->nji", P, w)
        q = (w * Pw).sum(-1) * cj
        g = np.maximum(0.0, g + z[:, t] - k)
        hit = (q > 1.0).any(1) | (g > hc)
        al[:, t] = hit
        if con is not None and hit.any():
            sel = hit & (t > diag_from) & (t <= diag_from + tol) & np.isnan(con[:, 0])
            if sel.any():
                j = np.argmax(q[sel], 1)
                idx = np.where(sel)[0]
                con[idx] = w[idx, j] * Pw[idx, j]
        w[hit] = 0.0
        g[hit] = 0.0
    return al, con


class Combined:
    """the A6 combined rule (multi-rate MEWMA + T2 -> CUSUM, joint kappa) on d features."""
    name = "combined"

    def fit(self, xtr):
        self.t2 = C.T2().fit(xtr.reshape(-1, xtr.shape[-1]))
        return self

    def _z(self, x):
        s = self.t2.score(x.reshape(-1, x.shape[-1])).reshape(x.shape[:2])
        return (s - self.zm) / self.zs

    def calibrate(self, xv, off):
        s = self.t2.score(xv.reshape(-1, xv.shape[-1])).reshape(xv.shape[:2])[:, off:]
        self.zm, self.zs = s.mean(), s.std() + 1e-12
        z = self._z(xv)
        mu, P = self.t2.mu, self.t2.P
        inf = np.inf
        rate = lambda hs, hc: union_run(xv, mu, P, hs, z, hc)[0][:, off:].mean()
        h0 = []
        for j in range(len(RATES)):
            h0.append(bisect(lambda h: rate([h if i == j else inf for i in range(len(RATES))], inf)))
        c0 = bisect(lambda h: rate([inf] * len(RATES), h))
        h0 = np.array(h0)
        kap = bisect(lambda kk: rate(kk * h0, kk * c0), lo=0.0, hi=1.0)
        self.hs, self.hc, self.kappa = kap * h0, kap * c0, float(kap)
        self.val_rate = float(rate(self.hs, self.hc))
        return self

    def alarms(self, x, diag_from=None, tol=None):
        return union_run(x, self.t2.mu, self.t2.P, self.hs, self._z(x), self.hc, diag_from=diag_from, tol=tol)


class ScoreCusum:
    """per-window score (S, T, 1) -> standardised with validation mean/sd -> one-sided CUSUM (k = 0.5)."""
    name = "cusum"

    def fit(self, xtr):
        return self

    def calibrate(self, xv, off):
        s = xv[..., 0][:, off:]
        self.m, self.s = s.mean(), s.std() + 1e-12
        z = (xv[..., 0] - self.m) / self.s
        self.h = bisect(lambda h: detect.cusum_alarms(z, h, KC)[:, off:].mean())
        self.val_rate = float(detect.cusum_alarms(z, self.h, KC)[:, off:].mean())
        return self

    def alarms(self, x, diag_from=None, tol=None):
        return detect.cusum_alarms((x[..., 0] - self.m) / self.s, self.h, KC), None


class Batch:
    """every BATCH scored windows: Hotelling T2 of the batch mean (covariance Sigma / BATCH), alarm at the window closing the batch."""
    name = "batch"

    def fit(self, xtr):
        self.t2 = C.T2().fit(xtr.reshape(-1, xtr.shape[-1]))
        return self

    def _stats(self, x, off):
        S, T, d = x.shape
        nb = (T - off) // BATCH
        m = x[:, off:off + nb * BATCH].reshape(S, nb, BATCH, d).mean(2) - self.t2.mu
        return BATCH * np.einsum("sbi,ij,sbj->sb", m, self.t2.P, m), nb

    def calibrate(self, xv, off):
        st, nb = self._stats(xv, off)
        total = xv.shape[0] * (xv.shape[1] - off)
        allow = int(np.floor(ALPHA * total))
        v = np.sort(st.ravel())[::-1]
        self.h = float(v[allow]) if allow < len(v) else 0.0
        self.off = off
        self.val_rate = float((st > self.h).sum() / total)
        return self

    def alarms(self, x, diag_from=None, tol=None):
        st, nb = self._stats(x, self.off)
        al = np.zeros(x.shape[:2], bool)
        for b in range(nb):
            al[:, self.off + (b + 1) * BATCH - 1] = st[:, b] > self.h
        return al, None


class Bocpd:
    """BOCPD with run-length window m = 20 (the A7 setting), on the monitored windows."""
    name = "bocpd"

    def fit(self, xtr):
        import run_a7 as A7
        self.bo = A7.BOCPD(xtr.reshape(-1, xtr.shape[-1]), m=20, refractory=21)
        return self

    def calibrate(self, xv, off):
        r = lambda h: self.bo.short_mass_alarms(xv, h, 0)[:, off:].mean()
        lo, hi = 0.0, 1.0
        for _ in range(25):
            mid = 0.5 * (lo + hi)
            if r(mid) > ALPHA:
                lo = mid
            else:
                hi = mid
        self.h = hi
        self.val_rate = float(r(hi))
        return self

    def alarms(self, x, diag_from=None, tol=None):
        return self.bo.short_mass_alarms(x, self.h, 0), None


class BasisCusum:
    """Amendment A9, register basis CUSUM (RBC): x (S, T, nb) register means of the signed readout per basis -> standardised with the
    validation mean and sd of the scored windows -> two one-sided CUSUMs per basis (k = 0.5), one common threshold, all reset after an alarm.
    Diagnosis: basis index (0 = first basis, ...) of the CUSUM with the largest value at the first alarm in (diag_from, diag_from + tol]."""
    name = "basis_cusum"

    def fit(self, xtr):
        return self

    def _z(self, x):
        z = (x - self.m) / self.s
        return np.concatenate([z, -z], -1)

    def _run(self, z, h, diag_from=None, tol=None):
        S, T, d2 = z.shape
        nb = d2 // 2
        g = np.zeros((S, d2))
        al = np.zeros((S, T), dtype=bool)
        dg = np.full(S, -1) if diag_from is not None else None
        for t in range(T):
            g = np.maximum(0.0, g + z[:, t] - KC)
            hit = (g > h).any(1)
            al[:, t] = hit
            if dg is not None and hit.any():
                sel = hit & (t > diag_from) & (t <= diag_from + tol) & (dg < 0)
                if sel.any():
                    dg[sel] = np.argmax(g[sel], 1) % nb
            g[hit] = 0.0
        return al, dg

    def calibrate(self, xv, off):
        s = xv[:, off:].reshape(-1, xv.shape[-1])
        self.m, self.s = s.mean(0), s.std(0) + 1e-12
        z = self._z(xv)
        self.h = bisect(lambda h: self._run(z, h)[0][:, off:].mean())
        self.val_rate = float(self._run(z, self.h)[0][:, off:].mean())
        return self

    def alarms(self, x, diag_from=None, tol=None):
        return self._run(self._z(x), self.h, diag_from, tol)


def regmean(x):
    """register mean per basis: (S, T, 8 * nb) -> (S, T, nb)."""
    S, T, d = x.shape
    return x.reshape(S, T, d // NQ, NQ).mean(-1)


# ------------------------------------------------------------------------------------------------ Amendment A10
ALPHA0 = 0.05                         # global level of the published spectral test (h = 1 reproduces it)
SDD_CHUNK = 16                        # streams per block in the spectral computation (memory)


def chi2_sf(x, k):
    """survival function of chi-squared(k) for integer k, closed form (numpy only, identical on every machine)."""
    h = 0.5 * x
    if h <= 0:
        return 1.0
    if k % 2 == 0:
        s, term = 1.0, 1.0
        for j in range(1, k // 2):
            term *= h / j
            s += term
        return math.exp(-h) * s
    s = sum(math.exp((j - 0.5) * math.log(h) - math.lgamma(j + 0.5)) for j in range(1, (k - 1) // 2 + 1))
    return math.erfc(math.sqrt(h)) + math.exp(-h) * s


def chi2_isf(p, k):
    """x with P(chi-squared(k) > x) = p, by bisection."""
    lo, hi = 0.0, 1.0
    while chi2_sf(hi, k) > p:
        hi *= 2
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if chi2_sf(mid, k) > p:
            lo = mid
        else:
            hi = mid
    return hi


def dct_matrix(W):
    """orthonormal type-II DCT (rows: frequencies 0..W-1), Eq. (A1) of Proctor et al. (2020)."""
    F = np.sqrt(2.0 / W) * np.cos(np.pi / W * np.outer(np.arange(W), np.arange(W) + 0.5))
    F[0] /= np.sqrt(2.0)
    return F


class SpectralDrift:
    """Amendment A10, spectral drift detector (SDD) after Proctor et al. (2020), online over the last W windows.
    kind 'q' (SDD-Q): x (S, T, 24) signed readout per qubit and basis -> fractions of outcome 1, power normalised by the window mean (n shots per
    window; a series constant over the window gets power 1 at every non-zero frequency). kind 'r' (SDD-R): x (S, T, 3) register means per basis,
    standardised with the validation sd. Statistic: max(largest single power / chi2(1) threshold, largest averaged power / chi2(C)/C threshold),
    Bonferroni weights 1/2 at level ALPHA0; alarm when it exceeds h (calibrated); after an alarm the detector waits W windows.
    Diagnosis: basis (0 = Z, 1 = Y, 2 = X) with the largest mean power over the non-zero frequencies at the first alarm after the change."""
    name = "sdd"

    def __init__(self, kind, W, n):
        self.kind, self.W, self.n = kind, int(W), n
        self.F = dct_matrix(self.W)[1:].astype(np.float32)

    def fit(self, xtr):
        return self

    def _series(self, x):
        if self.kind == "q":
            return (1.0 - x) / 2.0
        return (x - self.m) / self.s

    def stats(self, x):
        """statistic (S, T) (-inf before the first full window) and diagnosed basis (S, T)."""
        y = np.ascontiguousarray(self._series(x), dtype=np.float32)
        S, T, C = y.shape
        W = self.W
        stat = np.full((S, T), -np.inf)
        bas = np.zeros((S, T), np.int8)
        if T < W:
            return stat, bas
        Tp = T - W + 1
        for a in range(0, S, SDD_CHUNK):
            yy = y[a:a + SDD_CHUNK]
            s = yy.shape[0]
            win = np.lib.stride_tricks.sliding_window_view(yy, W, axis=1)          # (s, Tp, C, W)
            P = (win.reshape(-1, W) @ self.F.T).reshape(s, Tp, C, W - 1) ** 2
            if self.kind == "q":
                xb = win.mean(-1, dtype=np.float64)
                v = xb * (1.0 - xb) / self.n
                const = v <= 1e-12
                P /= np.where(const, 1.0, v).astype(np.float32)[..., None]
                P[const] = 1.0
            stat[a:a + s, W - 1:] = np.maximum(P.max(axis=(2, 3)) / self.t_ind, P.mean(2).max(-1) / self.t_avg)
            mp = P.mean(3)
            if self.kind == "q":
                mp = mp.reshape(s, Tp, C // NQ, NQ).mean(-1)
            bas[a:a + s, W - 1:] = np.argmax(mp, -1)
        return stat, bas

    def _run(self, st, h, diag_from=None, tol=None, bas=None):
        S, T = st.shape
        al = np.zeros((S, T), dtype=bool)
        ready = np.zeros(S, dtype=np.int64)
        dg = np.full(S, -1) if diag_from is not None else None
        for t in range(self.W - 1, T):
            hit = (st[:, t] > h) & (t >= ready)
            if hit.any():
                al[hit, t] = True
                ready[hit] = t + self.W
                if dg is not None:
                    sel = hit & (t > diag_from) & (t <= diag_from + tol) & (dg < 0)
                    dg[sel] = bas[sel, t]
        return al, dg

    def calibrate(self, xv, off):
        C = xv.shape[-1]
        if self.kind == "r":
            s = xv[:, off:].reshape(-1, C)
            self.m, self.s = s.mean(0), s.std(0) + 1e-12
        self.t_ind = chi2_isf(ALPHA0 / 2 / ((self.W - 1) * C), 1)
        self.t_avg = chi2_isf(ALPHA0 / 2 / (self.W - 1), C) / C
        st, _ = self.stats(xv)
        self.h = bisect(lambda h: self._run(st, h)[0][:, off:].mean())
        self.val_rate = float(self._run(st, self.h)[0][:, off:].mean())
        return self

    def alarms(self, x, diag_from=None, tol=None):
        st, bas = self.stats(x)
        return self._run(st, self.h, diag_from, tol, bas)


class BasisChart(BasisCusum):
    """Amendment A10, chart alternatives on the RBC statistic: kind 'ewma' (per basis e_t = 0.8 e_{t-1} + 0.2 z_t) or 'shew' (Shewhart, e_t = z_t);
    alarm when any |e_t| exceeds the common threshold; EWMA reset to 0 after an alarm. Calibration and standardisation as BasisCusum.
    Diagnosis: basis with the largest |e_t| at the first alarm after the change."""
    name = "basis_chart"

    def __init__(self, kind):
        self.kind = kind

    def _z(self, x):
        return (x - self.m) / self.s

    def _run(self, z, h, diag_from=None, tol=None):
        S, T, nb = z.shape
        e = np.zeros((S, nb))
        al = np.zeros((S, T), dtype=bool)
        dg = np.full(S, -1) if diag_from is not None else None
        for t in range(T):
            e = 0.8 * e + 0.2 * z[:, t] if self.kind == "ewma" else z[:, t].copy()
            a = np.abs(e)
            hit = (a > h).any(1)
            al[:, t] = hit
            if dg is not None and hit.any():
                sel = hit & (t > diag_from) & (t <= diag_from + tol) & (dg < 0)
                if sel.any():
                    dg[sel] = np.argmax(a[sel], 1)
            e[hit] = 0.0
        return al, dg


def llr(st, p0, p1):
    """per-window log-likelihood ratio of the three-basis shots (first n per basis) with per-stream probabilities p0, p1 (S, 24)."""
    n = st["n"]
    k = np.concatenate([st["Z"][:, :, :n].sum(2), st["Y"][:, :, :n].sum(2), st["X"][:, :, :n].sum(2)], -1).astype(float)
    p0, p1 = np.clip(p0, 1e-4, 1 - 1e-4), np.clip(p1, 1e-4, 1 - 1e-4)
    a, b = np.log(p1 / p0)[:, None, :], np.log((1 - p1) / (1 - p0))[:, None, :]
    return (k * a + (n - k) * b).sum(-1)


def reg_probs(tab, regs, cfg):
    return np.stack([np.concatenate([tab[cfg][b][r * NQ:(r + 1) * NQ] for b in BASES]) for r in regs])


# ------------------------------------------------------------------------------------------------ evaluation
DETS = ("prop", "prop_mit", "zx", "pqf", "rf1_cusum", "rf1_comb", "rf32_cusum", "rf32_comb", "batch", "bocpd")
BASE_OF = {"prop_mit": "prop"}


def det_list(n, with_bocpd=True):
    d = [x for x in DETS if not (x == "zx" and n != 4) and not (x == "bocpd" and (n != 4 or not with_bocpd))]
    return d


# Amendment A9: the register basis CUSUM (three bases; Z+X version at n = 4), the four register-fidelity detectors at warm-up 50, and the
# A8 fidelity CUSUM k = 1 with its A8 warm-up as a check that the regenerated streams equal the A8 streams.
DETS9 = ("rbc", "rbc_zx", "rf1_cusum_b50", "rf1_comb_b50", "rf32_cusum_b50", "rf32_comb_b50", "rf1_cusum")
B9 = 50


def det_list9(n):
    return [x for x in DETS9 if not (x == "rbc_zx" and n != 4)]


# Amendment A10: RBC again (reproduction check), the chart alternatives on the RBC statistic and the spectral drift detector (SDD-Q, SDD-R).
DETS10 = ("rbc", "rbc_ewma", "rbc_shew", "sddq16", "sddq32", "sddq50", "sddr16", "sddr32", "sddr50")
SDD_VERSIONS = tuple(d for d in DETS10 if d.startswith("sdd"))


# A10 implementation note 4: the R1 competitors (A8 warm-up and warm-up 50) run again with the A10 detectors on the same draws, so that every
# detector of the R1/R4 comparisons is also evaluated on the null configuration (no change) that gives the empirical chance level.
DETS10_REF = ("rf1_cusum", "rf1_comb", "rf32_cusum", "rf32_comb", "rf1_cusum_b50", "rf1_comb_b50", "rf32_cusum_b50", "rf32_comb_b50")


def det_list10(n, ref=False):
    return list(DETS10) + (list(DETS10_REF) if ref else [])


def base_det(det):
    """name of the raw feature a detector reads."""
    if det.endswith("_b50"):
        return det[:-4]
    if det in ("rbc_ewma", "rbc_shew") or det.startswith("sddr"):
        return "rbc"
    if det.startswith("sddq"):
        return "prop"
    return det


def make(det, n=None):
    if det in ("rbc_ewma", "rbc_shew"):
        return BasisChart(det[4:])
    if det.startswith("sdd"):
        return SpectralDrift(det[3], int(det[4:]), n)
    det = base_det(det)
    if det in ("rbc", "rbc_zx"):
        return BasisCusum()
    if det.endswith("_cusum"):
        return ScoreCusum()
    if det == "batch":
        return Batch()
    if det == "bocpd":
        return Bocpd()
    return Combined()


class Feats:
    """features of one set of streams for every detector (raw, before centring)."""
    def __init__(self, st, tops, e):
        self.st = st
        self.raw = {"prop": f_prop(st), "pqf": f_pqf(st)}
        self.raw["prop_mit"] = mitigate(self.raw["prop"], e, st["reg"])
        self.raw["batch"] = self.raw["bocpd"] = self.raw["prop"]
        self.raw["rbc"] = regmean(self.raw["prop"])
        if st["n"] == 4:
            self.raw["zx"] = f_zx(st)
            self.raw["rbc_zx"] = regmean(self.raw["zx"])
        for k, top in tops.items():
            self.raw[f"rf{k}_cusum"] = self.raw[f"rf{k}_comb"] = f_regfid(st, top)

    def get(self, det, B):
        return centre(self.raw[base_det(det)], B)


def event_stats(al, c, tol, n, con=None, cfg=None, fq=None, basis_names="ZYX"):
    """event statistics on the scored windows; delays in shots; diagnosis counts (con: per-qubit contributions (S, 24) of the combined rule,
    or the basis index per stream (S,) of the A9 basis CUSUM, whose bases are named by basis_names)."""
    ev = detect.event_eval(al, c, tol)
    out = {"tp": ev["tp"], "fp": ev["fp"], "fn": ev["fn"], "n_prewin": ev["n_prewin"],
           "delays_shots": [int(d) * 3 * n for d in ev["delays"]]}
    if con is not None and con.ndim == 1:                                  # A9 basis CUSUM: basis index per stream (-1: none)
        ok = con >= 0
        if ok.any():
            truth = {"A": 0, "P": 1, "D": 2}[cfg[0]]
            names = basis_names
            out["diag_n"] = int(ok.sum())
            out["diag_type_ok"] = int(sum(names[b] == "ZYX"[truth] for b in con[ok]))
    elif con is not None:
        ok = ~np.isnan(con[:, 0])
        if ok.any():
            cc = con[ok]
            share_b = cc.reshape(-1, 3, NQ).sum(2)                         # Z, Y, X blocks
            truth = {"A": 0, "P": 1, "D": 2}[cfg[0]]
            out["diag_n"] = int(ok.sum())
            out["diag_type_ok"] = int((np.argmax(share_b, 1) == truth).sum())
            if fq is not None and (fq[ok] >= 0).all():
                share_q = cc.reshape(-1, 3, NQ).sum(1)
                out["diag_qubit_ok"] = int((np.argmax(share_q, 1) == fq[ok]).sum())
    return out


def run_unit(src, tab, e, n, split, Bmap, per_reg, rng, dets, faults=FAULTS, single=True, oracle=True, free_fresh_train=False,
             free_src=None, null=False, by_reg=False):
    """one seed x model x budget: fit, calibrate, evaluate. Returns a JSON-able dict.
    split = (train regs, val regs, test regs). Bmap[det] = warm-up. free_fresh_train: also measure the realised false-alarm rate on fresh
    change-free streams of the training registers (warm-up selection). free_src: draw the change-free test streams from this source instead
    (drift check: thresholds of the main run, in-control shots measured later); the training and validation streams are unchanged."""
    tr, va, te = split
    pr = per_reg
    S_tr = streams(src, tr, n, pr["train"])
    S_va = streams(src, va, n, pr["val"])
    S_fr = streams(free_src if free_src is not None else src, te, n, pr["free"])
    tops = {k: topk_codes(S_tr["X"], k) for k in (1, 32)}
    F_tr, F_va, F_fr = Feats(S_tr, tops, e), Feats(S_va, tops, e), Feats(S_fr, tops, e)
    out = {"n": n, "split": [list(map(int, s)) for s in split], "B": {d: int(Bmap[d]) for d in dets}, "models": {},
           "top1": tops[1].tolist(), "top32": tops[32].tolist()}
    F_fresh = Feats(streams(src, tr, n, pr["train"]), tops, e) if free_fresh_train else None
    fitted = {}
    for d in dets:
        B = Bmap[d]
        off = SCORE_FROM - B
        m = make(d, n).fit(F_tr.get(d, B))
        m.calibrate(F_va.get(d, B), off)
        fitted[d] = (m, B, off)
        al, _ = m.alarms(F_fr.get(d, B))
        rec = {"val_rate": m.val_rate, "free": {"fp": int(al[:, off:].sum()), "n": int(al[:, off:].size)}}
        if by_reg:                                                         # A10 note 7: false alarms per test register
            rec["free_by_reg"] = {str(int(r)): [int(al[S_fr["reg"] == r, off:].sum()), int(al[S_fr["reg"] == r, off:].size)] for r in te}
        if hasattr(m, "kappa"):
            rec["kappa"] = m.kappa
        if F_fresh is not None:
            al2, _ = m.alarms(F_fresh.get(d, B))
            rec["fresh_train_free"] = {"fp": int(al2[:, off:].sum()), "n": int(al2[:, off:].size)}
        out["models"][d] = rec
    if not faults:
        return out
    T_ic, T_f = IC_SHOTS // (3 * n), EV_SHOTS // (3 * n)
    # null=True (A10 note 4): after every fault configuration, event streams whose "fault" segment is in control as well ('IC'); the share of
    # them with an alarm in the post-switch segment and their F1 are the empirical chance level. Drawn last, so earlier draws are unchanged.
    for cfg in list(faults) + (["IC"] if null else []):
        for kind in (("all", "single") if single and cfg != "IC" else ("all",)):
            st = streams(src, te, n, pr["event"], cfg=cfg, single=(kind == "single"), rng=rng)
            Fe = Feats(st, tops, e)
            for d in dets:
                m, B, off = fitted[d]
                c_mon = T_ic - B - 1                                       # last in-control window, monitored coordinates
                diag = (d in ("prop", "rbc", "rbc_zx", "rbc_ewma", "rbc_shew") or d.startswith("sdd")) and cfg[0] in "APD"
                al, con = m.alarms(Fe.get(d, B), diag_from=c_mon if diag else None, tol=T_f)
                c = np.full(len(al), T_ic - SCORE_FROM - 1)
                out["models"][d].setdefault("events", {}).setdefault(cfg, {})[kind] = event_stats(
                    al[:, off:], c, T_f, n, con, cfg, st["fq"] if kind == "single" else None, "ZX" if d == "rbc_zx" else "ZYX")
                if by_reg:                                                 # A10 note 7: alarms after the switch per test register
                    br = {}
                    for r in te:
                        sel = st["reg"] == r
                        ev = detect.event_eval(al[sel, off:], c[sel], T_f)
                        br[str(int(r))] = [ev["tp"], ev["fn"], ev["fp"]]
                    out["models"][d]["events"][cfg][kind]["by_reg"] = br
            if oracle and kind == "all":
                p0, p1 = reg_probs(tab, st["reg"], "IC"), reg_probs(tab, st["reg"], cfg)
                v0, v1 = reg_probs(tab, S_va["reg"], "IC"), reg_probs(tab, S_va["reg"], cfg)
                zv = llr(S_va, v0, v1)
                off = SCORE_FROM
                h = bisect(lambda h: detect.cusum_alarms(zv, h, 0.0)[:, off:].mean())
                al = detect.cusum_alarms(llr(st, p0, p1), h, 0.0)
                c = np.full(len(al), T_ic - SCORE_FROM - 1)
                out["models"].setdefault("oracle", {}).setdefault("events", {})[cfg] = {"all": event_stats(al[:, off:], c, T_f, n)}
    return out


def split_registers(seed):
    p = np.random.default_rng([seed, 8080]).permutation(NREG)
    return p[:SPLIT[0]], p[SPLIT[0]:SPLIT[0] + SPLIT[1]], p[SPLIT[0] + SPLIT[1]:]
