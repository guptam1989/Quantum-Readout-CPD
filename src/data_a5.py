"""Amendment A5 datasets: the USC-HAD "switch" protocol applied without redesign to further sensor datasets.

Every dataset is reduced to `units` (subjects, or motor loads for the bearing rig); each unit holds bouts of a normal
regime and of several other regimes. Streams, windows (2 s, 0.5 s stride for inertial data), warm-up B, tolerance,
descriptors, compressor and split fractions are those of USC-HAD in Amendment A4. Nothing is tuned per dataset.

Raw files are parsed once into data/<name>_cache.npz:   python -I src/data_a5.py --build motionsense,pamap2,wisdm,cwru
"""
import os, sys, io, glob, zipfile, tarfile
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import data_real as DR
import data_a4 as D4

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PRE, TOL, B_WARM = DR.HAD_PRE, DR.HAD_TOL, D4.HAD_B        # 30 windows before the change, tolerance 20, warm-up 10
T = PRE + TOL + 1
PER_ACT = 5                                                 # post-change segments per (unit, regime), as USC-HAD's 5 trials
CAP_TRAIN_CHUNKS, CAP_TRAIN_WIN, CAP_VAL, CAP_FA = 120, 5000, 400, 400   # compute caps, identical for every model


def har_spec(fs):
    """USC-HAD descriptor settings at sampling rate fs: same window (2 s), stride (0.5 s), frequency resolution and bands;
    bands are clipped at the Nyquist frequency and a band lying entirely above it is dropped."""
    bands = [(lo, min(hi, fs / 2)) for lo, hi in DR.HAD_SPEC["bands"] if lo < fs / 2]
    return dict(fs=fs, win=2 * fs, stride=fs // 2, bands=bands, nfft=8 * fs, peak_band=(0.5, 10))


CWRU_SPEC = dict(fs=48000, win=2048, stride=512, nfft=2048, peak_band=(50, 6000),
                 bands=[(50, 500), (500, 1500), (1500, 3000), (3000, 6000), (6000, 12000), (12000, 24000)])
SETS = {
    "motionsense": dict(spec=har_spec(50), normal="walk", stride_s=0.5, title="MotionSense activity switches (phone in pocket, 50 Hz)"),
    "pamap2": dict(spec=har_spec(100), normal="walk", stride_s=0.5, title="PAMAP2 activity switches (chest IMU, 100 Hz)"),
    "wisdm": dict(spec=har_spec(20), normal="walk", stride_s=0.5, title="WISDM activity switches (phone accelerometer, 20 Hz)"),
    "cwru": dict(spec=CWRU_SPEC, normal="healthy", stride_s=512 / 48000, title="CWRU bearing fault onsets (48 kHz vibration)"),
}


# ---------------------------------------------------------------- raw parsers (data only; no code is executed from the downloads)
def _runs(key):
    """Start/end indices of maximal runs of equal consecutive rows of the integer array key (N,) or (N, k)."""
    key = key.reshape(len(key), -1)
    brk = np.flatnonzero(np.any(key[1:] != key[:-1], axis=1)) + 1
    return np.concatenate([[0], brk]), np.concatenate([brk, [len(key)]])


def parse_motionsense(root):
    """24 subjects, 50 Hz. Channels: total acceleration (gravity + user acceleration, g) and rotation rate (rad/s)."""
    names = {"wlk": "walk", "jog": "jog", "ups": "upstairs", "dws": "downstairs", "sit": "sit", "std": "stand"}
    out = {}
    with zipfile.ZipFile(os.path.join(root, "A_DeviceMotion_data.zip")) as z:
        for n in sorted(z.namelist()):
            p = n.replace("\\", "/").split("/")
            if not n.endswith(".csv") or p[-1].startswith(".") or "__MACOSX" in n or not p[-1].startswith("sub_"):
                continue
            act = p[-2].split("_")[0]
            a = np.genfromtxt(io.BytesIO(z.read(n)), delimiter=",", skip_header=1)
            x = np.concatenate([a[:, 4:7] + a[:, 10:13], a[:, 7:10]], axis=1).T      # (6, NS)
            out.setdefault(int(p[-1][4:-4]), {}).setdefault(names[act], []).append(x)
    return out


def parse_pamap2(root):
    """9 subjects, 100 Hz, continuous protocol sessions. Chest IMU: +-16 g accelerometer and gyroscope (6 channels).
    Bouts = maximal runs of one activity label; missing samples are linearly interpolated inside a bout."""
    names = {1: "lie", 2: "sit", 3: "stand", 4: "walk", 5: "run", 6: "cycle", 7: "nordic-walk", 12: "upstairs", 13: "downstairs",
             16: "vacuum", 17: "iron", 24: "rope-jump"}
    cols = [21, 22, 23, 27, 28, 29]
    zf = zipfile.ZipFile(os.path.join(root, "pamap2.zip"))
    inner = [n for n in zf.namelist() if n.lower().endswith(".zip")]
    if inner:                                                     # the UCI archive wraps the dataset zip
        zf = zipfile.ZipFile(io.BytesIO(zf.read(inner[0])))
    out = {}
    for n in sorted(zf.namelist()):
        if "Protocol/subject" not in n.replace("\\", "/") or not n.endswith(".dat"):
            continue
        a = np.fromstring(zf.read(n).decode("ascii"), sep=" ").reshape(-1, 54)
        sid = int(os.path.basename(n)[7:10])
        s, e = _runs(a[:, 1].astype(np.int64))
        for i, j in zip(s, e):
            lab = int(a[i, 1])
            if lab not in names or j - i < 400:
                continue
            x = a[i:j, cols].copy()
            t = np.arange(j - i)
            for c in range(6):
                ok = ~np.isnan(x[:, c])
                if ok.sum() < 0.9 * len(t):
                    break
                x[:, c] = np.interp(t, t[ok], x[ok, c])
            else:
                out.setdefault(sid, {}).setdefault(names[lab], []).append(x.T)
    return out


def parse_wisdm(root):
    """36 users, phone accelerometer, nominal 20 Hz with irregular time stamps. Bouts = runs of one (user, activity) with
    increasing time and no gap above 1 s; repeated time stamps are dropped and each bout is resampled to a uniform 20 Hz
    grid by linear interpolation."""
    with tarfile.open(os.path.join(root, "WISDM_ar_latest.tar.gz")) as tf:
        m = [x for x in tf.getmembers() if x.name.endswith("_raw.txt")][0]
        txt = tf.extractfile(m).read().decode("ascii", "replace")
    acts = {"Walking": "walk", "Jogging": "jog", "Upstairs": "upstairs", "Downstairs": "downstairs", "Sitting": "sit", "Standing": "stand"}
    code = {k: i for i, k in enumerate(acts)}
    rows = []
    for rec in txt.replace("\n", "").replace("\r", "").split(";"):
        f = rec.strip().strip(",").split(",")
        if len(f) != 6 or f[1] not in code:
            continue
        try:
            rows.append((int(f[0]), code[f[1]], int(f[2]), float(f[3]), float(f[4]), float(f[5])))
        except ValueError:
            continue
    a = np.array(rows, dtype=float)
    a = a[a[:, 2] > 0]
    same = np.concatenate([[False], (a[1:, 0] == a[:-1, 0]) & (a[1:, 1] == a[:-1, 1]) & (a[1:, 2] == a[:-1, 2])])
    a = a[~same]                                                  # repeated time stamps
    dt = np.diff(a[:, 2]) / 1e9
    seg = np.concatenate([[0], np.cumsum((dt < 0) | (dt > 1.0))])
    s, e = _runs(np.stack([a[:, 0], a[:, 1], seg], axis=1).astype(np.int64))
    inv = list(acts.values())
    out = {}
    for i, j in zip(s, e):
        t = (a[i:j, 2] - a[i, 2]) / 1e9
        if t[-1] < 5.0:
            continue
        grid = np.arange(0.0, t[-1], 0.05)
        x = np.stack([np.interp(grid, t, a[i:j, 3 + c]) for c in range(3)])
        out.setdefault(int(a[i, 0]), {}).setdefault(inv[int(a[i, 1])], []).append(x)
    return out


CWRU_FILES = {"healthy": (97, 98, 99, 100), "inner-0.007": (109, 110, 111, 112), "ball-0.007": (122, 123, 124, 125),
              "outer-0.007": (135, 136, 137, 138), "inner-0.014": (174, 175, 176, 177), "ball-0.014": (189, 190, 191, 192),
              "outer-0.014": (201, 202, 203, 204), "inner-0.021": (213, 214, 215, 217), "ball-0.021": (226, 227, 228, 229),
              "outer-0.021": (238, 239, 240, 241)}                 # file numbers for motor loads 0, 1, 2, 3 hp


def parse_cwru(root):
    """4 motor loads (units). 48 kHz drive-end bearing data; channels: drive-end and fan-end accelerometers."""
    from scipy.io import loadmat
    out, meta = {}, {}
    for name, ids in CWRU_FILES.items():
        for load, i in enumerate(ids):
            m = loadmat(os.path.join(root, f"{i}.mat"))
            pre = f"X{i:03d}"
            if pre + "_DE_time" not in m:                          # a few files carry another run's number
                pre = sorted(k for k in m if k.endswith("_DE_time"))[0][:-8]
            x = np.stack([np.asarray(m[pre + "_DE_time"], float).ravel(), np.asarray(m[pre + "_FE_time"], float).ravel()])
            rpm = [float(np.asarray(v).ravel()[0]) for k, v in m.items() if k.endswith("RPM")]
            meta[(name, load)] = (i, x.shape[1], rpm[0] if rpm else float("nan"))
            out.setdefault(load, {}).setdefault(name, []).append(x)
    return out, meta


def build_cache(name):
    root = os.path.join(ROOT, "data", name)
    if name == "cwru":
        units, meta = parse_cwru(root)
        for k, v in sorted(meta.items()):
            print("  cwru", k, "file %d, %d samples, %.0f rpm" % v)
    else:
        units = {"motionsense": parse_motionsense, "pamap2": parse_pamap2, "wisdm": parse_wisdm}[name](root)
    arrs = {f"{u}|{a}|{k}": x.astype(np.float32) for u, d in units.items() for a, lst in d.items() for k, x in enumerate(lst)}
    np.savez_compressed(os.path.join(ROOT, "data", name + "_cache.npz"), **arrs)
    return units


def load_units(name):
    z = np.load(os.path.join(ROOT, "data", name + "_cache.npz"), allow_pickle=False)
    units = {}
    for key in z.files:
        u, a, k = key.split("|")
        units.setdefault(int(u), {}).setdefault(a, []).append((int(k), np.asarray(z[key], float)))
    return {u: {a: [x for _, x in sorted(lst, key=lambda t: t[0])] for a, lst in d.items()} for u, d in sorted(units.items())}


# ---------------------------------------------------------------- the switch protocol
def split_units(name, n, seed):
    """train / validation / test unit indices. Inertial sets: USC-HAD fractions (5 : 5 : 4), re-drawn per seed.
    Bearing rig (4 loads): rotation, test load = seed mod 4, validation load = the next one (seed 4: the one after)."""
    if name in ("cwru", "paderborn"):                         # 4 operating conditions (A6 adds Paderborn)
        te = seed % 4
        va = (seed + 1 + seed // 4) % 4
        return np.array([u for u in range(4) if u not in (te, va)]), np.array([va]), np.array([te])
    perm = np.random.default_rng([seed, 600]).permutation(n)
    n_te, n_va = max(1, int(round(n * 4 / 14))), max(1, int(round(n * 5 / 14)))
    return perm[n_te + n_va:], perm[n_te:n_te + n_va], perm[:n_te]


def load_switch(name, seed, B, units=None, extra=None):
    """extra (A6, optional): callable(test_unit_ids, D) -> (dict name -> list of (T, F) descriptor arrays, dict of metadata
    arrays). Its streams are compressed with the same frozen compressor. extra=None reproduces A5 exactly."""
    cfg = SETS[name]
    spec, normal = cfg["spec"], cfg["normal"]
    ns_stream, ns_pre = DR._nsamp(T, spec), DR._nsamp(PRE, spec)
    ns_post = ns_stream - ns_pre
    units = load_units(name) if units is None else units
    ids = [u for u in sorted(units) if sum(max(0, x.shape[1] - ns_stream + 1) for x in units[u].get(normal, [])) > 0]   # units with a normal regime
    U = [units[u] for u in ids]
    changes = sorted({a for d in U for a in d if a != normal})
    tr, va, te = split_units(name, len(U), seed)

    def transitions(us, r):
        S, c, cond = [], [], []
        for u in us:
            walks = [x for x in U[u][normal] if x.shape[1] >= ns_pre]
            for a in changes:
                cands = [(x, st) for x in U[u].get(a, []) for st in range(0, x.shape[1] - ns_post + 1, ns_post)]
                if not cands:
                    continue
                for j in np.unique(np.linspace(0, len(cands) - 1, min(PER_ACT, len(cands))).round().astype(int)):
                    x, st = cands[j]
                    wk = walks[r.integers(len(walks))]
                    s0 = r.integers(0, wk.shape[1] - ns_pre + 1)
                    S.append(np.concatenate([wk[:, s0:s0 + ns_pre], x[:, st:st + ns_post]], axis=1))
                    c.append(PRE - 1)
                    cond.append(a)
        return S, c, cond

    te_S, c_te, cond = transitions(te, np.random.default_rng([seed, 601]))
    tu_S, c_tu, cond_tu = transitions(va, np.random.default_rng([seed, 603]))
    cat = np.concatenate([x for u in tr for x in U[u][normal]], axis=1)
    mu, sd = cat.mean(1, keepdims=True), cat.std(1, keepdims=True) + 1e-12
    D = lambda s: DR.descriptors((s - mu) / sd, **spec)

    def chunks(us, step):                                            # change-free chunks of T windows
        out = []
        for u in us:
            for x in U[u][normal]:
                if x.shape[1] >= ns_stream:
                    d = D(x)
                    out += [d[j:j + T] for j in range(0, len(d) - T + 1, step)]
        return out

    rc = np.random.default_rng([seed, 602])

    def cap(lst, n):
        return lst if len(lst) <= n else [lst[i] for i in np.sort(rc.permutation(len(lst))[:n])]

    if B == 0:
        allw = np.concatenate([D(x) for u in tr for x in U[u][normal] if x.shape[1] >= spec["win"]])
        d_train = [allw if len(allw) <= CAP_TRAIN_WIN else allw[np.sort(rc.permutation(len(allw))[:CAP_TRAIN_WIN])]]
    else:
        d_train = cap(chunks(tr, 20), CAP_TRAIN_CHUNKS)
    others = {"a_va": cap(chunks(va, 5), CAP_VAL), "a_te": [D(s) for s in te_S], "a_tu": [D(s) for s in tu_S], "a_fa": cap(chunks(te, 5), CAP_FA)}
    meta = {}
    if extra is not None:
        ex_streams, meta = extra([ids[u] for u in te], D)
        others.update(ex_streams)
    d = D4.compress_streams(d_train, others, B)
    d.update(meta)
    d.update(c_te=np.asarray(c_te), cond=np.asarray(cond), c_tu=np.asarray(c_tu), cond_tu=np.asarray(cond_tu),
             n_units=np.array([len(tr), len(va), len(te)]), test_units=np.array([ids[u] for u in te]))
    return d


if __name__ == "__main__":
    for nm in sys.argv[sys.argv.index("--build") + 1].split(","):
        un = build_cache(nm)
        spec = SETS[nm]["spec"]
        acts = sorted({a for d in un.values() for a in d})
        print(nm, ":", len(un), "units; regimes:", acts)
        for a in acts:
            secs = [sum(x.shape[1] for x in d.get(a, [])) / spec["fs"] for d in un.values()]
            print(f"   {a:14s} units with data {sum(s > 0 for s in secs):3d}, seconds per unit median {np.median([s for s in secs if s > 0]):8.1f}, "
                  f"bouts {sum(len(d.get(a, [])) for d in un.values())}")
