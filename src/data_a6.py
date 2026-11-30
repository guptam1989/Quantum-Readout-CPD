"""Amendment A6 datasets (never used before A6): HARTH, HAR70+, DSADS (UCI Daily and Sports Activities), Paderborn bearings.

They are registered in data_a5.SETS and run through the unchanged A5 switch protocol (data_a5.load_switch).
HARTH and HAR70+ are free-living recordings with continuous labels, so they also yield NATURALLY OCCURRING transitions
(walking bout -> the next labelled bout, no splice); these are added as the extra test streams `a_nat` of the test units.

Raw archives (data/<name>/): harth.zip, har70plus.zip (UCI 779, 780), dsads.zip (UCI 256), Paderborn K*.rar extracted to
data/paderborn/<bearing>/*.mat. Parsed once:   python -I src/data_a6.py --build harth,har70plus,dsads,paderborn
"""
import os, sys, io, glob, zipfile
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import data_real as DR
import data_a5 as D5

ROOT = D5.ROOT
FS_HAR = 50
HARTH_NAMES = {1: "walk", 2: "run", 3: "shuffle", 4: "upstairs", 5: "downstairs", 6: "stand", 7: "sit", 8: "lie",
               13: "cycle-sit", 14: "cycle-stand"}           # 130 / 140 (inactive cycling) are not used
DSADS_NAMES = ["sit", "stand", "lie-back", "lie-right", "upstairs", "downstairs", "elevator-still", "elevator-move", "walk",
               "treadmill-flat", "treadmill-incline", "treadmill-run", "stepper", "cross-trainer", "cycle-horizontal",
               "cycle-vertical", "rowing", "jump", "basketball"]   # a01 ... a19; a09 = walking in a parking lot
PAD_HEALTHY = ["K001", "K002", "K003", "K004", "K005", "K006"]
PAD_DAMAGED = ["KA04", "KA15", "KA16", "KA22", "KA30", "KI04", "KI14", "KI16", "KI18", "KI21", "KB23", "KB24", "KB27"]  # real damages
PAD_COND = ["N15_M07_F10", "N09_M07_F10", "N15_M01_F10", "N15_M07_F04"]   # operating conditions = units
PAD_MEAS = 4                                               # first 4 of the 20 measurements (4 s each) per bearing and condition
PAD_SPEC = dict(D5.CWRU_SPEC, fs=64000)                    # the CWRU settings unchanged (2,048-sample windows, 512 stride, same bands)

D5.SETS.update({
    "harth": dict(spec=D5.har_spec(FS_HAR), normal="walk", stride_s=0.5, title="HARTH free-living activity (back + thigh accelerometers, 50 Hz)"),
    "har70plus": dict(spec=D5.har_spec(FS_HAR), normal="walk", stride_s=0.5, title="HAR70+ free-living activity of adults aged 70-95 (50 Hz)"),
    "dsads": dict(spec=D5.har_spec(25), normal="walk", stride_s=12 / 25, title="DSADS daily and sports activities (torso IMU, 25 Hz)"),
    "paderborn": dict(spec=PAD_SPEC, normal="healthy", stride_s=512 / 64000, title="Paderborn real bearing damages (vibration + motor currents, 64 kHz)"),
})
NEW6 = ["harth", "har70plus", "dsads", "paderborn"]


def _ns(name):
    spec = D5.SETS[name]["spec"]
    ns_stream, ns_pre = DR._nsamp(D5.T, spec), DR._nsamp(D5.PRE, spec)
    return ns_pre, ns_stream - ns_pre


# ---------------------------------------------------------------- parsers (data only)
def _free_living(zpath, prefix):
    """HARTH / HAR70+: one CSV per subject (timestamp, back_x/y/z, thigh_x/y/z, label; some files carry an extra index column).
    Sessions are split at a time-stamp gap above 0.1 s or a backward stamp and resampled to a uniform 50 Hz grid (linear
    interpolation; label of the preceding sample). Bouts = maximal runs of one label of at least 4 s.
    Natural transitions: a walking bout of at least ns_pre samples directly followed (same session) by a bout of another used
    label of at least ns_post samples -> stream = last ns_pre walking samples + first ns_post samples of the next bout."""
    ns_pre, ns_post = _ns("harth")
    out = {}
    z = zipfile.ZipFile(zpath)
    for n in sorted(z.namelist()):
        if not n.endswith(".csv"):
            continue
        txt = z.read(n).decode("ascii", "replace").strip().split("\n")
        head = [h.strip().strip('"') for h in txt[0].split(",")]
        ci = [head.index(c) for c in ("back_x", "back_y", "back_z", "thigh_x", "thigh_y", "thigh_z")]
        ti, li = head.index("timestamp"), head.index("label")
        rows = [r.split(",") for r in txt[1:]]
        t = np.array([r[ti].strip('"') for r in rows], dtype="datetime64[ms]").astype(np.int64) / 1000.0
        x = np.array([[float(r[c]) for c in ci] for r in rows]).T
        lab = np.array([int(float(r[li])) for r in rows])
        sid = int("".join(ch for ch in os.path.basename(n) if ch.isdigit()))
        dt = np.diff(t)
        cut = np.flatnonzero((dt <= 0) | (dt > 0.1)) + 1
        for s0, e0 in zip(np.r_[0, cut], np.r_[cut, len(t)]):
            if e0 - s0 < 2:
                continue
            tt = t[s0:e0] - t[s0]
            grid = np.arange(0.0, tt[-1], 1.0 / FS_HAR)
            xs = np.stack([np.interp(grid, tt, x[c, s0:e0]) for c in range(6)])
            ls = lab[s0:e0][np.clip(np.searchsorted(tt, grid, side="right") - 1, 0, e0 - s0 - 1)]
            s, e = D5._runs(ls.astype(np.int64))
            for i, (a, b) in enumerate(zip(s, e)):
                if ls[a] in HARTH_NAMES and b - a >= 4 * FS_HAR:
                    out.setdefault(sid, {}).setdefault(HARTH_NAMES[ls[a]], []).append(xs[:, a:b])
                if (ls[a] == 1 and b - a >= ns_pre and i + 1 < len(s) and ls[s[i + 1]] in HARTH_NAMES and ls[s[i + 1]] != 1
                        and e[i + 1] - s[i + 1] >= ns_post):
                    nat = np.concatenate([xs[:, b - ns_pre:b], xs[:, s[i + 1]:s[i + 1] + ns_post]], axis=1)
                    out.setdefault(sid, {}).setdefault("nat-" + HARTH_NAMES[ls[s[i + 1]]], []).append(nat)
    return out


def parse_dsads(root):
    """8 subjects x 19 activities x 5 min (60 consecutive 5 s files, 125 rows each), 25 Hz. Torso unit: accelerometer and
    gyroscope (columns 1-6). Each (subject, activity) is one 5 min bout."""
    out = {}
    with zipfile.ZipFile(os.path.join(root, "dsads.zip")) as z:
        for ai, act in enumerate(DSADS_NAMES, 1):
            for p in range(1, 9):
                seg = [np.loadtxt(io.BytesIO(z.read(f"data/a{ai:02d}/p{p}/s{k:02d}.txt")), delimiter=",")[:, :6] for k in range(1, 61)]
                out.setdefault(p, {}).setdefault(act, []).append(np.concatenate(seg).T)
    return out


def parse_paderborn(root):
    """Units = 4 operating conditions. Regimes: 'healthy' (6 bearings) and each of 13 bearings with real damage.
    Channels: vibration_1, phase_current_1, phase_current_2 (64 kHz). First PAD_MEAS measurements per bearing and condition."""
    from scipy.io import loadmat
    out = {}
    for b in PAD_HEALTHY + PAD_DAMAGED:
        for u, cond in enumerate(PAD_COND):
            for k in range(1, PAD_MEAS + 1):
                f = os.path.join(root, b, f"{cond}_{b}_{k}.mat")
                m = loadmat(f)
                s = m[[x for x in m if not x.startswith("__")][0]][0, 0]
                ch = {str(y["Name"][0]): np.asarray(y["Data"], float).ravel() for y in s["Y"][0]}
                x = np.stack([ch["vibration_1"], ch["phase_current_1"], ch["phase_current_2"]])
                out.setdefault(u, {}).setdefault("healthy" if b in PAD_HEALTHY else b, []).append(x)
    return out


def build_cache(name):
    root = os.path.join(ROOT, "data", name)
    if name in ("harth", "har70plus"):
        units = _free_living(os.path.join(root, name + ".zip"), name)
    else:
        units = {"dsads": parse_dsads, "paderborn": parse_paderborn}[name](root)
    arrs = {f"{u}|{a}|{k}": x.astype(np.float32) for u, d in units.items() for a, lst in d.items() for k, x in enumerate(lst)}
    np.savez_compressed(os.path.join(ROOT, "data", name + "_cache.npz"), **arrs)
    return units


def split_nat(units):
    reg = {u: {a: v for a, v in d.items() if not a.startswith("nat-")} for u, d in units.items()}
    nat = {u: {a: v for a, v in d.items() if a.startswith("nat-")} for u, d in units.items()}
    return reg, nat


def load_a6(name, seed, B):
    """A5 switch protocol on an A6 dataset (+ natural transitions of the test units as a_nat / c_nat / cond_nat)."""
    units = D5.load_units(name)
    reg, nat = split_nat(units)
    def extra(test_ids, D):
        S = [(a, x) for u in test_ids for a, lst in sorted(nat.get(u, {}).items()) for x in lst]
        return {"a_nat": [D(x) for _, x in S]}, {"c_nat": np.full(len(S), D5.PRE - 1), "cond_nat": np.array([a for a, _ in S], dtype=str)}
    return D5.load_switch(name, seed, B, units=reg, extra=extra)


if __name__ == "__main__":
    for nm in sys.argv[sys.argv.index("--build") + 1].split(","):
        un = build_cache(nm)
        spec = D5.SETS[nm]["spec"]
        acts = sorted({a for d in un.values() for a in d})
        print(nm, ":", len(un), "units; regimes:", acts, flush=True)
        for a in acts:
            secs = [sum(x.shape[1] for x in d.get(a, [])) / spec["fs"] for d in un.values()]
            print(f"   {a:18s} units with data {sum(s > 0 for s in secs):3d}, seconds per unit median {np.median([s for s in secs if s > 0]):8.1f}, "
                  f"bouts {sum(len(d.get(a, [])) for d in un.values())}", flush=True)
