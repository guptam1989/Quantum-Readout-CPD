"""Amendment A4 datasets.

USC-HAD: same subject split and test streams as A3, plus (i) tuning transitions built from the VALIDATION subjects,
(ii) change-free streams of the TEST subjects (used only to measure / match false-alarm rates).
MIT-BIH AFDB: beat-to-beat (RR) interval descriptors from the PhysioNet .qrs beat annotations, record-wise 5-fold CV.

Both support a stream warm-up baseline: with B > 0 the descriptors of every stream are centred by the mean of the
stream's own first B windows (assumed change-free) before the shared PCA(8) -> angle compressor. B = 0 is the A3
population reference. Every model receives the same 8 angles.
"""
import os, glob
import numpy as np
import compress
import data_real as DR


def compress_streams(d_train, others, B):
    """d_train: list of (NW_i, F) descriptor arrays of change-free training streams.
    others: dict name -> list of (T, F) arrays. Returns angles; compressor fitted on training windows only."""
    cen = (lambda d: d) if B == 0 else (lambda d: d - d[:B].mean(0))
    tr = np.concatenate([cen(d)[B:] for d in d_train])
    comp = compress.DescriptorPCACompressor(8).fit(tr)
    out = {"a_tr": comp.angles(tr), "pca_var": comp.explained_variance_ratio, "B": np.array(B)}
    for k, lst in others.items():
        out[k] = np.stack([comp.angles(cen(d)) for d in lst]) if len(lst) else np.zeros((0, 1, 8))
    return out


# ---------------------------------------------------------------- USC-HAD
HAD_B = 10            # warm-up windows of the stream-baseline variant (6.5 s of signal)
HAD_T = DR.HAD_T


def load_uschad(root, seed, B):
    from scipy.io import loadmat
    spec = DR.HAD_SPEC
    rng = np.random.default_rng([seed, 501])                         # identical split and test streams to A3
    subs = sorted(glob.glob(os.path.join(root, "Subject*")), key=lambda p: int(os.path.basename(p)[7:]))
    perm = rng.permutation(len(subs))
    tr, va, te = perm[:5], perm[5:10], perm[10:]
    cache = {}

    def trials(si, act):
        if (si, act) not in cache:
            cache[(si, act)] = [np.asarray(loadmat(f)["sensor_readings"], float).T
                                for f in sorted(glob.glob(os.path.join(subs[si], f"a{act}t*.mat")))]
        return cache[(si, act)]

    ns_stream, ns_pre = DR._nsamp(HAD_T, spec), DR._nsamp(DR.HAD_PRE, spec)
    ns_post = ns_stream - ns_pre
    train_trials = [t for si in tr for t in trials(si, 1)]

    def transitions(subjects, r):
        S, c, cond = [], [], []
        for si in subjects:
            walks = [t for t in trials(si, 1) if t.shape[1] >= ns_pre]
            for act, name in DR.HAD_ACT.items():
                for post in trials(si, act):
                    if post.shape[1] < ns_post:
                        continue
                    wk = walks[r.integers(len(walks))]
                    st = r.integers(0, wk.shape[1] - ns_pre + 1)
                    S.append(np.concatenate([wk[:, st:st + ns_pre], post[:, :ns_post]], axis=1))
                    c.append(DR.HAD_PRE - 1)
                    cond.append(name)
        return S, c, cond

    te_S, c_te, cond = transitions(te, rng)                           # same draws as A3
    tu_S, c_tu, cond_tu = transitions(va, np.random.default_rng([seed, 503]))
    cat = np.concatenate(train_trials, axis=1)
    mu, sd = cat.mean(1, keepdims=True), cat.std(1, keepdims=True) + 1e-12
    D = lambda s: DR.descriptors((s - mu) / sd, **spec)

    def chunks(subjects, step):                                       # change-free chunks of HAD_T windows
        out = []
        for si in subjects:
            for t in trials(si, 1):
                d = D(t)
                out += [d[j:j + HAD_T] for j in range(0, len(d) - HAD_T + 1, step)]
        return out

    d_train = [D(t) for t in train_trials] if B == 0 else chunks(tr, 20)
    d = compress_streams(d_train, {"a_va": chunks(va, 5), "a_te": [D(s) for s in te_S], "a_tu": [D(s) for s in tu_S],
                                   "a_fa": chunks(te, 5)}, B)
    d.update(c_te=np.asarray(c_te), cond=np.asarray(cond), c_tu=np.asarray(c_tu), cond_tu=np.asarray(cond_tu))
    return d


# ---------------------------------------------------------------- MIT-BIH AFDB, RR-interval descriptors
QRS_CODES = set(range(1, 14)) | {25, 30, 34, 35, 38, 41}             # WFDB isqrs()
AF_FS, AF_WIN, AF_STRIDE = 250, 7500, 625                             # 30 s windows, 2.5 s stride
AF_PRE, AF_TOL = 100, 30
AF_T = AF_PRE + AF_TOL + 1
AF_B = 40                                                             # warm-up windows (127.5 s of signal)
AF_NS_STREAM = AF_STRIDE * (AF_T - 1) + AF_WIN
AF_NS_PRE = AF_STRIDE * (AF_PRE - 1) + AF_WIN
AF_NS_TOL = AF_TOL * AF_STRIDE
AF_MIN_RR = 4
N_TRAIN_PER_REC, N_VAL_PER_REC, N_FA_PER_REC = 8, 60, 30


def read_beats(path):
    """MIT annotation file -> sample index of every QRS annotation."""
    w = np.fromfile(path, dtype="<u2")
    out, t, i = [], 0, 0
    while i < len(w):
        A, I = int(w[i]) >> 10, int(w[i]) & 0x3FF
        i += 1
        if A == 0 and I == 0:
            break
        if A == 59:
            t += (int(w[i]) << 16) + int(w[i + 1])
            i += 2
        elif A in (60, 61, 62):
            pass
        elif A == 63:
            i += (I + 1) // 2
        else:
            t += I
            if A in QRS_CODES:
                out.append(t)
    return np.asarray(out, dtype=np.int64)


def rr_window(rr):
    """rr (n >= AF_MIN_RR,) RR intervals in seconds of one window -> 12 descriptors."""
    d = np.diff(rr)
    m, sd = rr.mean(), rr.std()
    rmssd = np.sqrt((d ** 2).mean())
    hist = np.histogram(rr, bins=np.arange(0.2, 2.0001, 0.05))[0].astype(float)
    p = hist[hist > 0] / max(1.0, hist.sum())
    ent = float(-(p * np.log(p)).sum()) if len(p) else 0.0
    mid = rr[1:-1]
    tpr = float((((mid > rr[:-2]) & (mid > rr[2:])) | ((mid < rr[:-2]) & (mid < rr[2:]))).mean())
    med = np.median(rr)
    sd1 = np.sqrt(d.var() / 2)
    sd2 = np.sqrt(max(2 * rr.var() - d.var() / 2, 0.0))
    return np.array([m, np.log(sd + 1e-4), np.log(rmssd + 1e-4), rmssd / m, float((np.abs(d) > 0.05).mean()), ent, tpr,
                     np.log(np.median(np.abs(rr - med)) + 1e-4), med, sd1 / (sd2 + 1e-4), np.log(rr.max() - rr.min() + 1e-4),
                     float((np.abs(d) > 0.1 * m).mean())])


def rr_stream(beats, s0, T=AF_T):
    """Descriptors (T, 12) of the stream starting at sample s0. Windows with too few beats reuse the nearest
    earlier valid window (the leading ones reuse the first valid window). Returns (desc or None, n_filled)."""
    out = np.full((T, 12), np.nan)
    lo = s0 + AF_STRIDE * np.arange(T)
    i0 = np.searchsorted(beats, lo, "left")
    i1 = np.searchsorted(beats, lo + AF_WIN, "left")
    for j in range(T):
        if i1[j] - i0[j] - 1 >= AF_MIN_RR:
            out[j] = rr_window(np.diff(beats[i0[j]:i1[j]]) / AF_FS)
    ok = ~np.isnan(out[:, 0])
    if not ok.any():
        return None, T
    idx = np.where(ok, np.arange(T), -1)
    idx = np.maximum.accumulate(idx)
    idx[idx < 0] = np.argmax(ok)
    return out[idx], int((~ok).sum())


def af_records(root):
    return sorted(os.path.basename(f)[:-4] for f in glob.glob(os.path.join(root, "*.dat")))


def af_meta(root, rec):
    """beats, rhythm segments (start, end, label), record length in samples."""
    ns = int(open(os.path.join(root, rec + ".hea")).readline().split()[3])
    rh = DR.read_rhythm(os.path.join(root, rec + ".atr"))
    segs = [(s, (rh[k + 1][0] if k + 1 < len(rh) else ns), a) for k, (s, a) in enumerate(rh)]
    return read_beats(os.path.join(root, rec + ".qrs")), segs, ns


def af_events(segs, ns):
    """Sample index of every qualifying '(N' -> '(AFIB' onset."""
    ev = []
    for k in range(1, len(segs)):
        s, e, a = segs[k]
        ps, pe, pa = segs[k - 1]
        if a == "(AFIB" and pa == "(N" and (pe - ps) >= AF_NS_PRE and (e - s) >= AF_NS_TOL and s - AF_NS_PRE + AF_NS_STREAM <= ns:
            ev.append(s)
    return ev


def load_afdb_rr(root, seed, fold, B):
    """Record-wise 5-fold CV: test = fold `fold` of a seed-specific permutation; validation = next 4 records; rest train."""
    margin = 30 * AF_FS
    recs = [r for r in af_records(root)                             # drop records with no change-free '(N' stream
            if any(a == "(N" and e - s - 2 * margin > AF_NS_STREAM for s, e, a in af_meta(root, r)[1])]
    perm = np.random.default_rng([seed, 504]).permutation(len(recs))
    folds = np.array_split(perm, 5)
    te = folds[fold]
    rest = np.array([r for r in perm if r not in set(te.tolist())])
    va, tr = rest[:4], rest[4:]
    rng = np.random.default_rng([seed, 505, fold])
    filled = [0, 0]

    def normal(ri, k):
        beats, segs, ns = af_meta(root, recs[ri])
        cands = []
        for s, e, a in segs:
            if a == "(N":
                cands += list(range(s + margin, e - margin - AF_NS_STREAM, AF_NS_STREAM))
        out = []
        for j in rng.permutation(len(cands))[:k]:
            d, nf = rr_stream(beats, cands[j])
            filled[1] += AF_T
            if d is not None:
                out.append(d)
                filled[0] += nf
        return out

    d_train = [s for ri in tr for s in normal(ri, N_TRAIN_PER_REC)]
    d_val = [s for ri in va for s in normal(ri, N_VAL_PER_REC)]
    d_fa, fa_rec, d_te, c_te, cond = [], [], [], [], []
    for ri in te:
        fa = normal(ri, N_FA_PER_REC)
        d_fa += fa
        fa_rec += [recs[ri]] * len(fa)
        beats, segs, ns = af_meta(root, recs[ri])
        for s in af_events(segs, ns):
            d, nf = rr_stream(beats, s - AF_NS_PRE)
            filled[1] += AF_T
            if d is not None:
                d_te.append(d)
                c_te.append(AF_PRE - 1)
                cond.append(recs[ri])
                filled[0] += nf
    d = compress_streams(d_train, {"a_va": d_val, "a_te": d_te, "a_fa": d_fa}, B)
    d.update(c_te=np.asarray(c_te, dtype=np.int64), cond=np.asarray(cond, dtype=str), fa_rec=np.asarray(fa_rec, dtype=str),
             filled=np.asarray(filled), n_rec=np.array([len(tr), len(va), len(te)]))
    return d
