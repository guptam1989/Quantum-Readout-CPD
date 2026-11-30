"""Real-data loaders for Stage 2 (USC-HAD activity transitions) and Stage 3 (MIT-BIH AFDB rhythm changes).

Both produce the same dataset dict as Stage 1: a_tr (N, 8) angles of change-free training windows,
a_va (nv, T, 8) change-free validation streams, a_te (nt, T, 8) test streams with one change each,
c_te (nt,) change window (last fully pre-change window), cond (nt,) condition label.
Compressor: per-channel z-normalisation (train statistics) -> window descriptors -> PCA(8) -> angles
(the Stage 1/2 compressor of the plan; the Stage 3 conv-autoencoder compressor is NOT implemented).
"""
import os, glob
import numpy as np
from numpy.lib.stride_tricks import sliding_window_view
import compress

# ---------------------------------------------------------------- generic descriptors
def descriptors(x, fs, win, stride, bands, nfft, peak_band):
    """x (C, NS) one stream -> (NW, 6 + len(bands)) descriptors (same definitions as Stage 1)."""
    w = sliding_window_view(x, win, axis=-1)[:, ::stride, :]       # (C, NW, win)
    w = np.transpose(w, (1, 0, 2))                                  # (NW, C, win)
    C = w.shape[1]
    freq = np.fft.rfftfreq(nfft, 1 / fs)
    out = np.empty((w.shape[0], 6 + len(bands)))
    mean_c = w.mean(-1)
    out[:, 0] = mean_c.mean(-1)
    wc = w - mean_c[..., None]
    out[:, 1] = wc.std(-1).mean(-1)
    out[:, 2] = np.log(w.mean(1).var(-1) + 1e-9)
    cov = np.einsum("wct,wdt->wcd", wc, wc) / win
    sd = np.sqrt(np.einsum("wcc->wc", cov)) + 1e-12
    corr = cov / (sd[:, :, None] * sd[:, None, :])
    iu = np.triu_indices(C, 1)
    out[:, 3] = corr[:, iu[0], iu[1]].mean(-1)
    psd = (np.abs(np.fft.rfft(wc * np.hanning(win), n=nfft, axis=-1)) ** 2).mean(1)   # (NW, F)
    for i, (lo, hi) in enumerate(bands):
        out[:, 4 + i] = np.log(psd[:, (freq >= lo) & (freq < hi)].sum(-1) + 1e-9)
    cm = (freq >= bands[0][0]) & (freq <= bands[-1][1])
    out[:, 4 + len(bands)] = (psd[:, cm] * freq[cm]).sum(-1) / (psd[:, cm].sum(-1) + 1e-12)
    pm = (freq >= peak_band[0]) & (freq <= peak_band[1])
    out[:, 5 + len(bands)] = freq[pm][np.argmax(psd[:, pm], axis=-1)]
    return out


def finish(train_streams, val_streams, test_streams, c_te, cond, spec):
    """Lists of raw streams (C, NS) -> dataset dict. Channel scaling and compressor fitted on training streams only."""
    cat = np.concatenate(train_streams, axis=1)
    mu, sd = cat.mean(1, keepdims=True), cat.std(1, keepdims=True) + 1e-12
    D = lambda s: descriptors((s - mu) / sd, **spec)
    d_tr = np.concatenate([D(s) for s in train_streams])
    comp = compress.DescriptorPCACompressor(8).fit(d_tr)
    A = lambda streams: np.stack([comp.angles(D(s)) for s in streams])
    return dict(a_tr=comp.angles(d_tr), a_va=A(val_streams), a_te=A(test_streams), c_te=np.asarray(c_te),
                cond=np.asarray(cond), pca_var=comp.explained_variance_ratio)


# ---------------------------------------------------------------- USC-HAD
HAD_SPEC = dict(fs=100, win=200, stride=50, bands=[(0.5, 1.5), (1.5, 3), (3, 5), (5, 8), (8, 15), (15, 50)],
                nfft=800, peak_band=(0.5, 10))
HAD_PRE, HAD_TOL = 30, 20                      # windows before the change; tolerance windows after it
HAD_T = HAD_PRE + HAD_TOL + 1                  # 51 windows per stream
HAD_ACT = {2: "walk-left", 3: "walk-right", 4: "walk-upstairs", 5: "walk-downstairs", 6: "run", 7: "jump",
           8: "sit", 9: "stand", 10: "sleep", 11: "elevator-up", 12: "elevator-down"}


def _nsamp(nwin, spec):
    return spec["stride"] * (nwin - 1) + spec["win"]


def load_uschad(root, seed):
    """Normal regime = walking forward (activity 1). Change = switch to another activity of the same subject.
    Subject split 5 train / 5 validation / 4 test (no subject in two splits)."""
    from scipy.io import loadmat
    rng = np.random.default_rng([seed, 501])
    subs = sorted(glob.glob(os.path.join(root, "Subject*")), key=lambda p: int(os.path.basename(p)[7:]))
    perm = rng.permutation(len(subs))
    tr, va, te = perm[:5], perm[5:10], perm[10:]

    def trials(si, act):
        out = []
        for f in sorted(glob.glob(os.path.join(subs[si], f"a{act}t*.mat"))):
            m = loadmat(f)
            out.append(np.asarray(m["sensor_readings"], float).T)   # (6, NS)
        return out

    ns_stream, ns_pre = _nsamp(HAD_T, HAD_SPEC), _nsamp(HAD_PRE, HAD_SPEC)
    ns_post = ns_stream - ns_pre
    train_streams = [t for si in tr for t in trials(si, 1)]
    val_streams = []
    for si in va:
        for t in trials(si, 1):
            for st in range(0, t.shape[1] - ns_stream + 1, 5 * HAD_SPEC["stride"]):   # overlapping change-free chunks
                val_streams.append(t[:, st:st + ns_stream])
    test_streams, c_te, cond, skipped = [], [], [], 0
    for si in te:
        walks = [t for t in trials(si, 1) if t.shape[1] >= ns_pre]
        for act, name in HAD_ACT.items():
            for post in trials(si, act):
                if post.shape[1] < ns_post:
                    skipped += 1
                    continue
                wk = walks[rng.integers(len(walks))]
                st = rng.integers(0, wk.shape[1] - ns_pre + 1)
                test_streams.append(np.concatenate([wk[:, st:st + ns_pre], post[:, :ns_post]], axis=1))
                c_te.append(HAD_PRE - 1)
                cond.append(name)
    d = finish(train_streams, val_streams, test_streams, c_te, cond, HAD_SPEC)
    d["info"] = np.array([len(train_streams), len(val_streams), len(test_streams), skipped])
    return d


# ---------------------------------------------------------------- MIT-BIH AFDB
AF_SPEC = dict(fs=250, win=2500, stride=625, bands=[(0.5, 3), (3, 8), (8, 15), (15, 25), (25, 40), (40, 100)],
               nfft=4096, peak_band=(0.5, 5))
AF_PRE, AF_TOL = 100, 30
AF_T = AF_PRE + AF_TOL + 1                     # 131 windows per stream (10 s windows, 2.5 s stride)


def read_212(path, nsig=2):
    b = np.fromfile(path, dtype=np.uint8)
    b = b[: len(b) // 3 * 3].reshape(-1, 3).astype(np.int32)
    s1 = b[:, 0] + ((b[:, 1] & 0x0F) << 8)
    s2 = b[:, 2] + ((b[:, 1] & 0xF0) << 4)
    s1[s1 > 2047] -= 4096
    s2[s2 > 2047] -= 4096
    return np.stack([s1, s2]).astype(np.int16)                      # (2, NS): interleaved signals 0 and 1


def read_rhythm(path):
    """MIT annotation file -> list of (sample, aux string) for rhythm-change annotations."""
    w = np.fromfile(path, dtype="<u2")
    raw = np.fromfile(path, dtype=np.uint8)
    out, t, i = [], 0, 0
    while i < len(w):
        A, I = int(w[i]) >> 10, int(w[i]) & 0x3FF
        i += 1
        if A == 0 and I == 0:
            break
        if A == 59:                                                 # SKIP: 32-bit interval, high word first
            t += (int(w[i]) << 16) + int(w[i + 1])
            i += 2
        elif A in (60, 61, 62):
            pass
        elif A == 63:                                               # AUX string of I bytes (padded to even)
            s = raw[2 * i: 2 * i + I].tobytes().split(b"\x00")[0].decode("ascii", "replace")
            i += (I + 1) // 2
            if out:
                out[-1] = (out[-1][0], s)
        else:
            t += I
            out.append((t, ""))
    return [(s, a) for s, a in out if a.startswith("(")]


def af_record(root, rec, cache):
    p = os.path.join(cache, rec + ".npy")
    if os.path.exists(p):
        sig = np.load(p, mmap_mode="r")
    else:
        os.makedirs(cache, exist_ok=True)
        sig = read_212(os.path.join(root, rec + ".dat"))
        tmp = p + f".{os.getpid()}.tmp.npy"
        np.save(tmp, sig)
        try:
            os.replace(tmp, p)
        except OSError:          # another process cached it first (Windows refuses to replace an open file)
            if os.path.exists(tmp):
                try:
                    os.remove(tmp)
                except OSError:
                    pass
    rh = read_rhythm(os.path.join(root, rec + ".atr"))
    segs = [(s, (rh[k + 1][0] if k + 1 < len(rh) else sig.shape[1]), a) for k, (s, a) in enumerate(rh)]
    return sig, segs


def load_afdb(root, cache, seed):
    """Normal regime = normal rhythm '(N'. Change = onset of atrial fibrillation '(AFIB' after >= 257.5 s of '(N',
    lasting >= 75 s. Record split 14 train / 4 validation / 5 test by seed."""
    rng = np.random.default_rng([seed, 502])
    recs = sorted(os.path.basename(f)[:-4] for f in glob.glob(os.path.join(root, "*.dat")))
    perm = rng.permutation(len(recs))
    tr, va, te = perm[:14], perm[14:18], perm[18:]
    ns_stream, ns_pre = _nsamp(AF_T, AF_SPEC), _nsamp(AF_PRE, AF_SPEC)
    ns_tol = AF_TOL * AF_SPEC["stride"]
    margin = 30 * AF_SPEC["fs"]
    mv = lambda x: np.asarray(x, float) / 200.0                     # default gain 200 adu/mV

    def normal_streams(ri, k):
        sig, segs = af_record(root, recs[ri], cache)
        cands = []
        for s, e, a in segs:
            if a == "(N":
                cands += list(range(s + margin, e - margin - ns_stream, ns_stream))
        pick = rng.permutation(len(cands))[:k]
        return [mv(sig[:, cands[j]: cands[j] + ns_stream]) for j in pick]

    train_streams = [s for ri in tr for s in normal_streams(ri, 5)]
    val_streams = [s for ri in va for s in normal_streams(ri, 15)]
    test_streams, c_te, cond = [], [], []
    for ri in te:
        sig, segs = af_record(root, recs[ri], cache)
        for k in range(1, len(segs)):
            s, e, a = segs[k]
            ps, pe, pa = segs[k - 1]
            if a == "(AFIB" and pa == "(N" and (pe - ps) >= ns_pre and (e - s) >= ns_tol and s + (ns_stream - ns_pre) <= sig.shape[1]:
                test_streams.append(mv(sig[:, s - ns_pre: s - ns_pre + ns_stream]))
                c_te.append(AF_PRE - 1)
                cond.append(recs[ri])
    d = finish(train_streams, val_streams, test_streams, c_te, cond, AF_SPEC)
    d["info"] = np.array([len(train_streams), len(val_streams), len(test_streams), 0])
    return d
