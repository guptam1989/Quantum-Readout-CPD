"""Stage 1 synthetic streams (EXPERIMENT_PLAN.md Section 4).

Conventions fixed here (the plan leaves them open):
  * sinusoid amplitude 1.0, one random phase per stream shared by the 4 channels;
  * noise = sigma * (sqrt(rho) * shared AR(1) + sqrt(1-rho) * individual AR(1)), AR coef 0.7, unit variance;
  * window t covers samples [50 t, 50 t + 200); stream has 220 windows = 11150 samples;
  * "change at window c" means the first post-change sample is 50 c + 200, i.e. window c is the last
    window that is entirely pre-change. Alarms at windows t <= c are false positives, alarms at
    c < t <= c + 30 are detections, delay = (t - c) windows = 0.5 s each.
"""
import numpy as np
from scipy.signal import lfilter

FS = 100
F0 = 5.0
NCH = 4
WIN = 200
STRIDE = 50
NWIN = 220
NSAMP = STRIDE * (NWIN - 1) + WIN
AR = 0.7
RHO = 0.6
CHANGE_TYPES = ["mean", "variance", "frequency", "correlation", "drift"]
SIZES = [0.25, 0.5, 1.0, 2.0]
C_LO, C_HI = 100, 160
DRIFT_WINDOWS = 20


def _ar1(rng, shape):
    """Stationary unit-variance AR(1) along the last axis."""
    e = rng.standard_normal(shape) * np.sqrt(1 - AR ** 2)
    x0 = rng.standard_normal(shape[:-1] + (1,))
    e[..., :1] = x0  # stationary start
    return lfilter([1.0], [1.0, -AR], e, axis=-1)


def make_streams(rng, n, sigma, ctype=None, m=None, c=None):
    """Return x (n, NCH, NSAMP). If ctype is given, c (n,) are the change windows."""
    shared = _ar1(rng, (n, 1, NSAMP))
    indiv = _ar1(rng, (n, NCH, NSAMP))
    phase = rng.uniform(0, 2 * np.pi, (n, 1, 1))
    t = np.arange(NSAMP) / FS
    tau = (STRIDE * np.asarray(c) + WIN) if ctype is not None else None
    post = (np.arange(NSAMP)[None, :] >= tau[:, None]) if ctype is not None else np.zeros((n, NSAMP), bool)
    rho_t = np.full((n, 1, NSAMP), RHO)
    noise_scale = np.ones((n, 1, NSAMP))
    f_t = np.full((n, NSAMP), F0)
    mean_t = np.zeros((n, 1, NSAMP))
    if ctype == "variance":
        noise_scale = np.where(post[:, None, :], 1 + 0.5 * m, 1.0)
    elif ctype == "frequency":
        f_t = np.where(post, F0 * (1 + 0.1 * m), F0)
    elif ctype == "correlation":
        rho_t = np.where(post[:, None, :], RHO * (1 - min(0.5 * m, 1.0)), RHO)
    elif ctype == "mean":
        mean_t = np.where(post[:, None, :], m * sigma, 0.0)
    elif ctype == "drift":
        ramp = np.clip((np.arange(NSAMP)[None, :] - tau[:, None]) / (DRIFT_WINDOWS * STRIDE), 0, 1)
        mean_t = (ramp * m * sigma)[:, None, :]
    # phase-continuous oscillation
    ph = 2 * np.pi * np.cumsum(f_t, axis=1) / FS
    sig = np.sin(ph + phase[:, 0, :])[:, None, :]  # (n,1,NSAMP) shared by channels
    noise = sigma * noise_scale * (np.sqrt(rho_t) * shared + np.sqrt(1 - rho_t) * indiv)
    return sig + noise + mean_t


# ---------------------------------------------------------------- window descriptors
BANDS = [(0.5, 3.0), (3.0, 4.5), (4.5, 5.5), (5.5, 7.0), (7.0, 12.0), (12.0, 50.0)]
NFFT = 800
_FREQ = np.fft.rfftfreq(NFFT, 1 / FS)
_HANN = np.hanning(WIN)
_BAND_MASKS = [((_FREQ >= lo) & (_FREQ < hi)) for lo, hi in BANDS]
_PK_MASK = (_FREQ >= 1.0) & (_FREQ <= 20.0)
_CEN_MASK = (_FREQ >= 0.5) & (_FREQ <= 50.0)
DESC_NAMES = (["level", "spread", "logvar_mean", "mean_corr"] + [f"logband{i}" for i in range(len(BANDS))]
              + ["spec_centroid", "peak_freq"])


def window_view(x):
    """x (n, NCH, NSAMP) -> (n, NWIN, NCH, WIN) view."""
    from numpy.lib.stride_tricks import sliding_window_view
    v = sliding_window_view(x, WIN, axis=-1)[..., ::STRIDE, :]  # (n, NCH, NWIN, WIN)
    return np.transpose(v, (0, 2, 1, 3))


def descriptors(x):
    """x (n, NCH, NSAMP) -> (n, NWIN, 12) window descriptors."""
    n = x.shape[0]
    w = window_view(x)  # (n, NW, C, WIN)
    nw = w.shape[1]
    out = np.empty((n, nw, len(DESC_NAMES)))
    mean_c = w.mean(-1)  # (n, NW, C)
    out[..., 0] = mean_c.mean(-1)
    wc = w - mean_c[..., None]
    sd = wc.std(-1)  # (n,NW,C)
    out[..., 1] = sd.mean(-1)
    out[..., 2] = np.log(w.mean(2).var(-1) + 1e-9)
    # mean pairwise correlation
    cov = np.einsum("nwct,nwdt->nwcd", wc, wc) / WIN
    sdv = np.sqrt(np.einsum("nwcc->nwc", cov)) + 1e-12
    corr = cov / (sdv[..., :, None] * sdv[..., None, :])
    iu = np.triu_indices(NCH, 1)
    out[..., 3] = corr[..., iu[0], iu[1]].mean(-1)
    # spectrum (channel-averaged periodogram, Hann, zero padded)
    spec = np.abs(np.fft.rfft(wc * _HANN, n=NFFT, axis=-1)) ** 2  # (n,NW,C,F)
    psd = spec.mean(2)  # (n,NW,F)
    for i, mk in enumerate(_BAND_MASKS):
        out[..., 4 + i] = np.log(psd[..., mk].sum(-1) + 1e-9)
    pc = psd[..., _CEN_MASK]
    out[..., 4 + len(BANDS)] = (pc * _FREQ[_CEN_MASK]).sum(-1) / (pc.sum(-1) + 1e-12)
    out[..., 5 + len(BANDS)] = _FREQ[_PK_MASK][np.argmax(psd[..., _PK_MASK], axis=-1)]
    return out
