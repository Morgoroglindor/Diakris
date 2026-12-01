"""
peak_tools.py - what is measured on an integrated peak besides its area: S/N, resolution, USP tailing and plates, PDA
peak purity (the spectrum across the peak), the background-corrected apex spectrum, and splitting overlapping peaks
into fitted Gaussian or exponentially modified Gaussian (EMG) curves.

Peaks are the dicts of pda_tools.integrate_window / auto_peaks (rt, start, end, height, area_min, area_s, fwhm_s, ts, ys,
base, ...); times in minutes.
"""
import numpy as np
from scipy.optimize import curve_fit
from scipy.signal import find_peaks
from scipy.special import erfcx

from pda_tools import smooth, clean_spectrum

PURITY_FLAG = 990          # similarity (of 1000) under which a peak may hold more than one compound
PURITY_MIN_SN = 50         # below this S/N the spectra on the slopes are too noisy to judge purity


def _net(q):
    sg = -1.0 if q.get('sign', 1) < 0 else 1.0
    return np.asarray(q['ts'], float), sg * (np.asarray(q['ys'], float) - np.asarray(q['base'], float))


def width_at(ts, net, k, frac):
    """(front, back) times where net falls to frac × net[k] on each side of the apex k, interpolated; NaN where the
    peak does not come down that far inside ts."""
    lvl = frac * net[k]; l = r = k
    while l > 0 and net[l] > lvl: l -= 1
    while r < len(net) - 1 and net[r] > lvl: r += 1
    tl = ts[l] + (lvl - net[l]) / (net[l + 1] - net[l] + 1e-12) * (ts[l + 1] - ts[l]) if l < k and net[l] <= lvl else np.nan
    tr = ts[r - 1] + (lvl - net[r - 1]) / (net[r] - net[r - 1] - 1e-12) * (ts[r] - ts[r - 1]) if r > k and net[r] <= lvl else np.nan
    return tl, tr


def peak_metrics(peaks, sigma):
    """Adds to the peaks of one trace (sorted by time): sn = height / noise σ, tailing = USP tailing factor at 5 % of the
    height, plates = 5.54 (tR / w½)², rs = resolution to the next peak, 1.18 ΔtR / (w½ + w½ of the next)."""
    for q in peaks:
        q['sn'] = abs(q['height']) / sigma if sigma > 0 else np.nan
        ts, net = _net(q); k = int(np.argmax(net)); q['tailing'] = np.nan
        if net[k] > 0:
            tl, tr = width_at(ts, net, k, 0.05)
            if ts[k] - tl > 0:
                q['tailing'] = (tr - tl) / (2 * (ts[k] - tl))
        w = q.get('fwhm_s', np.nan) / 60
        q['plates'] = 5.54 * (q['rt'] / w) ** 2 if np.isfinite(w) and w > 0 else np.nan
        q['rs'] = np.nan
    for a, b in zip(peaks, peaks[1:]):
        wa, wb = a.get('fwhm_s', np.nan) / 60, b.get('fwhm_s', np.nan) / 60
        if np.isfinite(wa + wb) and wa + wb > 0:
            a['rs'] = 1.18 * (b['rt'] - a['rt']) / (wa + wb)
    return peaks


def apex_spectrum(t, A, q, at=None, n=1):
    """The spectrum at time `at` (default: the apex), the mean of ±n scans, less the straight line between the spectra
    at the peak's start and end (the background under the peak)."""
    last = len(t) - 1
    i0, i1 = min(int(np.searchsorted(t, q['start'])), last), min(int(np.searchsorted(t, q['end'])), last)
    i = int(np.argmin(abs(t - (q['rt'] if at is None else at))))
    row = lambda j: A[max(0, j - n):min(last, j + n) + 1].astype(float).mean(axis=0)
    f = (t[i] - t[i0]) / (t[i1] - t[i0]) if t[i1] > t[i0] else 0.0
    return row(i) - ((1 - f) * row(i0) + f * row(i1))


def clean_apex(t, wl, A, q):
    """apex_spectrum with the D2 lamp lines bridged and a 4 nm smoothing, for display and the library: (wl, spectrum)."""
    return clean_spectrum(wl, apex_spectrum(t, A, q), 4.0, True, None)


def similarity(u, v, mask=None):
    """Shape similarity of two spectra, 0..1000 (1000 = the same shape whatever the scale): 1000 × cos of the angle."""
    if mask is not None:
        u, v = u[mask], v[mask]
    d = float(np.linalg.norm(u) * np.linalg.norm(v))
    return 1000.0 * float(np.dot(u, v)) / d if d > 0 else np.nan


def peak_purity(t, wl, A, q, frac=0.5):
    """PDA purity of a positive peak: similarity of the spectra on the rising and falling slopes (at `frac` of the
    height) to the apex spectrum, background corrected, over the wavelengths where the apex spectrum has signal.
    Returns dict(purity=the lower of the two, up=, down=) or None when it cannot be judged."""
    if q.get('sign', 1) < 0 or len(wl) < 5:
        return None
    ts, net = _net(q); k = int(np.argmax(net))
    if net[k] <= 0:
        return None
    tl, tr = width_at(ts, net, k, frac)
    if not (np.isfinite(tl) and np.isfinite(tr)):
        return None
    s0 = apex_spectrum(t, A, q)
    mask = s0 > 0.05 * s0.max()
    if mask.sum() < 5:
        return None
    up, down = similarity(apex_spectrum(t, A, q, tl), s0, mask), similarity(apex_spectrum(t, A, q, tr), s0, mask)
    return dict(purity=min(up, down), up=up, down=down)


# --------------------------------------------------------------------------- splitting overlapping peaks
def _gauss(x, area, mu, s):
    return area / (s * np.sqrt(2 * np.pi)) * np.exp(-0.5 * ((x - mu) / s) ** 2)


def _emg(x, area, mu, s, tau):
    """Exponentially modified Gaussian with unit area × `area` (erfcx keeps it finite for small tau)."""
    z = (s / tau - (x - mu) / s) / np.sqrt(2)
    return area / (2 * tau) * np.exp(-0.5 * ((x - mu) / s) ** 2) * erfcx(z)


def _starts(ts, net, n):
    """Apex positions to start a fit of n curves from: the tallest maxima, then shoulders (minima of the 2nd derivative)."""
    ys = smooth(net, 5); dt = float(np.median(np.diff(ts)))
    p, _ = find_peaks(ys, prominence=0.02 * ys.max())
    cand = list(p[np.argsort(ys[p])[::-1]])
    d2 = np.gradient(np.gradient(smooth(net, 9)))
    sh, _ = find_peaks(-d2)
    cand += [i for i in sh[np.argsort(ys[sh])[::-1]] if ys[i] > 0.05 * ys.max()]
    out = []
    for i in cand:
        if all(abs(ts[i] - ts[j]) > 4 * dt for j in out):
            out.append(i)
        if len(out) == n:
            break
    while len(out) < n:                                   # nothing more to see: spread the rest over the window
        out.append(int(len(ts) * (len(out) + 1) / (n + 1)))
    return sorted(out)


def fit_window(t, y, a, b, n=2, shape='gauss', baseline='linear', n_edge=2, max_sigma=None):
    """Split what lies between a and b (min) into n Gaussian ('gauss') or EMG ('emg') curves over a straight baseline
    (as integrate_window). Returns (peaks, r2): one peak dict per curve (src 'fit'; ts / ys / base for drawing, area
    from the fitted curve), and the R² of the fit; ([], nan) when it does not converge."""
    i0 = int(np.searchsorted(t, min(a, b))); i1 = min(int(np.searchsorted(t, max(a, b))), len(t) - 1)
    if i1 - i0 < 3 * n + 2:
        return [], np.nan
    ts, ys = t[i0:i1 + 1].astype(float), y[i0:i1 + 1].astype(float)
    if baseline == 'zero':
        base = np.zeros_like(ys)
    else:
        e = max(int(n_edge), 0)
        base = np.linspace(y[max(i0 - e, 0):i0 + e + 1].mean(), y[max(i1 - e, 0):i1 + e + 1].mean(), len(ys))
    net = ys - base
    if net.max() <= 0:
        return [], np.nan
    dt = float(np.median(np.diff(ts))); span = float(ts[-1] - ts[0])
    smax = min(span, max_sigma) if max_sigma else span      # widest curve allowed (min)
    s0 = min(max(span / (5 * n), 2 * dt), smax)
    emg = shape == 'emg'; npar = 4 if emg else 3
    p0, lo, hi = [], [], []
    for i in _starts(ts, net, n):
        h = max(float(net[i]), 1e-9)
        p0 += [h * s0 * np.sqrt(2 * np.pi), float(ts[i]), s0] + ([s0 / 2] if emg else [])
        lo += [0.0, float(ts[0]), dt / 2] + ([dt / 10] if emg else [])
        hi += [np.inf, float(ts[-1]), max(smax, dt)] + ([span] if emg else [])
    one = _emg if emg else _gauss

    def model(x, *p):
        return sum(one(x, *p[k:k + npar]) for k in range(0, len(p), npar))
    try:
        p, _ = curve_fit(model, ts, net, p0=p0, bounds=(lo, hi), maxfev=20000)
    except (RuntimeError, ValueError):
        return [], np.nan
    res = net - model(ts, *p)
    r2 = 1.0 - float(np.sum(res ** 2)) / max(float(np.sum((net - net.mean()) ** 2)), 1e-30)
    fine = np.linspace(ts[0], ts[-1], 4000)
    out = []
    for k in range(0, len(p), npar):
        c = one(fine, *p[k:k + npar]); j = int(np.argmax(c)); h = float(c[j])
        tl, tr = width_at(fine, c, j, 0.5)
        area = float(p[k])
        out.append(dict(rt=float(fine[j]), start=float(ts[0]), end=float(ts[-1]), height=h, area_min=area,
                        area_s=area * 60, fwhm_s=float((tr - tl) * 60) if np.isfinite(tr - tl) else np.nan,
                        ts=ts, ys=one(ts, *p[k:k + npar]) + base, base=base, src='fit', sign=1))
    out.sort(key=lambda q: q['rt'])
    return out, r2


def fit_auto(t, y, a, b, shape='gauss', baseline='linear', n_min=1, n_max=6, min_frac=0.02, good=0.997):
    """Deconvolution with the number of curves chosen from the data: fits n_min..n_max curves and keeps the fewest that
    explain the trace as well as its noise allows (R2 >= good, or within twice the noise when the trace is noisy);
    when none does, the best one. Every curve must hold at least min_frac of the area, and none may be more than
    1.5 x as wide as the tallest peak (a broad curve under the group is background, not a compound).
    Returns (peaks, r2, n); ([], nan, 0) when nothing converges."""
    i0 = int(np.searchsorted(t, min(a, b))); i1 = min(int(np.searchsorted(t, max(a, b))), len(t) - 1)
    max_sigma, target = None, good
    if i1 - i0 > 8:
        ts, ys = t[i0:i1 + 1].astype(float), y[i0:i1 + 1].astype(float)
        net = ys - np.linspace(ys[0], ys[-1], len(ys))
        j = int(np.argmax(net))
        if net[j] > 0:
            tl, tr = width_at(ts, net, j, 0.5)
            if tr > tl:
                max_sigma = 1.5 * (tr - tl) / 2.3548
        noise = float(np.median(np.abs(np.diff(net, 2)))) / (0.6745 * np.sqrt(6)) if len(net) > 4 else 0.0
        sst = float(np.sum((net - net.mean()) ** 2))
        if sst > 0:
            target = min(good, 1.0 - 2.0 * len(net) * noise ** 2 / sst)
    fits = []
    for n in range(max(1, n_min), max(n_min, n_max) + 1):
        comps, r2 = fit_window(t, y, a, b, n, shape, baseline=baseline, max_sigma=max_sigma)
        if not comps or r2 != r2:
            continue
        tot = sum(abs(q['area_min']) for q in comps) or 1.0
        if min(abs(q['area_min']) for q in comps) / tot < min_frac:
            continue
        fits.append((comps, r2, n))
        if r2 >= target:
            return comps, r2, n
    if not fits:
        return [], np.nan, 0
    return max(fits, key=lambda f: f[1])
