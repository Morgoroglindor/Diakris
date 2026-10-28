"""
pda_tools.py - chromatogram extraction and peak integration for PDA data (time x wavelength matrices).

    from pda_tools import extract_chromatogram, integrate_window, auto_peaks, noise_sigma, integrate_channels, channel_label
"""
import numpy as np
from scipy.signal import find_peaks, savgol_filter

_trapz = getattr(np, 'trapezoid', None) or np.trapz


def _band(wl, A, center, bw):
    m = (wl >= center - bw / 2) & (wl <= center + bw / 2)
    if not m.any():
        m = np.zeros(len(wl), bool); m[int(np.argmin(abs(wl - center)))] = True
    return A[:, m].mean(axis=1)


def extract_chromatogram(wl, A, center, bw=4.0, ref=None, ref_bw=None):
    """Chromatogram at `center` nm averaged over a band of width `bw` nm; optional reference-band subtraction."""
    y = _band(wl, A, center, bw).astype(float)
    if ref is not None:
        y = y - _band(wl, A, ref, ref_bw or bw)
    return y


def noise_sigma(y):
    """Robust noise estimate (MAD of the point-to-point differences / sqrt 2)."""
    d = np.diff(y)
    return float(1.4826 * np.median(abs(d - np.median(d))) / np.sqrt(2)) or 1e-9


def smooth(y, n=5):
    n = int(n)
    if n < 5 or n >= len(y):
        return y
    n += (n % 2 == 0)
    return savgol_filter(y, n, 2)


def integrate_window(t, y, t0, t1, baseline='linear', n_edge=2):
    """Integrate y between t0 and t1 (min). baseline: 'linear' (line between the two ends) or 'zero'.
    Returns a dict (area in mAU*min and mAU*s, height above baseline, apex time, FWHM in s)."""
    i0 = int(np.searchsorted(t, min(t0, t1))); i1 = int(np.searchsorted(t, max(t0, t1)))
    i1 = min(max(i1, i0 + 2), len(t) - 1); i0 = max(min(i0, i1 - 2), 0)
    ts, ys = t[i0:i1 + 1], y[i0:i1 + 1]
    if baseline == 'zero':
        base = np.zeros_like(ys)
    else:
        e = max(int(n_edge), 0)
        y0 = y[max(i0 - e, 0):i0 + e + 1].mean(); y1 = y[max(i1 - e, 0):i1 + e + 1].mean()
        base = np.linspace(y0, y1, len(ys))
    net = ys - base
    k = int(np.argmax(net)); h = float(net[k])
    area = float(_trapz(net, ts))
    fwhm = np.nan
    if h > 0:
        half = h / 2
        l = k
        while l > 0 and net[l] > half: l -= 1
        r = k
        while r < len(net) - 1 and net[r] > half: r += 1
        tl = ts[l] + (half - net[l]) / (net[l + 1] - net[l] + 1e-12) * (ts[l + 1] - ts[l]) if l < k else ts[l]
        tr = ts[r - 1] + (half - net[r - 1]) / (net[r] - net[r - 1] - 1e-12) * (ts[r] - ts[r - 1]) if r > k else ts[r]
        fwhm = float((tr - tl) * 60)
    return dict(rt=float(ts[k]), start=float(ts[0]), end=float(ts[-1]), height=h, area_min=area,
                area_s=area * 60, fwhm_s=fwhm, base=base, ts=ts, ys=ys)


def auto_peaks(t, y, prominence, min_width_s=3.0, smooth_n=5, t_range=None, baseline='linear', wlen_s=240):
    """Detect peaks and integrate each one. Bounds: valley to the neighbouring peak (or the prominence base on
    the outer side), then trimmed to where the peak rises more than ~2 sigma above its baseline.
    Returns a list of integrate_window() dicts."""
    dt = float(np.median(np.diff(t))) * 60              # seconds per sample
    ys = smooth(y, smooth_n); sig = noise_sigma(y)
    lo, hi = (t[0], t[-1]) if t_range is None else t_range
    p, props = find_peaks(ys, prominence=prominence, width=max(min_width_s / dt, 1), wlen=int(wlen_s / dt) | 1)
    out = []
    for k, i in enumerate(p):
        if not (lo <= t[i] <= hi):
            continue
        l, r = int(props['left_bases'][k]), int(props['right_bases'][k])
        if k > 0:
            l = max(l, int(p[k - 1]) + int(np.argmin(ys[p[k - 1]:i + 1])))
        if k < len(p) - 1:
            r = min(r, i + int(np.argmin(ys[i:p[k + 1] + 1])))
        net = ys[l:r + 1] - np.linspace(ys[l], ys[r], r - l + 1)
        h = net[i - l]; thr = max(2 * sig, 0.01 * h)
        a = i - l
        while a > 0 and net[a - 1] > thr: a -= 1
        b = i - l
        while b < len(net) - 1 and net[b + 1] > thr: b += 1
        l2, r2 = l + max(a - 2, 0), l + min(b + 2, len(net) - 1)
        out.append(integrate_window(t, y, t[l2], t[r2], baseline=baseline))
    return out


LAMP_LINES = ((484.0, 489.0), (654.0, 659.0))     # D2 emission lines (486.1 / 656.1 nm): the noisiest PDA pixels


def clean_spectrum(wl, u, smooth_nm=4.0, mask_lamp=True, grid=1.0):
    """Display-oriented spectrum: interpolate over the D2 lamp-line pixels, boxcar-smooth over `smooth_nm`
    (the method's band width) on the native pixel grid, and resample to a `grid` nm axis (None = keep native)."""
    wl = np.asarray(wl, float); u = np.asarray(u, float).copy()
    if mask_lamp:
        bad = np.zeros(len(wl), bool)
        for a, b in LAMP_LINES:
            bad |= (wl >= a) & (wl <= b)
        if bad.any() and (~bad).sum() > 2:
            u[bad] = np.interp(wl[bad], wl[~bad], u[~bad])
    if smooth_nm and smooth_nm > 0:
        n = max(int(round(smooth_nm / float(np.median(np.diff(wl))))), 1)
        if n > 1:
            u = np.convolve(np.pad(u, (n // 2, n - 1 - n // 2), mode='edge'), np.ones(n) / n, mode='valid')
    if grid:
        g = np.arange(np.ceil(wl[0]), np.floor(wl[-1]) + 1e-9, grid)
        return g, np.interp(g, wl, u)
    return wl, u


def asls_baseline(y, lam=1e7, p=1e-3, niter=10):
    """Asymmetric least squares baseline (Eilers & Boelens). Small p = baseline hugs the lower envelope."""
    from scipy import sparse
    from scipy.sparse.linalg import spsolve
    y = np.asarray(y, float); n = len(y)
    D = sparse.diags([1.0, -2.0, 1.0], [0, -1, -2], shape=(n, n - 2))
    P = (lam * D.dot(D.T)).tocsc()
    w = np.ones(n)
    for _ in range(niter):
        z = spsolve(sparse.diags(w, 0, format='csc') + P, w * y)
        w = p * (y > z) + (1 - p) * (y < z)
    return z


def correct_baseline(y, method='none', lam=1e7, p=1e-3, polarity='positive'):
    """Returns (y_corrected, baseline). polarity 'negative' fits the baseline to the upper envelope;
    'both' uses a plain heavy smooth (p=0.5), which only follows slow drift."""
    y = np.asarray(y, float)
    if method == 'none':
        return y, np.zeros_like(y)
    if polarity == 'negative':
        bl = -asls_baseline(-y, lam, p)
    elif polarity == 'both':
        bl = asls_baseline(y, lam, 0.5)
    else:
        bl = asls_baseline(y, lam, p)
    return y - bl, bl


def _negate(q):
    q['base'] = -q['base']; q['ys'] = -q['ys']
    for k in ('height', 'area_min', 'area_s'):
        q[k] = -q[k]
    q['sign'] = -1
    return q


def channel_label(c):
    """Short ASCII label for a channel dict {center, bw, ref, ref_bw}."""
    s = f"{c['center']:.0f} nm (bw {c['bw']:g})"
    if c.get('ref') is not None:
        s += f" - ref {c['ref']:.0f} (bw {(c.get('ref_bw') or c['bw']):g})"
    if c.get('bl_method', 'none') != 'none':
        s += ' BL'
    s += {'negative': ' neg', 'both': ' +/-'}.get(c.get('polarity', 'positive'), '')
    return s


def integrate_channels(t, wl, A, channels, k=8, prom=None, min_width_s=3.0, smooth_n=5,
                       t_range=None, baseline='linear', auto=True, manual=(),
                       bl_method='none', lam=1e7, p_asym=1e-3, polarity='positive'):
    """Extract + integrate several channels.
    channels: list of dicts {center, bw, ref (nm or None), ref_bw, label (optional)}.
    prom: fixed prominence threshold (mAU) or None for k x noise sigma, per channel.
    manual: iterable of (t0, t1) windows (min), integrated on every channel.
    bl_method 'none'|'asls' (+ lam, p_asym): baseline correction of each chromatogram before detection.
    polarity 'positive'|'negative'|'both': which peaks to detect (negative peaks get negative height/area).
    Returns a list of dicts: label, channel, y (corrected), y_raw, bl, sigma, thr, peaks."""
    res = []
    for c in channels:
        label = c.get('label') or channel_label(c)
        y_raw = extract_chromatogram(wl, A, c['center'], c['bw'], c.get('ref'), c.get('ref_bw'))
        pol = c.get('polarity', polarity)                    # per-channel settings override the defaults
        signs = {'positive': (1,), 'negative': (-1,), 'both': (1, -1)}[pol]
        y, bl = correct_baseline(y_raw, c.get('bl_method', bl_method).lower(), c.get('lam', lam),
                                 c.get('p_asym', p_asym), pol)
        sig = noise_sigma(y)
        thr = prom if prom is not None else k * sig
        peaks = []
        if auto:
            for sg in signs:
                for q in auto_peaks(t, sg * y, thr, min_width_s=min_width_s, smooth_n=smooth_n,
                                    t_range=t_range, baseline=baseline):
                    q['src'] = 'auto'; q['sign'] = 1
                    peaks.append(_negate(q) if sg < 0 else q)
        for a, b in manual:
            cands = []
            for sg in signs:
                q = integrate_window(t, sg * y, a, b, baseline=baseline); q['sign'] = 1
                cands.append(_negate(q) if sg < 0 else q)
            q = max(cands, key=lambda q: abs(q['height'])); q['src'] = 'manual'; peaks.append(q)
        for q in peaks:
            q['ch'] = label
        peaks.sort(key=lambda q: q['rt'])
        res.append(dict(label=label, channel=c, y=y, y_raw=y_raw, bl=bl, sigma=sig, thr=thr, peaks=peaks))
    return res


def find_steps(t, y, win_min=1.5, k=8.0, rel=0.2):
    """Times (min) of sustained level changes (steps) in a trace, e.g. the jump of a TIC when the mobile phase changes.
    A running median removes peaks narrower than ~win_min/2, so only steps are reported."""
    from scipy.ndimage import median_filter
    t = np.asarray(t, float); y = np.asarray(y, float)
    if len(y) < 40:
        return []
    dt = float(np.median(np.diff(t))); n = max(int(round(win_min / dt)), 5) | 1
    m = median_filter(y, size=n, mode='nearest'); h = n // 2 + 1
    idx = np.arange(h, len(y) - h)
    if len(idx) < 3:
        return []
    step = np.abs(m[idx + h] - m[idx - h])
    mad = 1.4826 * float(np.median(np.abs(step - np.median(step))))
    rng = float(np.percentile(m, 95) - np.percentile(m, 5))
    pk, _ = find_peaks(step, height=max(k * mad, rel * rng), distance=n)
    ym = median_filter(y, size=5, mode='nearest'); d = np.abs(np.diff(ym))
    out = []
    for i in pk:                                          # refine to the steepest point near the coarse position
        a, b = max(int(idx[i]) - h, 0), min(int(idx[i]) + h, len(d))
        out.append(float(t[a + int(np.argmax(d[a:b]))]))
    return sorted(out)


def segmented_baseline(t, y, breaks, lam=1e5, p=1e-3):
    """asls baseline fitted separately between the break times (a smooth baseline cannot follow a step)."""
    t = np.asarray(t, float); y = np.asarray(y, float)
    edges = [0] + sorted(int(np.searchsorted(t, b)) for b in breaks) + [len(t)]
    bl = np.zeros_like(y)
    for a, b in zip(edges[:-1], edges[1:]):
        if b - a >= 8:
            bl[a:b] = asls_baseline(y[a:b], lam, p)
        elif b > a:
            bl[a:b] = float(np.min(y[a:b]))
    return bl


# ------------------------------------------------------------------------------- mass spectrum background subtraction
def ms_background_scans(tm, j, mode='around', gap=0.3, width=0.3, t_range=None):
    """Positions (in the event's scan list, times tm) of the scans that make the background of the spectrum at scan j.
    mode 'around': the scans gap..gap+width min before and after the cursor scan (both sides of a peak);
         'range': the scans inside t_range = (t0, t1) min; anything else: none."""
    tm = np.asarray(tm, float)
    if mode == 'around':
        t, e = tm[j], 1e-9                                   # e: scan times are not exact multiples of the gap
        m = ((tm >= t - gap - width - e) & (tm <= t - gap + e)) | ((tm >= t + gap - e) & (tm <= t + gap + width + e))
    elif mode == 'range' and t_range is not None:
        a, b = sorted(float(v) for v in t_range)
        m = (tm >= a - 1e-9) & (tm <= b + 1e-9)
    else:
        return np.zeros(0, int)
    return np.flatnonzero(m)


def subtract_ms_background(mz, it, mz_bg, it_bg, factor=1.0, clean_pct=0.0, grid=20.0):
    """Mass spectrum less a background spectrum (both on the same 1/grid m/z grid, e.g. averaged scans); ions that go
    to or below zero are dropped, then (clean_pct > 0) ions under clean_pct % of the base peak. Returns (mz, it)."""
    mz = np.asarray(mz, float); it = np.asarray(it, float).copy()
    if len(mz) and len(mz_bg):
        k, kb = np.round(mz * grid).astype(np.int64), np.round(np.asarray(mz_bg, float) * grid).astype(np.int64)
        order = np.argsort(kb); kb = kb[order]; ib = np.asarray(it_bg, float)[order]
        pos = np.clip(np.searchsorted(kb, k), 0, len(kb) - 1)
        hit = kb[pos] == k
        it[hit] -= factor * ib[pos[hit]]
    keep = it > 0
    if clean_pct and keep.any():
        keep &= it >= clean_pct / 100.0 * it[keep].max()
    return mz[keep], it[keep]
