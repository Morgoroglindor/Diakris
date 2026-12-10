"""
pda_tools.py - chromatogram extraction and peak integration for PDA data (time x wavelength matrices).

    from pda_tools import extract_chromatogram, integrate_window, auto_peaks, noise_sigma, integrate_channels, channel_label
"""
import re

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
    if baseline == 'zero':
        base = np.zeros(i1 - i0 + 1)
    else:
        y0, y1 = _edge(y, i0, n_edge), _edge(y, i1, n_edge)
        base = np.linspace(y0, y1, i1 - i0 + 1)
    return _measure(t, y, i0, i1, base)


def _edge(y, i, n_edge=2):
    """Mean of y over i +/- n_edge points: the end of a straight baseline, less sensitive to noise than one point."""
    e = max(int(n_edge), 0)
    return float(y[max(i - e, 0):i + e + 1].mean())


def _measure(t, y, i0, i1, base):
    """The peak between points i0 and i1 above `base` (an array over those points)."""
    ts, ys = t[i0:i1 + 1], y[i0:i1 + 1]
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
        # a side reaches half height only if the trace really drops to it inside the window (a peak cut at a valley by
        # a drop line may not); a missing side is taken as the mirror of the other, never extrapolated
        hl = hr = None
        if l < k and net[l] <= half:
            hl = ts[k] - (ts[l] + (half - net[l]) / (net[l + 1] - net[l] + 1e-12) * (ts[l + 1] - ts[l]))
        if r > k and net[r] <= half:
            hr = (ts[r - 1] + (half - net[r - 1]) / (net[r] - net[r - 1] - 1e-12) * (ts[r] - ts[r - 1])) - ts[k]
        if hl is not None and hr is not None:
            fwhm = float((hl + hr) * 60)
        elif hl is not None or hr is not None:
            fwhm = float(2 * (hl if hl is not None else hr) * 60)
        if fwhm == fwhm and fwhm <= 0:
            fwhm = np.nan
    return dict(rt=float(ts[k]), start=float(ts[0]), end=float(ts[-1]), height=h, area_min=area,
                area_s=area * 60, fwhm_s=fwhm, base=base, ts=ts, ys=ys)


def auto_peaks(t, y, prominence, min_width_s=3.0, smooth_n=5, t_range=None, baseline='linear', wlen_s=240):
    """Detect peaks and integrate each one. Returns a list of integrate_window()-style dicts.

    Bounds: each peak runs out on both sides until the trace is back at its baseline (within the noise, or 0.1 % of
    the height), never past the valley to a neighbouring peak. Peaks that merge (the valley between them stays clearly
    above the baseline) are integrated as a group: one straight baseline under the whole group, from where it leaves
    the baseline to where it returns, and a vertical drop line at each valley, so the areas of the group add up to the
    area of the whole group (a separate baseline under each peak, from valley to valley, would cut away the part under
    the valleys)."""
    dt = float(np.median(np.diff(t))) * 60              # seconds per sample
    ys = smooth(y, smooth_n); sig = noise_sigma(y)
    lo, hi = (t[0], t[-1]) if t_range is None else t_range
    wl = int(wlen_s / dt) | 1
    p, props = find_peaks(ys, prominence=prominence, width=max(min_width_s / dt, 1), wlen=wl)
    if len(p) and 10 * float(np.max(props['widths'])) > wl:     # wide peaks: look for their bases further out
        wl = int(10 * float(np.max(props['widths']))) | 1
        p, props = find_peaks(ys, prominence=prominence, width=max(min_width_s / dt, 1), wlen=wl)
    n = len(p)
    if not n:
        return []
    L = [int(v) for v in props['left_bases']]; R = [int(v) for v in props['right_bases']]
    val = [None] + [int(p[k - 1]) + int(np.argmin(ys[p[k - 1]:p[k] + 1])) for k in range(1, n)]   # valley before peak k
    left = [max(L[k], val[k]) if k else L[k] for k in range(n)]
    right = [min(R[k], val[k + 1]) if k < n - 1 else R[k] for k in range(n)]
    left = [l if l < int(p[k]) else max(int(p[k]) - 1, 0) for k, l in enumerate(left)]
    right = [r if r > int(p[k]) else min(int(p[k]) + 1, len(y) - 1) for k, r in enumerate(right)]

    # groups of merged peaks: the valley to the next peak stays clearly above the baseline under both
    def lin(a, b, x):
        return ys[a] + (ys[b] - ys[a]) * (x - a) / max(b - a, 1)
    groups, cur = [], [0]
    for k in range(1, n):
        v = val[k]
        merged = right[k - 1] == v == left[k]
        if merged:
            a, b = left[cur[0]], right[k]
            hmin = min(ys[int(p[k - 1])] - lin(a, b, int(p[k - 1])), ys[int(p[k])] - lin(a, b, int(p[k])))
            merged = ys[v] - lin(a, b, v) > max(3 * sig, 0.02 * hmin)
        if merged:
            cur.append(k)
        else:
            groups.append(cur); cur = [k]
    groups.append(cur)

    def run_out(g, side):
        """From the outer apex of group g outwards to where the trace is back at the baseline (or the group's limit)."""
        a, b = left[g[0]], right[g[-1]]
        hmax = max(float(ys[int(p[k])] - lin(a, b, int(p[k]))) for k in g)
        thr = max(sig, 0.001 * abs(hmax))
        if side < 0:
            i = int(p[g[0]])
            while i > a and ys[i - 1] - lin(a, b, i - 1) > thr: i -= 1
            return max(i - 2, a)
        i = int(p[g[-1]])
        while i < b and ys[i + 1] - lin(a, b, i + 1) > thr: i += 1
        return min(i + 2, b)

    out = []
    for g in groups:
        a, b = run_out(g, -1), run_out(g, +1)
        if baseline == 'zero':
            line = lambda i0, i1: np.zeros(i1 - i0 + 1)
        else:
            ya, yb = _edge(y, a), _edge(y, b)
            line = lambda i0, i1, a=a, b=b, ya=ya, yb=yb: ya + (yb - ya) * (np.arange(i0, i1 + 1) - a) / max(b - a, 1)
        for m, k in enumerate(g):
            i0 = a if m == 0 else val[k]
            i1 = b if m == len(g) - 1 else val[g[m + 1]]
            if not (lo <= t[int(p[k])] <= hi) or i1 - i0 < 2:
                continue
            q = _measure(t, y, i0, i1, line(i0, i1))
            if len(g) > 1:
                q['group'] = (float(t[a]), float(t[b]))           # merged with its neighbours (drop lines)
            out.append(q)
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


LAM_RATE = 1.0                                     # points per second at which lambda is taken as given


def lam_points(lam, t=None):
    """The asls lambda for the sampling of time axis t (min). The second-difference penalty acts on points, so the
    same lambda would follow a peak 5x more closely at 10 points/s than at 2; lambda is therefore given for 1 point
    per second and scaled with the 4th power of the sampling rate, so the baseline is equally stiff in time on every
    instrument. Without t, lambda is used per point (old behaviour)."""
    if t is None or len(t) < 2:
        return lam
    rate = 1.0 / (float(np.median(np.diff(np.asarray(t, float)))) * 60.0)   # points per second
    return lam * (rate / LAM_RATE) ** 4


def asls_baseline(y, lam=1e7, p=1e-3, niter=10, t=None):
    """Asymmetric least squares baseline (Eilers & Boelens). Small p = baseline hugs the lower envelope.
    With t (min), lambda is per second of data (lam_points)."""
    from scipy import sparse
    from scipy.sparse.linalg import spsolve
    lam = lam_points(lam, t)
    y = np.asarray(y, float); n = len(y)
    D = sparse.diags([1.0, -2.0, 1.0], [0, -1, -2], shape=(n, n - 2))
    P = (lam * D.dot(D.T)).tocsc()
    w = np.ones(n)
    for _ in range(niter):
        z = spsolve(sparse.diags(w, 0, format='csc') + P, w * y)
        w = p * (y > z) + (1 - p) * (y < z)
    return z


def correct_baseline(y, method='none', lam=1e7, p=1e-3, polarity='positive', t=None):
    """Returns (y_corrected, baseline). polarity 'negative' fits the baseline to the upper envelope;
    'both' uses a plain heavy smooth (p=0.5), which only follows slow drift. t (min): lambda per second of data."""
    y = np.asarray(y, float)
    if method == 'none':
        return y, np.zeros_like(y)
    if polarity == 'negative':
        bl = -asls_baseline(-y, lam, p, t=t)
    elif polarity == 'both':
        bl = asls_baseline(y, lam, 0.5, t=t)
    else:
        bl = asls_baseline(y, lam, p, t=t)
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
                                 c.get('p_asym', p_asym), pol, t=t)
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
        peaks = replace_covered(peaks)
        for q in peaks:
            q['ch'] = label
        peaks.sort(key=lambda q: q['rt'])
        res.append(dict(label=label, channel=c, y=y, y_raw=y_raw, bl=bl, sigma=sig, thr=thr, peaks=peaks))
    return res


def replace_covered(peaks):
    """A manual window replaces the automatic peaks whose apex lies inside it (the same signal must not be counted
    twice in the totals and the area %)."""
    win = [(min(q['start'], q['end']), max(q['start'], q['end'])) for q in peaks if q.get('src') == 'manual']
    if not win:
        return peaks
    return [q for q in peaks if q.get('src') == 'manual' or not any(a <= q['rt'] <= b for a, b in win)]


def find_steps(t, y, win_min=1.5, k=8.0, rel=0.2):
    """Times (min) of sustained level changes (steps) in a trace, e.g. the jump of a TIC when the mobile phase changes.
    The steps are looked for in the lower envelope of the trace (a running 10th percentile over 2 x win_min, then a
    running median), where peaks narrower than about win_min do not show; a rise and a fall that come back to the same
    level within 2 x win_min are a peak, not two steps, and are dropped."""
    from scipy.ndimage import median_filter, percentile_filter
    t = np.asarray(t, float); y = np.asarray(y, float)
    if len(y) < 40:
        return []
    dt = float(np.median(np.diff(t))); n = max(int(round(win_min / dt)), 5) | 1
    env = percentile_filter(y, 10, size=2 * n + 1, mode='nearest')
    env = median_filter(env, size=n, mode='nearest'); h = n // 2 + 1
    idx = np.arange(h, len(y) - h)
    if len(idx) < 3:
        return []
    step = np.abs(env[idx + h] - env[idx - h])
    mad = 1.4826 * float(np.median(np.abs(step - np.median(step))))
    rng = float(np.percentile(env, 95) - np.percentile(env, 5))
    floor = 4 * noise_sigma(y)                           # a flat envelope's own wobble is not a step
    pk, _ = find_peaks(step, height=max(k * mad, rel * rng, floor, 1e-12), distance=n)
    ym = median_filter(y, size=5, mode='nearest')
    found = []
    for i in pk:
        c = int(idx[i])
        before = float(np.median(env[max(c - 2 * n, 0):max(c - h, 1)]))
        after = float(np.median(env[min(c + h, len(y) - 1):min(c + 2 * n, len(y))]))
        mid = 0.5 * (before + after)
        a, b = max(c - 2 * n, 0), min(c + 2 * n, len(y) - 1)       # where the trace itself crosses half-way
        seg = ym[a:b + 1] - mid
        cross = np.nonzero(np.sign(seg[:-1]) != np.sign(seg[1:]))[0]
        if len(cross):
            want = np.sign(after - before)
            good = [x for x in cross if np.sign(seg[x + 1] - seg[x]) == want] or list(cross)
            x = min(good, key=lambda x: abs(a + x - c))
            pos = min(a + int(x) + 1, len(y) - 1)           # the first point on the new level
        else:
            pos = c
        found.append((float(t[pos]), before, after))
    out = []
    for m, (tt, b0, a0) in enumerate(found):                       # up then down (or down then up) to the same level: a peak
        if out and out[-1] is not None:
            pt, pb, pa = out[-1]
            if tt - pt <= 2 * win_min and np.sign(pa - pb) != np.sign(a0 - b0) and abs(a0 - pb) < 0.25 * abs(pa - pb):
                out[-1] = None
                continue
        out.append((tt, b0, a0))
    return sorted(x[0] for x in out if x is not None)


def segmented_baseline(t, y, breaks, lam=1e5, p=1e-3):
    """asls baseline fitted separately between the break times (a smooth baseline cannot follow a step).
    lambda is per second of data (lam_points)."""
    t = np.asarray(t, float); y = np.asarray(y, float)
    edges = [0] + sorted(int(np.searchsorted(t, b)) for b in breaks) + [len(t)]
    bl = np.zeros_like(y)
    for a, b in zip(edges[:-1], edges[1:]):
        if b - a >= 8:
            bl[a:b] = asls_baseline(y[a:b], lam, p, t=t[a:b])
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


def subtract_ms_background(mz, it, mz_bg, it_bg, factor=1.0, clean_pct=0.0, grid=20.0, ppm=None):
    """Mass spectrum less a background spectrum (both on the same 1/grid m/z grid, e.g. averaged scans); ions that go
    to or below zero are dropped, then (clean_pct > 0) ions under clean_pct % of the base peak. Returns (mz, it).
    ppm: match each ion to the nearest background line within ppm instead (merged high-resolution centroids)."""
    mz = np.asarray(mz, float); it = np.asarray(it, float).copy()
    if ppm and len(mz) and len(mz_bg):
        order = np.argsort(np.asarray(mz_bg, float)); mb = np.asarray(mz_bg, float)[order]; ib = np.asarray(it_bg, float)[order]
        pos = np.clip(np.searchsorted(mb, mz), 1, max(len(mb) - 1, 1))
        lo = np.clip(pos - 1, 0, len(mb) - 1); hi = np.clip(pos, 0, len(mb) - 1)
        near = np.where(np.abs(mb[lo] - mz) <= np.abs(mb[hi] - mz), lo, hi)
        hit = np.abs(mb[near] - mz) <= ppm * 1e-6 * mz
        it[hit] -= factor * ib[near[hit]]
    elif len(mz) and len(mz_bg):
        k, kb = np.round(mz * grid).astype(np.int64), np.round(np.asarray(mz_bg, float) * grid).astype(np.int64)
        order = np.argsort(kb); kb = kb[order]; ib = np.asarray(it_bg, float)[order]
        pos = np.clip(np.searchsorted(kb, k), 0, len(kb) - 1)
        hit = kb[pos] == k
        it[hit] -= factor * ib[pos[hit]]
    keep = it > 0
    if clean_pct and keep.any():
        keep &= it >= clean_pct / 100.0 * it[keep].max()
    return mz[keep], it[keep]


# ------------------------------------------------------------------ MSn: precursors, searching, ion annotation
def group_precursors(p, tol=0.6):
    """Scans that isolated the same ion: isolation m/z p (NaN for MS1) -> (group of each scan, -1 for MS1; centre of each
    group). Neighbouring values closer than tol belong together (a trap's isolated m/z jitters by a few 0.01)."""
    p = np.asarray(p, float); g = np.full(len(p), -1, dtype=int)
    k = np.where(~np.isnan(p))[0]
    if not len(k):
        return g, np.zeros(0)
    order = k[np.argsort(p[k])]
    g[order] = np.cumsum(np.r_[0, np.diff(p[order]) > tol])
    return g, np.array([float(p[g == i].mean()) for i in range(int(g.max()) + 1)])


def ms2_search(scans, t_min, precursor, labels=None, target=None, fragment=None, loss=None, tol=0.5, min_rel=0.01):
    """Scans of a run matching an MSn search. scans: [(mz, intensity), ...]; precursor: isolation m/z per scan (NaN: not
    MSn, skipped). target: isolated m/z; fragment: a fragment m/z in the scan; loss: a neutral loss (precursor - fragment).
    Ions below min_rel of the scan's base peak are ignored. -> [dict(scan, t, precursor, mz, intensity, rel)], by time."""
    p = np.asarray(precursor, float); out = []
    for i in np.where(~np.isnan(p))[0]:
        if target is not None and abs(p[i] - target) > tol:
            continue
        mz, it = scans[i]; mz = np.asarray(mz, float); it = np.asarray(it, float)
        if not len(mz) or it.max() <= 0:
            continue
        keep = it >= min_rel * it.max()
        hit = keep.copy()
        if fragment is not None:
            hit &= np.abs(mz - fragment) <= tol
        if loss is not None:
            hit &= np.abs(p[i] - mz - loss) <= tol
        if not hit.any():
            continue
        b = np.where(hit)[0][np.argmax(it[hit])] if (fragment is not None or loss is not None) else int(np.argmax(it))
        out.append(dict(scan=int(i), t=float(t_min[i]), precursor=float(p[i]), mz=float(mz[b]), intensity=float(it[b]),
                        rel=100.0 * float(it[b] / it.max())))
    return sorted(out, key=lambda q: q['t'])


C13 = 1.00335
ADDUCTS = {'+': (('[M+NH4]+', 17.02655), ('[M+Na]+', 21.98194), ('[M+K]+', 37.95588)),
           '-': (('[M+Cl]-', 35.97668), ('[M+HCOO]-', 46.00548), ('[M+CH3COO]-', 60.02113))}
PROTON = 1.00728


def _strongest_apart(mz, it, idx, tol):
    """Of the ions idx, strongest first, those at least tol apart: an averaged spectrum holds one ion on several grid
    points, and it should count once."""
    out = []
    for i in idx[np.argsort(it[idx])[::-1]]:
        if all(abs(mz[i] - mz[j]) > tol for j in out):
            out.append(int(i))
    return out


def annotate_ions(mz, it, polarity='+', tol=0.3, min_rel=0.02, max_ions=60):
    """What the strong ions of a spectrum may be, judged only by mass differences, so these are suggestions: isotope peaks
    (with the charge they imply), adducts of a lighter [M+H]+ / [M-H]-, water loss and dimers.
    -> {index in mz: text}. Isotope peaks are decided first and are not used as parents."""
    mz = np.asarray(mz, float); it = np.asarray(it, float); notes = {}
    if not len(mz) or it.max() <= 0:
        return notes
    idx = _strongest_apart(mz, it, np.where(it >= min_rel * it.max())[0], tol)[:max_ions]
    idx = sorted(idx, key=lambda i: mz[i])
    find = lambda m: [j for j in idx if abs(mz[j] - m) <= tol]
    iso = set()
    for i in idx:                                           # isotope: a stronger ion just below
        for z in (1, 2, 3):                                 # z > 1 only when the window can tell the spacing apart
            if z > 1 and tol >= C13 / z / 2:
                continue
            below = [j for j in find(mz[i] - C13 / z) if it[j] > it[i]]
            if below:
                notes[i] = f'M+1 of {mz[below[0]]:.1f}' + (f' (z={z})' if z > 1 else '')
                iso.add(i); break
    base = '[M+H]+' if polarity == '+' else '[M-H]-'
    for i in idx:
        if i in iso:
            continue
        for name, d in ADDUCTS.get(polarity, ()):
            par = [j for j in find(mz[i] - d) if j not in iso]
            if par:
                notes[i] = f'{name} of {mz[par[0]]:.1f}'; break
        if i in notes:
            continue
        par = [j for j in find(mz[i] + 18.01056) if j not in iso and it[j] > 0]
        if par:
            notes[i] = f'-H2O of {mz[par[0]]:.1f}'; continue
        sign = 1 if polarity == '+' else -1
        par = [j for j in find((mz[i] + sign * PROTON) / 2) if j not in iso]
        if par:
            notes[i] = f"[2M{'+H' if sign > 0 else '-H'}]{polarity} of {mz[par[0]]:.1f}"
    return notes


def polarity_pairs(mz_pos, it_pos, mz_neg, it_neg, tol=0.3, min_rel=0.02):
    """Ions of opposite polarity that may be the same molecule: m/z(+) - m/z(-) = 2 protons ([M+H]+ and [M-H]-).
    -> [(neutral mass, m/z +, m/z -)], strongest + ion first."""
    mz_pos, it_pos, mz_neg, it_neg = [np.asarray(a, float) for a in (mz_pos, it_pos, mz_neg, it_neg)]
    if not len(mz_pos) or not len(mz_neg):
        return []
    okp = _strongest_apart(mz_pos, it_pos, np.where(it_pos >= min_rel * it_pos.max())[0], tol)
    okn = np.array(_strongest_apart(mz_neg, it_neg, np.where(it_neg >= min_rel * it_neg.max())[0], tol))
    out = []
    for i in okp:
        d = np.abs(mz_neg[okn] + 2 * PROTON - mz_pos[i])
        if len(d) and d.min() <= tol:
            out.append((float(mz_pos[i] - PROTON), float(mz_pos[i]), float(mz_neg[okn[int(np.argmin(d))]])))
    return out


def adducts_from_text(text):
    """m/z values in pasted text, e.g. the adduct table copied from Kekulex ("[M+H]+<tab>304.1234"). When some lines name
    an ion ([M...), only those lines count, so a formula or a mass line is not taken for an m/z."""
    lines = [ln for ln in (text or '').splitlines() if ln.strip()]
    named = [ln for ln in lines if '[' in ln and ']' in ln]
    out = []
    for ln in named or lines:
        if named:
            ln = ln[ln.rindex(']') + 1:]
        for x in re.findall(r'(?<![\w.])\d+\.?\d*', ln.replace(',', ' ').replace(';', ' ')):
            v = float(x)
            if v >= 20 and v not in out:
                out.append(v)
    return out


# ------------------------------------------------------------------ comparing runs, calibration
def align_shift(t_ref, y_ref, t, y, max_shift=2.0, dt=None):
    """Time shift (min) to add to (t, y) so it lines up with (t_ref, y_ref): the maximum of their cross-correlation
    within +/- max_shift, refined to a fraction of a sample. Slow drift is removed first (a running median)."""
    t_ref, y_ref, t, y = [np.asarray(a, float) for a in (t_ref, y_ref, t, y)]
    if len(t_ref) < 8 or len(t) < 8:
        return 0.0
    dt = dt or max(float(np.median(np.diff(t_ref))), float(np.median(np.diff(t))), 1e-3)
    n = min(int((max(t_ref[-1], t[-1]) - min(t_ref[0], t[0])) / dt) + 1, 200000)
    g = min(t_ref[0], t[0]) + dt * np.arange(n)
    a = np.interp(g, t_ref, y_ref, left=0, right=0); b = np.interp(g, t, y, left=0, right=0)
    w = max(int(1.0 / dt) | 1, 5)
    from scipy.ndimage import median_filter
    a = a - median_filter(a, w, mode='nearest'); b = b - median_filter(b, w, mode='nearest')
    if not a.std() or not b.std():
        return 0.0
    a = (a - a.mean()) / a.std(); b = (b - b.mean()) / b.std()
    c = np.fft.irfft(np.fft.rfft(a, 2 * n) * np.conj(np.fft.rfft(b, 2 * n)))
    m = int(max_shift / dt)
    lags = np.r_[np.arange(0, m + 1), np.arange(-m, 0)]
    v = c[lags]
    k = int(np.argmax(v))
    frac = 0.0
    if 0 < k < len(v) - 1 and k != m:
        d = v[k - 1] - 2 * v[k] + v[k + 1]
        frac = 0.5 * (v[k - 1] - v[k + 1]) / d if d else 0.0
    return float((lags[k] + frac) * dt)


def linear_fit(x, y, through_zero=False):
    """y = slope x + intercept over the finite pairs. -> dict(slope, intercept, r2, n) or None with fewer than 2 points."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y); x, y = x[ok], y[ok]
    if len(x) < 2 or np.ptp(x) == 0:
        return None
    if through_zero:
        slope, icpt = float((x * y).sum() / (x * x).sum()), 0.0
    else:
        slope, icpt = [float(v) for v in np.polyfit(x, y, 1)]
    res = y - (slope * x + icpt); tot = y - (y.mean() if not through_zero else 0.0)
    return dict(slope=slope, intercept=icpt, r2=1.0 - float((res ** 2).sum() / ((tot ** 2).sum() or 1.0)), n=int(len(x)))
