"""
library.py - a small compound library: the name, retention time, UV-vis spectrum (λmax) and main m/z of compounds the
user has identified, kept in one JSON file, and the matching of a new run's peaks against it.

The file is %APPDATA%\\LCViewer\\compound_library.json (LCV_LIBRARY overrides it); it is plain JSON, so it can be copied
to a colleague or edited by hand.
"""
import datetime
import json
import os

import numpy as np

from peak_tools import similarity

GRID = np.arange(190.0, 801.0, 1.0)          # the UV-vis spectra are stored on this 1 nm grid, as fractions of their max


def default_path():
    if os.environ.get('LCV_LIBRARY'):
        return os.environ['LCV_LIBRARY']
    return os.path.join(os.environ.get('APPDATA') or os.path.expanduser('~'), 'LCViewer', 'compound_library.json')


def load(path=None):
    path = path or default_path()
    try:
        with open(path, encoding='utf-8') as fh:
            data = json.load(fh)
    except FileNotFoundError:
        return []
    return [e for e in (data.get('compounds', []) if isinstance(data, dict) else data) if isinstance(e, dict) and e.get('name')]


def save(entries, path=None):
    path = path or default_path()
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    tmp = path + '.tmp'
    with open(tmp, 'w', encoding='utf-8') as fh:
        json.dump({'format': 'lcviewer-compound-library', 'version': 1, 'compounds': entries}, fh, indent=1)
    os.replace(tmp, path)


def to_grid(wl, s):
    """A spectrum on the library grid (NaN outside the measured range), scaled to its maximum."""
    wl = np.asarray(wl, float); s = np.asarray(s, float)
    g = np.interp(GRID, wl, s, left=np.nan, right=np.nan)
    m = np.nanmax(g) if np.any(np.isfinite(g)) else 0
    return g / m if m > 0 else g


def lambda_max(wl, s, n=3, lo=220.0):
    """Up to n band maxima (nm, strongest first) above `lo` nm: bands at least 8 nm wide and 10 % of the strongest."""
    from scipy.signal import find_peaks
    wl = np.asarray(wl, float); s = np.asarray(s, float); keep = wl >= lo
    wl, s = wl[keep], s[keep]
    if len(s) < 5 or s.max() <= 0:
        return []
    step = float(np.median(np.diff(wl)))                 # a band is at least ~8 nm wide: noise spikes are not
    p, pr = find_peaks(s, prominence=0.1 * s.max(), width=8.0 / step)
    p = [i for i in p[np.argsort(s[p])[::-1]] if s[i] >= 0.1 * s.max()]
    return [round(float(wl[i]), 1) for i in p[:n]]


def make_entry(name, rt, wl=None, spec=None, mz=None, ions=(), polarity='', source=''):
    e = dict(name=name.strip(), rt=round(float(rt), 3), added=datetime.date.today().isoformat(), source=source)
    if wl is not None and spec is not None and len(wl) >= 5:
        g = to_grid(wl, spec)
        e['uv'] = [None if not np.isfinite(v) else round(float(v), 4) for v in g]
        e['lmax'] = lambda_max(wl, spec)
    if mz is not None:
        e['mz'] = round(float(mz), 4)
    if len(ions):
        e['ions'] = [round(float(x), 4) for x in ions]
    if polarity:
        e['polarity'] = polarity
    return e


def add(entries, entry):
    """Add or replace (same name, case ignored) an entry; returns the new list."""
    out = [e for e in entries if e['name'].lower() != entry['name'].lower()]
    return out + [entry]


def uv_score(entry, wl, spec):
    """Similarity (0..1000) of a measured spectrum to the entry's, over the shared range where either has signal."""
    if not entry.get('uv') or wl is None or len(wl) < 5:
        return np.nan
    a = np.array([np.nan if v is None else v for v in entry['uv']], float); b = to_grid(wl, spec)
    ok = np.isfinite(a) & np.isfinite(b)
    ok &= (a > 0.05) | (b > 0.05)
    return similarity(a, b, ok) if ok.sum() >= 5 else np.nan


def match(entries, cands, rt_tol=1.0, min_sim=950.0, mz_tol=0.5):
    """Name the candidate peaks. cands: [dict(rt, wl, spec, ions)] (ions: m/z of the strongest ions at the peak, may be
    empty). An entry fits a candidate when the retention times differ by rt_tol min at most (0: any time), the UV-vis
    spectra match by min_sim or more (when both have one), and the entry's m/z is among the ions (when both have them);
    a candidate needs a UV or an m/z match. Each entry names one candidate at most, the best.
    Returns [(candidate index, entry, uv score or nan, m/z found or None)]."""
    pairs = []
    for i, c in enumerate(cands):
        for e in entries:
            if rt_tol > 0 and abs(c['rt'] - e.get('rt', c['rt'])) > rt_tol:
                continue
            sc = uv_score(e, c.get('wl'), c.get('spec'))
            if np.isfinite(sc) and sc < min_sim:
                continue
            hit = None
            if e.get('mz') is not None and len(c.get('ions', ())):
                d = [abs(x - e['mz']) for x in c['ions']]
                if min(d) > mz_tol:
                    continue
                hit = c['ions'][int(np.argmin(d))]
            if not np.isfinite(sc) and hit is None:
                continue
            rank = (sc if np.isfinite(sc) else 900.0) + (50.0 if hit is not None else 0.0) - 10 * abs(c['rt'] - e.get('rt', c['rt']))
            pairs.append((rank, i, e, sc, hit))
    out, used_c, used_e = [], set(), set()
    for rank, i, e, sc, hit in sorted(pairs, key=lambda p: -p[0]):
        if i in used_c or e['name'] in used_e:
            continue
        used_c.add(i); used_e.add(e['name'])
        out.append((i, e, sc, hit))
    return sorted(out, key=lambda m: m[0])
