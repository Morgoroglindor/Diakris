"""The UV traces HyStar stores in a Bruker .d folder (<name>.unt, header #BFALCCHROM#).

The file holds f32 arrays, each after a marker: u32 n, f64 1.0, f64 -1.0. They come as (values, times) pairs: first the
detector channels at the full rate, then slow traces (about 1 point/s, e.g. pump pressure) that are skipped here. A
later channel's own time array can be overwritten by the slow traces, so it borrows the time axis of the channel before
(same rate). The wavelengths are in LCParms.txt ("Wavelength: 371"), in channel order. A file without UV has only
one-point arrays.
"""
import glob
import os
import re

import numpy as np

_MARK = re.compile(re.escape(bytes(6) + b'\xf0\x3f' + bytes(6) + b'\xf0\xbf'))


def _arrays(b):
    """[f32 array, ...] in file order; an array ends at the next marker or at the end of the file, whatever n says."""
    hits = [m.start() for m in _MARK.finditer(b) if m.start() >= 4]
    out = []
    for k, s in enumerate(hits):
        n = int.from_bytes(b[s - 4:s], 'little')
        start = s + 16
        limit = (hits[k + 1] - 4 - start) // 4 if k + 1 < len(hits) else (len(b) - start) // 4
        out.append(np.frombuffer(b, '<f4', max(min(n, limit), 0), start))
    return out


def _is_time(a):
    return len(a) > 10 and a[0] >= -0.5 and a[-1] > a[0] and bool(np.all(np.diff(a) >= -1e-6))


def _wavelengths(folder):
    try:
        with open(os.path.join(folder, 'LCParms.txt'), errors='replace') as fh:
            return [float(x) for x in re.findall(r'Wavelength:\s*([\d.]+)', fh.read())]
    except OSError:
        return []


def read_uv(folder):
    """[(t_min, y, wavelength or None), ...] of the UV channels in a Bruker .d folder; [] when there are none."""
    files = glob.glob(os.path.join(glob.escape(folder), '*.unt'))
    if not files:
        return []
    with open(files[0], 'rb') as fh:
        b = fh.read()
    if not b.startswith(b'#BFALCCHROM#'):
        return []
    arrs = _arrays(b)
    pairs, last = [], None
    for k, y in enumerate(arrs):
        if len(y) <= 10 or _is_time(y):
            continue
        x = arrs[k + 1] if k + 1 < len(arrs) else None
        if x is not None and _is_time(x) and len(x) >= len(y) - 1:
            last = x
        elif last is None or abs(len(last) - len(y)) > 1:
            continue
        else:
            x = last
        m = min(len(x), len(y))
        if x[m - 1] - x[0] > 0.2:
            pairs.append((np.asarray(x[:m], float), np.asarray(y[:m], float)))
    if not pairs:
        return []
    full = max(len(t) for t, _y in pairs)
    pairs = [p for p in pairs if len(p[0]) > full / 2]      # the detector channels, not the slow traces
    wl = _wavelengths(folder)
    return [(t, y, wl[k] if k < len(wl) else None) for k, (t, y) in enumerate(pairs)]
