"""Bruker .d folders with an analysis.baf (micrOTOF, maXis, impact, compact, amaZon, ...): read through Bruker's own
Baf2Sql library (vendor/baf2sql/baf2sql_c.dll on Windows, libbaf2sql_c.so on Linux; signed by Bruker Daltonik, from
the pyBaf2Sql project). Bruker publishes no macOS build, so there .d folders with an analysis.baf go through the
converter route (msconvert) in datasources.py.

Raw data are never written to: Baf2Sql writes an index, analysis.sqlite, next to the analysis.baf it opens, so the run
is opened from a folder of Diakris' own (baf_index in the local application data, see index_dir()) that holds a hard
link to analysis.baf (or a copy, on another drive) and copies of its small companion files, including the
recalibration (Calibrator.ami) when DataAnalysis made one. The line (centroided) spectra are
used; a scan without one gets the local maxima of its profile spectrum instead, and read_baf says how many of each.
"""
import ctypes
import hashlib
import os
import shutil
import sqlite3
import sys
from ctypes import POINTER, c_char_p, c_double, c_int, c_uint32, c_uint64

import numpy as np

_dll = None


LIB_NAME = {'win32': 'baf2sql_c.dll', 'linux': 'libbaf2sql_c.so'}.get(sys.platform)   # no macOS build from Bruker
COMPANIONS = ('analysis.baf_idx', 'analysis.baf_xtr', 'calib.bin',   # small files Baf2Sql reads beside the .baf; the
              'Calibrator.ami', 'calibration.sqlite')              # last two hold a recalibration made in DataAnalysis


def dll_path():
    """The Baf2Sql library: vendor/baf2sql next to this file (source), next to the program or in its bundle."""
    if LIB_NAME is None:
        return None
    roots = [os.path.dirname(os.path.abspath(__file__))]
    if getattr(sys, 'frozen', False):
        roots = [getattr(sys, '_MEIPASS', ''), os.path.dirname(sys.executable)] + roots
    for r in roots:
        p = os.path.join(r, 'vendor', 'baf2sql', LIB_NAME)
        if os.path.isfile(p):
            return p
    return None


def available():
    return dll_path() is not None


def why_unavailable():
    """Why Bruker .baf files cannot be read here (for the message the user sees)."""
    if LIB_NAME is None:
        return ('Bruker publishes its Baf2Sql library (needed for analysis.baf) only for Windows and Linux; on this '
                'system convert the run to mzML (e.g. ProteoWizard msconvert) or open it on Windows.')
    return f'the Bruker Baf2Sql library ({LIB_NAME}) is missing: run tools/fetch_baf2sql.py.'


def index_dir():
    """Where Diakris keeps the indexes (analysis.sqlite) Baf2Sql makes, so the .d folder itself is never written to."""
    if sys.platform == 'win32':
        base = os.environ.get('LOCALAPPDATA') or os.path.expanduser('~')
    else:
        base = os.environ.get('XDG_CACHE_HOME') or os.path.join(os.path.expanduser('~'), '.cache')
    return os.path.join(base, 'Diakris', 'baf_index')


def staged(folder):
    """A folder of our own holding the run's analysis.baf (hard link, or a copy on another drive) and copies of its
    small companions, for Baf2Sql to open and write its index next to. Keyed by the run's path, size and date, so a
    changed run gets a new index."""
    src = os.path.join(folder, 'analysis.baf'); st = os.stat(src)
    key = hashlib.sha1(f'{os.path.abspath(folder)}|{st.st_size}|{st.st_mtime_ns}'.encode('utf-8')).hexdigest()[:16]
    dst = os.path.join(index_dir(), key)
    os.makedirs(dst, exist_ok=True)
    tgt = os.path.join(dst, 'analysis.baf')
    if not (os.path.isfile(tgt) and os.path.getsize(tgt) == st.st_size):
        if os.path.exists(tgt):
            os.remove(tgt)
        try:
            os.link(src, tgt)                                # no copy of the (large) data on the same drive
        except OSError:
            shutil.copyfile(src, tgt)
    for name in COMPANIONS:
        s = os.path.join(folder, name); t = os.path.join(dst, name)
        if os.path.isfile(s):
            if not (os.path.isfile(t) and os.path.getsize(t) == os.path.getsize(s)
                    and os.path.getmtime(t) >= os.path.getmtime(s)):
                shutil.copy2(s, t)
        elif os.path.isfile(t):                              # e.g. a recalibration removed since: follow the run
            os.remove(t)
    return dst


def _lib():
    global _dll
    if _dll is None:
        p = dll_path()
        if p is None:
            raise ValueError('Cannot read Bruker analysis.baf: ' + why_unavailable())
        d = ctypes.cdll.LoadLibrary(p)
        d.baf2sql_get_sqlite_cache_filename_v2.argtypes = [c_char_p, c_uint32, c_char_p, c_int]
        d.baf2sql_get_sqlite_cache_filename_v2.restype = c_uint32
        d.baf2sql_array_open_storage.argtypes = [c_int, c_char_p]
        d.baf2sql_array_open_storage.restype = c_uint64
        d.baf2sql_array_close_storage.argtypes = [c_uint64]
        d.baf2sql_array_close_storage.restype = None
        d.baf2sql_array_get_num_elements.argtypes = [c_uint64, c_uint64, POINTER(c_uint64)]
        d.baf2sql_array_get_num_elements.restype = c_int
        d.baf2sql_array_read_double.argtypes = [c_uint64, c_uint64, POINTER(c_double)]
        d.baf2sql_array_read_double.restype = c_int
        d.baf2sql_get_last_error_string.argtypes = [c_char_p, c_uint32]
        d.baf2sql_get_last_error_string.restype = c_uint32
        _dll = d
    return _dll


def _error(d, what):
    n = d.baf2sql_get_last_error_string(None, 0)
    buf = ctypes.create_string_buffer(max(int(n), 1)); d.baf2sql_get_last_error_string(buf, n)
    return ValueError(f'Bruker Baf2Sql: {what}: {buf.value.decode("utf-8", "replace") or "unknown error"}')


def read_baf(folder):
    """The run in a Bruker .d folder. Returns dict(events=[(t_min, [(mz, intensity), ...]), ...], labels=[...],
    props={...}, kinds=[(line scans, profile-maxima scans) per event]). One event per acquisition key (polarity /
    MS level / scan mode), as the .lcd reader's MS events. The .d folder is only read (see staged())."""
    d = _lib()
    baf = os.path.join(staged(folder), 'analysis.baf').encode('utf-8')
    n = d.baf2sql_get_sqlite_cache_filename_v2(None, 0, baf, 0)
    if n == 0:
        raise _error(d, f'could not index analysis.baf (in {index_dir()})')
    buf = ctypes.create_string_buffer(n); d.baf2sql_get_sqlite_cache_filename_v2(buf, n, baf, 0)
    con = sqlite3.connect(f'file:{buf.value.decode("utf-8")}?mode=ro', uri=True)
    try:
        keys = con.execute('SELECT Id, Polarity, ScanMode, MsLevel FROM AcquisitionKeys ORDER BY Id').fetchall()
        rows = con.execute('SELECT Rt, AcquisitionKey, LineMzId, LineIntensityId, ProfileMzId, ProfileIntensityId, Id '
                           'FROM Spectra ORDER BY Rt').fetchall()
        try:                                                 # MSn: the isolated m/z of the last stage of each spectrum
            steps = dict(con.execute('SELECT TargetSpectrum, Mass FROM Steps ORDER BY Number').fetchall())
        except sqlite3.Error:
            steps = {}
        props = dict(con.execute('SELECT Key, Value FROM Properties').fetchall())
    finally:
        con.close()
    h = d.baf2sql_array_open_storage(0, baf)                    # 0: recalibrated data, as DataAnalysis shows
    if not h:
        raise _error(d, 'could not open analysis.baf')

    def read(ident):
        k = c_uint64(0)
        if not d.baf2sql_array_get_num_elements(h, ident, k):
            raise _error(d, 'array size')
        a = np.empty(k.value, np.float64)
        if k.value and not d.baf2sql_array_read_double(h, ident, a.ctypes.data_as(POINTER(c_double))):
            raise _error(d, 'array read')
        return a
    try:
        per = {kid: ([], [], []) for kid, *_ in keys}
        kinds = {}
        for rt, key, lmz, lint, pmz, pint, sid in rows:
            kd = kinds.setdefault(key, [0, 0])
            if lmz is not None and lint is not None:
                mz, it = read(lmz), read(lint); kd[0] += 1
            elif pmz is not None and pint is not None:               # no line spectrum: keep the profile's local maxima
                mz, it = read(pmz), read(pint); kd[1] += 1
                pk = np.r_[False, (it[1:-1] > it[:-2]) & (it[1:-1] >= it[2:]), False] & (it > 0)
                mz, it = mz[pk], it[pk]
            else:
                mz, it = np.zeros(0), np.zeros(0)
            per.setdefault(key, ([], [], []))
            per[key][0].append(rt / 60.0); per[key][1].append((mz, it))
            m = steps.get(sid)
            per[key][2].append(float(m) if m else float('nan'))
    finally:
        d.baf2sql_array_close_storage(h)
    events, labels, pres, kd = [], [], [], []
    for kid, pol, scan, lev in keys:
        tt, sc, pre = per.get(kid, ([], [], []))
        if not sc:
            continue
        events.append((np.array(tt), sc)); pres.append(pre); kd.append(tuple(kinds.get(kid, (0, 0))))
        labels.append(f"MS{lev + 1 if lev is not None else 1} {'+' if not pol else '-'}")
    return dict(events=events, labels=labels, props=props, precursors=pres, kinds=kd)


def kind_text(n_line, n_prof):
    """What the spectra of an event are, for the exports: line spectra, profile maxima, or a mix."""
    if n_prof == 0:
        return 'line spectra (centroids stored by the acquisition software)'
    if n_line == 0:
        return 'local maxima of the profile spectra (no line spectra stored)'
    return f'line spectra, and local maxima of the profile for {n_prof} of {n_line + n_prof} scans without one'

