"""Bruker .d folders with an analysis.baf (micrOTOF, maXis, impact, compact, amaZon, ...): read through Bruker's own
Baf2Sql library (vendor/baf2sql/baf2sql_c.dll, signed by Bruker Daltonik; from the pyBaf2Sql project). Windows only.

Baf2Sql writes an index, analysis.sqlite, next to analysis.baf the first time a run is opened (as Bruker DataAnalysis
does); the spectra themselves are read from the .baf on demand. The line (centroided) spectra are used: profile spectra
are only kept for a few scans, and lines are what the mass spectrum panel draws.
"""
import ctypes
import os
import sqlite3
import sys
from ctypes import POINTER, c_char_p, c_double, c_int, c_uint32, c_uint64

import numpy as np

_dll = None


def dll_path():
    """baf2sql_c.dll: vendor/baf2sql next to this file (source), next to the program or in its bundle (installed)."""
    roots = [os.path.dirname(os.path.abspath(__file__))]
    if getattr(sys, 'frozen', False):
        roots = [getattr(sys, '_MEIPASS', ''), os.path.dirname(sys.executable)] + roots
    for r in roots:
        p = os.path.join(r, 'vendor', 'baf2sql', 'baf2sql_c.dll')
        if os.path.isfile(p):
            return p
    return None


def available():
    return sys.platform == 'win32' and dll_path() is not None


def _lib():
    global _dll
    if _dll is None:
        p = dll_path()
        if p is None:
            raise ValueError('Bruker Baf2Sql library (vendor\\baf2sql\\baf2sql_c.dll) not found.')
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
    props={...}). One event per acquisition key (polarity / MS level / scan mode), as the .lcd reader's MS events."""
    d = _lib()
    baf = os.path.join(folder, 'analysis.baf').encode('utf-8')
    n = d.baf2sql_get_sqlite_cache_filename_v2(None, 0, baf, 0)
    if n == 0:
        raise _error(d, 'could not index analysis.baf (is the folder writable?)')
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
        for rt, key, lmz, lint, pmz, pint, sid in rows:
            if lmz is not None and lint is not None:
                mz, it = read(lmz), read(lint)
            elif pmz is not None and pint is not None:               # no line spectrum: keep the profile's local maxima
                mz, it = read(pmz), read(pint)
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
    events, labels, pres = [], [], []
    for kid, pol, scan, lev in keys:
        tt, sc, pre = per.get(kid, ([], [], []))
        if not sc:
            continue
        events.append((np.array(tt), sc)); pres.append(pre)
        labels.append(f"MS{lev + 1 if lev is not None else 1} {'+' if not pol else '-'}")
    return dict(events=events, labels=labels, props=props, precursors=pres)
