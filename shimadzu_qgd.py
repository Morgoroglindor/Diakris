"""
shimadzu_qgd.py - Shimadzu GCMSsolution .qgd files (GC-MS, e.g. QP2010 with a GC-2010), read without Shimadzu software.

A .qgd is an OLE compound file (like the LabSolutions .lcd). The scans are in the storage "GCMS Raw Data":
  Retention Time   int32 per scan, ms
  Spectrum Index   int32 per scan, byte offset of the scan in "MS Raw Data"
  TIC Data         int64 per scan
  MS Raw Data      per scan a 32-byte header (uint32 scan number, uint32 time in ms, ..., uint16 at 20 = bytes per
                   intensity (2 to 4), uint16 at 22 = number of points), then per point uint16 m/z × 20 and the intensity
                   as an unsigned little-endian integer of that many bytes.
The sum of each scan's intensities equals its TIC value, which is how the layout was checked.

    read_qgd(path) -> dict(t_min, scans [(mz, intensity)], tic, sample)
"""
import struct

import numpy as np

RAW = 'GCMS Raw Data/'


def is_qgd(path):
    try:
        import olefile
        if not olefile.isOleFile(path):
            return False
        with olefile.OleFileIO(path) as o:
            return o.exists(RAW + 'MS Raw Data') and o.exists(RAW + 'Spectrum Index')
    except OSError:
        return False


def _sample_name(prop):
    """The sample name from the 'File Property' stream: the first run of printable text after the version and user."""
    words = [w.decode('latin-1') for w in prop.split(b'\0') if len(w) >= 2 and all(32 <= c < 127 for c in w)]
    skip = {'Admin', 'Unknown'}
    for w in words[1:]:
        if w not in skip and not w.replace('.', '').strip().isdigit():
            return w.strip()
    return ''


def read_qgd(path):
    import olefile
    with olefile.OleFileIO(path) as o:
        raw = o.openstream(RAW + 'MS Raw Data').read()
        idx = np.frombuffer(o.openstream(RAW + 'Spectrum Index').read(), '<i4').astype(np.int64)
        rt = np.frombuffer(o.openstream(RAW + 'Retention Time').read(), '<i4') if o.exists(RAW + 'Retention Time') else None
        tic = np.frombuffer(o.openstream(RAW + 'TIC Data').read(), '<i8') if o.exists(RAW + 'TIC Data') else None
        prop = o.openstream('File Property').read() if o.exists('File Property') else b''
    scans, times = decode_scans(raw, idx)
    t_min = (np.asarray(rt, float) if rt is not None and len(rt) == len(scans) else np.asarray(times, float)) / 60000.0
    if tic is None or len(tic) != len(scans):
        tic = np.array([int(i.sum()) for _m, i in scans], np.int64)
    return dict(t_min=t_min, scans=scans, tic=np.asarray(tic, np.int64), sample=_sample_name(prop))


def decode_scans(raw, idx):
    """The scans of 'MS Raw Data' at the byte offsets idx: ([(m/z, intensity)], [time in ms])."""
    scans, times = [], []
    for off in idx:
        off = int(off)
        _scan, t_ms = struct.unpack_from('<II', raw, off)
        w, n = struct.unpack_from('<HH', raw, off + 20)
        if not 1 <= w <= 4:
            raise ValueError(f'Unexpected intensity width {w} at byte {off} of the .qgd raw data.')
        rec = np.frombuffer(raw, np.uint8, count=n * (2 + w), offset=off + 32).reshape(n, 2 + w)
        mz = rec[:, :2].copy().view('<u2').ravel() / 20.0
        b = np.zeros((n, 4), np.uint8); b[:, :w] = rec[:, 2:]
        scans.append((mz.astype(np.float32), b.view('<u4').ravel().astype(np.int64)))
        times.append(t_ms)
    return scans, times
