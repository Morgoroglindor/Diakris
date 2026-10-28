"""Bruker ion-trap .d folders (amaZon / esquire / HCT) with an Analysis.yep, read by bruker_yep.py."""
import glob
import os
import struct
import zlib

import numpy as np
import pytest


def _record(rtype, scan, payload):
    head = struct.pack('<5I', 0, rtype, 1000 + scan, 3, 0x1f) + bytes.fromhex('30ac10f882050000')
    return head + struct.pack('<3I', scan, 2000, 11) + zlib.compress(payload)


def _scan(scan, ticks, tic, precursors, polarity, peaks):
    h = struct.pack('<IfI2fi2fIi', ticks, tic, scan, 100.0, 800.0, 0, 0, 0, ticks, 0) + struct.pack('<2I', 3, 4 * len(precursors))
    h += struct.pack(f'<{len(precursors)}f', *precursors) + struct.pack('<I5fI', 20, 1.0, 2.0, polarity, 2.0 * bool(precursors), 0, 1)
    block = b'\0' * 24
    data = np.asarray(peaks, '<f4').tobytes()
    n = len(peaks)
    head = struct.pack('<20i', 80 + len(block) + len(data), 0, 80, 6, 0, 0, 0, 0, len(block), ticks, 0, 0, 0, 0, n, 0, 0, 0, 0, 0)
    return _record(0x13c, scan, h) + _record(0x13b, scan, head + block + data)


def _write_yep(folder):
    os.makedirs(folder)
    b = b'Yellop1.1\0' + b'\0' * 54
    tick = 1 / 64e-6                                         # one second
    scans = [(0, 60, [], 0, [(150.1, 10.0), (301.2, 50.0)]), (1, 61, [301.2], 0, [(200.5, 5.0)]),
             (2, 62, [], 1, [(299.2, 40.0)]), (3, 120, [], 0, [(150.1, 20.0), (301.2, 70.0)])]
    for k, (s, sec, pre, pol, pk) in enumerate(scans):
        b += _scan(k + 1, int(sec * tick), 1e3, pre, pol, pk) + b'\0' * 7
    with open(os.path.join(folder, 'Analysis.yep'), 'wb') as fh:
        fh.write(b)
    with open(os.path.join(folder, 'SampleInfo.xml'), 'w') as fh:
        fh.write('<SampleTable><Sample SampleID="beet 5" /></SampleTable>')


def test_synthetic_yep(tmp_path):
    import datasources as ds
    d = str(tmp_path / 'trap.d'); _write_yep(d)
    assert ds.kind_of(d) == 'bruker'
    with ds.open_data(d) as src:
        assert type(src).__name__ == 'YepSource' and src.sample == 'beet 5'
        assert src.event_labels == ['MS1 +', 'MS2 +', 'MS1 -']
        sel = src.events[0]
        assert np.allclose(src.t_min[sel], [1.0, 2.0], atol=1e-6)
        mz, it = src.scans[sel[1]]
        assert np.allclose(mz, [150.1, 301.2], atol=1e-4) and np.allclose(it, [20, 70])
        assert np.allclose(src.scans[src.events[1][0]][0], [200.5], atol=1e-4)
        t, wl, A = src.pda()
        assert len(t) == 2


def _yep_folders():
    roots = [r for r in (os.environ.get('LCV_SAMPLES'), os.environ.get('LCV_YEP')) if r]
    found = []
    for r in roots:
        found += [os.path.dirname(p) for p in glob.glob(os.path.join(r, '**', 'Analysis.yep'), recursive=True)]
    return sorted(set(found))[:2]


@pytest.mark.skipif(not _yep_folders(), reason='no Bruker .d with Analysis.yep under LCV_SAMPLES / LCV_YEP')
@pytest.mark.parametrize('folder', _yep_folders() or [None])
def test_real_yep_folder(folder):
    import datasources as ds
    with ds.open_data(folder) as src:
        assert type(src).__name__ == 'YepSource' and src.has_ms and len(src.scans) > 10
        for sel in src.events.values():
            assert np.all(np.diff(src.t_min[sel]) > 0)
        mz = np.concatenate([m for m, _i in src.scans[:20] if len(m)])
        assert mz.min() > 10 and mz.max() < 5000
