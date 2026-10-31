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
        assert len(t) == 8 and 'placeholder' in src.note        # two scans: too few for a chromatogram of their own


def test_analysis_yep_alone_opens(tmp_path):
    import datasources as ds
    d = str(tmp_path / 'trap.d'); _write_yep(d)
    other = tmp_path / 'upload'; other.mkdir()
    (other / 'Analysis.yep').write_bytes(open(os.path.join(d, 'Analysis.yep'), 'rb').read())
    assert ds.kind_of(str(other / 'Analysis.yep')) == 'bruker'
    with ds.open_data(str(other / 'Analysis.yep')) as src:
        assert type(src).__name__ == 'YepSource' and src.name == 'Analysis'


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


def test_direct_infusion_times_start_at_zero(tmp_path):
    import bruker_yep
    d = str(tmp_path / 'inf.d'); os.makedirs(d)
    tick = 1 / 64e-6
    b = b'Yellop1.1\0' + b'\0' * 54 + _scan(1, 2000000000, 1e3, [], 0, [(150.1, 10.0)]) + _scan(2, 2000000000 + int(30 * tick), 1e3, [], 0, [(150.1, 11.0)])
    with open(os.path.join(d, 'Analysis.yep'), 'wb') as fh:
        fh.write(b)
    r = bruker_yep.read_yep(d)
    assert np.allclose(r['events'][0][0], [0.0, 0.5], atol=1e-6)


def _msn_viewer(qapp, tmp_path):
    import viewer_core as core
    d = str(tmp_path / 'msn.d'); os.makedirs(d)
    tick = 1 / 64e-6
    b = b'Yellop1.1\0' + b'\0' * 54; n = 1
    for c in range(30):
        sec = 60 + 3 * c
        b += _scan(n, int(sec * tick), 1e3, [], 0, [(413.5, 100.0), (391.3, 50.0)]); n += 1
        b += _scan(n, int((sec + 1) * tick), 1e3, [413.5], 0, [(250.1, 10.0)]); n += 1
        b += _scan(n, int((sec + 2) * tick), 1e3, [391.3], 0, [(300.2, 20.0)]); n += 1
    with open(os.path.join(d, 'Analysis.yep'), 'wb') as fh:
        fh.write(b)
    v = core.start(core.Dataset.load(d)); v.ui()
    return v


def test_viewer_never_mixes_precursors(qapp, tmp_path):
    v = _msn_viewer(qapp, tmp_path)
    try:
        assert v.ev.options[1][0] == 'event 2: MS2 +'
        v.ev.value = 1
        assert [o[1] for o in v.ms_prec.options] == [-1, 0, 1]      # all, 391.3, 413.5
        v.ms_avg.value = 3
        sel, tm, j, lo, hi = v.ms_scan()
        mz, _ = v.ms_spectrum(sel[lo:hi])
        assert len(mz) == 1                                          # one precursor's fragment only, though scans alternate
        v.ms_prec.value = 1
        assert len(v._ev_sel()) == 30 and len(v.ms_res[0]['t']) == 30
        v.ms_prec.value = -1
        assert len(v.ms_res[0]['t']) == 60
    finally:
        v.close()


def test_viewer_search_jumps_to_the_scan(qapp, tmp_path):
    v = _msn_viewer(qapp, tmp_path)
    try:
        v.sr_frag.value = '300.2'; v._ms_search()
        assert len(v.sr_list.options) == 30
        scan = v.sr_list.options[5][1]
        v.sr_list.value = scan
        assert v.ev.value == 1 and v.ms_t.value == pytest.approx(v.ds.source.t_min[scan], abs=1e-3)
        v.ms_annot.value = True
        v.ms_annot.value = False
    finally:
        v.close()
