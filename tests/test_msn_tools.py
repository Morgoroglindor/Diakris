"""Precursor grouping, MSn search, ion suggestions, run alignment, calibration, Bruker UV and profile decoding."""
import glob
import os
import struct

import numpy as np
import pytest

import pda_tools as pt


def test_group_precursors_joins_jitter_only():
    g, c = pt.group_precursors([np.nan, 413.55, 391.62, 413.52, np.nan, 445.3])
    assert list(g[[0, 4]]) == [-1, -1] and g[1] == g[3] and len(set(g[[1, 2, 5]])) == 3
    assert c[g[1]] == pytest.approx(413.535)


def test_ms2_search_by_precursor_fragment_and_loss():
    scans = [(np.array([100.0]), np.array([9.0])), (np.array([150.0, 200.0]), np.array([5.0, 10.0])),
             (np.array([150.0, 182.0]), np.array([10.0, 2.0]))]
    t = np.array([1.0, 2.0, 3.0]); p = np.array([np.nan, 300.0, 200.0])
    assert [q['scan'] for q in pt.ms2_search(scans, t, p, target=300.0)] == [1]
    assert [q['scan'] for q in pt.ms2_search(scans, t, p, fragment=150.0)] == [1, 2]
    assert [q['scan'] for q in pt.ms2_search(scans, t, p, loss=18.0)] == [2]        # 200 - 182
    assert pt.ms2_search(scans, t, p, fragment=999.0) == []


def test_annotate_ions():
    mz = np.array([304.1, 305.1, 326.08, 286.09, 607.2]); it = np.array([100.0, 18.0, 30.0, 25.0, 12.0])
    n = pt.annotate_ions(mz, it, '+', 0.05)
    assert n[1].startswith('M+1 of 304.1')
    assert n[2].startswith('[M+Na]+ of 304.1')
    assert n[3].startswith('-H2O of 304.1')
    assert n[4].startswith('[2M+H]+ of 304.1')
    assert 0 not in n


def test_polarity_pairs():
    r = pt.polarity_pairs([304.1, 500.0], [100.0, 50.0], [302.086], [10.0], 0.05)
    assert len(r) == 1 and r[0][1] == 304.1 and r[0][0] == pytest.approx(303.0927)


def test_adducts_from_clipboard_text():
    txt = 'Formula\tC18H18N2O5\n[M+H]+\t343.1288\n[M+Na]+\t365.1108\n[2M+H]+\t685.2504'
    assert pt.adducts_from_text(txt) == [343.1288, 365.1108, 685.2504]
    assert pt.adducts_from_text('303.1, 505.2') == [303.1, 505.2]
    assert pt.adducts_from_text('nothing here') == []


@pytest.mark.parametrize('true', [0.37, -0.82, 0.0])
def test_align_shift_finds_a_known_shift(true):
    t = np.linspace(0, 30, 3001)
    f = lambda x: sum(a * np.exp(-0.5 * ((x - c) / 0.08) ** 2) for a, c in ((5, 6), (9, 11), (3, 17), (7, 24)))
    y_ref = f(t); y = f(t + true)                           # the run's peaks come `true` min early
    assert pt.align_shift(t, y_ref, t, y) == pytest.approx(true, abs=0.015)


def test_linear_fit_and_calibrate():
    import batch
    rows = [dict(conc=1.0, area=12.0), dict(conc=2.0, area=22.0), dict(conc=None, area=32.0), dict(conc=4.0, area=42.0)]
    fit = batch.calibrate(rows)
    assert fit['slope'] == pytest.approx(10) and fit['intercept'] == pytest.approx(2) and fit['r2'] == pytest.approx(1)
    assert rows[2]['conc_found'] == pytest.approx(3.0)
    assert batch.calibrate([dict(conc=1.0, area=1.0)]) is None


def test_batch_measures_each_file_and_survives_a_bad_one(tmp_path):
    import batch
    from conftest import gauss
    t = np.linspace(0, 10, 1201)
    for k, a in enumerate((10.0, 20.0)):
        with open(tmp_path / f'r{k}.csv', 'w') as fh:
            fh.write('time,signal\n')
            for x, y in zip(t, gauss(t, 4.0, 0.1, a)):
                fh.write(f'{x},{y}\n')
    (tmp_path / 'bad.lcd').write_bytes(b'not a real file')
    files = batch.data_files(str(tmp_path)); assert len(files) == 3
    r = {os.path.basename(p): batch.measure(p, dict(kind='uv', wl=200.0, bw=4.0)) for p in files}
    assert 'error' in r['bad.lcd']
    assert r['r0.csv']['rt'] == pytest.approx(4.0, abs=0.02)
    assert r['r1.csv']['area'] == pytest.approx(2 * r['r0.csv']['area'], rel=0.02)
    out = tmp_path / 'o.csv'; batch.write_csv(str(out), list(r.values()), 'note')
    assert 'bad.lcd' in out.read_text(encoding='utf-8-sig')


def test_profile_decoding_jumps_and_runs():
    import bruker_yep
    H = [0] * 24; H[12] = 8; H[18] = 8; H[20] = 800
    words = [5, 6, -1000, 7, 8, 9, -2000, 1]
    o = struct.pack('<24i', *H) + b'\0' * 8 + struct.pack(f'<{len(words)}i', *words)
    mz, it = bruker_yep.decode_profile(o)
    assert list(mz) == [100.0, 100.125, 125.0, 125.125, 125.25, 250.0] and list(it) == [5, 6, 7, 8, 9, 1]


def _uv_file(tmp_path):
    d = tmp_path / 'run.d'; d.mkdir()
    head = lambda n: struct.pack('<I', n) + bytes(6) + b'\xf0\x3f' + bytes(6) + b'\xf0\xbf'
    arr = lambda a: np.asarray(a, '<f4').tobytes()
    t = np.linspace(0.02, 30, 1000); y1 = np.sin(t) + 2; y2 = np.cos(t) + 3
    slow_t = np.linspace(0.05, 30, 40); slow = 1000 + slow_t
    b = b'#BFALCCHROM#' + bytes(200)
    b += head(1000) + arr(y1) + bytes(20) + head(1000) + arr(t) + bytes(20)
    b += head(1000) + arr(y2) + bytes(20) + head(1000) + arr(slow_t) + bytes(20)        # n stale: slow data overwrite it
    b += head(40) + arr(slow) + bytes(20) + head(40) + arr(slow_t)
    (d / 'run.unt').write_bytes(b)
    (d / 'LCParms.txt').write_text('1  Shimadzu  Wavelength: 371\n2  Shimadzu  Wavelength: 480\n')
    return str(d), t, y1, y2


def test_bruker_uv_channels(tmp_path):
    import bruker_uv
    d, t, y1, y2 = _uv_file(tmp_path)
    r = bruker_uv.read_uv(d)
    assert [c[2] for c in r] == [371.0, 480.0]
    assert np.allclose(r[0][0], t, atol=1e-4) and np.allclose(r[0][1], y1, atol=1e-4)
    assert np.allclose(r[1][1], y2, atol=1e-4)
    assert bruker_uv.read_uv(str(tmp_path)) == []


def _yep_folders():
    roots = [r for r in (os.environ.get('LCV_SAMPLES'), os.environ.get('LCV_YEP')) if r]
    out = []
    for r in roots:
        out += [os.path.dirname(p) for p in glob.glob(os.path.join(r, '**', 'Analysis.yep'), recursive=True)]
    return sorted(set(out))[:6]


@pytest.mark.skipif(not _yep_folders(), reason='no Analysis.yep under LCV_SAMPLES / LCV_YEP')
@pytest.mark.parametrize('folder', _yep_folders() or [None])
def test_real_yep_profile_matches_lines(folder):
    import datasources as ds
    with ds.open_data(folder) as src:
        i = max(range(len(src.scans)), key=lambda k: len(src.scans[k][0]))
        m, it = src.profile(i); lm, li = src.scans[i]
        top = float(lm[np.argmax(li)])
        assert abs(float(m[np.argmin(abs(m - top))]) - top) < 0.1 and len(m) > len(lm)
