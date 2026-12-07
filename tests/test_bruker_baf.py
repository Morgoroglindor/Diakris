"""Bruker .d folders with analysis.baf, read through Bruker's Baf2Sql library (bruker_baf.py), and high-resolution
mass spectra in the viewer (the m/z grid follows the source)."""
import glob
import os

import numpy as np
import pytest

from conftest import gauss, write_matrix_csv


def _baf_folders():
    roots = [r for r in (os.environ.get('LCV_SAMPLES'), os.environ.get('LCV_BAF')) if r]
    found = []
    for r in roots:
        found += [os.path.dirname(p) for p in glob.glob(os.path.join(r, '**', 'analysis.baf'), recursive=True)]
    return sorted(set(found))[:2]


def test_kind_and_fallback_without_the_library(tmp_path, monkeypatch):
    import bruker_baf, datasources as ds
    d = tmp_path / 'run.d'; d.mkdir(); (d / 'analysis.baf').write_bytes(b'x')
    assert ds.kind_of(str(d)) == 'bruker'
    monkeypatch.setattr(bruker_baf, 'dll_path', lambda: None)             # no Baf2Sql: the converter route, as before
    with pytest.raises(ValueError, match='MSConvert'):
        ds.open_data(str(d))


def test_high_resolution_spectra_keep_their_decimals(qapp, tmp_path):
    import viewer_core as core
    t = np.linspace(0, 10, 1201); wl = np.arange(200.0, 402.0, 2.0)
    ds = core.Dataset.load(write_matrix_csv(str(tmp_path / 'hr.csv'), t, wl, np.outer(gauss(t, 4.0, 0.05, 100), np.ones(101))))
    tm = np.linspace(0, 10, 300)
    ds.source._set_ms([(tm, [(np.array([432.2799, 432.2801, 433.2833]), np.array([1000.0, 50.0, 200.0])) for _ in tm])])
    ds.source.mz_grid = 1e4
    v = core.start(ds); v.ui()
    try:
        mz, _ = v._ms_auto
        # 4 decimals, not a 0.05 grid; 432.2799 and 432.2801 (0.5 ppm apart) are one ion, at their weighted m/z
        assert list(np.round(mz, 4)) == [432.2799, 433.2833]
        assert v.eic_tol.value == pytest.approx(0.01)
        v.eic_txt.value = '432.2799'
        assert [r['label'] for r in v.ms_res] == ['TIC', 'm/z 432.2799']
    finally:
        v.close()


@pytest.mark.skipif(not _baf_folders(), reason='no Bruker .d with analysis.baf under LCV_SAMPLES / LCV_BAF')
@pytest.mark.parametrize('folder', _baf_folders() or [None])
def test_real_baf_folder(folder):
    import bruker_baf, datasources as ds
    if not bruker_baf.available():
        pytest.skip('Baf2Sql library not installed (python tools/fetch_baf2sql.py)')
    with ds.open_data(folder) as src:
        assert type(src).__name__ == 'BafSource' and src.has_ms and len(src.scans) > 10
        t, wl, A = src.pda()
        assert np.all(np.diff(t) >= 0)
        if not getattr(src, '_uv', None):                                       # with UV data the panel shows the UV traces
            assert len(t) == len(src.events[min(src.events)])
        assert getattr(src, 'spectrum_kinds', None) and len(src.spectrum_kinds) == len(src.events)
        mz = np.concatenate([m for m, _i in src.scans[:20] if len(m)])
        assert np.abs(mz - np.round(mz, 1)).max() > 0.01                     # high-resolution m/z values


def test_a_file_picked_inside_a_d_folder_stands_for_the_folder(tmp_path):
    import datasources as ds
    d = tmp_path / 'run.d'; d.mkdir(); (d / 'analysis.baf').write_bytes(b'x'); (d / 'calib.bin').write_bytes(b'x')
    (d / 'method.m').mkdir(); (d / 'method.m' / 'submethods.xml').write_text('<x/>')
    for f in ('analysis.baf', 'calib.bin'):
        assert ds.data_root(str(d / f)) == str(d) and ds.kind_of(str(d / f)) == 'bruker'
    assert ds.kind_of(str(d / 'method.m' / 'submethods.xml')) is None             # only the .d folder's own files
    other = tmp_path / 'plain'; other.mkdir(); (other / 'x.csv').write_text('t,y\n')
    assert ds.data_root(str(other / 'x.csv')) == str(other / 'x.csv')
