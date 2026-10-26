"""Checks on real instrument files. Set LCV_SAMPLES to a folder that holds them (searched recursively), e.g.

    set LCV_SAMPLES=C:\\Users\\me\\Desktop\\Cromatograma NeoBn
    python -m pytest tests\\test_real_files.py

Without LCV_SAMPLES (or without matching files) these tests are skipped. They check what lcd_reader.py documents as its
assumptions (m/z = raw / 20, the PDA time axis, the %B programme) rather than exact numbers of one file."""
import glob
import os

import numpy as np
import pytest

ROOT = os.environ.get('LCV_SAMPLES')


def _files(pattern):
    if not ROOT:
        return []
    found = glob.glob(os.path.join(ROOT, '**', pattern), recursive=True)
    return sorted({os.path.normcase(p): p for p in found}.values())[:3]      # Windows: *.cdf and *.CDF match the same file


def _params(pattern):
    found = _files(pattern)
    return found or [pytest.param(None, marks=pytest.mark.skip(reason=f'no {pattern} under LCV_SAMPLES'))]


@pytest.mark.parametrize('path', _params('*.lcd'))
def test_lcd_reader(path):
    from lcd_reader import LCDFile
    with LCDFile(path) as f:
        t, wl, A = f.pda()
        assert A.shape == (len(t), len(wl)) and len(t) > 8
        assert np.all(np.diff(t) > 0) and t[0] == 0
        assert np.all(np.diff(wl) > 0) and 150 < wl[0] < wl[-1] < 1000
        assert np.isfinite(A).all()
        if f.has_ms:
            mz = np.concatenate([s[0] for s in f.scans[:200] if len(s[0])])
            frac = np.abs(mz - np.round(mz))
            assert np.median(frac) < 0.35                       # ions near integer masses (m/z = raw / 20)
            assert len(f.t_min) == len(f.tic) and np.all(np.diff(f.t_min) >= 0)
        g = f.method_gradient()
        if g is not None:
            ts = [p[0] for p in g['points']]
            assert ts == sorted(ts) and all(0 <= p[1] <= 100 for p in g['points'])


@pytest.mark.parametrize('path', _params('*.lcd') + _files('*.cdf'))
def test_viewer_opens(path, qapp):
    import viewer_core
    v = viewer_core.start(path)
    try:
        v.ui()
        assert v.res and v.data_chrom()['df'].shape[0] == len(v.ds.t)
    finally:
        v.close(); v.ds.close()
