"""The viewer without a screen (QT_QPA_PLATFORM=offscreen): Dataset loading, building the UI, switching files, export,
the %B helpers, and the main window reading its file on a worker thread."""
import os

import numpy as np
import pytest

from conftest import gauss, write_matrix_csv


@pytest.fixture
def core(qapp):
    import viewer_core
    yield viewer_core
    viewer_core.load_async = None
    viewer_core.on_open = None


@pytest.fixture
def second_csv(tmp_path):
    t = np.linspace(0, 8, 961); wl = np.arange(200.0, 402.0, 2.0)
    A = np.outer(gauss(t, 2.0, 0.05, 40), gauss(wl, 260, 30, 1.0) + 0.2)
    return write_matrix_csv(str(tmp_path / 'run2.csv'), t, wl, A)


def _rts(viewer):
    return sorted(round(q['rt'], 1) for r in viewer.res for q in r['peaks'])


def test_dataset_load(core, pda_csv):
    d = core.Dataset.load(pda_csv)
    assert d.A.shape == (len(d.t), len(d.wl))
    assert d.source.name == 'run1' and d.grad is None


def test_dataset_load_rejects_too_short_run(core, tmp_path):
    p = write_matrix_csv(str(tmp_path / 'short.csv'), np.arange(5.0), np.arange(200.0, 220.0, 2.0), np.ones((5, 10)))
    with pytest.raises(ValueError, match='too few'):
        core.Dataset.load(p)


def test_start_builds_viewer_and_integrates(core, pda_csv):
    v = core.start(pda_csv)
    assert v is core.app and v.ui() is not None
    assert 3.0 in _rts(v) and 6.0 in _rts(v)
    d = v.data_chrom()
    assert d['df'].shape[0] == len(v.ds.t)
    v.close()


def test_open_file_switches_dataset_and_closes_the_old_one(core, pda_csv, second_csv):
    v1 = core.start(pda_csv); v1.ui()
    closed, opened = [], []
    v1.ds.close = lambda: closed.append(True)
    core.on_open = opened.append
    v1.open_file(second_csv, keep=True)
    v2 = core.app
    assert v2 is not v1 and v2.ds.source.name == 'run2'
    assert closed == [True] and opened == [v2.ds.source]
    assert _rts(v2) == [2.0]
    assert v2.ds.t[-1] == pytest.approx(8.0)                    # the new viewer reads its own data, not the old file's
    v2.close()


def test_open_file_failure_keeps_current_viewer(core, pda_csv, tmp_path):
    bad = tmp_path / 'bad.csv'; bad.write_text('no numbers here\n', encoding='utf-8')
    v1 = core.start(pda_csv); v1.ui()
    v1.open_file(str(bad))
    assert core.app is v1
    assert 'Could not open' in v1.msg.value
    assert not v1._opening and not v1.btn_open.disabled         # ready for the next attempt
    v1.close()


def test_open_file_goes_through_load_async(core, pda_csv, second_csv):
    calls = []

    def loader(path, done, fail):
        calls.append(path); done(core.Dataset.load(path))
    core.load_async = loader
    v1 = core.start(pda_csv); v1.ui()
    v1.open_file(second_csv)
    assert calls == [second_csv] and core.app.ds.source.name == 'run2'
    core.app.close()


def test_export_writes_csv(core, pda_csv, tmp_path):
    v = core.start(pda_csv); v.ui()
    v.ex_dir.value = str(tmp_path)
    v.export(only='chrom')
    files = [f for f in os.listdir(tmp_path) if f.endswith('.csv') and 'chromatogram' in f]
    assert len(files) == 1, v.ex_info.value
    with open(tmp_path / files[0], encoding='utf-8-sig') as fh:
        assert fh.readline().startswith('Time (min)')
    v.close()


def test_gradient_helpers(core):
    pts, err = core.parse_gradient('0:10, 40:50; 41:95')
    assert pts == [(0, 10), (40, 50), (41, 95)] and not err
    assert core.parse_gradient('0:10, 5')[0] is None
    assert core.parse_gradient('5:10, 1:20')[1]                 # decreasing times
    g = dict(core.STYLE['grad'])
    try:
        core.STYLE['grad'].update(source='file', delay=0.5, show=True)
        tt, yy = core.grad_curve({'points': [(0, 5), (10, 95)]})
        assert list(tt) == [0.5, 10.5] and list(yy) == [5, 95]
        assert core.grad_curve(None) is None
        assert core.grad_wanted({'points': [(0, 5), (10, 95)]}) and not core.grad_wanted(None)
        core.STYLE['grad'].update(source='manual', manual='0:20, 5:80')
        assert list(core.grad_curve(None)[1]) == [20, 80]       # typed programme: the file's is not needed
    finally:
        core.STYLE['grad'].clear(); core.STYLE['grad'].update(g)


def test_main_window_reads_on_worker_thread(qapp, pda_csv, monkeypatch):
    import threading
    import diakris
    import viewer_core
    threads = []
    real = viewer_core.Dataset.load.__func__
    monkeypatch.setattr(viewer_core.Dataset, 'load',
                        classmethod(lambda cls, p: (threads.append(threading.current_thread()), real(cls, p))[1]))
    win = diakris.MainWindow(os.path.abspath(pda_csv))
    try:
        assert threads and threads[0] is not threading.main_thread(), 'the file was read on the GUI thread'
        assert win.windowTitle().startswith('run1.csv')
        assert viewer_core.app.ds.source.name == 'run1'
    finally:
        viewer_core.app.close(); win.close()
        viewer_core.load_async = viewer_core.on_open = None


def test_each_peak_has_its_own_colour(core, pda_csv):
    from matplotlib.collections import PolyCollection
    v = core.start(core.Dataset.load(pda_csv)); v.ui()
    try:
        assert not v.pk_colors.value                                             # off by default: one colour per trace
        v.pk_colors.value = True
        fills = [c for c in v.figC.axes[0].collections if isinstance(c, PolyCollection)]
        cols = {tuple(np.round(fc[:3], 3)) for c in fills for fc in c.get_facecolors()}
        assert len(v.rows) >= 2 and len(cols) == len(v.rows)                  # one colour per peak
        assert len(set(v._row_colors)) == len(v.rows)                          # the table swatches match
        v.pk_colors.value = False
        fills = [c for c in v.figC.axes[0].collections if isinstance(c, PolyCollection)]
        assert len({tuple(np.round(fc[:3], 3)) for c in fills for fc in c.get_facecolors()}) == 1
    finally:
        v.pk_colors.value = False; v.close()
