"""Right click on a plot: a menu that copies that one plot (as shown, or as Save figures renders it) to the clipboard."""
import numpy as np
import pytest
from PyQt6 import QtCore, QtGui, QtWidgets

from conftest import gauss, write_matrix_csv


@pytest.fixture
def lcms(qapp, tmp_path):
    import viewer_core as core
    t = np.linspace(0, 10, 1201); wl = np.arange(200.0, 402.0, 2.0)
    A = np.outer(gauss(t, 3.0, 0.05, 100), gauss(wl, 254, 30, 1.0) + 0.2)
    ds = core.Dataset.load(write_matrix_csv(str(tmp_path / 'lcms.csv'), t, wl, A))
    tm = np.linspace(0, 10, 600)
    ds.source._set_ms([(tm, [(np.array([150.0, 301.1]), np.array([1000, int(y)])) for y in gauss(tm, 3.02, 0.06, 1e6) + 1e4])])
    v = core.start(ds); v.ui()
    yield v
    v.close()


def click(view, button, move=0):
    p0 = QtCore.QPointF(50, 40); p1 = QtCore.QPointF(50 + move, 40)
    for typ, p in ((QtCore.QEvent.Type.MouseButtonPress, p0), (QtCore.QEvent.Type.MouseButtonRelease, p1)):
        e = QtGui.QMouseEvent(typ, p, view.mapToGlobal(p), button, button if typ == QtCore.QEvent.Type.MouseButtonPress
                              else QtCore.Qt.MouseButton.NoButton, QtCore.Qt.KeyboardModifier.NoModifier)
        QtWidgets.QApplication.sendEvent(view, e)


def test_right_click_opens_the_menu_of_that_plot_only(lcms, monkeypatch):
    v = lcms; got = []
    monkeypatch.setattr(v, '_plot_menu', lambda k, pos, e=None: got.append(k))
    click(v.img_spec.qw, QtCore.Qt.MouseButton.RightButton)
    click(v.img_msc.qw, QtCore.Qt.MouseButton.RightButton)
    click(v.img_chrom.qw, QtCore.Qt.MouseButton.RightButton, move=30)     # a right drag pans: no menu
    click(v.img_chrom.qw, QtCore.Qt.MouseButton.LeftButton)
    assert got == ['spec', 'msc']


@pytest.mark.parametrize('k', ['chrom', 'spec', 'msc', 'mss', 'heat'])
def test_copy_puts_just_that_plot_on_the_clipboard(lcms, k):
    v = lcms
    fig = v._fig_for(k)['fig']
    img = v._copy_plot(k)
    W, H = fig.canvas.get_width_height(physical=True)
    assert (img.width(), img.height()) == (W, H)                         # the plot as on screen, not the combined figure
    clip = QtWidgets.QApplication.clipboard().image()
    assert (clip.width(), clip.height()) == (W, H)
    v.sv_dpi.value = 150
    img = v._copy_plot(k, as_saved=True)
    w_in, h_in = fig.get_size_inches()
    assert abs(img.width() - w_in * 150) <= 2 and abs(img.height() - h_in * 150) <= 2
    assert v._fig_for(k)['fig'].canvas.get_width_height(physical=True) == (W, H)   # the screen is put back
