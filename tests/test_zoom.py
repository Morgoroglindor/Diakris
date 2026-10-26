"""Smooth zoom / pan of the chromatograms: the wheel and drags only stretch the picture already drawn (cheap), the real
drawing happens once when the view rests - and lands exactly where the preview was heading (no jump)."""
import numpy as np
import pytest

from conftest import gauss, write_matrix_csv


@pytest.fixture
def lcms(qapp, tmp_path):
    import viewer_core as core
    t = np.linspace(0, 10, 1201); wl = np.arange(200.0, 402.0, 2.0)
    A = np.outer(gauss(t, 3.0, 0.05, 100) + gauss(t, 7.0, 0.06, 40), gauss(wl, 254, 30, 1.0) + 0.2)
    ds = core.Dataset.load(write_matrix_csv(str(tmp_path / 'lcms.csv'), t, wl, A))
    tm = np.linspace(0, 10, 600)
    ds.source._set_ms([(tm, [(np.array([150.0, 301.1]), np.array([1000, int(y)])) for y in gauss(tm, 3.02, 0.06, 1e6) + 1e4])])
    v = core.start(ds); v.ui()
    calls = {'main': 0, 'ms': 0}
    real_main, real_ms = v.draw_main, v.draw_ms_chrom
    v.draw_main = lambda: (calls.__setitem__('main', calls['main'] + 1), real_main())[1]
    v.draw_ms_chrom = lambda: (calls.__setitem__('ms', calls['ms'] + 1), real_ms())[1]
    v.calls = calls
    yield v
    v.close()


def _wheel(v, key='C', notches=1.0, fx=0.5, fy=0.5, ctrl=False):
    """A wheel event at fraction (fx, fy) of the plot area of chromatogram `key`, as _ImageView sends it."""
    fig = v.figC if key == 'C' else v.figMC
    left, bot, axw, axh = v._gstate[key]['geo']; W, H = fig.get_size_inches()
    bw = 1000.0; bh = bw * H / W
    v._on_mouse_g(key, dict(type='wheel', relativeX=(left + fx * axw) / W * bw, relativeY=(1 - (bot + fy * axh) / H) * bh,
                            boundingRectWidth=bw, boundingRectHeight=bh, deltaY=-1.0 if notches > 0 else 1.0, steps=1,
                            notches=notches, ctrlKey=ctrl, shiftKey=False))


def _rest(v):
    """Let the timers run until the preview has come to rest and the real drawing is done."""
    import qtwidgets as w
    for _ in range(500):
        if v._pv is None:
            break
        w.flush_later()
    w.flush_later()


def test_wheel_only_stretches_then_draws_once(lcms):
    v = lcms
    view0 = tuple(v.view.value); v.calls.update(main=0, ms=0)
    for _ in range(3):
        _wheel(v, notches=1.0, fx=0.3)                       # three notches in a row: no drawing yet
    assert v.calls == {'main': 0, 'ms': 0}
    assert tuple(v.view.value) == view0
    assert v.img_chrom.qw._prev is not None and v.img_msc.qw._prev is not None   # both pictures follow at once
    target = v._pv['xt']; yt = dict(v._pv['yt'])
    assert target[1] - target[0] == pytest.approx((view0[1] - view0[0]) * 0.8 ** 3, rel=1e-6)
    _rest(v)
    assert v.calls == {'main': 1, 'ms': 1}                   # one real drawing of each, when the view rested
    assert tuple(v.view.value) == pytest.approx(target)
    assert v._gstate['C']['lim'] == pytest.approx(yt['C'])   # the drawing lands where the preview went: no jump
    assert v._gstate['MC']['lim'] == pytest.approx(yt['MC'])
    assert v.img_chrom.qw._prev is None and v.img_msc.qw._prev is None
    assert v.zoom.value == -1.0                              # 'custom' in the zoom list


def test_zoom_keeps_the_time_under_the_pointer(lcms):
    v = lcms
    (x0, x1), _ = v._lims_g('C'); t_ptr = x0 + 0.3 * (x1 - x0)
    _wheel(v, notches=2.0, fx=0.3)
    (a, b), _ = v._lims_g('C')
    assert a + 0.3 * (b - a) == pytest.approx(t_ptr)
    _rest(v)


def test_touchpad_fractions_zoom_a_little(lcms):
    v = lcms
    w0 = v.view.value[1] - v.view.value[0]
    _wheel(v, notches=0.125)
    a, b = v._pv['xt']
    assert (b - a) / w0 == pytest.approx(1.25 ** -0.125)
    _rest(v)


def test_preview_maps_the_target_into_the_drawn_picture(lcms):
    v = lcms
    _wheel(v, notches=1.0, fx=0.5)
    _rest(v)
    (rx0, rx1) = v._gstate['C']['xl']
    _wheel(v, notches=1.0, fx=0.5)                           # zoom in around the middle by 0.8
    v._pv['xs'] = v._pv['xt']; v._pv['ys'] = dict(v._pv['yt']); v._pv_show()
    rect, src, _bg, blank = v.img_chrom.qw._prev
    assert src[0] == pytest.approx(0.1) and src[2] == pytest.approx(0.8)      # middle 80 % of the drawn area
    assert len(blank) == 2                                    # time and y numbers hidden while they do not match
    _rest(v)


def test_drag_pans_without_easing(lcms):
    v = lcms
    _wheel(v, notches=3.0); _rest(v)                         # zoom in first so there is room to pan
    v._apply_g('C', x=(v.view.value[0] + 0.5, v.view.value[1] + 0.5), now=True)
    assert v._pv['xs'] == v._pv['xt']                        # follows the pointer exactly
    v.calls.update(main=0, ms=0)
    _rest(v)
    assert v.calls['main'] == 1


def test_ctrl_wheel_zooms_y_only(lcms):
    v = lcms
    view0 = tuple(v.view.value); y0 = v._gstate['C']['lim']
    _wheel(v, notches=1.0, fy=0.2, ctrl=True)
    assert v._pv['xt'] == pytest.approx(view0)
    ya, yb = v._pv['yt']['C']
    assert (yb - ya) == pytest.approx((y0[1] - y0[0]) * 0.8)
    _rest(v)
    assert v._gstate['C']['lim'] == pytest.approx((ya, yb))


def test_other_view_changes_end_the_preview(lcms):
    v = lcms
    _wheel(v, notches=1.0)
    v.set_view(float(v.ds.t[0]), float(v.ds.t[-1]))          # e.g. the zoom list or a double-click
    assert v._pv is None and v.img_chrom.qw._prev is None


def test_preview_paints(qapp, lcms):
    """The stretched picture really is painted (and quickly)."""
    import time
    v = lcms
    q = v.img_chrom.qw; q.resize(900, q.heightForWidth(900)); q.show(); qapp.processEvents()
    _wheel(v, notches=2.0, fx=0.25)
    t0 = time.perf_counter()
    img = q.grab().toImage()
    assert time.perf_counter() - t0 < 0.1
    assert not img.isNull()
    _rest(v)
