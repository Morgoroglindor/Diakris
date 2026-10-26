"""Zoom / pan of the chromatograms: every step is drawn for real but cheaply (moving parts by matplotlib over a kept
picture, ticks / numbers / peak labels by Qt), the full drawing happens once when the view rests and lands exactly where
the frames went (no jump); left drag selects a range to zoom into, right drag pans."""
import time

import numpy as np
import pytest

from conftest import gauss, write_matrix_csv


@pytest.fixture
def lcms(qapp, tmp_path):
    from PyQt6 import QtWidgets
    import viewer_core as core
    t = np.linspace(0, 10, 1201); wl = np.arange(200.0, 402.0, 2.0)
    A = np.outer(gauss(t, 3.0, 0.05, 100) + gauss(t, 7.0, 0.06, 40), gauss(wl, 254, 30, 1.0) + 0.2)
    ds = core.Dataset.load(write_matrix_csv(str(tmp_path / 'lcms.csv'), t, wl, A))
    tm = np.linspace(0, 10, 600)
    ds.source._set_ms([(tm, [(np.array([150.0, 301.1]), np.array([1000, int(y)])) for y in gauss(tm, 3.02, 0.06, 1e6) + 1e4])])
    v = core.start(ds)
    win = QtWidgets.QScrollArea(); win.setWidgetResizable(True); win.setWidget(v.ui().qw); win.resize(1400, 2400); win.show()
    qapp.processEvents()
    calls = {'main': 0, 'ms': 0}
    real_main, real_ms = v.draw_main, v.draw_ms_chrom
    v.draw_main = lambda: (calls.__setitem__('main', calls['main'] + 1), real_main())[1]
    v.draw_ms_chrom = lambda: (calls.__setitem__('ms', calls['ms'] + 1), real_ms())[1]
    v.calls = calls
    yield v
    v.close(); win.close()


def _ev(v, key, typ, fx=0.5, fy=0.5, **kw):
    """A mouse event at fraction (fx, fy) of the plot area of `key`, as _ImageView sends it."""
    fig = v._plot_of(key)[0]
    left, bot, axw, axh = v._gstate[key]['geo']; W, H = fig.get_size_inches()
    bw = 1000.0; bh = bw * H / W
    v._on_mouse_g(key, dict(type=typ, relativeX=(left + fx * axw) / W * bw, relativeY=(1 - (bot + fy * axh) / H) * bh,
                            boundingRectWidth=bw, boundingRectHeight=bh, ctrlKey=False, shiftKey=False, **kw))


def _wheel(v, key='C', notches=1.0, fx=0.5, fy=0.5, ctrl=False):
    _ev(v, key, 'wheel', fx, fy, deltaY=-1.0 if notches > 0 else 1.0, steps=1, notches=notches)
    if ctrl:
        raise NotImplementedError


def _frames(v, seconds=0.12):
    """Run animation frames for a while (real time, so the easing advances)."""
    import qtwidgets as w
    end = time.perf_counter() + seconds
    while time.perf_counter() < end and v._pv is not None:
        if w._later.get('pv-frame', [None, None])[1] is not None:
            w._later['pv-frame'][0].stop(); w._fire('pv-frame')
        time.sleep(0.01)


def _rest(v):
    """Let the frames finish, the view rest and the full drawing happen."""
    import qtwidgets as w
    for _ in range(600):
        if v._pv is None and not v._svs():
            break
        time.sleep(0.005)
        w.flush_later()
    w.flush_later()


def test_wheel_draws_real_frames_then_one_full_drawing(lcms):
    v = lcms
    view0 = tuple(v.view.value); v.calls.update(main=0, ms=0)
    pic0 = v.img_chrom.value
    for _ in range(3):
        _wheel(v, notches=1.0, fx=0.3)                       # three notches: frames, no full drawing yet
    _frames(v)
    assert v.calls == {'main': 0, 'ms': 0}
    assert tuple(v.view.value) == view0
    assert v.img_chrom.value is not pic0 and v.img_msc.qw._ov    # new pictures, with ticks / numbers painted over
    ax = v._axes['C'][0]
    assert ax.get_xlim() == pytest.approx(v._pv['xs'])       # the frame shows the eased range, really drawn
    target = v._pv['xt']; yt = dict(v._pv['yt'])
    assert target[1] - target[0] == pytest.approx((view0[1] - view0[0]) * 0.8 ** 3, rel=1e-6)
    _rest(v)
    assert v.calls == {'main': 1, 'ms': 1}                   # one full drawing of each, when the view rested
    assert tuple(v.view.value) == pytest.approx(target)
    assert v._gstate['C']['lim'] == pytest.approx(yt['C'])   # it lands where the frames went: no jump
    assert v._gstate['MC']['lim'] == pytest.approx(yt['MC'])
    assert v.img_chrom.qw._ov is None and v.img_msc.qw._ov is None
    assert v.zoom.value == -1.0                              # 'custom' in the zoom list


def test_frame_overlay_has_ticks_numbers_and_labels(lcms):
    v = lcms
    _wheel(v, notches=1.0, fx=0.5); _frames(v, 0.2)
    ov = v.img_chrom.qw._ov
    texts = [t[2] for t in ov['texts']]
    ax = v._axes['C'][0]
    lo, hi = ax.get_xlim()
    numbers = [float(t.replace('−', '-')) for t in texts if t.replace('−', '-').replace('.', '', 1).lstrip('-').isdigit()]
    assert any(lo <= n <= hi for n in numbers)               # time numbers of the new range
    assert ov['lines']                                       # tick marks
    assert any('3.00' in t or '3.0' in t for t in texts)     # the peak label at 3 min
    _rest(v)


def test_frames_are_cheap(lcms):
    v = lcms
    _wheel(v, notches=1.0); _frames(v, 0.05)
    key, img, fig = v._pv_plots()[0]
    t0 = time.perf_counter()
    for i in range(10):
        v._mo_frame(key, img, fig, (2.0 + 0.01 * i, 6.0), v._c_ylim(2.0, 6.0))
    assert (time.perf_counter() - t0) / 10 < 0.04            # ms per frame, all inclusive (full drawing: ~100 ms)
    _rest(v)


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


def test_left_drag_selects_a_range_to_zoom_into(lcms):
    v = lcms
    (x0, x1), _ = v._lims_g('C')
    _ev(v, 'C', 'mousedown', fx=0.2, button='left')
    _ev(v, 'C', 'mousemove', fx=0.35)
    _ev(v, 'C', 'mousemove', fx=0.5)
    ov = v.img_chrom.qw._ov
    assert ov and ov['rects'] and 'min' in ov['texts'][0][2]  # the band, with the range written on it
    v.calls.update(main=0, ms=0)
    _ev(v, 'C', 'mouseup', fx=0.5, button='left')
    assert v.img_chrom.qw._ov is None or not v.img_chrom.qw._ov.get('rects')
    _rest(v)
    assert v.view.value == pytest.approx((x0 + 0.2 * (x1 - x0), x0 + 0.5 * (x1 - x0)))
    assert v.calls['main'] == 1


def test_left_click_still_moves_the_cursor(lcms):
    v = lcms
    (x0, x1), _ = v._lims_g('C')
    _ev(v, 'C', 'mousedown', fx=0.25, button='left'); _ev(v, 'C', 'mouseup', fx=0.25, button='left')
    assert v.tsel.value == pytest.approx(x0 + 0.25 * (x1 - x0), abs=2 * v.dt)
    assert v._pv is None                                     # no zoom


def test_right_drag_pans(lcms):
    v = lcms
    _wheel(v, notches=3.0); _rest(v)                         # zoom in first so there is room to pan
    a, b = v.view.value
    _ev(v, 'C', 'mousedown', fx=0.5, button='right')
    _ev(v, 'C', 'mousemove', fx=0.4)                         # content follows the pointer to the left
    assert v._pv['xs'] == v._pv['xt']                        # no easing: follows the pointer
    assert v._pv['xt'][0] == pytest.approx(a + 0.1 * (b - a))
    _ev(v, 'C', 'mouseup', fx=0.4, button='right')
    _rest(v)


def test_band_zoom_on_the_mass_spectrum(lcms):
    v = lcms
    _ev(v, 'MS', 'mousedown', fx=0.1, button='left'); _ev(v, 'MS', 'mousemove', fx=0.6)
    x0, x1 = v._gstate['MS']['xl']
    _ev(v, 'MS', 'mouseup', fx=0.6, button='left')
    _rest(v)
    assert v._mss_x == pytest.approx((x0 + 0.1 * (x1 - x0), x0 + 0.6 * (x1 - x0)))


def test_other_view_changes_end_the_frames(lcms):
    v = lcms
    _wheel(v, notches=1.0); _frames(v, 0.05)
    v.set_view(float(v.ds.t[0]), float(v.ds.t[-1]))          # e.g. the zoom list or a double-click
    assert v._pv is None and v.img_chrom.qw._ov is None
    assert not v._axes['C'][0].xaxis.get_animated()          # the full drawing shows matplotlib's own axes again


def test_reset_zoom_returns_to_the_whole_run(lcms):
    v = lcms
    _wheel(v, notches=3.0, fx=0.3); _rest(v)
    v._ylim = {'C': (v.mode.value, 0.0, 5.0)}                # a y zoom too
    v.calls.update(main=0, ms=0)
    v.reset_zoom()
    _rest(v)
    assert v.view.value == pytest.approx((float(v.ds.t[0]), float(v.ds.t[-1])))
    assert not v._ylim and v.zoom.value == 0.0               # y automatic, 'whole run' in the zoom list
    assert v.calls['main'] == 1


def test_key_f_resets_the_zoom(qapp, pda_csv):
    import os
    import lc_viewer
    import viewer_core as core
    from PyQt6 import QtCore, QtGui
    win = lc_viewer.MainWindow(os.path.abspath(pda_csv))
    try:
        assert win.acts['reset'].shortcut() == QtGui.QKeySequence('F')
        core.app.set_view(2.0, 4.0, mark_custom=True)
        win.acts['reset'].trigger(); _rest(core.app)
        assert core.app.view.value == pytest.approx((float(core.app.ds.t[0]), float(core.app.ds.t[-1])))
    finally:
        core.app.close(); win.close()
        core.HOSTED = False; core.load_async = core.on_open = None


# ---- the spectra work the same way
def test_uv_spectrum_wheel_zoom_in_real_frames(lcms):
    v = lcms
    x0, x1 = v.sp_xlim
    calls = {'spec': 0}; real = v.draw_spec
    v.draw_spec = lambda: (calls.__setitem__('spec', calls['spec'] + 1), real())[1]
    _wheel(v, key='S', notches=2.0, fx=0.25)
    import qtwidgets as w
    for _ in range(5):                                       # a few frames
        time.sleep(0.02); w._later.get('sv-frame-S', [None, None])[1] and (w._later['sv-frame-S'][0].stop(), w._fire('sv-frame-S'))
    assert calls['spec'] == 0 and v.img_spec.qw._ov            # frames with painted ticks, no full drawing yet
    target = v._svs()['S']['xt']
    _rest(v)
    assert calls['spec'] == 1
    assert v.sp_xlim == pytest.approx(target)
    xp = x0 + 0.25 * (x1 - x0)
    assert target[0] + 0.25 * (target[1] - target[0]) == pytest.approx(xp)   # the wavelength under the pointer stays
    assert v.sp_x.value == pytest.approx(target)                            # the range slider follows


def test_uv_spectrum_band_zoom_and_reset(lcms):
    v = lcms
    x0, x1 = v._gstate['S']['xl']
    _ev(v, 'S', 'mousedown', fx=0.2, button='left'); _ev(v, 'S', 'mousemove', fx=0.5)
    assert 'nm' in v.img_spec.qw._ov['texts'][0][2]
    _ev(v, 'S', 'mouseup', fx=0.5, button='left'); _rest(v)
    assert v.sp_xlim == pytest.approx((x0 + 0.2 * (x1 - x0), x0 + 0.5 * (x1 - x0)))
    v.reset_zoom(); _rest(v)                                  # F: every plot back to its whole range
    assert v.sp_xlim == pytest.approx(v._xfull()) and v.sp_ylim is None
    assert v._mss_x is None


def test_right_drag_pans_the_spectrum(lcms):
    v = lcms
    _wheel(v, key='S', notches=3.0); _rest(v)
    a, b = v.sp_xlim
    _ev(v, 'S', 'mousedown', fx=0.5, button='right'); _ev(v, 'S', 'mousemove', fx=0.4)
    assert v._svs()['S']['xt'][0] == pytest.approx(a + 0.1 * (b - a))
    _ev(v, 'S', 'mouseup', fx=0.4, button='right'); _rest(v)


def test_wavelength_slider_left_of_the_chromatogram(lcms):
    v = lcms
    assert v.wl_v.qw is not None and v._ui_parts['pda'].children[0].children[0] is v.wl_v
    v.wl_v.value = 300.0
    assert v.wl_s.value == pytest.approx(300.0) and v.wl_vt.value == pytest.approx(300.0)
    v.wl_s.value = 254.0
    assert v.wl_v.value == pytest.approx(254.0)


def test_time_axes_still_line_up_with_the_wavelength_column(qapp, lcms):
    v = lcms
    qapp.processEvents()
    gx = lambda img: img.qw.mapTo(v._root.qw, img.qw.rect().topLeft()).x()
    assert gx(v.img_chrom) == gx(v.img_msc) and v.img_chrom.qw.width() == v.img_msc.qw.width()


def test_mass_spectrum_is_black_by_default(qapp):
    import viewer_core as core
    import theme
    assert core.STYLE_DEFAULT['ms_color'] == '#000000'
    theme.set('light'); assert core.panel_style('mss')['color'].lower() in ('#000000', 'black')
    theme.set('dark')
    try:
        assert core.panel_style('mss')['color'].lower() != '#000000'      # light stems on the dark theme
    finally:
        theme.set('light')
