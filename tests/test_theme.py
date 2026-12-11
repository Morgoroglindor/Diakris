"""Light / dark theme: the palette is complete, and a switch at run time recolours everything that has its own colours
(the bug was: panels, the peaks table frame and coloured labels kept the colours of the theme the program started in)."""
import pytest

import theme


@pytest.fixture
def light_after(qapp):
    yield
    theme.apply(qapp, 'light')


@pytest.mark.parametrize('name', ['light', 'dark'])
def test_palette_sets_every_frame_shade(qapp, name):
    from PyQt6.QtGui import QPalette
    theme.set(name)
    try:
        p = theme.palette()
        R = QPalette.ColorRole
        for role, key in ((R.Window, 'window'), (R.Base, 'base'), (R.Button, 'button'), (R.Light, 'light'),
                          (R.Midlight, 'midlight'), (R.Mid, 'mid'), (R.Dark, 'dark'), (R.Shadow, 'shadow')):
            assert p.color(role).name().lower() == theme.T[key].lower(), role
    finally:
        theme.set('light')


def _hosted(qapp, viewer):
    """The viewer in a window that carries the stylesheet, as in the program."""
    from PyQt6 import QtWidgets
    win = QtWidgets.QMainWindow(); theme.register_window(win)
    win.setCentralWidget(viewer.ui().qw); win.resize(1300, 900); win.show(); qapp.processEvents()
    return win


def _bg(widget):
    """Rendered background colour just inside the widget's left edge (inside a 1 px border)."""
    return widget.grab().toImage().pixelColor(3, widget.height() // 2).name().lower()


def test_switch_at_run_time_recolours_viewer_widgets(qapp, pda_csv, light_after):
    import viewer_core as core
    theme.apply(qapp, 'light')
    v = core.start(pda_csv); win = _hosted(qapp, v)
    theme.listeners.append(core.refresh_theme)
    try:
        nav = v._ui_parts['nav']                                                    # this viewer's (not an old one's)
        assert nav._inner.objectName() == 'pdaNav'
        assert v.table_box._t.window() is win                                       # the peak table lives in the window
        assert _bg(nav._inner) == theme.LIGHT['alt'].lower()
        theme.apply(qapp, 'dark'); qapp.processEvents()
        assert _bg(nav._inner) == theme.DARK['alt'].lower()                       # what you see, not just a setting
        assert theme.DARK['base'] in win.styleSheet()
        assert theme.DARK['muted'] in v.head_html.qw.text()
        assert qapp.palette().window().color().name().lower() == theme.DARK['window'].lower()
        assert v.figC.get_facecolor()[:3] != (1.0, 1.0, 1.0)              # the plots went dark too
        theme.apply(qapp, 'light'); qapp.processEvents()
        assert _bg(nav._inner) == theme.LIGHT['alt'].lower()
        assert theme.LIGHT['muted'] in v.head_html.qw.text()
    finally:
        theme.listeners.remove(core.refresh_theme)
        v.close(); win.close()


def test_theme_switch_is_quick(qapp, pda_csv, light_after):
    """The stylesheet lives on the windows: a switch re-styles one window's widgets once (an application-wide stylesheet
    re-styled every widget several times over and took seconds)."""
    import time
    import viewer_core as core
    v = core.start(pda_csv); win = _hosted(qapp, v)
    try:
        assert not qapp.styleSheet()
        t0 = time.perf_counter(); theme.apply(qapp, 'dark'); qapp.processEvents()
        assert time.perf_counter() - t0 < 1.5
    finally:
        v.close(); win.close()


def test_primary_buttons_follow_theme(qapp, light_after):
    import qtwidgets as w
    from PyQt6 import QtWidgets
    b = w.Button('Go'); b.add_class('pda-primary'); b.disabled = True
    assert b.qw.property('pdaPrimary') is True
    win = QtWidgets.QWidget(); theme.register_window(win)
    lay = QtWidgets.QVBoxLayout(win); lay.addWidget(b.qw); win.resize(120, 60); win.show(); qapp.processEvents()
    for name in ('light', 'dark'):
        theme.apply(qapp, name); qapp.processEvents()
        assert _bg(b.qw) == theme.T['btn_off'].lower()                             # disabled accent button, themed
    win.close()


def test_save_figures_in_light_keeps_dark_gui(qapp, pda_csv, tmp_path, light_after):
    import viewer_core as core
    theme.apply(qapp, 'dark')
    v = core.start(pda_csv); v.ui()
    try:
        v.sv_dir.value = str(tmp_path); v.sv_what.value = ('chrom',); v.sv_fmt.value = 'png'
        v.save_figures()
        assert theme.is_dark()                                          # back to dark after writing light figures
        assert list(tmp_path.glob('*.png'))
        from PIL import Image
        img = Image.open(next(tmp_path.glob('*.png'))).convert('RGB')
        assert img.getpixel((2, 2)) == (255, 255, 255)                  # the saved figure itself is light
    finally:
        v.close()


def test_settings_stay_out_of_the_registry():
    import os
    s = theme.settings()
    assert os.path.normcase(os.path.normpath(s.fileName())) == os.path.normcase(os.environ['LCV_SETTINGS_FILE'])


def test_recent_files_newest_first_without_duplicates(qapp, tmp_path):
    import diakris
    theme.settings().remove('recent')
    for i in range(10):
        diakris.add_recent(str(tmp_path / f'f{i}.lcd'))
    diakris.add_recent(str(tmp_path / 'f5.lcd'))
    r = diakris.recent_files()
    assert len(r) == diakris.RECENT_MAX
    assert r[0].endswith('f5.lcd') and r[1].endswith('f9.lcd')
    assert len({p.lower() for p in r}) == len(r)


def test_window_geometry_round_trip(qapp):
    from PyQt6 import QtWidgets
    a = QtWidgets.QMainWindow(); a.setGeometry(120, 130, 800, 600)
    theme.save_geometry(a, 'test')
    b = QtWidgets.QMainWindow()
    assert theme.restore_geometry(b, 'test')
    assert abs(b.width() - 800) <= 4 and abs(b.height() - 600) <= 4      # the platform may add / take a frame pixel
    assert not theme.restore_geometry(QtWidgets.QMainWindow(), 'never-saved')


def test_first_start_copies_the_lc_viewer_folder(tmp_path, monkeypatch):
    """Diakris was LC viewer: %APPDATA%\LCViewer (style, compound library) is copied once, without the old logs."""
    import applog
    old, new = tmp_path / 'LCViewer', tmp_path / 'Diakris'
    old.mkdir(); (old / 'pda_style.json').write_text('{}'); (old / 'compound_library.json').write_text('[]')
    (old / 'lcviewer.log').write_text('old log')
    monkeypatch.setattr(applog, 'OLD_DIR', str(old)); monkeypatch.setattr(applog, 'LOG_DIR', str(new))
    applog._take_over_old_folder()
    assert sorted(p.name for p in new.iterdir()) == ['compound_library.json', 'pda_style.json']
    (new / 'pda_style.json').write_text('{"changed": 1}')
    applog._take_over_old_folder()                                   # only once: later starts leave Diakris alone
    assert (new / 'pda_style.json').read_text() == '{"changed": 1}'
