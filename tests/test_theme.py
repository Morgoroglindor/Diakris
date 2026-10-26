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


def test_switch_at_run_time_recolours_viewer_widgets(qapp, pda_csv, light_after):
    import viewer_core as core
    import qtwidgets as w
    theme.apply(qapp, 'light')
    v = core.start(pda_csv); v.ui()
    theme.listeners.append(core.refresh_theme)
    try:
        nav, scroll = v._ui_parts['nav'], v._ui_parts['table']                      # this viewer's (not an old one's)
        assert 'pda-nav' in nav._classes and 'pda-scroll' in scroll._classes
        assert theme.LIGHT['alt'] in nav._inner.styleSheet()
        theme.apply(qapp, 'dark')
        assert theme.DARK['alt'] in nav._inner.styleSheet()
        assert theme.DARK['base'] in scroll.qw.styleSheet()
        assert theme.DARK['muted'] in v.status.qw.text() or theme.DARK['muted'] in v.head_html.qw.text()
        assert qapp.palette().window().color().name().lower() == theme.DARK['window'].lower()
        assert v.figC.get_facecolor()[:3] != (1.0, 1.0, 1.0)              # the plots went dark too
        theme.apply(qapp, 'light')
        assert theme.LIGHT['alt'] in nav._inner.styleSheet()
        assert theme.LIGHT['muted'] in v.head_html.qw.text()
    finally:
        theme.listeners.remove(core.refresh_theme)
        v.close()


def test_primary_buttons_follow_theme(qapp, light_after):
    import qtwidgets as w
    b = w.Button('Go'); b.add_class('pda-primary')
    theme.apply(qapp, 'light'); w.refresh_theme()
    assert theme.LIGHT['btn_off'] in b.qw.styleSheet()
    theme.apply(qapp, 'dark'); w.refresh_theme()
    assert theme.DARK['btn_off'] in b.qw.styleSheet()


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
    import lc_viewer
    theme.settings().remove('recent')
    for i in range(10):
        lc_viewer.add_recent(str(tmp_path / f'f{i}.lcd'))
    lc_viewer.add_recent(str(tmp_path / 'f5.lcd'))
    r = lc_viewer.recent_files()
    assert len(r) == lc_viewer.RECENT_MAX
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
