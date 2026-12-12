"""The look: %B on the MS chromatogram, the application stylesheet in both themes, the toolbar icons, the main window's
toolbar and status bar, and labels that are never clipped."""
import os

import numpy as np
import pytest

import theme
from conftest import gauss, write_matrix_csv


@pytest.fixture
def lcms(qapp, tmp_path):
    import viewer_core as core
    t = np.linspace(0, 10, 1201); wl = np.arange(200.0, 402.0, 2.0)
    A = np.outer(gauss(t, 3.0, 0.05, 100), gauss(wl, 254, 30, 1.0) + 0.2)
    ds = core.Dataset.load(write_matrix_csv(str(tmp_path / 'lcms.csv'), t, wl, A))
    tm = np.linspace(0, 10, 600)
    ds.source._set_ms([(tm, [(np.array([150.0, 301.1]), np.array([1000, int(y)])) for y in gauss(tm, 3.02, 0.06, 1e6) + 1e4])])
    g = dict(core.STYLE['grad'])
    core.STYLE['grad'].update(source='manual', manual='0:5, 8:95', show=True, ms=True, axis=True, cursor=True)
    v = core.start(ds); v.ui()
    yield v
    v.close()
    core.STYLE['grad'].clear(); core.STYLE['grad'].update(g)


def test_ms_chromatogram_has_the_gradient_and_its_cursor_guide(lcms):
    import viewer_core as core
    v = lcms
    assert core.GRAD_DEFAULT['ms'] is True
    assert len(v.figMC.axes) == 2                                   # TIC axes + the %B axis
    assert v.figMC.axes[1].get_ylabel() == '%B'
    arts = v._gcur_artists('MC')
    assert arts, 'no %B guide on the MS chromatogram'
    v.ms_t.value = 4.0
    v.blit('MC', v.figMC, [v.cur_ms], v.img_msc, 4.0)
    txt = [a for a in arts if hasattr(a, 'get_text')][0]
    assert txt.get_text() == '50.0%' and txt.get_visible()          # 5 -> 95 %B over 8 min: 50 % at 4 min
    core.STYLE['grad']['ms'] = False                                # the option still turns it off
    v.draw_ms_chrom()
    assert len(v.figMC.axes) == 1 and not v._gcur_artists('MC')
    core.STYLE['grad']['ms'] = True


@pytest.mark.parametrize('name', ['light', 'dark'])
def test_stylesheet_builds_with_its_images(qapp, name):
    theme.set(name)
    try:
        css = theme.stylesheet('#8C2155')
        for key in ('window', 'card', 'border', 'sel'):
            assert theme.T[key] in css
        paths = [p for p in css.split('url(')[1:]]
        assert paths
        for p in paths:
            f = p.split(')')[0]
            assert os.path.isfile(f) and os.path.isfile(f.replace('.png', '@2x.png')), f
    finally:
        theme.set('light')


def test_icons_render(qapp):
    import icons
    for name in icons._DRAW:
        ic = icons.icon(name)
        assert not ic.isNull() and not ic.pixmap(18, 18).isNull(), name
    for name in ('folder', 'parent', 'data'):
        assert not icons.list_icon(name).isNull(), name


def test_file_list_rows_get_icons(qapp):
    import qtwidgets as w
    s = w.Select(options=[])
    s.icon_for = lambda v: None if v == 'plain' else __import__('icons').list_icon('folder' if v == 'dir' else 'data')
    s.options = [('a folder', 'dir'), ('a file', 'file'), ('no icon', 'plain')]
    got = [not s._lw.item(i).icon().isNull() for i in range(3)]
    assert got == [True, True, False]


def test_labels_are_never_clipped(qapp):
    import qtwidgets as w
    f = w.BoundedFloatText(value=1, description='A rather long field description (in)', layout=w.Layout(width='215px'),
                           style={'description_width': '135px'})
    need = f._lab.fontMetrics().horizontalAdvance(f.description)
    assert f._lab.minimumWidth() >= need
    short = w.BoundedFloatText(value=1, description='Width', style={'description_width': '135px'})
    assert short._lab.minimumWidth() == 135                         # short labels keep the layout's column width


def test_main_window_toolbar_status_bar_and_header(qapp, pda_csv):
    import diakris
    import viewer_core as core
    win = diakris.MainWindow(os.path.abspath(pda_csv))
    try:
        tb = win.toolbar
        texts = [a.text() for a in tb.actions() if a.text()]
        for want in ('&Open data file…', '&Export CSV', '&Save figures'):
            assert want in texts
        assert all(not win.acts[k].icon().isNull() for k in ('open', 'export', 'figures', 'advisor', 'theme'))
        v = core.app
        v.tsel.value = 3.0
        assert win.st_fields['time'].text() == 't = 3.000 min'
        assert 'PDA' in win.st_fields['file'].text()
        head_tools = v._ui_parts['top'][0].children[1]
        assert not head_tools.children                              # file buttons live in the toolbar here
        v.msg.value = "<span class='pda-err'>Something went wrong</span>"
        assert 'Something went wrong' in win.st_msg.text()
        labels = lambda: [tb.widgetForAction(win.acts[k]).text() for k in ('open', 'advisor')]
        assert labels() == ['Open', 'Pythia']
        was_dark = theme.is_dark()
        win.toggle_theme()
        assert theme.is_dark() != was_dark
        assert labels() == ['Open', 'Pythia']               # short toolbar labels survive a theme switch
        win.toggle_theme()
    finally:
        core.app.close(); win.close()
        core.HOSTED = False; core.load_async = core.on_open = None


def test_window_opens_blank_then_loads_a_file(qapp, pda_csv, monkeypatch):
    import diakris, viewer_core as core
    monkeypatch.setattr(core, 'app', None)
    asked = []
    monkeypatch.setattr(diakris, 'pick_file', lambda *a, **k: asked.append(1) or '')
    win = diakris.MainWindow()                                        # no file: start page, no dialog
    try:
        assert not asked and core.app is None and not win.acts['export'].isEnabled() and win.acts['open'].isEnabled()
        win.open_path(pda_csv)
        assert core.app is not None and win.acts['export'].isEnabled() and 'run1' in win.windowTitle()
    finally:
        if core.app is not None:
            core.app.close()
        win.close()


def test_unreadable_first_file_keeps_the_start_page(qapp, tmp_path, monkeypatch):
    import diakris, viewer_core as core
    from PyQt6 import QtWidgets
    monkeypatch.setattr(core, 'app', None)
    monkeypatch.setattr(QtWidgets.QMessageBox, 'critical', lambda *a, **k: None)
    bad = tmp_path / 'bad.csv'; bad.write_text('nothing\n', encoding='utf-8')
    win = diakris.MainWindow(str(bad))
    try:
        assert core.app is None and not win.acts['export'].isEnabled()
    finally:
        win.close()


def test_peak_table_sorts_and_a_row_click_goes_to_the_peak(qapp, tmp_path):
    import numpy as np
    from PyQt6 import QtCore
    import viewer_core as core
    from conftest import gauss, write_matrix_csv
    t = np.linspace(0, 10, 1201); wl = np.arange(200.0, 402.0, 2.0)
    A = np.outer(gauss(t, 3.0, 0.05, 50) + gauss(t, 6.0, 0.05, 100), gauss(wl, 254, 30, 1.0) + 0.2)
    v = core.start(core.Dataset.load(write_matrix_csv(str(tmp_path / 'r.csv'), t, wl, A))); v.ui()
    try:
        tb = v.table_box._t
        cols = [tb.horizontalHeaderItem(i).text() for i in range(tb.columnCount())]
        h = cols.index('height'); rt = cols.index('RT (min)')
        tb.sortItems(h, QtCore.Qt.SortOrder.DescendingOrder)
        assert float(tb.item(0, rt).text()) == pytest.approx(6.0, abs=0.02)        # the tallest peak first
        tb.cellClicked.emit(1, 0)
        assert v.tsel.value == pytest.approx(3.0, abs=0.02)                         # the row's peak, not row 1 of the data
        v.refresh()
        assert tb.horizontalHeader().sortIndicatorSection() == h                    # the sort survives a recompute
    finally:
        v.close()


def test_command_palette_finds_commands_and_tabs(qapp):
    import palette
    ran = []
    entries = [('Export CSV', 'File   Ctrl+E', lambda: ran.append('export')),
               ('Save figures', 'File   Ctrl+S', lambda: ran.append('figures')),
               ('Baseline tab', 'Trace settings', lambda: ran.append('baseline'))]
    assert [e[0] for e in palette.matches(entries, 'base')] == ['Baseline tab']
    assert [e[0] for e in palette.matches(entries, 'sav fig')] == ['Save figures']
    assert len(palette.matches(entries, '')) == 3
    dlg = palette.CommandPalette(None, entries)
    dlg.edit.setText('export'); dlg._run()
    qapp.processEvents()
    assert ran == ['export']


def test_clicking_a_recent_run_opens_it_without_crashing(qapp, tmp_path, monkeypatch):
    """Opening replaces the start page; it must happen after the click, not inside it (Qt crashed finishing the click
    on the deleted list)."""
    import numpy as np
    from PyQt6 import QtCore, QtTest, QtWidgets
    import diakris
    from conftest import gauss, write_matrix_csv
    t = np.linspace(0, 10, 601); wl = np.arange(200.0, 302.0, 2.0)
    f = write_matrix_csv(str(tmp_path / 'run.csv'), t, wl, np.outer(gauss(t, 4.0, 0.1, 50), np.ones(len(wl))))
    monkeypatch.setattr(diakris, 'recent_files', lambda: [f])
    monkeypatch.setattr('sys.argv', ['diakris'])                               # not pytest's own arguments
    opened = []
    win = diakris.MainWindow()
    monkeypatch.setattr(win, 'open_path', lambda p: opened.append(p))
    win.show_start(); win.show(); QtTest.QTest.qWaitForWindowExposed(win)
    try:
        tree = win.findChild(QtWidgets.QTreeWidget, 'pdaRecent')
        it = tree.topLevelItem(0)
        tree.itemClicked.emit(it, 0); tree.itemActivated.emit(it, 0)            # a double click sends both
        assert opened == []                                                      # not inside the click
        QtTest.QTest.qWait(150)
        assert opened == [f]                                                     # once, just after it
    finally:
        win.close()
