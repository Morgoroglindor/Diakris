"""
theme.py - light / dark colours shared by the LC viewer and the method advisor.

    theme.T            current colours (a dict that is updated in place when the theme changes)
    theme.set('dark')  switch; theme.listeners are called by theme.apply() afterwards
    theme.make_app()   QApplication with the saved theme (Light, Dark or Follow system)

The choice is kept per user (QSettings: the registry on Windows).
"""
import os
import sys

# light / midlight / mid / dark / shadow: the bevel and frame shades Qt's Fusion style draws tab panes, frames, scroll bars
# and spin-box arrows with (left unset they keep Qt's light defaults, which show as pale lines and slabs on the dark theme).
# accent_fg: the accent as text / marks on the background; grad: the %B curve; btn_off: a disabled coloured button.
LIGHT = dict(name='light', window='#F6F5F8', base='#FFFFFF', alt='#F4F3F6', text='#222222', button='#ECEAF0',
             muted='#6B6F78', rule='#D8D4DD', err='#B3261E', groove='#D8D4DD', tip='#FFFFE0', disabled='#9A9AA2',
             light='#FFFFFF', midlight='#F3F1F5', mid='#B9B5C0', dark='#9E9AA6', shadow='#6E6A75',
             fig_bg='white', fig_fg='black', fig_grid='0.88', ink='#222222', link='#8C2155',
             accent_fg='#8C2155', grad='#2E7D32', btn_off='#C9C6CE', btn_off_text='#F4F3F6')
DARK = dict(name='dark', window='#1F2026', base='#15161B', alt='#272932', text='#E6E6EA', button='#2F313A',
            muted='#A0A6B1', rule='#3B3E49', err='#FF8A80', groove='#3B3E49', tip='#2F313A', disabled='#6E727C',
            light='#3D404B', midlight='#34363F', mid='#24262D', dark='#111216', shadow='#000000',
            fig_bg='#17181D', fig_fg='#E6E6EA', fig_grid='0.22', ink='#F2F2F4', link='#E58FB5',
            accent_fg='#E58FB5', grad='#66BB6A', btn_off='#3B3E49', btn_off_text='#7C808B')

T = dict(LIGHT)
listeners = []                                             # callables run after a theme change


def set(name):
    T.clear()
    T.update(DARK if name == 'dark' else LIGHT)


def is_dark():
    return T['name'] == 'dark'


def mpl_rc():
    """Matplotlib rc settings that turn plots dark (an empty-effect set for the light theme)."""
    return {'figure.facecolor': T['fig_bg'], 'axes.facecolor': T['fig_bg'], 'savefig.facecolor': T['fig_bg'],
            'text.color': T['fig_fg'], 'axes.edgecolor': T['fig_fg'], 'axes.labelcolor': T['fig_fg'],
            'xtick.color': T['fig_fg'], 'ytick.color': T['fig_fg'], 'grid.color': T['fig_grid'],
            'legend.labelcolor': T['fig_fg']}


def lighten_ink(ink):
    """A very dark 'ink' (live trace colour) is replaced by the theme's light ink in the dark theme."""
    if not is_dark():
        return ink
    from matplotlib import colors
    r, g, b = colors.to_rgb(ink)
    return T['ink'] if 0.299 * r + 0.587 * g + 0.114 * b < 0.35 else ink


# ------------------------------------------------------------------------------------------------ Qt side
def settings():
    """The per-user settings of both programs (theme, window positions, recent files): the registry on Windows.
    LCV_SETTINGS_FILE=path.ini keeps them in that file instead (the tests use it to stay off the real settings)."""
    from PyQt6.QtCore import QSettings
    ini = os.environ.get('LCV_SETTINGS_FILE')
    return QSettings(ini, QSettings.Format.IniFormat) if ini else QSettings('LCViewer', 'LCViewer')


def load_pref():
    v = settings().value('theme', 'system')
    return v if v in ('light', 'dark', 'system') else 'system'


def save_pref(v):
    settings().setValue('theme', v)


def restore_geometry(window, key):
    """Put a top-level window back where it was last closed (size, position, maximised); False the first time."""
    g = settings().value(f'geometry/{key}')
    return bool(g) and window.restoreGeometry(g)


def save_geometry(window, key):
    settings().setValue(f'geometry/{key}', window.saveGeometry())


def resolve(pref, app):
    if pref in ('light', 'dark'):
        return pref
    try:                                                   # Qt 6.5+: the operating system's setting
        from PyQt6.QtCore import Qt
        return 'dark' if app.styleHints().colorScheme() == Qt.ColorScheme.Dark else 'light'
    except Exception:
        return 'light'


def palette(accent='#8C2155'):
    """A complete palette for the current theme: every role Fusion paints with, in every colour group."""
    from PyQt6.QtGui import QColor, QPalette
    p = QPalette()
    R, G = QPalette.ColorRole, QPalette.ColorGroup
    for role, key in ((R.Window, 'window'), (R.WindowText, 'text'), (R.Base, 'base'), (R.AlternateBase, 'alt'),
                      (R.Text, 'text'), (R.Button, 'button'), (R.ButtonText, 'text'), (R.ToolTipBase, 'tip'),
                      (R.ToolTipText, 'text'), (R.PlaceholderText, 'disabled'), (R.Link, 'link'), (R.LinkVisited, 'link'),
                      (R.Light, 'light'), (R.Midlight, 'midlight'), (R.Mid, 'mid'), (R.Dark, 'dark'), (R.Shadow, 'shadow'),
                      (R.BrightText, 'err')):
        p.setColor(role, QColor(T[key]))
    for role in (R.Highlight, getattr(R, 'Accent', None)):     # Accent: Qt 6.6+
        if role is not None:
            p.setColor(role, QColor(accent))
    p.setColor(R.HighlightedText, QColor('#FFFFFF'))
    for role in (R.Text, R.ButtonText, R.WindowText):
        p.setColor(G.Disabled, role, QColor(T['disabled']))
    p.setColor(G.Disabled, R.Base, QColor(T['window']))
    p.setColor(G.Disabled, R.Button, QColor(T['window']))
    p.setColor(G.Disabled, R.Highlight, QColor(T['mid']))
    return p


_applying = False
current_pref = 'system'                                    # what apply() last applied (not necessarily what is saved)


def apply(app, pref=None, accent='#8C2155', notify=True):
    """Apply 'light' / 'dark' / 'system' to the application palette (and tell the open windows)."""
    global _applying, current_pref
    if _applying:                                          # setColorScheme below re-enters through colorSchemeChanged
        return
    _applying = True
    try:
        pref = current_pref = pref or load_pref()
        _set_scheme(app, pref)
        set(resolve(pref, app))
        app.setPalette(palette(accent))
        # Fusion paints tab pages in a brightened button colour: a pale slab on the dark theme. Use the panel colour.
        app.setStyleSheet(f"QTabWidget::pane{{background:{T['alt']};border:1px solid {T['rule']};top:-1px;}}")
        if notify:
            for fn in list(listeners):
                try:
                    fn()
                except RuntimeError:                       # a window that no longer exists
                    pass
    finally:
        _applying = False


def _set_scheme(app, pref):
    """Tell Qt which scheme the program uses (Qt 6.8+): on Windows this makes the title bar and the native menus
    and dialogs dark or light along with the window; 'system' hands the choice back to the operating system."""
    try:
        from PyQt6.QtCore import Qt
        hints = app.styleHints()
        want = {'light': Qt.ColorScheme.Light, 'dark': Qt.ColorScheme.Dark}.get(pref, Qt.ColorScheme.Unknown)
        if hasattr(hints, 'setColorScheme'):
            hints.setColorScheme(want)
    except (ImportError, AttributeError):
        pass


def resource(name):
    """Path of a data file shipped with the program (next to the sources, or inside the frozen bundle)."""
    for base in (getattr(sys, '_MEIPASS', None), os.path.dirname(os.path.abspath(sys.executable if getattr(sys, 'frozen', False) else __file__))):
        if base and os.path.isfile(os.path.join(base, name)):
            return os.path.join(base, name)
    return None


def make_app(argv, name, accent='#8C2155'):
    from PyQt6 import QtGui, QtWidgets
    app = QtWidgets.QApplication(argv)
    app.setApplicationName(name)
    app.setStyle('Fusion')                                 # same look everywhere
    apply(app, accent=accent, notify=False)
    try:                                                   # follow the operating system when 'system' is chosen
        from PyQt6.QtCore import QTimer
        # Only when following the system: the signal also fires when apply() itself picks light or dark (the saved
        # choice may lag behind). Deferred: Qt resets the palette for the new system scheme after this signal.
        app.styleHints().colorSchemeChanged.connect(
            lambda _s: current_pref == 'system' and QTimer.singleShot(
                0, lambda: current_pref == 'system' and apply(app, 'system', accent=accent)))
    except AttributeError:                                 # Qt before 6.5: no system scheme to follow
        pass
    ico = resource('lcviewer.ico')
    if ico:
        app.setWindowIcon(QtGui.QIcon(ico))
    return app


def add_menu(window, menubar_menu, on_change=None):
    """Adds Theme > Light / Dark / Follow system to a menu; returns the actions."""
    from PyQt6.QtGui import QAction, QActionGroup
    sub = menubar_menu.addMenu('&Theme')
    grp = QActionGroup(window); grp.setExclusive(True)
    cur = load_pref()
    for label, key in (('&Light', 'light'), ('&Dark', 'dark'), ('&Follow system', 'system')):
        a = QAction(label, window, checkable=True); a.setChecked(key == cur); grp.addAction(a); sub.addAction(a)
        a.triggered.connect(lambda _c=False, k=key: (save_pref(k), apply(window_app(window), k), on_change and on_change()))
    return sub


def window_app(window):
    from PyQt6.QtWidgets import QApplication
    return QApplication.instance()
