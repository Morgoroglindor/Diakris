"""
theme.py - light / dark colours shared by the LC viewer and the method advisor.

    theme.T            current colours (a dict that is updated in place when the theme changes)
    theme.set('dark')  switch; theme.listeners are called by theme.apply() afterwards
    theme.make_app()   QApplication with the saved theme (Light, Dark or Follow system)

The choice is kept per user (QSettings: the registry on Windows).
"""
import os
import sys

LIGHT = dict(name='light', window='#F6F5F8', base='#FFFFFF', alt='#F4F3F6', text='#222222', button='#ECEAF0',
             muted='#6B6F78', rule='#D8D4DD', err='#B3261E', groove='#D8D4DD', tip='#FFFFE0', disabled='#9A9AA2',
             fig_bg='white', fig_fg='black', fig_grid='0.88', ink='#222222', link='#8C2155')
DARK = dict(name='dark', window='#1F2026', base='#15161B', alt='#272932', text='#E6E6EA', button='#2F313A',
            muted='#A0A6B1', rule='#3B3E49', err='#FF8A80', groove='#3B3E49', tip='#2F313A', disabled='#6E727C',
            fig_bg='#17181D', fig_fg='#E6E6EA', fig_grid='0.22', ink='#F2F2F4', link='#E58FB5')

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
def load_pref():
    from PyQt6.QtCore import QSettings
    v = QSettings('LCViewer', 'LCViewer').value('theme', 'system')
    return v if v in ('light', 'dark', 'system') else 'system'


def save_pref(v):
    from PyQt6.QtCore import QSettings
    QSettings('LCViewer', 'LCViewer').setValue('theme', v)


def resolve(pref, app):
    if pref in ('light', 'dark'):
        return pref
    try:                                                   # Qt 6.5+: the operating system's setting
        from PyQt6.QtCore import Qt
        return 'dark' if app.styleHints().colorScheme() == Qt.ColorScheme.Dark else 'light'
    except Exception:
        return 'light'


def palette(accent='#8C2155'):
    from PyQt6.QtGui import QColor, QPalette
    p = QPalette()
    R, G = QPalette.ColorRole, QPalette.ColorGroup
    for role, key in ((R.Window, 'window'), (R.WindowText, 'text'), (R.Base, 'base'), (R.AlternateBase, 'alt'),
                      (R.Text, 'text'), (R.Button, 'button'), (R.ButtonText, 'text'), (R.ToolTipBase, 'tip'),
                      (R.ToolTipText, 'text'), (R.PlaceholderText, 'disabled'), (R.Link, 'link')):
        p.setColor(role, QColor(T[key]))
    p.setColor(R.Highlight, QColor(accent)); p.setColor(R.HighlightedText, QColor('#FFFFFF'))
    for role in (R.Text, R.ButtonText, R.WindowText):
        p.setColor(G.Disabled, role, QColor(T['disabled']))
    return p


def apply(app, pref=None, accent='#8C2155', notify=True):
    """Apply 'light' / 'dark' / 'system' to the application palette (and tell the open windows)."""
    pref = pref or load_pref()
    set(resolve(pref, app))
    app.setPalette(palette(accent))
    if notify:
        for fn in list(listeners):
            try:
                fn()
            except RuntimeError:                           # a window that no longer exists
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
        app.styleHints().colorSchemeChanged.connect(lambda _s: load_pref() == 'system' and apply(app, accent=accent))
    except Exception:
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
