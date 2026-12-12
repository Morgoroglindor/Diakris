"""
palette.py - the command palette (Ctrl+K): type a few letters of any command or tab, Enter runs it.

    palette.CommandPalette(parent, entries).exec()      entries: [(label, detail, callable), ...]

Matching: every word typed must appear in the label or its detail (in any order, case ignored); the commands whose
label starts with what was typed come first.
"""
from PyQt6 import QtCore, QtGui, QtWidgets
from PyQt6.QtCore import Qt


def matches(entries, text):
    """The entries for the typed text, best first."""
    words = text.lower().split()
    if not words:
        return list(entries)
    out = []
    for e in entries:
        hay = (e[0] + ' ' + (e[1] or '')).lower()
        if all(w in hay for w in words):
            label = e[0].lower()
            rank = (0 if label.startswith(text.lower().strip()) else 1 if words[0] in label.split() else 2)
            out.append((rank, e))
    return [e for _, e in sorted(out, key=lambda x: x[0])]


class CommandPalette(QtWidgets.QDialog):
    def __init__(self, parent, entries):
        super().__init__(parent, Qt.WindowType.Popup | Qt.WindowType.FramelessWindowHint)
        self.setObjectName('pdaPalette')
        self.entries = list(entries); self.shown = []
        v = QtWidgets.QVBoxLayout(self); v.setContentsMargins(8, 8, 8, 8); v.setSpacing(6)
        self.edit = QtWidgets.QLineEdit(); self.edit.setPlaceholderText('Type a command or a tab, e.g. export, baseline, Pythia')
        self.edit.setAccessibleName('Command')
        self.list = QtWidgets.QListWidget(); self.list.setAccessibleName('Matching commands')
        self.list.setUniformItemSizes(True)
        v.addWidget(self.edit); v.addWidget(self.list)
        self.edit.textChanged.connect(self._fill)
        self.edit.installEventFilter(self)
        self.list.itemActivated.connect(lambda _it: self._run())
        self._fill('')
        if parent is not None:                               # centred near the top of the window, like an editor's palette
            w = min(640, parent.width() - 80)
            self.resize(w, 380)
            g = parent.geometry()
            self.move(g.x() + (g.width() - w) // 2, g.y() + 90)

    def _fill(self, text):
        self.list.clear()
        self.shown = matches(self.entries, text)
        for label, detail, _fn in self.shown:
            it = QtWidgets.QListWidgetItem(label + (f'    {detail}' if detail else ''))
            self.list.addItem(it)
        if self.shown:
            self.list.setCurrentRow(0)

    def eventFilter(self, obj, e):
        if obj is self.edit and e.type() == QtCore.QEvent.Type.KeyPress:
            k = e.key()
            if k in (Qt.Key.Key_Down, Qt.Key.Key_Up):
                r = self.list.currentRow() + (1 if k == Qt.Key.Key_Down else -1)
                self.list.setCurrentRow(max(0, min(r, self.list.count() - 1)))
                return True
            if k in (Qt.Key.Key_Return, Qt.Key.Key_Enter):
                self._run(); return True
            if k == Qt.Key.Key_Escape:
                self.reject(); return True
        return super().eventFilter(obj, e)

    def _run(self):
        r = self.list.currentRow()
        if 0 <= r < len(self.shown):
            fn = self.shown[r][2]
            self.accept()
            QtCore.QTimer.singleShot(0, fn)                  # after the palette has closed


def menu_entries(menubar):
    """(label, 'Menu > ... shortcut', action.trigger) for every enabled command in a menu bar."""
    out = []

    def walk(menu, path):
        for a in menu.actions():
            if a.isSeparator() or not a.isVisible():
                continue
            if a.menu() is not None:
                walk(a.menu(), path + [a.text().replace('&', '')])
                continue
            if not a.isEnabled() or not a.text():
                continue
            sc = a.shortcut().toString(QtGui.QKeySequence.SequenceFormat.NativeText)
            label = a.text().replace('&', '').rstrip('…').rstrip('.').strip()
            out.append((label, ' > '.join(path) + (f'   {sc}' if sc else ''), a.trigger))
    for a in menubar.actions():
        if a.menu() is not None:
            walk(a.menu(), [a.text().replace('&', '')])
    return out
