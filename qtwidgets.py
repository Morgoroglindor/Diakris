"""
qtwidgets.py - a small PyQt6 re-implementation of the part of `ipywidgets` that the LC viewer notebook (now Diakris) uses.

The viewer logic (viewer_core.py) was written against ipywidgets (`w.FloatSlider`, `w.Dropdown`, `.observe(...)`,
`.value`, ...). This module offers the same names and behaviour on top of native Qt widgets, so the program can run
as a normal desktop window (and be frozen into an .exe) without Jupyter.

Only what the viewer needs is implemented: it is not a general ipywidgets replacement.
"""
import contextlib
import math
import re
import sys
import weakref

from PyQt6 import QtCore, QtGui, QtWidgets
from PyQt6.QtCore import Qt, QSize, QRect, QPoint, pyqtSignal
from PyQt6.QtWidgets import QSizePolicy

import theme

ACCENT = '#8C2155'
_accent_users = weakref.WeakSet()
_themed = weakref.WeakSet()                               # widgets whose colours depend on the light/dark theme
_UNSET = object()
_QUIET = 0


@contextlib.contextmanager
def quiet():
    """No change notifications / clicks while widgets are being torn down (Qt emits signals as children go)."""
    global _QUIET
    _QUIET += 1
    try:
        yield
    finally:
        _QUIET -= 1

_AL = Qt.AlignmentFlag
_POL = QSizePolicy.Policy


def set_accent(color):
    """Accent colour of primary buttons / slider handles (the viewer's 'Cursor / accent' style colour)."""
    global ACCENT
    ACCENT = color
    theme.set_accent(color)                                # check boxes, focus rings and selected tabs use it too
    for wd in list(_accent_users):
        try:
            wd._restyle()
        except RuntimeError:
            pass


def style_role(q, name):
    """Give a Qt widget a role the application stylesheet (theme.stylesheet) styles, e.g. 'pdaPrimary' for a coloured
    button. Colours then come with the theme: no stylesheet of its own, so a theme switch stays cheap."""
    q.setProperty(name, True)
    if q.isVisible():                                      # already styled: apply the new rule now
        q.style().unpolish(q); q.style().polish(q)


def refresh_theme():
    """Re-render what draws its own theme colours (rich-text labels, the range sliders). Call after every theme change
    (viewer_core.refresh_theme does); everything else follows the application stylesheet."""
    for wd in list(_themed):
        try:
            wd._retheme()
        except RuntimeError:
            pass


_later = {}


def call_later(key, ms, fn):
    """Run fn once, ms milliseconds from now; a new call with the same key replaces the pending one (coalescing)."""
    ent = _later.get(key)
    if ent is None:
        tm = QtCore.QTimer(); tm.setSingleShot(True); ent = _later[key] = [tm, None]
        tm.timeout.connect(lambda k=key: _fire(k))
    ent[1] = fn
    ent[0].start(ms)


def _fire(key):
    ent = _later.get(key)
    if ent and ent[1] is not None:
        fn, ent[1] = ent[1], None
        fn()


def flush_later():
    """Run every pending call_later now (before saving / exporting, and in tests)."""
    for key, ent in list(_later.items()):
        if ent[1] is not None:
            ent[0].stop(); _fire(key)


def cancel_later():
    for ent in _later.values():
        ent[0].stop(); ent[1] = None


def process_events():
    QtWidgets.QApplication.processEvents()


# ------------------------------------------------------------------------------------------------ helpers
def _px(v):
    if isinstance(v, (int, float)):
        return int(v)
    m = re.fullmatch(r'\s*(-?[\d.]+)\s*px\s*', v or '')
    return int(float(m.group(1))) if m else None


def _pct(v):
    m = re.fullmatch(r'\s*([\d.]+)\s*%\s*', v or '') if isinstance(v, str) else None
    return float(m.group(1)) if m else None


def _eq(a, b):
    try:
        r = a == b
        return bool(r) if not hasattr(r, '__len__') else all(r)
    except Exception:
        return a is b


def _opts(options):
    out = []
    for o in options:
        if isinstance(o, (tuple, list)) and len(o) == 2:
            out.append((str(o[0]), o[1]))
        else:
            out.append((str(o), o))
    return out


def _margins(spec):
    """CSS shorthand ('4px 2px', '0 0 4px 139px') -> (left, top, right, bottom) in px."""
    if not spec:
        return None
    vals = [(_px(p) if p.endswith('px') else (0 if p in ('0', 'auto') else None)) or 0 for p in spec.split()]
    if len(vals) == 1: t = r = b = l = vals[0]
    elif len(vals) == 2: t = b = vals[0]; r = l = vals[1]
    elif len(vals) == 3: t, r, b = vals; l = r
    else: t, r, b, l = vals[:4]
    return l, t, r, b


# ------------------------------------------------------------------------------------------ HTML -> Qt rich text
def _cls():
    T = theme.T
    return {'pda-note': f"color:{T['muted']};", 'pda-meta': f"color:{T['muted']};",
            'pda-err': f"color:{T['err']};",
            'pda-title': f"font-family:Bahnschrift;font-size:17pt;font-weight:600;color:{T['text']};",
            'pda-section': f"font-family:Bahnschrift;font-size:11pt;font-weight:600;color:{T['text']};",
            'pda-sub': f"font-weight:600;color:{T['text']};", 'pda-lines': '',
            'pda-chip': f"font-family:Bahnschrift;color:{T['graphite']};font-weight:600;"}   # the data type, as a plain word


def _qt_html(s):
    """The notebook HTML uses CSS classes; Qt's rich text only knows inline styles, so translate."""
    s = re.sub(r'<style>.*?</style>', '', s or '', flags=re.S)
    cls = _cls()
    s = re.sub(r"<span class='pda-sw' style='background:([^']+)'></span>", r"<span style='color:\1'>&#9632;</span>&nbsp;", s)
    if "<table class='pda-table'>" in s:                    # data tables: header band and zebra rows in theme colours
        T = theme.T
        s = s.replace("<table class='pda-table'>", "<table cellspacing='0' cellpadding='4' width='100%'>")
        s = s.replace('<thead><tr>', f"<thead><tr bgcolor='{T['header']}'>")
        th = f"style='color:{T['muted']};font-weight:600;'"
        s = s.replace("<th class='l'>", f"<th align='left' {th}>").replace("<th class=''>", f"<th align='right' {th}>")
        head, sep, body = s.partition('<tbody>')
        n = [0]

        def zebra(_m):
            n[0] += 1
            return f"<tr bgcolor='{T['zebra'] if n[0] % 2 == 0 else T['base']}'>"
        s = head + sep + re.sub(r'<tr>', zebra, body)
    s = s.replace("<th class='l'>", "<th align='left'>").replace("<th class=''>", "<th align='right'>")
    s = s.replace("<td class='l'>", "<td align='left'>").replace("<td class=''>", "<td align='right'>")
    s = s.replace('<td>', "<td align='right'>")

    def tag(m):
        name, attrs = m.group(1), m.group(2)
        cm = re.search(r"\sclass='([^']*)'", attrs)
        if not cm:
            return m.group(0)
        css = ''.join(cls.get(c, '') for c in cm.group(1).split())
        attrs = attrs.replace(cm.group(0), '')
        sm = re.search(r"\sstyle='([^']*)'", attrs)
        if sm:
            attrs = attrs.replace(sm.group(0), f" style='{css}{sm.group(1)}'")
        elif css:
            attrs += f" style='{css}'"
        return f'<{name}{attrs}>'
    return re.sub(r'<(\w+)((?:\s[^>]*)?)>', tag, s)


# ------------------------------------------------------------------------------------------------ flow layout
class FlowLayout(QtWidgets.QLayout):
    """Left-to-right layout that wraps onto new lines (CSS `flex-flow: row wrap`). Items whose horizontal size
    policy is Expanding share the space left over on their line (CSS `flex: 1 1 auto`)."""
    REF_WIDTH = 1000

    def __init__(self, parent=None, spacing=6):
        super().__init__(parent)
        self._items = []
        self._sp = spacing
        self.top_align = False
        self.setContentsMargins(0, 0, 0, 0)

    def addItem(self, item): self._items.append(item)
    def count(self): return len(self._items)
    def itemAt(self, i): return self._items[i] if 0 <= i < len(self._items) else None
    def takeAt(self, i): return self._items.pop(i) if 0 <= i < len(self._items) else None
    def expandingDirections(self): return Qt.Orientation(0)
    def hasHeightForWidth(self): return True
    def heightForWidth(self, w): return self._do(QRect(0, 0, w, 0), True)
    def setGeometry(self, rect):
        super().setGeometry(rect)
        self._do(rect, False)

    def minimumSize(self):
        m = self.contentsMargins()
        s = QSize()
        for it in self._items:
            if not it.isEmpty():
                s = s.expandedTo(it.minimumSize())
        return s + QSize(m.left() + m.right(), m.top() + m.bottom())

    def sizeHint(self):                                    # parents that ignore height-for-width (tab pages) use this
        m = self.contentsMargins()
        return QSize(self.minimumSize().width(), self.heightForWidth(self.REF_WIDTH))

    def _do(self, rect, test):
        m = self.contentsMargins()
        x0, y = rect.x() + m.left(), rect.y() + m.top()
        right = rect.right() - m.right() + 1
        lines, line, x = [], [], x0
        for it in self._items:
            if it.isEmpty():
                continue
            h = it.sizeHint()
            if line and x + h.width() > right:
                lines.append(line); line = []; x = x0
            line.append((it, h.width(), h.height())); x += h.width() + self._sp
        if line:
            lines.append(line)
        for ln in lines:
            lh = max(h for _, _, h in ln)
            if not test:
                used = sum(w for _, w, _ in ln) + self._sp * (len(ln) - 1)
                grow = [i for i, (it, _, _) in enumerate(ln)
                        if it.widget() is not None and it.widget().sizePolicy().horizontalPolicy() == _POL.Expanding
                        and it.widget().maximumWidth() >= 16777215]
                extra = (right - x0 - used) / len(grow) if grow and right - x0 > used else 0
                x = x0
                for i, (it, w, h) in enumerate(ln):
                    if i in grow:
                        w += int(extra)
                    it.setGeometry(QRect(x, y + (0 if self.top_align else (lh - h) // 2), w, h))
                    x += w + self._sp
            y += lh + self._sp
        return y - self._sp + m.bottom() - rect.y() if lines else m.top() + m.bottom()


# ------------------------------------------------------------------------------------------------ base classes
class Layout:
    """Mimics ipywidgets.Layout: plain attributes (unset ones read as None); assigning one re-applies the layout."""
    def __init__(self, **kw):
        object.__setattr__(self, '_owner', None)
        for k, v in kw.items():
            object.__setattr__(self, k, v)

    def __getattr__(self, k):
        return None

    def __setattr__(self, k, v):
        object.__setattr__(self, k, v)
        if k != '_owner' and self._owner is not None:
            self._owner._apply_layout()


class Style:
    def __init__(self, owner, d):
        object.__setattr__(self, '_o', owner)
        object.__setattr__(self, '_d', dict(d))

    def __getattr__(self, k):
        return self._d.get(k)

    def __setattr__(self, k, v):
        self._d[k] = v
        self._o._style_changed(k)


class Widget:
    _width_mode = 'fixed'                                  # 'fixed': layout.width is exact; 'min': a lower bound

    def __init__(self, layout=None, style=None, **_ignored):
        self._obs = {}
        self._hold = False
        self._classes = set()
        self._parent_box = None
        self._tooltip = ''
        self._disabled = False
        self._hidden = False
        self.qw = None
        self.layout = layout if isinstance(layout, Layout) else Layout(**(layout or {}))
        object.__setattr__(self.layout, '_owner', self)
        self.style = Style(self, style or {})

    # ---- qt plumbing
    def _init_qt(self, qw):
        self.qw = qw
        self._apply_layout()
        if self._tooltip:
            qw.setToolTip(self._tooltip)
        if self._disabled:
            qw.setEnabled(False)

    def _apply_layout(self):
        q = self.qw
        if q is None:
            return
        L = self.layout
        wpx = _px(L.width)
        if wpx is not None:
            q.setMinimumWidth(wpx) if self._width_mode == 'min' else q.setFixedWidth(wpx)
        if _px(L.min_width) is not None:
            q.setMinimumWidth(_px(L.min_width))
        if _px(L.min_height) is not None:
            q.setMinimumHeight(_px(L.min_height))
        if _px(L.height) is not None:
            q.setFixedHeight(_px(L.height))
        if L.display == 'none':
            if not self._hidden:
                self._hidden = True; q.hide()
        elif self._hidden:
            self._hidden = False
            if q.parentWidget() is not None:
                q.show()
        if self._parent_box is not None:
            self._parent_box._item_changed(self)

    def _style_changed(self, key):
        self._restyle()

    def _restyle(self):
        pass

    def _class_added(self, name):
        pass

    # ---- ipywidgets-like API
    def observe(self, handler, names='value', type='change'):
        for n in ([names] if isinstance(names, str) else names):
            self._obs.setdefault(n, []).append(handler)

    def unobserve(self, handler, names='value', type='change'):
        for n in ([names] if isinstance(names, str) else names):
            if handler in self._obs.get(n, []):
                self._obs[n].remove(handler)

    def unobserve_all(self, name=None):
        if name is None:
            self._obs.clear()
        else:
            self._obs[name] = []

    def _notify(self, name, old, new):
        if self._hold or _QUIET or _eq(old, new):
            return
        for h in list(self._obs.get(name, [])):
            h({'name': name, 'old': old, 'new': new, 'owner': self, 'type': 'change'})

    @contextlib.contextmanager
    def hold_trait_notifications(self):
        prev, self._hold = self._hold, True
        try:
            yield
        finally:
            self._hold = prev

    def add_class(self, name):
        self._classes.add(name)
        self._class_added(name)

    @property
    def disabled(self):
        return self._disabled

    @disabled.setter
    def disabled(self, v):
        self._disabled = bool(v)
        if self.qw is not None:
            self.qw.setEnabled(not self._disabled)

    @property
    def tooltip(self):
        return self._tooltip

    @tooltip.setter
    def tooltip(self, v):
        self._tooltip = v or ''
        if self.qw is not None:
            self.qw.setToolTip(self._tooltip)

    def close(self):
        self._obs.clear()
        q, self.qw = self.qw, None
        if q is not None:
            try:
                q.hide(); q.setParent(None); q.deleteLater()
            except RuntimeError:
                pass


class _Described(Widget):
    """Widgets with a `description` label on their left (sliders, text fields, dropdowns)."""
    def _compose(self, field, description, vertical=False):
        host = QtWidgets.QWidget()
        h = QtWidgets.QVBoxLayout(host) if vertical else QtWidgets.QHBoxLayout(host)
        h.setContentsMargins(0, 0, 0, 0); h.setSpacing(4 if vertical else 6)
        self._vertical = vertical
        self._lab = QtWidgets.QLabel()
        if vertical:
            self._lab.setAlignment(_AL.AlignHCenter)
        else:
            self._lab.setMinimumWidth(_px(self.style.description_width) or 80)
        h.addWidget(self._lab, 0, _AL.AlignHCenter if vertical else _AL(0))
        h.addWidget(field, 1, _AL.AlignHCenter if vertical else _AL(0))
        self._field = field
        self._lab.setBuddy(field)                            # the label names the control for screen readers too
        self._description = ''
        self.description = description
        return host

    @property
    def description(self):
        return self._description

    @description.setter
    def description(self, v):
        self._description = v or ''
        self._lab.setText(self._description)
        f = getattr(self, '_field', None)
        if f is not None and self._description:
            f.setAccessibleName(re.sub(r'<[^>]+>', '', self._description))
            for c in f.findChildren(QtWidgets.QWidget):     # a slider's own spin box / slider inside the field
                if not c.accessibleName():
                    c.setAccessibleName(re.sub(r'<[^>]+>', '', self._description))
        self._lab.setVisible(bool(self._description))
        self._fit_label()

    def _fit_label(self):
        """The label keeps its layout width, but never less than its text needs (a clipped label reads badly)."""
        if getattr(self, '_vertical', False):                # label above the field: no column width
            return
        need = self._lab.fontMetrics().horizontalAdvance(self._description) + 6 if self._description else 0
        self._lab.setMinimumWidth(max(_px(self.style.description_width) or 80, need))

    def _style_changed(self, key):
        if key == 'description_width' and hasattr(self, '_lab'):
            self._fit_label()
        else:
            self._restyle()


# ------------------------------------------------------------------------------------------------ containers
class Box(Widget):
    def __init__(self, children=(), layout=None, vertical=True, **kw):
        super().__init__(layout, **kw)
        self._vertical = vertical
        self._children = []
        flow = (not vertical) and bool(self.layout.flex_flow) and 'wrap' in self.layout.flex_flow
        self._flow = flow
        q = QtWidgets.QWidget()
        q.setAttribute(Qt.WidgetAttribute.WA_StyledBackground, True)
        self._lay = FlowLayout(q) if flow else (QtWidgets.QVBoxLayout(q) if vertical else QtWidgets.QHBoxLayout(q))
        self._lay.setContentsMargins(0, 0, 0, 0)
        if flow:
            self._lay.top_align = self.layout.align_items in ('flex-start', 'start')
        if not flow:
            self._lay.setSpacing(3 if vertical else 6)
        self._inner = q
        self._init_qt(q)
        self.children = children

    # children -------------------------------------------------------------------------------------------
    @property
    def children(self):
        return tuple(self._children)

    @children.setter
    def children(self, kids):
        for c in self._children:                           # detach (the old widgets are closed by their owner)
            if c.qw is not None:
                try:
                    c.qw.hide(); c.qw.setParent(None)
                except RuntimeError:
                    pass
            c._parent_box = None
        while self._lay.count():
            self._lay.takeAt(0)
        self._children = list(kids)
        sb = (not self._vertical and not self._flow and self.layout.justify_content == 'space-between')
        for i, c in enumerate(self._children):
            if c.qw is None:
                continue
            c._parent_box = self
            if sb and i > 0:
                self._lay.addStretch(1)
            self._add(c)
            if c._hidden:
                c.qw.hide()
            else:
                c.qw.show()
        if self._vertical and not any(c.layout.flex for c in self._children):    # a flex child takes the height
            self._lay.addStretch(1)
        if not self._vertical and not self._flow and any(_pct(c.layout.width) for c in self._children):
            self._lay.setSpacing(0)

    def _add(self, c):
        if self._flow:
            self._lay.addWidget(c.qw)
            if c.layout.flex:
                p = c.qw.sizePolicy(); p.setHorizontalPolicy(_POL.Expanding); c.qw.setSizePolicy(p)
            if isinstance(c.qw, QtWidgets.QLabel):
                c.qw.setWordWrap(False)
            return
        stretch, align = self._item_props(c)
        if not self._vertical and isinstance(c.qw, QtWidgets.QLabel):
            c.qw.setWordWrap(False)
        self._lay.addWidget(c.qw, stretch, align)
        self._item_changed(c)

    def _item_props(self, c):
        align = Qt.AlignmentFlag(0)
        ai = self.layout.align_items
        if not self._vertical:
            align = {'center': _AL.AlignVCenter, 'flex-start': _AL.AlignTop, 'start': _AL.AlignTop}.get(ai, Qt.AlignmentFlag(0))
        pct = _pct(c.layout.width)
        stretch = int(pct * 10) if (pct and not self._vertical) else 0
        if c.layout.flex and not stretch:
            stretch = 1
        return stretch, align

    def _item_changed(self, c):
        if self._flow or c.qw is None or c not in self._children:
            return
        stretch, _ = self._item_props(c)
        if stretch and not self._vertical:
            p = c.qw.sizePolicy(); p.setHorizontalPolicy(_POL.Expanding); c.qw.setSizePolicy(p)
            if _pct(c.layout.width):
                c.qw.setMinimumWidth(0)
        if hasattr(self._lay, 'setStretchFactor'):
            self._lay.setStretchFactor(c.qw, stretch)
        self._lay.invalidate()

    def _apply_layout(self):
        super()._apply_layout()
        m = _margins(self.layout.padding) or _margins(self.layout.margin)
        if m is not None and hasattr(self, '_lay'):
            self._lay.setContentsMargins(*m)
        if _px(self.layout.gap) is not None and hasattr(self, '_lay') and not self._flow:   # CSS gap: space between children
            self._lay.setSpacing(_px(self.layout.gap))

    def _class_added(self, name):
        q = self._inner
        if name == 'pda-scroll':
            sa = QtWidgets.QScrollArea()
            sa.setWidgetResizable(True)
            sa.setSizeAdjustPolicy(QtWidgets.QAbstractScrollArea.SizeAdjustPolicy.AdjustToContents)
            sa.setMaximumHeight(340)
            sa.setWidget(q)
            sa.setObjectName('pdaScroll'); q.setObjectName('pdaScrollInner')
            self.qw = sa
            self._apply_layout()
        elif name == 'pda-nav':
            q.setObjectName('pdaNav')
            self._lay.setContentsMargins(8, 5, 8, 5)
        elif name == 'pda-card':                           # a white (dark: raised) panel on the page
            q.setObjectName('pdaCard')
            self._lay.setContentsMargins(12, 10, 12, 12)
            if not self._flow:
                self._lay.setSpacing(6)
        elif name == 'pda-head':
            q.setObjectName('pdaHead')


class VBox(Box):
    def __init__(self, children=(), layout=None, **kw):
        super().__init__(children, layout, vertical=True, **kw)


class HBox(Box):
    def __init__(self, children=(), layout=None, **kw):
        super().__init__(children, layout, vertical=False, **kw)


class _AdaptiveTabs(QtWidgets.QTabWidget):
    """QTabWidget that is only as tall as the page that is showing (Qt uses the tallest page by default) and that
    re-measures the page when its width changes (pages contain wrapping rows)."""
    def __init__(self):
        super().__init__()
        self._last = 0
        self.setSizePolicy(_POL.Expanding, _POL.Maximum)
        self.currentChanged.connect(lambda _i: self.updateGeometry())

    def _page_height(self, minimum=False, width=None):
        pg = self.currentWidget()
        if pg is None:
            return 60
        lay = pg.layout()
        if lay is not None and lay.hasHeightForWidth():
            return lay.heightForWidth(max((width if width else self.width()) - 6, 300))
        return (pg.minimumSizeHint() if minimum else pg.sizeHint()).height()

    def hasHeightForWidth(self):                           # the stock QTabWidget would report the tallest page
        return True

    def heightForWidth(self, w):
        return self._page_height(width=w) + self.tabBar().sizeHint().height() + 8

    def sizeHint(self):
        bar = self.tabBar().sizeHint()
        return QSize(max(bar.width(), 300), self._page_height() + bar.height() + 8)

    def minimumSizeHint(self):
        return QSize(300, self.sizeHint().height())

    def resizeEvent(self, e):
        super().resizeEvent(e)
        h = self._page_height()
        if h != self._last:
            self._last = h
            self.updateGeometry()


class Tab(Widget):
    def __init__(self, children=(), layout=None, **kw):
        super().__init__(layout, **kw)
        self._children = list(children)
        q = _AdaptiveTabs()
        for c in self._children:
            q.addTab(c.qw, '')
        q.currentChanged.connect(self._on_changed)
        self._index = 0
        self._init_qt(q)

    @property
    def children(self):
        return tuple(self._children)

    def set_title(self, i, title):
        self.qw.setTabText(i, title)

    @property
    def selected_index(self):
        return self._index

    @selected_index.setter
    def selected_index(self, i):
        self.qw.setCurrentIndex(int(i))

    def _on_changed(self, i):
        old, self._index = self._index, i
        self._notify('selected_index', old, i)


class Output(Widget):
    """Collects whatever is printed inside `with out:` (used for tracebacks) and shows it in a red text box."""
    def __init__(self, layout=None, **kw):
        super().__init__(layout, **kw)
        q = QtWidgets.QPlainTextEdit()
        q.setReadOnly(True)
        q.setMaximumHeight(160)
        self._init_qt(q)
        self.layout.display = 'none'
        q.setObjectName('pdaOutput')                        # error colour: application stylesheet

    def clear_output(self, wait=False):
        if self.qw is not None:
            self.qw.clear(); self.layout.display = 'none'

    def __enter__(self):
        self._saved = (sys.stdout, sys.stderr)
        sys.stdout = sys.stderr = self
        return self

    def __exit__(self, *a):
        sys.stdout, sys.stderr = self._saved
        if self.qw is not None:
            self.layout.display = None

    def write(self, s):
        if s and self.qw is not None:
            self.qw.appendPlainText(s.rstrip('\n'))
        return len(s)

    def flush(self):
        pass


class Link:
    """w.link / w.jslink: keep two traits equal."""
    def __init__(self, src, tgt):
        self._a, self._an = src
        self._b, self._bn = tgt
        self._busy = False
        self._ha = lambda ch: self._sync(self._a, self._an, self._b, self._bn)
        self._hb = lambda ch: self._sync(self._b, self._bn, self._a, self._an)
        self._a.observe(self._ha, self._an)
        self._b.observe(self._hb, self._bn)
        setattr(self._b, self._bn, getattr(self._a, self._an))

    def _sync(self, s, sn, d, dn):
        if self._busy:
            return
        self._busy = True
        try:
            setattr(d, dn, getattr(s, sn))
        finally:
            self._busy = False

    def unlink(self):
        self._a.unobserve(self._ha, self._an)
        self._b.unobserve(self._hb, self._bn)

    close = unlink


def link(src, tgt): return Link(src, tgt)
def jslink(src, tgt): return Link(src, tgt)


# ------------------------------------------------------------------------------------------------ simple leaves
class Label(Widget):
    def __init__(self, value='', layout=None, **kw):
        super().__init__(layout, **kw)
        self._value = value
        q = QtWidgets.QLabel(value)
        self._init_qt(q)

    @property
    def value(self): return self._value

    @value.setter
    def value(self, v):
        self._value = v
        if self.qw is not None:
            self.qw.setText(v)


class HTML(Widget):
    def __init__(self, value='', layout=None, **kw):
        super().__init__(layout, **kw)
        self._value = ''
        q = QtWidgets.QLabel()
        q.setTextFormat(Qt.TextFormat.RichText)
        q.setWordWrap(True)
        q.setAlignment(_AL.AlignLeft | _AL.AlignTop)
        q.setOpenExternalLinks(True)
        q.setSizePolicy(_POL.Expanding, _POL.Preferred)
        q.setMinimumWidth(40)
        self._init_qt(q)
        self.value = value
        _themed.add(self)

    def _retheme(self):
        if self.qw is not None:
            self.qw.setText(_qt_html(self._value))

    def _class_added(self, name):
        if name == 'pda-h' and self.qw is not None:       # a section title on a card, with an accent mark
            self.qw.setObjectName('pdaH')

    @property
    def value(self): return self._value

    @value.setter
    def value(self, v):
        if v == self._value:                               # unchanged: no new layout (refresh_theme re-renders colours)
            return
        old, self._value = self._value, v
        if self.qw is not None:
            self.qw.setText(_qt_html(v))
        self._notify('value', old, v)                      # like the other widgets (the status bar mirrors messages)


class _SortItem(QtWidgets.QTableWidgetItem):
    """A cell that sorts by its number (NaN last), or by its text when it has none."""
    def __lt__(self, other):
        a, b = self.data(Qt.ItemDataRole.UserRole), other.data(Qt.ItemDataRole.UserRole)
        if isinstance(a, (int, float)) and isinstance(b, (int, float)):
            na, nb = a != a, b != b
            if na or nb:
                return nb and not na                     # numbers before empty cells, whichever way it sorts
            return a < b
        return self.text().lower() < other.text().lower()


class DataTable(Widget):
    """A data table with a fixed header, sorting by clicking a column, a coloured swatch per row and a click callback.
    value = dict(columns=[...], rows=[[(text, sort value, style) ...], ...], swatches=[colour per row], tips={col: tip},
                 left=set of left-aligned columns, empty='message when there are no rows'); style None, 'err' or 'dim'.
    on_row(fn): fn(row) with the row's index in the given rows, whatever the sort order."""
    MAX_ROWS = 14

    def __init__(self, layout=None, **kw):
        super().__init__(layout, **kw)
        box = QtWidgets.QWidget(); v = QtWidgets.QVBoxLayout(box); v.setContentsMargins(0, 0, 0, 0); v.setSpacing(0)
        t = QtWidgets.QTableWidget()
        t.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        t.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
        t.setSelectionMode(QtWidgets.QAbstractItemView.SelectionMode.SingleSelection)
        t.verticalHeader().setVisible(False); t.setAlternatingRowColors(True); t.setShowGrid(False)
        t.setWordWrap(False); t.setSortingEnabled(True)
        t.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeMode.ResizeToContents)
        t.horizontalHeader().setStretchLastSection(False)
        t.horizontalHeader().setSortIndicatorShown(True)
        t.horizontalHeader().setToolTip('Click a column to sort; click a row to go to that peak')
        t.setVerticalScrollMode(QtWidgets.QAbstractItemView.ScrollMode.ScrollPerPixel)
        t.setHorizontalScrollMode(QtWidgets.QAbstractItemView.ScrollMode.ScrollPerPixel)
        t.cellClicked.connect(lambda r, c: self._clicked(r))
        msg = QtWidgets.QLabel(); msg.setWordWrap(True); msg.setObjectName('pdaNote'); msg.setContentsMargins(10, 8, 10, 8)
        v.addWidget(t); v.addWidget(msg)
        self._t, self._msg, self._cb, self._value = t, msg, [], None
        self._init_qt(box)
        self.value = dict(columns=[], rows=[])

    def on_row(self, fn):
        self._cb.append(fn)

    def _clicked(self, r):
        it = self._t.item(r, 0)
        if it is not None:
            k = it.data(Qt.ItemDataRole.UserRole + 1)
            for fn in list(self._cb):
                fn(int(k))

    @property
    def value(self): return self._value

    @value.setter
    def value(self, v):
        self._value = v = dict(v or {})
        t = self._t; cols, rows = list(v.get('columns', [])), list(v.get('rows', []))
        empty = not rows
        self._msg.setVisible(empty); self._msg.setText(v.get('empty', '') if empty else '')
        t.setVisible(not empty)
        if empty:
            return
        sort_col = t.horizontalHeader().sortIndicatorSection(); sort_ord = t.horizontalHeader().sortIndicatorOrder()
        old_cols = [t.horizontalHeaderItem(i).text() for i in range(t.columnCount()) if t.horizontalHeaderItem(i)]
        t.setSortingEnabled(False); t.clearContents()
        t.setColumnCount(len(cols)); t.setRowCount(len(rows))
        tips, left = v.get('tips', {}), set(v.get('left', ()))
        sw = v.get('swatches') or []
        err = QtGui.QColor(v.get('err_color', '#B3261E'))
        for j, c in enumerate(cols):
            h = QtWidgets.QTableWidgetItem(c); h.setToolTip(tips.get(c, ''))
            h.setTextAlignment(int((_AL.AlignLeft if c in left else _AL.AlignRight) | _AL.AlignVCenter))
            t.setHorizontalHeaderItem(j, h)
        for i, row in enumerate(rows):
            for j, cell in enumerate(row):
                text, key, style = (list(cell) + [None, None])[:3] if isinstance(cell, (tuple, list)) else (str(cell), None, None)
                it = _SortItem(text)
                it.setData(Qt.ItemDataRole.UserRole, key if key is not None else text)
                it.setData(Qt.ItemDataRole.UserRole + 1, i)
                it.setTextAlignment(int((_AL.AlignLeft if cols[j] in left else _AL.AlignRight) | _AL.AlignVCenter))
                if j == 0 and i < len(sw) and sw[i]:
                    pm = QtGui.QPixmap(10, 10); pm.fill(QtGui.QColor(sw[i])); it.setIcon(QtGui.QIcon(pm))
                if style == 'err':
                    it.setForeground(err); f = it.font(); f.setBold(True); it.setFont(f)
                    it.setToolTip(v.get('err_tip', ''))
                t.setItem(i, j, it)
        t.setSortingEnabled(True)
        if old_cols == cols and 0 <= sort_col < len(cols):
            t.sortItems(sort_col, sort_ord)                # keep the user's sort when the peaks are recomputed
        else:
            t.horizontalHeader().setSortIndicator(-1, Qt.SortOrder.AscendingOrder)
        rh = t.verticalHeader().defaultSectionSize(); hh = t.horizontalHeader().sizeHint().height()
        sb = t.horizontalScrollBar().sizeHint().height()
        t.setFixedHeight(hh + rh * min(len(rows), self.MAX_ROWS) + sb + 4)


_SYMBOL_NAMES = {'«': 'Step back several points', '‹': 'Step back one point', '›': 'Step forward one point',
                 '»': 'Step forward several points', '+': 'Add', '−': 'Remove', '-': 'Remove'}


def _speak_name(q, description, tooltip):
    """An accessible name for a button whose text is a symbol (‹ » ±): its tooltip, else the text."""
    txt = re.sub(r'<[^>]+>', '', description or '')
    if tooltip and (len(txt.strip()) <= 2 or not any(ch.isalnum() for ch in txt)):
        q.setAccessibleName(tooltip)


class Button(Widget):
    _width_mode = 'min'

    def __init__(self, description='', tooltip='', layout=None, **kw):
        super().__init__(layout, **kw)
        self._tooltip = tooltip or ''
        self._cb = []
        q = QtWidgets.QPushButton(description)
        q.clicked.connect(lambda _=False: None if _QUIET else [cb(self) for cb in list(self._cb)])
        self._init_qt(q)
        _speak_name(q, description, tooltip or _SYMBOL_NAMES.get((description or '').strip(), ''))

    @property
    def description(self): return self.qw.text()

    @description.setter
    def description(self, v): self.qw.setText(v)

    def on_click(self, cb, remove=False):
        if remove:
            self._cb.remove(cb)
        else:
            self._cb.append(cb)

    def _class_added(self, name):
        if self.qw is not None and name in ('pda-primary', 'pda-step'):
            style_role(self.qw, {'pda-primary': 'pdaPrimary', 'pda-step': 'pdaStep'}[name])


class Checkbox(Widget):
    def __init__(self, value=False, description='', indent=True, layout=None, **kw):
        super().__init__(layout, **kw)
        self._value = bool(value)
        q = QtWidgets.QCheckBox(description)
        q.setChecked(self._value)
        q.toggled.connect(lambda b: setattr(self, 'value', b))
        self._init_qt(q)

    @property
    def value(self): return self._value

    @value.setter
    def value(self, v):
        v = bool(v); old = self._value
        if v == old:
            return
        self._value = v
        self.qw.blockSignals(True); self.qw.setChecked(v); self.qw.blockSignals(False)
        self._notify('value', old, v)

    @property
    def description(self): return self.qw.text()

    @description.setter
    def description(self, v): self.qw.setText(v)


class Text(_Described):
    def __init__(self, value='', placeholder='', description='', continuous_update=True, layout=None, **kw):
        super().__init__(layout, **kw)
        self._value = value
        self._le = QtWidgets.QLineEdit(value)
        self._le.setPlaceholderText(placeholder)
        if continuous_update:
            self._le.textChanged.connect(lambda s: setattr(self, 'value', s))
        else:
            self._le.editingFinished.connect(lambda: setattr(self, 'value', self._le.text()))
        self._init_qt(self._compose(self._le, description))

    @property
    def value(self): return self._value

    @value.setter
    def value(self, v):
        v = '' if v is None else str(v); old = self._value
        if v == old:
            return
        self._value = v
        self._le.blockSignals(True); self._le.setText(v); self._le.blockSignals(False)
        self._notify('value', old, v)


# ------------------------------------------------------------------------------------------------ numbers
class _Spin(QtWidgets.QDoubleSpinBox):
    def textFromValue(self, v):
        if self.decimals() == 0:
            return str(int(round(v)))
        s = f'{v:.9f}'.rstrip('0').rstrip('.')
        return s if s not in ('', '-0') else '0'

    def wheelEvent(self, e):
        e.accept() if self.hasFocus() else e.ignore()
        if self.hasFocus():
            super().wheelEvent(e)


class _NumText(_Described):
    def __init__(self, value=0.0, min=None, max=None, step=1.0, description='', layout=None, is_int=False, **kw):
        super().__init__(layout, **kw)
        self._int = is_int
        self._min = -1e12 if min is None else float(min)
        self._max = 1e12 if max is None else float(max)
        self._step = float(step)
        sp = _Spin()
        sp.setDecimals(0 if is_int else 9)
        sp.setKeyboardTracking(False)
        sp.setFocusPolicy(Qt.FocusPolicy.ClickFocus)
        sp.setButtonSymbols(QtWidgets.QAbstractSpinBox.ButtonSymbols.UpDownArrows)
        sp.setAccelerated(True)
        self._sp = sp
        self._set_range()
        self._value = self._coerce(value)
        sp.setValue(self._value)
        sp.valueChanged.connect(lambda v: setattr(self, 'value', v))
        self._init_qt(self._compose(sp, description))

    def _coerce(self, v):
        v = max(self._min, min(self._max, float(v)))
        return int(round(v)) if self._int else v

    def _set_range(self):
        self._sp.blockSignals(True)
        self._sp.setRange(self._min, self._max)
        self._sp.setSingleStep(self._step)
        self._sp.blockSignals(False)

    @property
    def value(self): return self._value

    @value.setter
    def value(self, v):
        v = self._coerce(v); old = self._value
        if v == old:
            return
        self._value = v
        self._sp.blockSignals(True); self._sp.setValue(v); self._sp.blockSignals(False)
        self._notify('value', old, v)

    def _bound(name):
        def get(self): return getattr(self, '_' + name)
        def put(self, v):
            setattr(self, '_' + name, float(v)); self._set_range()
        return property(get, put)

    min, max, step = _bound('min'), _bound('max'), _bound('step')


class BoundedFloatText(_NumText):
    def __init__(self, value=0.0, min=0.0, max=100.0, step=0.1, **kw):
        super().__init__(value, min, max, step, **kw)


class FloatText(_NumText):
    def __init__(self, value=0.0, step=0.1, **kw):
        super().__init__(value, None, None, step, **kw)


class BoundedIntText(_NumText):
    def __init__(self, value=0, min=0, max=100, step=1, **kw):
        super().__init__(value, min, max, step, is_int=True, **kw)


# ------------------------------------------------------------------------------------------------ sliders


class _Slider(QtWidgets.QSlider):
    def __init__(self, orientation=Qt.Orientation.Horizontal):
        super().__init__(orientation)
        self.setFocusPolicy(Qt.FocusPolicy.ClickFocus)

    def wheelEvent(self, e):
        if self.hasFocus():
            super().wheelEvent(e)
        else:
            e.ignore()

    def mousePressEvent(self, e):                          # a click on the groove jumps there
        if e.button() == Qt.MouseButton.LeftButton:
            opt = QtWidgets.QStyleOptionSlider(); self.initStyleOption(opt)
            st = self.style()
            handle = st.subControlRect(QtWidgets.QStyle.ComplexControl.CC_Slider, opt,
                                       QtWidgets.QStyle.SubControl.SC_SliderHandle, self)
            if not handle.contains(e.position().toPoint()):
                groove = st.subControlRect(QtWidgets.QStyle.ComplexControl.CC_Slider, opt,
                                           QtWidgets.QStyle.SubControl.SC_SliderGroove, self)
                if self.orientation() == Qt.Orientation.Horizontal:
                    span = max(groove.width() - handle.width(), 1)
                    pos = int(e.position().x()) - groove.x() - handle.width() // 2
                    up = False
                else:                                      # vertical: the minimum is at the bottom
                    span = max(groove.height() - handle.height(), 1)
                    pos = int(e.position().y()) - groove.y() - handle.height() // 2
                    up = True
                self.setValue(QtWidgets.QStyle.sliderValueFromPosition(self.minimum(), self.maximum(), pos, span, up))
        super().mousePressEvent(e)


def _slider_css(color):
    T = theme.T
    return (f"QSlider{{min-height:20px;}}"
            f"QSlider::groove:horizontal{{height:2px;background:{T['groove']};border-radius:0px;}}"
            f'QSlider::sub-page:horizontal{{background:{color};border-radius:0px;}}'
            f"QSlider::handle:horizontal{{background:{color};width:7px;height:16px;margin:-7px 0;border-radius:1px;"
            f"border:1px solid {T['card']};}}"
            f"QSlider::handle:horizontal:hover{{background:{QtGui.QColor(color).lighter(120).name()};}}"
            f"QSlider::sub-page:horizontal:disabled, QSlider::handle:horizontal:disabled{{background:{T['disabled']};}}")


class FloatSlider(_Described):
    _is_int = False
    _default_fmt = '.2f'

    def __init__(self, value=0.0, min=0.0, max=100.0, step=0.1, description='', continuous_update=True,
                 readout=True, readout_format=None, orientation='horizontal', layout=None, **kw):
        super().__init__(layout, **kw)
        self._min, self._max, self._step = float(min), float(max), float(step)
        self._cont = continuous_update
        self._fmt = readout_format or self._default_fmt
        self._busy = False
        self._value = self._coerce(value)
        vertical = orientation == 'vertical'               # label above, readout below, maximum at the top
        self._sl = _Slider(Qt.Orientation.Vertical if vertical else Qt.Orientation.Horizontal)
        self._ro = QtWidgets.QLabel()
        self._ro.setMinimumWidth(0 if vertical else 52)
        if vertical:
            self._ro.setAlignment(_AL.AlignHCenter)
            self._sl.setSizePolicy(_POL.Preferred, _POL.Expanding)
        self._ro.setVisible(bool(readout))
        host = self._compose(self._sl, description, vertical=vertical)
        host.layout().addWidget(self._ro)
        self._reconfig()
        self._sl.valueChanged.connect(self._on_slider)
        self._sl.sliderReleased.connect(lambda: self._commit(self._val_at(self._sl.value())))
        self._init_qt(host)
        self._restyle()
        _themed.add(self)

    def _retheme(self):
        self._restyle()

    # value <-> slider position
    def _coerce(self, v):
        v = max(self._min, min(self._max, float(v)))
        return int(round(v)) if self._is_int else v

    def _n(self):
        return max(int(round((self._max - self._min) / self._step)), 1) if self._step > 0 else 1000

    def _val_at(self, p):
        return self._coerce(self._min + p * ((self._max - self._min) / self._n() if self._step <= 0 else self._step))

    def _pos_of(self, v):
        step = (self._max - self._min) / self._n() if self._step <= 0 else self._step
        return int(round((v - self._min) / step))

    def _reconfig(self):
        self._busy = True
        self._sl.setRange(0, self._n())
        self._value = self._coerce(self._value)
        self._sl.setValue(min(self._pos_of(self._value), self._n()))
        self._busy = False
        self._readout()

    def _readout(self):
        self._ro.setText(format(self._value, self._fmt))

    def _on_slider(self, p):
        if self._busy:
            return
        v = self._val_at(p)
        self._ro.setText(format(v, self._fmt))
        if self._cont or not self._sl.isSliderDown():
            self._commit(v)

    def _commit(self, v):
        self.value = v

    @property
    def value(self): return self._value

    @value.setter
    def value(self, v):
        v = self._coerce(v); old = self._value
        if v == old:
            return
        self._value = v
        self._busy = True; self._sl.setValue(min(self._pos_of(v), self._n())); self._busy = False
        self._readout()
        self._notify('value', old, v)

    def _bound(name):
        def get(self): return getattr(self, '_' + name)
        def put(self, v):
            setattr(self, '_' + name, float(v)); self._reconfig()
        return property(get, put)

    min, max, step = _bound('min'), _bound('max'), _bound('step')

    def _restyle(self):
        if self.qw is None:
            return
        c = self.style.handle_color
        css = _slider_css(c) if c else ''                  # a slider given a colour (the time cursor) keeps it
        if css != getattr(self, '_css', ''):               # setting a stylesheet re-styles the widget: only on a change
            self._css = css; self._sl.setStyleSheet(css)


class IntSlider(FloatSlider):
    _is_int = True
    _default_fmt = 'd'


class _RangeBar(QtWidgets.QWidget):
    moved = pyqtSignal(int, int)
    released = pyqtSignal(int, int)
    PAD = 8

    def __init__(self):
        super().__init__()
        self._n, self._lo, self._hi, self._drag, self._color = 100, 0, 100, None, None   # None: graphite
        self.setMinimumSize(120, 22)
        self.setSizePolicy(_POL.Expanding, _POL.Fixed)

    def set_state(self, n, lo, hi, color=None):
        self._n, self._lo, self._hi = n, lo, hi
        if color:
            self._color = color
        self.update()

    def _x(self, p):
        return self.PAD + (self.width() - 2 * self.PAD) * p / max(self._n, 1)

    def _p(self, x):
        return int(min(max(round((x - self.PAD) / max(self.width() - 2 * self.PAD, 1) * self._n), 0), self._n))

    def paintEvent(self, e):
        p = QtGui.QPainter(self)
        p.setRenderHint(QtGui.QPainter.RenderHint.Antialiasing)
        cy = self.height() / 2
        p.setPen(Qt.PenStyle.NoPen)
        p.setBrush(QtGui.QColor(theme.T['groove'])); p.drawRect(QtCore.QRectF(self.PAD, cy - 1, self.width() - 2 * self.PAD, 2))
        col = QtGui.QColor(self._color or theme.T['graphite']) if self.isEnabled() else QtGui.QColor(theme.T['disabled'])
        p.setBrush(col)
        x0, x1 = self._x(self._lo), self._x(self._hi)
        p.drawRect(QtCore.QRectF(x0, cy - 1, max(x1 - x0, 1), 2))
        p.setPen(QtGui.QPen(QtGui.QColor(theme.T['card']), 1))                # same caps as the single sliders
        for x in (x0, x1):
            p.drawRoundedRect(QtCore.QRectF(x - 3.5, cy - 8, 7, 16), 1, 1)

    def mousePressEvent(self, e):
        x = e.position().x(); p = self._p(x)
        d_lo, d_hi = abs(x - self._x(self._lo)), abs(x - self._x(self._hi))
        self._drag = 'lo' if (d_lo < d_hi or (d_lo == d_hi and p < self._lo)) else 'hi'
        self.mouseMoveEvent(e)

    def mouseMoveEvent(self, e):
        if not self._drag:
            return
        p = self._p(e.position().x())
        if self._drag == 'lo':
            self._lo = min(p, self._hi)
        else:
            self._hi = max(p, self._lo)
        self.update()
        self.moved.emit(self._lo, self._hi)

    def mouseReleaseEvent(self, e):
        if self._drag:
            self._drag = None
            self.released.emit(self._lo, self._hi)

    def wheelEvent(self, e):
        e.ignore()


class FloatRangeSlider(_Described):
    def __init__(self, value=(0.0, 1.0), min=0.0, max=100.0, step=0.1, description='', continuous_update=True,
                 readout=True, readout_format='.2f', layout=None, **kw):
        super().__init__(layout, **kw)
        self._min, self._max, self._step = float(min), float(max), float(step)
        self._cont, self._fmt = continuous_update, readout_format
        self._bar = _RangeBar()
        self._ro = QtWidgets.QLabel()
        self._ro.setMinimumWidth(96)
        self._ro.setVisible(bool(readout))
        host = self._compose(self._bar, description)
        host.layout().addWidget(self._ro)
        self._value = self._coerce(value)
        self._reconfig()
        self._bar.moved.connect(self._on_moved)
        self._bar.released.connect(lambda lo, hi: self._commit(lo, hi))
        self._init_qt(host)
        self._restyle()
        _themed.add(self)

    def _retheme(self):
        self._bar.update()

    def _n(self):
        return max(int(round((self._max - self._min) / self._step)), 1) if self._step > 0 else 1000

    def _unit(self):
        return self._step if self._step > 0 else (self._max - self._min) / self._n()

    def _coerce(self, v):
        a, b = sorted((float(v[0]), float(v[1])))
        return (max(self._min, min(self._max, a)), max(self._min, min(self._max, b)))

    def _val_at(self, p):
        return max(self._min, min(self._max, self._min + p * self._unit()))

    def _pos_of(self, v):
        return int(round((v - self._min) / self._unit()))

    def _reconfig(self):
        self._value = self._coerce(self._value)
        self._draw()

    def _draw(self):
        lo, hi = self._value
        self._bar.set_state(self._n(), min(self._pos_of(lo), self._n()), min(self._pos_of(hi), self._n()),
                            self.style.handle_color or None)
        self._ro.setText(f'{lo:{self._fmt}} – {hi:{self._fmt}}')

    def _on_moved(self, lo, hi):
        a, b = self._val_at(lo), self._val_at(hi)
        self._ro.setText(f'{a:{self._fmt}} – {b:{self._fmt}}')
        if self._cont:
            self._commit(lo, hi)

    def _commit(self, lo, hi):
        self.value = (self._val_at(lo), self._val_at(hi))

    @property
    def value(self): return self._value

    @value.setter
    def value(self, v):
        v = self._coerce(v); old = self._value
        if _eq(v, old):
            return
        self._value = v
        self._draw()
        self._notify('value', old, v)

    def _bound(name):
        def get(self): return getattr(self, '_' + name)
        def put(self, v):
            setattr(self, '_' + name, float(v)); self._reconfig()
        return property(get, put)

    min, max, step = _bound('min'), _bound('max'), _bound('step')

    def _restyle(self):
        if self.qw is not None:
            self._draw()


# ------------------------------------------------------------------------------------------------ selections
class _Combo(QtWidgets.QComboBox):
    def __init__(self):
        super().__init__()
        self.setFocusPolicy(Qt.FocusPolicy.ClickFocus)

    def wheelEvent(self, e):
        if self.hasFocus():
            super().wheelEvent(e)
        else:
            e.ignore()


class Dropdown(_Described):
    def __init__(self, options=(), value=_UNSET, description='', layout=None, **kw):
        super().__init__(layout, **kw)
        self._cb = _Combo()
        self._cb.setMinimumContentsLength(6)
        self._cb.setSizeAdjustPolicy(QtWidgets.QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self._raw, self._pairs, self._value = (), [], None
        self._fill(options)
        self._cb.currentIndexChanged.connect(self._on_index)
        self._init_qt(self._compose(self._cb, description))
        if value is not _UNSET:
            self.value = value

    def _fill(self, options):
        self._raw = tuple(options)
        self._pairs = _opts(options)
        self._cb.blockSignals(True)
        self._cb.clear()
        for lab, _ in self._pairs:
            self._cb.addItem(lab)
        self._cb.blockSignals(False)
        self._value = self._pairs[0][1] if self._pairs else None
        self._cb.blockSignals(True); self._cb.setCurrentIndex(0 if self._pairs else -1); self._cb.blockSignals(False)

    @property
    def options(self): return self._raw

    @options.setter
    def options(self, opts):
        old = self._value
        self._fill(opts)
        self._notify('value', old, self._value)

    def _on_index(self, i):
        if 0 <= i < len(self._pairs):
            self.value = self._pairs[i][1]

    @property
    def value(self): return self._value

    @value.setter
    def value(self, v):
        for i, (_, val) in enumerate(self._pairs):
            if _eq(val, v):
                old = self._value
                self._value = val
                self._cb.blockSignals(True); self._cb.setCurrentIndex(i); self._cb.blockSignals(False)
                self._notify('value', old, val)
                return


class Select(Widget):
    _multi = False

    def __init__(self, options=(), value=None, rows=5, layout=None, **kw):
        super().__init__(layout, **kw)
        q = QtWidgets.QListWidget()
        q.setSelectionMode(QtWidgets.QAbstractItemView.SelectionMode.ExtendedSelection if self._multi
                           else QtWidgets.QAbstractItemView.SelectionMode.SingleSelection)
        q.setMinimumHeight(max(rows, 2) * 19 + 6)
        q.setSizePolicy(_POL.Expanding, _POL.Preferred)
        self._lw, self._dbl = q, []
        self._raw, self._pairs = (), []
        self.icon_for = None                                # optional: value -> QIcon (or None) for each row
        self.placeholder = ''                               # grey hint shown while the list is empty
        self._value = () if self._multi else None
        q.itemSelectionChanged.connect(self._on_sel)
        q.itemDoubleClicked.connect(lambda _it: [cb() for cb in list(self._dbl)])
        self._init_qt(q)
        self._fill(options)
        if value:
            self.value = value

    def on_double_click(self, cb):
        self._dbl.append(cb)

    def _fill(self, options):
        self._raw, self._pairs = tuple(options), _opts(options)
        self._lw.blockSignals(True)
        self._lw.clear()
        for lab, val in self._pairs:
            ic = self.icon_for(val) if self.icon_for else None
            self._lw.addItem(QtWidgets.QListWidgetItem(ic, lab) if ic is not None else QtWidgets.QListWidgetItem(lab))
        if not self._pairs and getattr(self, 'placeholder', ''):
            it = QtWidgets.QListWidgetItem(self.placeholder)  # not selectable, in the placeholder colour
            it.setFlags(QtCore.Qt.ItemFlag.NoItemFlags)
            it.setForeground(self._lw.palette().color(QtGui.QPalette.ColorRole.PlaceholderText))
            self._lw.addItem(it)
        self._lw.blockSignals(False)
        self._value = () if self._multi else None

    @property
    def options(self): return self._raw

    @options.setter
    def options(self, opts):
        old = self._value
        self._fill(opts)
        self._notify('value', old, self._value)

    def _on_sel(self):
        rows = sorted(i.row() for i in self._lw.selectedIndexes())
        new = tuple(self._pairs[r][1] for r in rows) if self._multi else (self._pairs[rows[0]][1] if rows else None)
        old, self._value = self._value, new
        self._notify('value', old, new)

    @property
    def value(self): return self._value

    @value.setter
    def value(self, v):
        want = list(v) if self._multi else [v]
        old = self._value
        self._lw.blockSignals(True)
        self._lw.clearSelection()
        got = []
        for i, (_, val) in enumerate(self._pairs):
            if any(_eq(val, x) for x in want if x is not None):
                self._lw.item(i).setSelected(True); got.append(val)
        if got and not self._multi:
            self._lw.setCurrentRow([p[1] for p in self._pairs].index(got[0]))
            self._lw.item(self._lw.currentRow()).setSelected(True)
        self._lw.blockSignals(False)
        self._value = tuple(got) if self._multi else (got[0] if got else None)
        self._notify('value', old, self._value)


class SelectMultiple(Select):
    _multi = True


class ToggleButtons(Widget):
    def __init__(self, options=(), value=_UNSET, style=None, tooltips=(), layout=None, **kw):
        super().__init__(layout, style=style, **kw)
        q = QtWidgets.QWidget()
        h = QtWidgets.QHBoxLayout(q); h.setContentsMargins(0, 0, 0, 0); h.setSpacing(0)
        self._pairs = _opts(options)
        self._grp = QtWidgets.QButtonGroup(q); self._grp.setExclusive(True)
        bw = _px((style or {}).get('button_width'))
        for i, (lab, _) in enumerate(self._pairs):
            b = QtWidgets.QPushButton(lab); b.setCheckable(True)
            if bw: b.setMinimumWidth(bw)
            if i < len(tooltips): b.setToolTip(tooltips[i])
            self._grp.addButton(b, i); h.addWidget(b)
        h.addStretch(1)
        self._value = self._pairs[0][1] if self._pairs else None
        if self._pairs:
            self._grp.button(0).setChecked(True)
        self._grp.idClicked.connect(lambda i: setattr(self, 'value', self._pairs[i][1]))
        self._init_qt(q)
        if value is not _UNSET:
            self.value = value

    @property
    def value(self): return self._value

    @value.setter
    def value(self, v):
        for i, (_, val) in enumerate(self._pairs):
            if _eq(val, v):
                old, self._value = self._value, val
                self._grp.button(i).setChecked(True)
                self._notify('value', old, val)
                return


class ColorPicker(_Described):
    def __init__(self, value='#000000', concise=False, description='', layout=None, **kw):
        super().__init__(layout, **kw)
        self._btn = QtWidgets.QPushButton()
        self._btn.setFixedSize(30 if concise else 40, 22)
        self._btn.clicked.connect(self._pick)
        self._value = QtGui.QColor(value).name()
        host = self._compose(self._btn, '' if concise else description)
        if not concise:
            host.layout().addStretch(1)
        self._init_qt(host)
        self._paint()

    def _paint(self):
        self._btn.setStyleSheet(f'QPushButton{{background:{self._value};border:1px solid #888;border-radius:3px;}}')
        self._btn.setToolTip(self._value)

    def _pick(self):
        c = QtWidgets.QColorDialog.getColor(QtGui.QColor(self._value), self.qw)
        if c.isValid():
            self.value = c.name()

    @property
    def value(self): return self._value

    @value.setter
    def value(self, v):
        c = QtGui.QColor(v)
        if not c.isValid():
            return
        v = c.name(); old = self._value
        if v == old:
            return
        self._value = v
        self._paint()
        self._notify('value', old, v)


# ------------------------------------------------------------------------------------------------ image
class _ImageView(QtWidgets.QWidget):
    """Shows a pixmap scaled to the widget width (keeping its aspect ratio) and forwards mouse events."""
    def __init__(self):
        super().__init__()
        self._pm = None
        self._ov = None                                    # things painted over the picture (set_overlay)
        self.resized = None                                # callable(width, height shown) after a size change
        self._fonts = {}
        self.handler = None                                # callable(dict) or None
        self.context = None                                # callable(global QPoint) on a right click that is not a drag
        self._rpress = None
        self._pend = None
        self._timer = QtCore.QTimer(self); self._timer.setSingleShot(True); self._timer.timeout.connect(self._flush)
        p = QSizePolicy(_POL.Expanding, _POL.Preferred); p.setHeightForWidth(True)
        self.setSizePolicy(p)
        self.setMinimumSize(40, 20)
        self.setMouseTracking(False)

    def set_png(self, data):
        """data: PNG bytes, or ('rgba', width, height, bytes) straight from a matplotlib canvas (faster)."""
        if isinstance(data, tuple):
            _k, w_, h_, buf = data
            pm = QtGui.QPixmap.fromImage(QtGui.QImage(buf, w_, h_, w_ * 4, QtGui.QImage.Format.Format_RGBA8888).copy())
        else:
            pm = QtGui.QPixmap()
            if not pm.loadFromData(data):
                return
        had = self._pm
        self._pm = pm
        if had is None or had.size() != pm.size():
            self.updateGeometry()
        self.update()

    def resizeEvent(self, e):
        super().resizeEvent(e)
        if self.resized is not None:
            self.resized(self.width(), self.heightForWidth(self.width()))

    def hasHeightForWidth(self): return True

    def heightForWidth(self, w):
        return int(w * self._pm.height() / self._pm.width()) if self._pm else 20

    def sizeHint(self):
        return self._pm.size() if self._pm else QSize(40, 20)

    def minimumSizeHint(self): return QSize(40, 20)

    def set_overlay(self, ov=None):
        """Paint over the picture (None: nothing). ov: dict with, in picture pixels (y down),
            lines=[(x0, y0, x1, y1, width, colour)], rects=[(x, y, w, h, fill colour, fill alpha, edge colour)],
            texts=[(x, y, text, colour, font family, pixel size, 'left' | 'center' | 'right', 'top' | 'center' | 'bottom' |
                    'baseline')].
        The viewer paints tick marks, numbers and peak labels this way while a chromatogram zooms (much cheaper than
        matplotlib's), and the band of a range selection."""
        self._ov = ov
        self.update()

    def set_frame(self, data, ov):
        """A new picture and its overlay at once (one repaint)."""
        self._ov = ov
        self.set_png(data)

    def paintEvent(self, e):
        if self._pm is None:
            return
        p = QtGui.QPainter(self)
        # a picture drawn at the size it is shown (zoom frames) needs no smoothing; the full drawings are scaled down
        p.setRenderHint(QtGui.QPainter.RenderHint.SmoothPixmapTransform,
                        abs(self._pm.width() - self.width() * self.devicePixelRatioF()) > 1)
        h = self.heightForWidth(self.width())
        p.drawPixmap(QRect(0, 0, self.width(), h), self._pm)
        if self._ov:
            p.setRenderHint(QtGui.QPainter.RenderHint.Antialiasing)
            p.setRenderHint(QtGui.QPainter.RenderHint.TextAntialiasing)
            p.scale(self.width() / self._pm.width(), h / self._pm.height())     # picture pixels -> screen
            self._paint_overlay(p, self._ov)

    def _font(self, family, px):
        key = (family, round(px * 4))
        f = self._fonts.get(key)
        if f is None:
            f = QtGui.QFont(family); f.setPixelSize(max(1, round(px))); f.setHintingPreference(QtGui.QFont.HintingPreference.PreferNoHinting)
            self._fonts[key] = f = (f, QtGui.QFontMetricsF(f))
        return f

    def _paint_overlay(self, p, ov):
        for x, y, w_, h_, fill, alpha, edge in ov.get('rects', ()):
            c = QtGui.QColor(fill); c.setAlphaF(alpha)
            r = QtCore.QRectF(x, y, w_, h_)
            p.fillRect(r, c)
            if edge:
                p.setPen(QtGui.QPen(QtGui.QColor(edge), 1.5)); p.drawLine(r.topLeft(), r.bottomLeft()); p.drawLine(r.topRight(), r.bottomRight())
        pen = None
        for x0, y0, x1, y1, width, col in ov.get('lines', ()):
            if pen is None or pen[0] != (width, col):
                q = QtGui.QPen(QtGui.QColor(col), width); q.setCapStyle(Qt.PenCapStyle.FlatCap)
                p.setPen(q); pen = ((width, col), q)
            p.drawLine(QtCore.QLineF(x0, y0, x1, y1))
        for x, y, text, col, family, px, ha, va in ov.get('texts', ()):
            f, fm = self._font(family, px)
            p.setFont(f); p.setPen(QtGui.QColor(col))
            w_ = fm.horizontalAdvance(text)
            x0 = x - {'left': 0, 'center': w_ / 2, 'right': w_}.get(ha, 0)
            base = {'top': y + fm.ascent(), 'bottom': y - fm.descent(), 'center': y + (fm.ascent() - fm.descent()) / 2}.get(va, y)
            p.drawText(QtCore.QPointF(x0, base), text)

    # ---- mouse -> DOM-like events (the viewer's zoom / pan code was written for these)
    def _flush(self):
        pend, self._pend = self._pend, None
        if pend is not None and self.handler is not None:
            self.handler(pend)

    _BUTTONS = {Qt.MouseButton.LeftButton: 'left', Qt.MouseButton.RightButton: 'right', Qt.MouseButton.MiddleButton: 'middle'}

    def _event(self, typ, e, **extra):
        pos = e.position() if hasattr(e, 'position') else QtCore.QPointF(0, 0)
        mods = e.modifiers()
        if hasattr(e, 'button') and e.button() in self._BUTTONS:
            extra.setdefault('button', self._BUTTONS[e.button()])
        return dict(type=typ, relativeX=pos.x(), relativeY=pos.y(), boundingRectWidth=self.width(),
                    boundingRectHeight=self.heightForWidth(self.width()),
                    ctrlKey=bool(mods & Qt.KeyboardModifier.ControlModifier),
                    shiftKey=bool(mods & Qt.KeyboardModifier.ShiftModifier), **extra)

    def _emit_now(self, typ, e, **extra):
        if self.handler is None:
            return False
        self._flush()                                      # keep the order of events
        self.handler(self._event(typ, e, **extra))
        return True

    def mousePressEvent(self, e):
        self._rpress = e.position() if e.button() == Qt.MouseButton.RightButton else None
        if e.button() in self._BUTTONS and self._emit_now('mousedown', e):
            self.setCursor(Qt.CursorShape.ClosedHandCursor if e.button() != Qt.MouseButton.LeftButton
                           else Qt.CursorShape.SizeHorCursor)              # left: select a range, other buttons: pan

    def mouseMoveEvent(self, e):                           # a slow redraw must not queue up one call per pixel: keep the last
        if self.handler is not None:
            self._pend = self._event('mousemove', e)
            self._timer.start(0)

    def mouseReleaseEvent(self, e):
        if self._emit_now('mouseup', e):
            self.unsetCursor()
        p, self._rpress = self._rpress, None
        if (e.button() == Qt.MouseButton.RightButton and p is not None and self.context is not None
                and (e.position() - p).manhattanLength() < 5):
            self.context(e.globalPosition().toPoint(), self._event('context', e))

    def mouseDoubleClickEvent(self, e):
        self._emit_now('dblclick', e)

    def leaveEvent(self, e):
        if self.handler:
            self._flush()
            self.handler(dict(type='mouseleave'))

    def wheelEvent(self, e):
        if self.handler is None:
            e.ignore(); return
        notches = e.angleDelta().y() / 120.0                # a mouse notch is 120; touchpads send small fractions
        if not notches:
            e.accept(); return
        sign = -1 if notches > 0 else 1
        pend = self._pend
        if pend is not None and pend['type'] == 'wheel' and (1 if pend['deltaY'] > 0 else -1) == sign:
            pend['steps'] += 1; pend['notches'] += notches
            pend['relativeX'] = e.position().x(); pend['relativeY'] = e.position().y()
        else:
            self._flush()
            self._pend = self._event('wheel', e, deltaY=float(sign), steps=1, notches=notches)
        self._timer.start(0)
        e.accept()


class Image(Widget):
    def __init__(self, value=b'', format='png', layout=None, **kw):
        super().__init__(layout, **kw)
        self._value = b''
        self._init_qt(_ImageView())
        if value:
            self.value = value

    @property
    def value(self): return self._value

    @value.setter
    def value(self, v):
        self._value = v
        if self.qw is not None:
            self.qw.set_png(v)

    def overlay(self, ov=None):
        """Paint `ov` over the picture (see _ImageView.set_overlay); None: the picture alone."""
        if self.qw is not None:
            self.qw.set_overlay(ov)

    def frame(self, data, ov):
        """A new picture with its overlay, in one repaint (used for the frames of a zoom)."""
        self._value = data
        if self.qw is not None:
            self.qw.set_frame(data, ov)

    def on_resize(self, fn):
        """Call fn(width, height of the picture shown) whenever the image changes size."""
        self.qw.resized = fn

    def on_screen(self):
        """Is any of the image visible now (not scrolled away, not hidden)?"""
        return self.qw is not None and self.qw.isVisible() and not self.qw.visibleRegion().isEmpty()

    def on_context(self, fn):
        """Call fn(global QPoint, event dict as for the mouse handler) on a right click (a right drag is not one)."""
        self.qw.context = fn

    def set_mouse_handler(self, fn):
        """Receive 'mousedown', 'mousemove', 'mouseup', 'mouseleave', 'dblclick' and 'wheel' events (None = off)."""
        self.qw.handler = fn
        self.qw.setMouseTracking(False)
