"""LEGACY: build viewer_core.py from the code cells of the notebook (v3) + Qt patches.

    python tools/notebook_import/make_core.py notebook.ipynb out.py [--force]

viewer_core.py is now edited directly (it is the source of the program); this importer is kept only to bring over code
from a newer notebook. It regenerates the whole file, so it would discard every change made to viewer_core.py since:
write to another file and merge by hand. It refuses to overwrite an existing file without --force, and stops without
writing anything when one of the text anchors it patches is no longer found in the notebook.

The viewer cell is the code cell that contains the line `# @viewer-core`, or else the one that defines `class PDAApp`.
"""
import json, os, re, sys
args = [a for a in sys.argv[1:] if a != '--force']
if len(args) != 2:
    sys.exit(__doc__)
nb, out = args
if os.path.exists(out) and '--force' not in sys.argv:
    sys.exit(f'{out} exists: it would be overwritten (and every hand edit in it lost). Write to another file or pass --force.')
HERE = os.path.dirname(os.path.abspath(__file__))
cells = [''.join(c['source']) for c in json.load(open(nb, encoding='utf-8'))['cells'] if c['cell_type'] == 'code']
found = [c for c in cells if '# @viewer-core' in c] or [c for c in cells if 'class PDAApp' in c]
if len(found) != 1:
    sys.exit(f'Expected exactly one viewer cell (marked "# @viewer-core" or defining class PDAApp), found {len(found)}.')
src = found[0]
missing, ambiguous = [], []
def sub(old, new, n=1):
    global src
    k = src.count(old)
    if not k:
        missing.append(old[:70]); return
    if n == 1 and k > 1:
        ambiguous.append(old[:70])                       # only the first occurrence is patched
    src = src.replace(old, new) if n == 0 else src.replace(old, new, n)
def splice(start, end, new):
    """Replace the text from `start` up to (not including) `end` by `new`."""
    global src
    i, j = src.find(start), src.find(end)
    if i < 0 or j < i:
        missing.append('splice: ' + start[:60]); return
    src = src[:i] + new + src[j:]
sub("STYLE_FILE = 'pda_style.json'", "STYLE_FILE = os.path.join(USER_DIR, 'pda_style.json')")
sub("self.sv_dir = w.Text(value=os.getcwd(),", "self.sv_dir = w.Text(value=os.path.dirname(os.path.abspath(lcd.path)),")
sub("('Notebook folder', os.getcwd())", "('Documents', os.path.join(os.path.expanduser('~'), 'Documents'))")
sub("os.getcwd()", "APP_DIR", 0)
sub("it is loaded automatically when the notebook runs.", "it is loaded automatically when the program starts.")
sub("return p if os.path.isabs(p) else os.path.join(APP_DIR, p)", "return p if os.path.isabs(p) else os.path.join(USER_DIR, p)")
sub("in the notebook folder makes it the default next time", "in your user folder makes it the default next time")
sub("next to the notebook loads automatically", "in your user folder loads automatically")
sub("    CSS = make_css(ACCENT)\n    return st", "    RC.update(theme.mpl_rc())                               # dark / light plot colours\n    CSS = make_css(ACCENT)\n    w.set_accent(ACCENT)\n    return st")
splice("    def _tk_dialog(self, kind, **kw):", "    def native_open(self):", '''    def _tk_dialog(self, kind, **kw):
        """System file / folder dialog (Qt: the native Windows Explorer dialog on Windows)."""
        from PyQt6.QtWidgets import QApplication, QFileDialog
        parent = QApplication.activeWindow()
        if kind == 'file':
            return QFileDialog.getOpenFileName(parent, kw.get('title', ''), kw.get('initialdir', ''),
                                               'Shimadzu LabSolutions data (*.lcd);;All files (*.*)')[0]
        return QFileDialog.getExistingDirectory(parent, kw.get('title', ''), kw.get('initialdir', ''))

''')
splice("    # direct mouse control (optional: needs the ipyevents package)", "    def _pointer(self, e):",
       '''    # direct mouse control on the UV-vis plot (wheel = zoom, drag = pan, double-click = reset)
    def _hook_mouse(self):
        self._mouse = True
        self._mouse_handlers(self.sp_mouse.value)
        self.sp_mouse_note.value = ("<div class='pda-note'>Wheel over a plot zooms around the pointer (UV-vis: shift = X only, ctrl = Y only). "
                                    "On the chromatograms and the mass spectrum the wheel zooms time / m/z and Y follows the data; "
                                    "ctrl+wheel or the wheel over the axis numbers zooms Y. Drag pans; a click on a chromatogram moves "
                                    "the cursor; double-click resets.</div>")

    def _on_mouse_toggle(self, ch):
        self._mouse_handlers(ch['new'])
        self._drag = self._gdrag = None

''')
sub("        if self._mouse is not None:\n            self._mouse.close(); self._mouse = None\n", "        self._mouse = None\n")
sub("""        for l in self._links: l.close()
        for l in self._pylinks: l.unlink()
        self._mouse = None
        if self._root is not None:
            close_tree(self._root); self._root = None
""", """        with w.quiet():                                      # Qt emits change signals while widgets are deleted
            for l in self._links: l.close()
            for l in self._pylinks: l.unlink()
            self._mouse = None
            if self._root is not None:
                close_tree(self._root); self._root = None
""")
sub("        for b in busy: b.disabled = True\n", "        for b in busy: b.disabled = True\n        w.process_events()\n")
sub("        new.ui()                                              # swap the new viewer into the shared container\n        app = new\n",
    "        new.ui()                                              # swap the new viewer into the shared container\n        app = new\n        if on_open: on_open(lcd)\n")
sub("        self.fb_list.observe(S(self._on_fb_select), 'value')\n",
    "        self.fb_list.observe(S(self._on_fb_select), 'value')\n"
    "        self.fb_list.on_double_click(S(lambda: self._open_selected() if self._fb_kind.get(self.fb_list.value) == 'file' else None))\n")

# =================================================================================== %B gradient overlay (added for the Qt program)
GRAD_BLOCK = """
# ------------------------------------------------------------------------------------------------ %B gradient overlay
# The pump's %B time programme is stored in the method inside the .lcd file (LCDFile.method_gradient); it can also be
# typed in. It is drawn on a second y-axis over the chromatogram. All settings live in STYLE['grad'].
GRAD_FILE = None                                            # dict(points, flow, temperature) read from the open file
GRAD_DEFAULT = dict(show=True, ms=False, source='file', manual='', delay=0.0, color='#2E7D32', width=1.3, ls='--',
                    alpha=0.9, fill=False, fill_alpha=0.10, behind=True, points=False, axis=True, follow=True,
                    label='%B', ymin=0.0, ymax=100.0, csv=True,
                    cursor=True, cdot=True, clabel=True, cdec=1, cfollow=True, ccolor='#8C2155', cwidth=1.6, cls='-', nav=True)
_GRAD_RANGE = dict(delay=(-120, 120), width=(0.1, 12), alpha=(0.05, 1), fill_alpha=(0.01, 0.8), ymin=(-1000, 1000),
                   ymax=(-1000, 1000), cwidth=(0.2, 8))


def _clean_grad(v):
    out = dict(GRAD_DEFAULT)
    for k, x in dict(v or {}).items():
        if k not in GRAD_DEFAULT:
            continue
        d = GRAD_DEFAULT[k]
        try:
            if isinstance(d, bool): x = bool(x)
            elif isinstance(d, int): x = int(np.clip(int(x), 0, 3))
            elif isinstance(d, float): x = float(np.clip(float(x), *_GRAD_RANGE[k]))
            elif k in ('color', 'ccolor'): x = mcolors.to_hex(x)
            elif k in ('ls', 'cls'): x = x if x in ('-', '--', ':', '-.') else d
            elif k == 'source': x = x if x in ('file', 'manual') else d
            else: x = str(x)
        except (TypeError, ValueError):
            continue
        out[k] = x
    if out['ymax'] <= out['ymin']:
        out['ymin'], out['ymax'] = GRAD_DEFAULT['ymin'], GRAD_DEFAULT['ymax']
    return out


def parse_gradient(text):
    \"\"\"'0:10, 40:50, 41:95' (time min : %B, separated by commas, semicolons or lines; use a dot for decimals)
    -> ([(t, %B), ...], error message or '').\"\"\"
    nums = re.findall(r'[-+]?(?:\\d+\\.?\\d*|\\.\\d+)(?:[eE][-+]?\\d+)?', re.sub(r'[:;,\\t]', ' ', text or ''))
    if not nums:
        return None, ''
    if len(nums) % 2 or len(nums) < 4:
        return None, 'Give at least two time:%B pairs, e.g. 0:10, 40:50, 41:95.'
    pts = [(float(a), float(b)) for a, b in zip(nums[::2], nums[1::2])]
    if any(b[0] < a[0] for a, b in zip(pts, pts[1:])):
        return None, 'The times must not decrease.'
    return pts, ''


def grad_curve():
    \"\"\"(times in min, %B) of the programme to draw, shifted by the delay; None when there is nothing to draw.\"\"\"
    g = STYLE['grad']
    pts = parse_gradient(g['manual'])[0] if g['source'] == 'manual' else (GRAD_FILE or {}).get('points')
    if not pts or len(pts) < 2:
        return None
    return np.array([p[0] for p in pts]) + g['delay'], np.array([p[1] for p in pts], float)


def grad_color():
    \"\"\"Colour of the %B curve (the default green is replaced by a lighter one on the dark theme).\"\"\"
    c = STYLE['grad']['color']
    return '#66BB6A' if theme.is_dark() and c.lower() == GRAD_DEFAULT['color'].lower() else c


def grad_wanted(ms=False):
    g = STYLE['grad']
    return bool(g['show'] and (g['ms'] or not ms) and grad_curve() is not None)


def grad_margin(ms=False):
    \"\"\"Inches taken from the plot width for the right-hand %B axis (the figure keeps its size).\"\"\"
    g = STYLE['grad']
    if not (grad_wanted(ms) and g['axis']):
        return 0.0
    fs, ls = STYLE['font_size'], STYLE['label_size']
    need = (0.5 * fs + 3.5 + 1.9 * fs + (5 + 1.3 * ls if g['label'] else 0)) / 72.0
    return max(0.0, need - 0.25 + 0.03)


def draw_gradient(ax, v0, v1, ms=False):
    \"\"\"Draw the %B programme on a twin y-axis of ax. Returns that axis (or None).\"\"\"
    if not grad_wanted(ms):
        return None
    from matplotlib.ticker import AutoMinorLocator, MaxNLocator
    g = STYLE['grad']; tt, yy = grad_curve(); col = grad_color()
    ax2 = ax.twinx()
    ax2.plot(tt, yy, color=col, lw=g['width'] * STYLE['line_scale'], ls=g['ls'], alpha=g['alpha'],
             marker='o' if g['points'] else None, ms=3.5, solid_capstyle='butt')
    if g['fill']:
        ax2.fill_between(tt, g['ymin'], yy, color=col, alpha=g['fill_alpha'], lw=0)
    ax2.set_xlim(v0, v1); ax2.set_ylim(g['ymin'], g['ymax'])
    if g['behind']:                                             # the axes with the larger zorder is drawn on top
        ax.set_zorder(2); ax2.set_zorder(1); ax.patch.set_visible(False)
    else:
        ax.set_zorder(1); ax2.set_zorder(2)
    if g['axis']:
        c = col if g['follow'] else 'black'
        ax2.yaxis.set_major_locator(MaxNLocator(nbins=6, steps=[1, 2, 2.5, 5, 10]))
        if STYLE['minor']:
            ax2.yaxis.set_minor_locator(AutoMinorLocator(2))
        ax2.tick_params(axis='y', which='both', colors=c)
        ax2.set_ylabel(g['label'], color=c)
        ax.tick_params(axis='y', which='both', right=False)     # the %B ticks replace the mirrored mAU ticks
        for a in (ax, ax2):
            a.spines['right'].set_color(c)
    else:
        ax2.yaxis.set_visible(False); ax2.spines['right'].set_visible(False)
    return ax2


"""
GRAD_PAGE = """
    # ---- %B gradient overlay: controls (tab 'Gradient (%B)')
    _GRAD_WIDGETS = (('g_show', 'show'), ('g_ms', 'ms'), ('g_src', 'source'), ('g_man', 'manual'), ('g_delay', 'delay'),
                     ('g_color', 'color'), ('g_width', 'width'), ('g_ls', 'ls'), ('g_alpha', 'alpha'), ('g_fill', 'fill'),
                     ('g_fill_a', 'fill_alpha'), ('g_behind', 'behind'), ('g_pts', 'points'), ('g_axis', 'axis'),
                     ('g_follow', 'follow'), ('g_label', 'label'), ('g_ymin', 'ymin'), ('g_ymax', 'ymax'), ('g_csv', 'csv'),
                     ('g_cur', 'cursor'), ('g_cdot', 'cdot'), ('g_clab', 'clabel'), ('g_cdec', 'cdec'), ('g_cfollow', 'cfollow'),
                     ('g_ccol', 'ccolor'), ('g_cw', 'cwidth'), ('g_cls', 'cls'), ('g_nav', 'nav'))

    def _grad_page(self, page, row, note):
        px = lambda v: w.Layout(width=f'{v}px')
        D = lambda d, dw=150: dict(description=d, style={'description_width': f'{dw}px'})
        sub = lambda s: w.HTML(f"<div class='pda-sub'>{s}</div>")
        self._glock = True
        self.g_show = w.Checkbox(True, description='Show the %B gradient over the chromatogram', indent=False, layout=px(330))
        self.g_ms = w.Checkbox(False, description='Also on the MS chromatograms', indent=False, layout=px(250))
        self.g_src = w.ToggleButtons(options=[('From the .lcd method', 'file'), ('Typed in', 'manual')], value='file',
                                     style={'button_width': '150px'})
        self.g_man = w.Text(value='', placeholder='time:%B points, e.g.  0:10, 40:50, 41:95, 51:95, 53:5, 63:5',
                            continuous_update=False, layout=w.Layout(flex='1 1 auto', width='auto', min_width='420px'),
                            **D('Gradient points', 110))
        self.g_info = w.HTML()
        self.g_delay = w.BoundedFloatText(value=0.0, min=-120, max=120, step=0.05, layout=px(250), **D('Delay (min)', 150))
        self.g_delay.tooltip = ('Shifts the curve to the right. The programme is the pump setting; the composition reaches the column '
                                'after the dwell time (dwell volume / flow) and the detector a little later.')
        self.g_color = w.ColorPicker(concise=False, layout=px(250), **D('Colour', 150))
        self.g_width = w.BoundedFloatText(value=1.3, min=0.1, max=12, step=0.1, layout=px(250), **D('Line width (pt)', 150))
        self.g_ls = w.Dropdown(options=[('solid', '-'), ('dashed', '--'), ('dotted', ':'), ('dash-dot', '-.')], value='--',
                               layout=px(250), **D('Line style', 150))
        self.g_alpha = w.FloatSlider(value=0.9, min=0.05, max=1.0, step=0.05, continuous_update=False, readout_format='.2f',
                                     layout=px(380), **D('Opacity', 150))
        self.g_fill = w.Checkbox(False, description='Fill under the curve', indent=False, layout=px(200))
        self.g_fill_a = w.FloatSlider(value=0.1, min=0.01, max=0.8, step=0.01, continuous_update=False, readout_format='.2f',
                                      layout=px(380), **D('Fill opacity', 150))
        self.g_behind = w.Checkbox(True, description='Draw behind the traces', indent=False, layout=px(220))
        self.g_pts = w.Checkbox(False, description='Mark the gradient points', indent=False, layout=px(220))
        self.g_axis = w.Checkbox(True, description='Show the %B axis on the right', indent=False, layout=px(260))
        self.g_follow = w.Checkbox(True, description='Axis in the line colour', indent=False, layout=px(220))
        self.g_label = w.Text(value='%B', continuous_update=False, layout=px(250), **D('Axis label', 150))
        self.g_ymin = w.BoundedFloatText(value=0, min=-1000, max=1000, step=5, layout=px(250), **D('%B axis from', 150))
        self.g_ymax = w.BoundedFloatText(value=100, min=-1000, max=1000, step=5, layout=px(250), **D('to', 150))
        self.g_csv = w.Checkbox(True, description='Add a %B column to the chromatogram CSV', indent=False, layout=px(330))
        self.g_cur = w.Checkbox(True, description='Show the %B at the time cursor on the graph', indent=False, layout=px(330))
        self.g_cdot = w.Checkbox(True, description='Dot on the curve', indent=False, layout=px(130))
        self.g_clab = w.Checkbox(True, description='Value label', indent=False, layout=px(120))
        self.g_cdec = w.BoundedIntText(value=1, min=0, max=3, step=1, layout=px(250), **D('Decimals', 150))
        self.g_cfollow = w.Checkbox(True, description='Same colour as the gradient curve', indent=False, layout=px(260))
        self.g_ccol = w.ColorPicker(concise=False, layout=px(250), **D('Guide colour', 150))
        self.g_cw = w.BoundedFloatText(value=1.6, min=0.2, max=8, step=0.1, layout=px(250), **D('Guide width (pt)', 150))
        self.g_cls = w.Dropdown(options=[('solid', '-'), ('dashed', '--'), ('dotted', ':'), ('dash-dot', '-.')], value='-',
                                layout=px(250), **D('Guide style', 150))
        self.g_nav = w.Checkbox(True, description='Show the %B in the control bar (next to the buttons)', indent=False, layout=px(380))
        self.g_now = w.HTML()
        self.g_reset = w.Button(description='Reset gradient style', layout=px(160))
        for a, k in self._GRAD_WIDGETS:
            getattr(self, a).observe(self._safe(lambda ch, k=k: self._on_grad(k, ch)), 'value')
        self.g_reset.on_click(self._safe(lambda _b: self._grad_reset()))
        self._glock = False
        self._grad_ready = True
        self._push_grad()
        return page(row(self.g_show, self.g_ms), row(self.g_src), row(self.g_man), self.g_info,
                    w.HBox([w.VBox([sub('Line'), self.g_color, self.g_width, self.g_ls, self.g_alpha, row(self.g_fill),
                                    self.g_fill_a, row(self.g_behind, self.g_pts),
                                    sub('%B at the time cursor'), row(self.g_cur), row(self.g_cdot, self.g_clab), self.g_cdec,
                                    row(self.g_cfollow), self.g_ccol, self.g_cw, self.g_cls, row(self.g_nav)],
                                   layout=w.Layout(width='49%', min_width='460px')),
                            w.VBox([sub('Axis and timing'), row(self.g_axis, self.g_follow), self.g_label, self.g_ymin,
                                    self.g_ymax, self.g_delay, row(self.g_csv), row(self.g_reset)],
                                   layout=w.Layout(width='49%', min_width='460px'))],
                           layout=w.Layout(align_items='flex-start', flex_flow='row wrap', justify_content='space-between')),
                    note('The %B curve is the pump programme stored in the method of the .lcd file (read automatically) or the points '
                         'you type; the chromatogram keeps the left axis. Everything here is part of the style: <i>Save style</i> in '
                         'the Display tab keeps it, and saved figures and the CSV export include the overlay.'))

    def _on_grad(self, key, ch):
        if self._glock:
            return
        g = dict(STYLE['grad']); g[key] = ch['new']
        STYLE['grad'] = _clean_grad(g)
        self._push_grad()
        self._redraw_grad()

    def _grad_reset(self):
        STYLE['grad'] = dict(GRAD_DEFAULT)
        self._push_grad(); self._redraw_grad()

    def _redraw_grad(self):
        self.draw_main()
        if self.ms_ok:
            self.draw_ms_chrom()
        self._export_preview()

    def _push_grad(self):
        \"\"\"STYLE['grad'] -> the Gradient tab widgets (no redraw).\"\"\"
        if not getattr(self, '_grad_ready', False):
            return
        g = STYLE['grad']; self._glock = True
        try:
            for a, k in self._GRAD_WIDGETS:
                wd = getattr(self, a)
                if wd.value != g[k]:
                    wd.value = g[k]
            man = g['source'] == 'manual'
            self.g_man.disabled = not man
            for a in ('g_fill_a',):
                getattr(self, a).disabled = not g['fill']
            for a in ('g_label', 'g_ymin', 'g_ymax', 'g_follow'):
                getattr(self, a).disabled = not g['axis']
            for a in ('g_cdot', 'g_clab', 'g_cdec', 'g_cfollow', 'g_cw', 'g_cls'):
                getattr(self, a).disabled = not g['cursor']
            self.g_ccol.disabled = not g['cursor'] or g['cfollow']
            if man:
                pts, err = parse_gradient(g['manual'])
                msg = (f"<span class='pda-err'>{html.escape(err)}</span>" if err else
                       ("<span class='pda-note'>Type the programme above (time in min : %B).</span>" if not pts else
                        "<span class='pda-note'>" + self._grad_text(pts) + '</span>'))
            elif GRAD_FILE:
                fl = GRAD_FILE.get('flow')
                msg = ("<span class='pda-note'>From the method stored in the file: " + self._grad_text(GRAD_FILE['points'])
                       + (f'; flow {fl:g} mL/min' if fl else '') + '.</span>')
            else:
                msg = ("<span class='pda-err'>No %B programme was found in this file.</span> "
                       "<span class='pda-note'>Choose “Typed in” and enter it.</span>")
            self.g_info.value = f"<div style='margin:2px 0 4px'>{msg}</div>"
        finally:
            self._glock = False

    # ---- %B at the time cursor: guide line + dot + label on the graph (animated, so cheap to move) and a readout in the control bar
    def _make_gcur(self, ax2, v0, v1):
        g = STYLE['grad']; self._gcur = []; self._gcfg = None
        if ax2 is None or not g['cursor']:
            return
        col = grad_color() if g['cfollow'] else g['ccolor']                # the guide follows the gradient colour
        line = ax2.plot([], [], color=col, lw=g['cwidth'] * STYLE['line_scale'], ls=g['cls'], animated=True, zorder=20,
                        solid_capstyle='butt')[0]
        dot = ax2.plot([], [], 'o', color=col, ms=5.5, animated=True, zorder=21, clip_on=False)[0] if g['cdot'] else None
        txt = ax2.text(v1, 0, '', color=col, fontsize=STYLE['font_size'], ha='right', va='bottom', animated=True,
                       zorder=22) if g['clabel'] else None
        self._gcur = [a for a in (line, dot, txt) if a is not None]
        self._gcfg = (line, dot, txt, v0, v1)

    def _gcur_update(self, tt):
        \"\"\"Move the %B guide to time tt, update the control-bar readout; returns the artists to draw.\"\"\"
        g = STYLE['grad']; gc = grad_curve()
        y = float(np.interp(tt, gc[0], gc[1], left=np.nan, right=np.nan)) if gc is not None else float('nan')
        ok = y == y
        if getattr(self, 'g_now', None) is not None:
            col = grad_color()
            s = f"<span style='color:{col};font-weight:600'>%B {y:.{g['cdec']}f}</span>" if (ok and g['nav']) else ''
            if self.g_now.value != s:
                self.g_now.value = s
        cfg = getattr(self, '_gcfg', None)
        if not cfg:
            return []
        line, dot, txt, v0, v1 = cfg
        show = ok and g['show']
        for a in self._gcur:
            a.set_visible(show)
        if show:
            line.set_data([tt, v1], [y, y])
            if dot is not None:
                dot.set_data([tt], [y])
            if txt is not None:
                rng = g['ymax'] - g['ymin']
                top = y > g['ymin'] + 0.9 * rng
                txt.set_position((v1 - 0.006 * (v1 - v0), y + (-1 if top else 1) * 0.015 * rng))
                txt.set_va('top' if top else 'bottom')
                txt.set_text(f"{y:.{g['cdec']}f}%")
        return [a for a in self._gcur if a.get_visible()]

    @staticmethod
    def _grad_text(pts):
        return ' → '.join(f'{b:g}% at {a:g} min' for a, b in pts[:12]) + (' …' if len(pts) > 12 else '')

"""
GRAD_CSV = """        if grad_wanted(False) and STYLE['grad']['csv']:
            gt, gy = grad_curve()
            cols.append(('B (%)', np.interp(t[m], gt, gy, left=np.nan, right=np.nan)))
"""
def gsub(old, new, n=1):
    global src
    k = src.count(old)
    if not k:
        missing.append('GRAD: ' + old[:70]); return
    if n == 1 and k > 1:
        ambiguous.append('GRAD: ' + old[:70])
    src = src.replace(old, new, n)
gsub("STYLE_DEFAULT = dict(", GRAD_BLOCK + "STYLE_DEFAULT = dict(")
gsub("    spec={}, mss={})", "    spec={}, mss={}, grad=dict(GRAD_DEFAULT))")
gsub("            elif isinstance(d, dict):                         # per-plot settings", "            elif k == 'grad': v = _clean_grad(v)\n            elif isinstance(d, dict):                         # per-plot settings")
gsub("'cmap', 'fill_alpha')}", "'cmap', 'fill_alpha', 'grad')}")
gsub("    global lcd, t, wl, A\n    new = LCDFile(path)", "    global lcd, t, wl, A, GRAD_FILE\n    new = LCDFile(path)")
gsub("    prev = (lcd, t, wl, A)\n    lcd, t, wl, A = new, nt, nwl, nA\n",
     "    prev = (lcd, t, wl, A, GRAD_FILE)\n    lcd, t, wl, A = new, nt, nwl, nA\n    try:\n        GRAD_FILE = new.method_gradient()\n    except Exception:\n        GRAD_FILE = None\n")
gsub("    global lcd, t, wl, A\n    lcd, t, wl, A = prev", "    global lcd, t, wl, A, GRAD_FILE\n    lcd, t, wl, A, GRAD_FILE = prev")
# chromatogram plot
gsub("        f = self.figC; f.clear()\n        ax = place(f, M_LEFT, M_BOT, AXW_C, AX_H)",
     "        f = self.figC; f.clear(); axw = max(AXW_C - grad_margin(False), 1.0)\n        ax = place(f, M_LEFT, M_BOT, axw, AX_H)")
gsub("            label_peaks(ax, marks, v0, v1, y0, y1, AXW_C, AX_H)", "            label_peaks(ax, marks, v0, v1, y0, y1, axw, AX_H)")
gsub("        minor_ticks(ax)\n        ax.set_xlabel('Time (min)')\n        ax.set_ylabel({'overlay'", "        minor_ticks(ax)\n        self._make_gcur(draw_gradient(ax, v0, v1, False), v0, v1)\n        ax.set_xlabel('Time (min)')\n        ax.set_ylabel({'overlay'")
# MS chromatogram plot
gsub("        f = self.figMC; f.clear(); bot = M_BOT - 0.07; axh = MS_H - bot - M_TOP\n        ax = place(f, M_LEFT, bot, AXW_C, axh)",
     "        f = self.figMC; f.clear(); bot = M_BOT - 0.07; axh = MS_H - bot - M_TOP; axw = max(AXW_C - grad_margin(True), 1.0)\n        ax = place(f, M_LEFT, bot, axw, axh)")
gsub("            label_peaks(ax, marks, v0, v1, y0, y1, AXW_C, axh)", "            label_peaks(ax, marks, v0, v1, y0, y1, axw, axh)")
gsub("        minor_ticks(ax)\n        ax.set_xlabel('Time (min)'); ax.set_ylabel('Normalized intensity'", "        minor_ticks(ax)\n        draw_gradient(ax, v0, v1, True)\n        ax.set_xlabel('Time (min)'); ax.set_ylabel('Normalized intensity'")
# %B at the cursor: blit, saving without the cursor, control-bar readout
gsub("        for ln in lines: ln.set_xdata([tt, tt])\n        fig.canvas.restore_region(self.bg[key])\n        for ln in lines: fig.draw_artist(ln)\n",
     "        for ln in lines: ln.set_xdata([tt, tt])\n        extra = self._gcur_update(tt) if key == 'C' else []\n        fig.canvas.restore_region(self.bg[key])\n        for ln in lines: fig.draw_artist(ln)\n        for a in extra: fig.draw_artist(a)\n")
gsub("                    if cur is not None: cur.set_visible(bool(self.sv_cursor.value))\n",
     "                    if cur is not None: cur.set_visible(bool(self.sv_cursor.value))\n                    gprev = [(a, a.get_visible()) for a in getattr(self, '_gcur', [])] if k == 'chrom' else []\n                    for a, v in gprev: a.set_visible(v and bool(self.sv_cursor.value))\n")
gsub("                        if cur is not None: cur.set_visible(was)\n", "                        if cur is not None: cur.set_visible(was)\n                        for a, v in gprev: a.set_visible(v)\n")
gsub("        right = w.VBox([w.HBox([self.btn_prev, self.btn_next, self.jump], layout=w.Layout(align_items='center')),\n                        w.HBox([self.btn_pin, self.btn_unpin, self.btn_lmax],",
     "        right = w.VBox([w.HBox([self.btn_prev, self.btn_next, self.jump], layout=w.Layout(align_items='center')),\n                        w.HBox([self.btn_pin, self.btn_unpin, self.btn_lmax, self.g_now],")
# tab, style sync, CSV
gsub("        # display style\n        sub = lambda s:", "        pages.append(self._grad_page(page, row, note)); names.append('Gradient (%B)')\n        # display style\n        sub = lambda s:")
gsub("            for p in self.pw:\n                self._push_panel(p)\n        finally:\n            self._slock = False\n", "            for p in self.pw:\n                self._push_panel(p)\n            self._push_grad()\n        finally:\n            self._slock = False\n")
gsub("        rng = ', zoomed range' if self.ex_range.value else ''\n        return dict(title=f'Chromatogram{rng}'", GRAD_CSV + "        rng = ', zoomed range' if self.ex_range.value else ''\n        return dict(title=f'Chromatogram{rng}'")
gsub("    def _head_html(self):", GRAD_PAGE + "    def _head_html(self):")
gsub("lcd = t = wl = A = None            # the open file (set by load_lcd)", "lcd = t = wl = A = None            # the open file (set by load_lcd)")


# ------------------------------------------------------------------------------------------------ light / dark theme
import re as _re
src = _re.sub(r"Figure\(figsize=", "Figure(facecolor=theme.T['fig_bg'], figsize=", src)
gsub("PALETTE, PIN_COLORS, ACCENT, INK = list(st['palette']), list(st['pins']), st['accent'], st['ink']",
     "PALETTE, PIN_COLORS, ACCENT, INK = list(st['palette']), list(st['pins']), st['accent'], theme.lighten_ink(st['ink'])")
gsub("        self.figH.set_size_inches(CHROM_W + SPEC_W, HEAT_H)\n        if self.ms_ok:\n            G = panel_geom('mss')",
     "        self.figH.set_size_inches(CHROM_W + SPEC_W, HEAT_H)\n        for _f in (self.figC, self.figS, self.figH) + ((self.figMC, self.figMS) if self.ms_ok else ()):\n            _f.set_facecolor(theme.T['fig_bg'])\n        if self.ms_ok:\n            G = panel_geom('mss')")
gsub("        fmt, dpi = self.sv_fmt.value, int(self.sv_dpi.value); saved = []\n        try:\n            os.makedirs(folder, exist_ok=True)",
     "        fmt, dpi = self.sv_fmt.value, int(self.sv_dpi.value); saved = []\n        relight = theme.is_dark() and SAVE_LIGHT              # figures are written with the light theme\n        if relight:\n            theme.set('light'); apply_style(STYLE); self.restyle()\n        try:\n            os.makedirs(folder, exist_ok=True)")
gsub("            self._heat_key = None                            # saving at another dpi leaves the Agg canvases stale: redraw\n",
     "            if relight:\n                theme.set('dark'); apply_style(STYLE); self.restyle()\n            self._heat_key = None                            # saving at another dpi leaves the Agg canvases stale: redraw\n")
gsub("kw = dict(dpi=dpi, format=fmt, facecolor='white',", "kw = dict(dpi=dpi, format=fmt, facecolor=theme.T['fig_bg'],")
gsub("            with open(p, 'w', encoding='utf-8') as fh:\n                json.dump(STYLE, fh, indent=1)", "            os.makedirs(os.path.dirname(p) or '.', exist_ok=True)\n            with open(p, 'w', encoding='utf-8') as fh:\n                json.dump(STYLE, fh, indent=1)")

sub("            f = 0.8 if e.get('deltaY', 0) < 0 else 1.25      # wheel up = zoom in", "            f = (0.8 if e.get('deltaY', 0) < 0 else 1.25) ** max(int(e.get('steps', 1)), 1)      # wheel up = zoom in")
sub("description='Mouse on the spectrum: wheel = zoom, drag = pan, double-click = reset'", "description='Mouse on the plots: wheel = zoom, drag = pan, click = cursor, double-click = reset'")

for _patch in ('ms_patch.py', 'formats_patch.py', 'speed_patch.py', 'refs_patch.py'):
    exec(open(os.path.join(HERE, _patch), encoding='utf-8').read())

sub("""def to_png(fig):
    arr = np.asarray(fig.canvas.buffer_rgba())
    bio = io.BytesIO(); PILImage.fromarray(arr).save(bio, format='PNG', compress_level=1)
    return bio.getvalue()
""", """def to_png(fig):
    \"\"\"The rendered canvas for the Qt image view: raw RGBA, so there is no PNG encode / decode round trip.\"\"\"
    arr = np.ascontiguousarray(np.asarray(fig.canvas.buffer_rgba()))
    return ('rgba', arr.shape[1], arr.shape[0], arr.tobytes())
""")

header = '''"""
viewer_core.py - the PDA + MS viewer / integrator of LC_reader_version_3.ipynb, running on Qt instead of Jupyter.

The analysis, plotting and export code is the notebook's; the widget layer is different (qtwidgets.py provides the
ipywidgets-style classes on top of PyQt6), plus native file dialogs and mouse handling, and the %B gradient overlay.
Regenerate from a newer notebook with make_core.py. Use `start(path)` to open a file and `app.ui()` for the widget.
"""
import io, os, re, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import qtwidgets as w
import theme
from matplotlib.figure import Figure
from matplotlib.collections import PolyCollection, LineCollection
from matplotlib.backends.backend_agg import FigureCanvasAgg
from PIL import Image as PILImage
from lcd_reader import LCDFile
from datasources import open_data, is_data_path, kind_of, describe, dir_size, DATA_FILTER
from pda_tools import extract_chromatogram, integrate_window, auto_peaks, noise_sigma, integrate_channels, channel_label, clean_spectrum, find_steps, segmented_baseline

# folder of the program (next to the .exe when frozen): where pda_style.json lives
APP_DIR = os.path.dirname(os.path.abspath(sys.executable if getattr(sys, 'frozen', False) else __file__))

# per-user folder for the saved style (the program folder may be read-only after installation)
USER_DIR = os.path.join(os.environ.get('APPDATA') or os.path.expanduser('~/.config'), 'LCViewer')
SAVE_LIGHT = True                  # saved figures use the light theme even when the dark theme is on screen

lcd = t = wl = A = None            # the open file (set by load_lcd)
app = None                         # viewer of the open file
on_open = None                     # optional callback(lcd) called after another file was opened from the viewer

'''
footer = '''

def refresh_theme():
    """Re-apply the style after theme.set(...) (plot colours follow the light / dark theme) and redraw."""
    apply_style(STYLE)
    if app is not None and app._root is not None:
        app.restyle()


def start(path, dpi=120):
    """Open `path` and return the viewer (call .ui() for its widget)."""
    global app
    load_lcd(path)
    app = PDAApp(dpi=dpi)
    return app
'''
if ambiguous:
    print('anchors found more than once (only the first was patched):', *ambiguous, sep='\n  ')
if missing:
    sys.exit('Not written: these anchors are no longer in the notebook, so their patches would be lost:\n  '
             + '\n  '.join(missing))
open(out, 'w', encoding='utf-8').write(header + src + footer)
print('written:', out)
