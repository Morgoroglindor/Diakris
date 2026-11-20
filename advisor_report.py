"""
advisor_report.py - the method advisor's results as a PDF: the runs and their methods, the advice, the model fit, the
suggested method (table and LabSolutions time programme), its robustness, the plots and the resolution map.

    advisor_report.write(advisor_window, 'advice.pdf')
"""
import io
import re
import textwrap
import time

import matplotlib as mpl
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.figure import Figure

import advisor_core as A

A4 = (8.27, 11.69)
GREY, ERR = '#666666', '#B3261E'
RC = {'font.size': 8, 'figure.facecolor': 'white', 'axes.facecolor': 'white', 'text.color': '#111111', 'pdf.fonttype': 42}


def _plain(html):
    """Text of the advisor's HTML snippets (line breaks kept)."""
    s = re.sub(r'<br\s*/?>|</p>|</li>|</h3>', '\n', html or '')
    s = re.sub(r'<li>', '• ', s)
    s = re.sub(r'<[^>]+>', '', s)
    return s.replace('&lt;', '<').replace('&gt;', '>').replace('&amp;', '&').strip()


class _Pages:
    """Text flowing over A4 pages."""
    def __init__(self, pdf, title):
        self.pdf, self.title, self.f, self.y = pdf, title, None, 0.0

    def _new(self):
        if self.f is not None:
            self.pdf.savefig(self.f)
        self.f = Figure(figsize=A4); self.y = 0.95
        self.f.text(0.07, 0.975, self.title, fontsize=7, color=GREY)

    def head(self, text):
        self.line(text, size=12, weight='bold', gap=0.012)

    def line(self, text, size=8.5, weight='normal', color='#111111', gap=0.0, width=110, mono=False):
        for k, part in enumerate([text] if mono else (textwrap.wrap(text, width) or [''])):
            if self.f is None or self.y < 0.06:
                self._new()
            self.f.text(0.07 if k == 0 else 0.09, self.y, part, fontsize=size, weight=weight, color=color, va='top',
                        family='monospace' if mono else None)
            self.y -= 0.0125 * size / 8.5
        self.y -= gap

    def para(self, text, **kw):
        for ln in text.split('\n'):
            self.line(ln, **kw)
        self.y -= 0.006

    def table(self, head, rows, widths):
        self.line('  '.join(h.ljust(w) for h, w in zip(head, widths)), size=7, weight='bold', mono=True)
        for r in rows:
            self.line('  '.join(str(c).ljust(w) for c, w in zip(r, widths)), size=7, mono=True)
        self.y -= 0.008

    def image(self, fig, height):
        if self.f is None or self.y - height < 0.05:
            self._new()
        buf = io.BytesIO(); fig.savefig(buf, format='png', dpi=170, facecolor='white'); buf.seek(0)
        img = mpl.image.imread(buf, format='png')
        h, w = img.shape[:2]; width = min(0.86, height * A4[1] / h * w / A4[0])
        ax = self.f.add_axes([0.07, self.y - height, width, height]); ax.imshow(img); ax.axis('off')
        self.y -= height + 0.015

    def close(self):
        if self.f is not None:
            self.pdf.savefig(self.f)


def write(win, path):
    """Write the report of advisor window `win` to path. Returns the number of pages."""
    import theme
    col, sy, g = win.column(), win.system(), win.goals()
    with mpl.rc_context(RC), PdfPages(path) as pdf:
        P = _Pages(pdf, f'Method advisor report  ·  {time.strftime("%Y-%m-%d %H:%M")}')
        P.head('Method advisor report')
        P.line(f'Column {col.length:g} x {col.id:g} mm, {col.dp:g} um (total porosity {col.eps_t:g}); dwell volume {sy.dwell_volume:g} mL; '
               f'B = {sy.organic}; {sy.temperature:g} degC; pressure limit {sy.max_pressure:g} bar; detector {sy.detector}'
               + (f' ({sy.additive})' if sy.detector == 'MS' else '') + '.', gap=0.006)
        P.line('Runs', size=10, weight='bold')
        for r in win.runs:
            prog = ', '.join(f'{t:g} min {100 * ph:.0f}%' for t, ph in r.program.as_table())
            P.line(f'{r.name}: {r.flow:g} mL/min, {A.run_temp(r, sy):g} degC, {A.run_organic(r, sy)}; gradient {prog}; '
                   f'{len(r.used())} ticked peak(s)' + (f", targets: {', '.join(p.get('name') or f'{p['rt']:.2f} min' for p in r.used() if p.get('target'))}"
                                                     if any(p.get('target') for p in r.used()) else ''))
        P.line('Goals', size=10, weight='bold')
        P.line(f'Rs >= {g.rs_target:g}' + (' for the target peaks' if g.targets else '') + f'; last peak before {g.max_runtime:g} min; '
               f'flow {g.flow_min:g}-{g.flow_max:g} mL/min; %B {100 * g.phi_min:.0f}-{100 * g.phi_max:.0f}'
               + (f'; temperature {g.temp_min:g}-{g.temp_max:g} degC' if g.temp_vary else '') + '.', gap=0.006)
        if win._advice_html:
            P.line('Advice', size=10, weight='bold'); P.para(_plain(win._advice_html))
        if win.fit is not None:
            f = win.fit
            P.line('Model fit (LSS)', size=10, weight='bold')
            rows = [[f"{i + 1} {f['sets'][0][i].get('name') or ''}".strip(), ', '.join(f'{x:.2f}' for x in f['obs'][:, i]),
                     f"{f['logkw'][i]:.2f}", f"{f['S'][i]:.2f}" + ('' if f['multi'] else ' est.'),
                     f"{f['B'][i]:.0f}" + ('' if f.get('multi_T') else ' typ.'), f"{f['residual'][i]:.3f}"] for i in range(len(f['logkw']))]
            P.table(['#', 'tR in runs (min)', 'log kw', 'S', 'B (K)', 'misfit'], rows, [14, 26, 7, 9, 9, 7])
            for n in f['notes']:
                P.line(n, color=ERR)
        if win._method_html:
            P.line('Suggested method', size=10, weight='bold'); P.para(_plain(win._method_html))
            rows = getattr(win, '_rows', None)
            if rows:
                P.table(['time (min)', '%B', 'flow (mL/min)'], [[f'{a:g}', f'{b:g}', f'{c:g}'] for a, b, c in rows], [11, 7, 13])
                P.line('As a LabSolutions time programme:', weight='bold')
                for ln in A.labsolutions_program(rows, getattr(win, '_rows_T', None)).split('\n'):
                    P.line('  '.join(c.ljust(w) for c, w in zip(ln.split('\t'), (7, 11, 15, 8))), size=7, mono=True)
                P.y -= 0.008
        if win._robust:
            P.line('Robustness', size=10, weight='bold')
            P.table(['change', 'smallest Rs', 'change', 'last peak (min)'],
                    [[r['label'], f"{r['rs_min']:.2f}", f"{r['d_rs']:+.2f}", f"{r['last']:.1f}"] for r in win._robust], [24, 12, 8, 14])
        light = theme.is_dark()
        if light:                                            # the plots in the light theme, as in Diakris' saved figures
            theme.set('light'); win._redraw(); win._draw_map()
        try:
            P.line('Plots', size=10, weight='bold')
            P.image(win.fig, 0.42)
            if win._map is not None:
                P.image(win.map_fig, 0.30)
        finally:
            if light:
                theme.set('dark'); win._redraw(); win._draw_map()
        P.line('Model predictions (LSS retention, gaussian peaks); confirm every suggestion with a run.', color=GREY)
        P.close()
        pages = pdf.get_pagecount()
        pdf.infodict()['Title'] = 'Method advisor report'
    return pages
