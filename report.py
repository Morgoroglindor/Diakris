"""
report.py - a PDF report of the open run: the chromatograms as shown, the peak table, and for every peak its UV-vis
spectrum at the apex (background corrected, λmax marked) next to its mass spectrum.

    report.write(viewer, 'run.pdf')
"""
import io
import os
import time

import matplotlib as mpl
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.figure import Figure

import library
from peak_tools import clean_apex, PURITY_FLAG, PURITY_MIN_SN

A4 = (8.27, 11.69)
INK, GREY, ACC = '#111111', '#777777', '#1F5FBF'
RC = {'font.size': 8, 'axes.linewidth': 0.6, 'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.major.size': 2.5,
      'ytick.major.size': 2.5, 'axes.edgecolor': INK, 'text.color': INK, 'axes.labelcolor': INK, 'xtick.color': INK,
      'ytick.color': INK, 'figure.facecolor': 'white', 'axes.facecolor': 'white', 'pdf.fonttype': 42}
ROWS_PER_PAGE = 34
PEAKS_PER_PAGE = 3


def _png(v, k, dpi=200):
    buf = io.BytesIO()
    v._save_one(k, buf, 'png', dpi, False)
    buf.seek(0)
    return mpl.image.imread(buf, format='png')


def _page(title, sub=''):
    f = Figure(figsize=A4)
    f.text(0.07, 0.965, title, fontsize=13, weight='bold')
    if sub:
        f.text(0.07, 0.948, sub, fontsize=7.5, color=GREY)
    return f


def _image(f, img, top, height):
    """Place a rendered plot `height` (figure fraction) tall under `top`, at most the page width."""
    h, w = img.shape[:2]
    W, H = A4; width = min(0.86, height * H / h * w / W)
    ax = f.add_axes([0.07, top - height, width, height]); ax.imshow(img); ax.axis('off')


def _num(v, dec):
    if v is None or (isinstance(v, float) and not np.isfinite(v)) or v == '':
        return '–'
    if isinstance(v, str):
        return v
    return f'{v:,.0f}' if abs(v) >= 1e4 else f'{v:.{dec}f}'


def _peak_rows(v):
    nums = v._peak_numbers()[0]; ms_ids = {id(q) for q in v.ms_rows}
    tot = {}
    for q in v.rows + v.ms_rows:
        tot[q['ch']] = tot.get(q['ch'], 0) + abs(q['area_min'])
    out = []
    for q in sorted(v.rows + v.ms_rows, key=lambda q: (id(q) in ms_ids, q['ch'], q['rt'])):
        out.append([str(nums.get(id(q), '')), v.name_of(q, id(q) in ms_ids) or '', q['ch'].replace(' [live]', ''),
                    _num(q['rt'], 3), _num(q['height'], 3), _num(q['area_min'], 4),
                    _num(100 * abs(q['area_min']) / (tot[q['ch']] or 1), 2), _num(q.get('fwhm_s'), 1),
                    _num(q.get('sn'), 0), _num(q.get('rs'), 2), _num(q.get('tailing'), 2), _num(q.get('plates'), 0),
                    _num(q.get('purity'), 0) + (' ⚠' if q.get('purity', np.inf) < PURITY_FLAG and q.get('sn', 0) >= PURITY_MIN_SN else '')])
    return out


HEAD = ['#', 'name', 'trace', 'RT (min)', 'height', 'area', 'area %', 'FWHM (s)', 'S/N', 'Rs', 'tailing', 'N', 'purity']
WIDTHS = [0.035, 0.11, 0.17, 0.065, 0.075, 0.08, 0.06, 0.07, 0.055, 0.05, 0.055, 0.07, 0.065]


def _table_pages(pdf, v, sub):
    rows = _peak_rows(v)
    if not rows:
        return
    for p in range(0, len(rows), ROWS_PER_PAGE):
        f = _page('Peak table' + (' (continued)' if p else ''), sub)
        ax = f.add_axes([0.05, 0.06, 0.9, 0.86]); ax.axis('off')
        chunk = rows[p:p + ROWS_PER_PAGE]
        t = ax.table(cellText=chunk, colLabels=HEAD, colWidths=WIDTHS, loc='upper center', cellLoc='right', colLoc='right')
        t.auto_set_font_size(False); t.set_fontsize(6.5); t.scale(1, 1.25)
        for (r, c), cell in t.get_celld().items():
            cell.set_linewidth(0.3); cell.set_edgecolor('#BBBBBB')
            if c in (1, 2):
                cell.set_text_props(ha='left'); cell._loc = 'left'
            if r == 0:
                cell.set_text_props(weight='bold'); cell.set_facecolor('#EEF2F8')
            elif chunk[r - 1][-1].endswith('⚠') and c == len(HEAD) - 1:
                cell.get_text().set_color('#C62828')
        if p == 0:
            f.text(0.05, 0.035, f'S/N: height / noise σ; Rs: resolution to the next peak; tailing: USP, at 5 % height; N: plates, '
                                f'5.54 (tR / w½)²; purity: PDA spectra on both slopes vs the apex, 1000 = same shape '
                                f'(⚠ under {PURITY_FLAG} with S/N ≥ {PURITY_MIN_SN}).', fontsize=6, color=GREY, wrap=True)
        pdf.savefig(f)


def _peaks(v):
    """One representative peak per peak number: the tallest PDA peak, else the tallest MS peak."""
    nums = v._peak_numbers()[0]; best = {}
    cands = [(q, False) for q in (v.rows if v._has_pda() else [])] + [(q, True) for q in v.ms_rows]
    for q, ms in cands:
        n = nums.get(id(q)); cur = best.get(n)
        if cur is None or (cur[1] and not ms) or (cur[1] == ms and abs(q['height']) > abs(cur[0]['height'])):
            best[n] = (q, ms)
    return sorted(((n, q, ms) for n, (q, ms) in best.items()), key=lambda x: v._uv_time(x[1], x[2]))


def _uv_axes(ax, v, q):
    wl, s = clean_apex(v.ds.t, v.ds.wl, v.ds.A, q)
    ax.plot(wl, s, color=INK, lw=0.9)
    for x in library.lambda_max(wl, s):
        y = float(np.interp(x, wl, s))
        ax.annotate(f'{x:.0f}', (x, y), xytext=(0, 3), textcoords='offset points', ha='center', fontsize=6.5, color=ACC)
    ax.axhline(0, color=GREY, lw=0.4)
    ax.set_xlim(max(wl[0], 190), min(wl[-1], 800)); ax.set_xlabel('Wavelength (nm)', fontsize=7)
    ax.set_ylabel('Absorbance (mAU)', fontsize=7); ax.tick_params(labelsize=6.5)
    top = float(np.nanmax(s)) if np.any(np.isfinite(s)) else 1.0
    ax.set_ylim(min(0.0, float(np.nanmin(s))) * 1.05, top * 1.15 if top > 0 else 1.0)


def _ms_axes(ax, v, t):
    sel = v._ev_sel(); tm = v.ds.source.t_min[sel]
    j = int(np.argmin(abs(tm - t)))
    sel, tm, j = v._same_precursor(v.ds.source, sel, tm, j)
    mz, it = v.ms_spectrum(sel[max(0, j - 1):j + 2])
    if not len(mz):
        ax.text(0.5, 0.5, 'no scans', ha='center', transform=ax.transAxes, color=GREY); ax.axis('off'); return
    it = it / it.max() * 100
    ax.vlines(mz, 0, it, color=ACC, lw=0.7)
    hr = getattr(v.ds.source, 'mz_grid', 20) > 100; chosen = []
    for k in np.argsort(it)[::-1]:
        if len(chosen) >= 6: break
        if all(abs(mz[k] - mz[c]) >= (0.05 * (mz.max() - mz.min()) or 1) for c in chosen): chosen.append(k)
    for k in chosen:
        ax.annotate(f'{mz[k]:.{4 if hr else 1}f}', (mz[k], it[k]), xytext=(0, 2), textcoords='offset points', ha='center',
                    fontsize=6.5)
    ax.set_xlim(mz.min() - 10, mz.max() + 10); ax.set_ylim(0, 118)
    ax.set_xlabel('m/z', fontsize=7); ax.set_ylabel('Relative intensity (%)', fontsize=7); ax.tick_params(labelsize=6.5)
    ax.set_title(f'{v.ev_name(v.ev.value)}, {tm[j]:.2f} min', fontsize=7, color=GREY, loc='right')


def _peak_pages(pdf, v, sub):
    peaks = _peaks(v)
    pda, ms = v._has_pda(), v.ms_ok; d = v.ms_delay.value if ms else 0.0
    if not peaks or not (pda or ms):
        return
    for p in range(0, len(peaks), PEAKS_PER_PAGE):
        f = _page('Peaks' + (' (continued)' if p else ''), sub)
        for r, (n, q, is_ms) in enumerate(peaks[p:p + PEAKS_PER_PAGE]):
            top = 0.90 - r * 0.295; t = v._uv_time(q, is_ms)
            nm = v.name_of(q, is_ms)
            bits = [f'Peak {n}', nm, f'{t:.2f} min', f"area {_num(q['area_min'], 4)} ({q['ch'].replace(' [live]', '')})"]
            if q.get('purity') == q.get('purity') and q.get('purity') is not None:
                bits.append(f"purity {q['purity']:.0f}")
            f.text(0.07, top, '  ·  '.join(b for b in bits if b), fontsize=9, weight='bold')
            cols = [c for c in ('uv' if pda and not is_ms else None, 'ms' if ms else None) if c]
            for c_i, c in enumerate(cols):
                w = 0.86 if len(cols) == 1 else 0.39
                ax = f.add_axes([0.09 + c_i * 0.47, top - 0.245, w, 0.205])
                if c == 'uv':
                    _uv_axes(ax, v, q)
                else:
                    _ms_axes(ax, v, t + d)
        pdf.savefig(f)


def write(v, path):
    """Write the report of viewer v to path (.pdf). Returns the number of pages."""
    name = os.path.basename(v.ds.source.path.rstrip('/' + os.sep))
    sub = f'{name}  ·  {time.strftime("%Y-%m-%d %H:%M")}'
    imgs = v._export_look(lambda: [_png(v, 'chrom')] + ([_png(v, 'msc')] if v.ms_ok else []))
    with mpl.rc_context(RC), PdfPages(path) as pdf:
        f = _page('LC viewer report', sub)
        f.text(0.07, 0.928, os.path.abspath(v.ds.source.path), fontsize=7, color=GREY)
        info = [f"{v.ds.t[0]:.2f}–{v.ds.t[-1]:.2f} min", f'{len(v.rows)} PDA peak(s)' if v._has_pda() else 'no PDA spectra']
        if v.ms_ok:
            info.append(f'{len(v.ms_rows)} MS peak(s), {v.ev_name(v.ev.value)}')
        if v.names:
            info.append('named: ' + ', '.join(n['name'] for n in v.names))
        f.text(0.07, 0.912, '  ·  '.join(info), fontsize=7.5, wrap=True)
        h = 0.40 if len(imgs) > 1 else 0.5
        for i, img in enumerate(imgs):
            _image(f, img, 0.89 - i * (h + 0.02), h)
        pdf.savefig(f)
        _table_pages(pdf, v, sub)
        _peak_pages(pdf, v, sub)
        pages = pdf.get_pagecount()
        d = pdf.infodict(); d['Title'] = f'LC viewer report: {name}'; d['Creator'] = 'LC viewer'
    return pages
