"""
viewer_core.py - the PDA + MS viewer / integrator, on Qt (started from LC_reader_version_3.ipynb).

This file is the source of the viewer: edit it directly. (It was first generated from the notebook by
tools/notebook_import/make_core.py; that importer is kept only to bring over code from a newer notebook by hand.)
The widget layer is qtwidgets.py (ipywidgets-style classes on top of PyQt6).

    ds = Dataset.load(path)        # read a file (safe to call off the GUI thread)
    viewer = start(ds)             # the viewer of that file; viewer.ui() is its widget
"""
import io, logging, os, re, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import icons
from PyQt6 import QtCore
import qtwidgets as w
import theme
import formula, library
from peak_tools import peak_metrics, peak_purity, clean_apex, fit_window, fit_auto, PURITY_FLAG, PURITY_MIN_SN
from matplotlib.figure import Figure
from matplotlib.collections import PolyCollection, LineCollection
from matplotlib.backends.backend_agg import FigureCanvasAgg
from PIL import Image as PILImage
from lcd_reader import LCDFile
from datasources import open_data, is_data_path, kind_of, describe, dir_size, DATA_FILTER, KIND_NAMES
from pda_tools import group_precursors, ms2_search, annotate_ions, polarity_pairs, adducts_from_text, align_shift, extract_chromatogram, integrate_window, auto_peaks, noise_sigma, integrate_channels, channel_label, clean_spectrum, find_steps, segmented_baseline, correct_baseline, replace_covered, ms_background_scans, subtract_ms_background

# folder of the program (next to the .exe when frozen): where pda_style.json lives
APP_DIR = os.path.dirname(os.path.abspath(sys.executable if getattr(sys, 'frozen', False) else __file__))

# per-user folder for the saved style (the program folder may be read-only after installation)
USER_DIR = os.path.join(os.environ.get('APPDATA') or os.path.expanduser('~/.config'), 'Diakris')
SAVE_LIGHT = True                  # saved figures use the light theme even when the dark theme is on screen

log = logging.getLogger('diakris')
app = None                         # viewer of the open file (each viewer holds its own Dataset in .ds)
on_open = None                     # optional callback(source) called after another file was opened from the viewer
WLCOL_PX = 76                      # width of the wavelength column left of the chromatogram (an equal gap left of the MS one)
HOSTED = False                     # True in the desktop program: its toolbar / status bar carry the file buttons and messages
load_async = None                  # optional loader(path, done(ds), fail(exc)) that reads files off the GUI thread

import html, traceback, fnmatch, time, struct, json, csv, copy
import matplotlib as mpl
from matplotlib import font_manager, colors as mcolors
from matplotlib.ticker import MultipleLocator, AutoMinorLocator
from scipy.signal import find_peaks

SPEC_RANGE = (190.0, 800.0)        # x range of the UV-vis panel (clipped to the detector range)
_fonts = {f.name for f in font_manager.fontManager.ttflist}
FONT_LIST = sorted(_fonts, key=str.lower)
FONT = next((f for f in ('Arial', 'Helvetica', 'Liberation Sans', 'Nimbus Sans', 'DejaVu Sans') if f in _fonts), 'DejaVu Sans')

# ---------------------------------------------------------------------------------------------------------- display style
# Everything the Display tab changes. Sizes in points (fonts, axes lines) and inches (figures). A style saved as
# pda_style.json next to this notebook is loaded automatically when this cell runs.
_hex = lambda cs: [mcolors.to_hex(c) for c in cs]
PALETTES = {                                                # channel colours (live channel and cursor spectrum use 'ink')
    'Tableau (default)': _hex(['tab:blue', 'tab:red', 'tab:green', 'tab:purple', 'tab:brown', 'tab:pink', 'tab:olive',
                               'tab:cyan', 'tab:orange', 'tab:gray']),
    'Colour-blind safe (Okabe-Ito)': ['#0072B2', '#D55E00', '#009E73', '#CC79A7', '#E69F00', '#56B4E9', '#882255',
                                      '#44AA99', '#999933', '#999999'],
    'Dark': _hex(mpl.colormaps['Dark2'].colors + mpl.colormaps['Set1'].colors[:2]),
    'Bright': _hex(mpl.colormaps['Set1'].colors + (mpl.colormaps['Dark2'].colors[0],)),
    'Grey scale': ['#000000', '#555555', '#888888', '#AAAAAA', '#333333', '#777777', '#999999', '#BBBBBB', '#444444', '#666666'],
}
PIN_PALETTES = {                                            # pinned spectra
    'Default': ['#E07B00', '#00897B', '#6D4C9F', '#B8860B', '#455A64', '#7CB342', '#AD1457', '#5D4037'],
    'Colour-blind safe (Okabe-Ito)': ['#E69F00', '#56B4E9', '#009E73', '#D55E00', '#CC79A7', '#0072B2', '#999933', '#882255'],
    'Dark': _hex(mpl.colormaps['Dark2'].colors),
    'Grey scale': ['#666666', '#999999', '#444444', '#BBBBBB', '#555555', '#888888', '#333333', '#AAAAAA'],
}
CMAPS = ['viridis', 'cividis', 'plasma', 'inferno', 'magma', 'turbo', 'jet', 'Greys', 'gray', 'Blues', 'YlGnBu', 'RdBu_r']
N_PAL, N_PIN = 10, 8


# ------------------------------------------------------------------------------------------------ %B gradient overlay
# The pump's %B time programme is stored in the method inside the .lcd file (LCDFile.method_gradient); it can also be
# typed in. It is drawn on a second y-axis over the chromatogram. All settings live in STYLE['grad'].
GRAD_DEFAULT = dict(show=True, ms=True, source='file', manual='', delay=0.0, color='#2E7D32', width=1.3, ls='--',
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
    """'0:10, 40:50, 41:95' (time min : %B, separated by commas, semicolons or lines; use a dot for decimals)
    -> ([(t, %B), ...], error message or '')."""
    nums = re.findall(r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?', re.sub(r'[:;,\t]', ' ', text or ''))
    if not nums:
        return None, ''
    if len(nums) % 2 or len(nums) < 4:
        return None, 'Give at least two time:%B pairs, e.g. 0:10, 40:50, 41:95.'
    pts = [(float(a), float(b)) for a, b in zip(nums[::2], nums[1::2])]
    if any(b[0] < a[0] for a, b in zip(pts, pts[1:])):
        return None, 'The times must not decrease.'
    return pts, ''


def grad_curve(file_grad):
    """(times in min, %B) of the programme to draw, shifted by the delay; None when there is nothing to draw.
    file_grad: the programme read from the open file (Dataset.grad), used when the source is 'file'."""
    g = STYLE['grad']
    pts = parse_gradient(g['manual'])[0] if g['source'] == 'manual' else (file_grad or {}).get('points')
    if not pts or len(pts) < 2:
        return None
    return np.array([p[0] for p in pts]) + g['delay'], np.array([p[1] for p in pts], float)


def grad_color():
    """Colour of the %B curve (the default green is replaced by a lighter one on the dark theme)."""
    c = STYLE['grad']['color']
    return '#66BB6A' if theme.is_dark() and c.lower() == GRAD_DEFAULT['color'].lower() else c


def grad_wanted(file_grad, ms=False):
    g = STYLE['grad']
    return bool(g['show'] and (g['ms'] or not ms) and grad_curve(file_grad) is not None)


def grad_margin(file_grad, ms=False):
    """Inches taken from the plot width for the right-hand %B axis (the figure keeps its size)."""
    g = STYLE['grad']
    if not (grad_wanted(file_grad, ms) and g['axis']):
        return 0.0
    fs, ls = STYLE['font_size'], STYLE['label_size']
    need = (0.5 * fs + 3.5 + 1.9 * fs + (5 + 1.3 * ls if g['label'] else 0)) / 72.0
    return max(0.0, need - 0.25 + 0.03)


def draw_gradient(ax, v0, v1, file_grad, ms=False):
    """Draw the %B programme on a twin y-axis of ax. Returns that axis (or None)."""
    if not grad_wanted(file_grad, ms):
        return None
    from matplotlib.ticker import AutoMinorLocator, MaxNLocator
    g = STYLE['grad']; tt, yy = grad_curve(file_grad); col = grad_color()
    ax2 = ax.twinx()
    ax2.set_autoscale_on(False)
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


# ------------------------------------------------------------------------------------------------ fraction collector
# The fractions the collector took (LCDFile.fractions, Dataset.fractions) are drawn as a strip of numbered tubes along
# the bottom of the chromatograms, optionally with faint bands over the plot. Settings: STYLE['frac'].
FRAC_DEFAULT = dict(show=True, ms=True, numbers=True, shade=True, color='#1565C0', alpha=0.10, strip=0.06, delay=0.0,
                    first=1, table=True, csv=True)
_FRAC_RANGE = dict(alpha=(0.0, 0.8), strip=(0.02, 0.25), delay=(-30, 30))


def _clean_frac(v):
    out = dict(FRAC_DEFAULT)
    for k, x in dict(v or {}).items():
        if k not in FRAC_DEFAULT:
            continue
        d = FRAC_DEFAULT[k]
        try:
            if isinstance(d, bool): x = bool(x)
            elif isinstance(d, int): x = int(np.clip(int(x), 0, 9999))
            elif isinstance(d, float): x = float(np.clip(float(x), *_FRAC_RANGE[k]))
            else: x = mcolors.to_hex(x)
        except (TypeError, ValueError):
            continue
        out[k] = x
    return out


def frac_color():
    c = STYLE['frac']['color']
    return '#64B5F6' if theme.is_dark() and c.lower() == FRAC_DEFAULT['color'].lower() else c


def frac_list(fractions):
    """The fractions as drawn: [(tube number, start, end), ...] with the delay and the first tube number applied."""
    f = STYLE['frac']
    return [(q['tube'] + f['first'] - 1, q['start'] + f['delay'], q['end'] + f['delay']) for q in fractions or []]


def frac_wanted(fractions, ms=False):
    f = STYLE['frac']
    return bool(fractions and f['show'] and (f['ms'] or not ms))


def fraction_of(fractions, a, b):
    """Tube numbers collecting any part of the time window a..b, as text ('4' or '4–6'); '' when none."""
    tubes = [n for n, s, e in frac_list(fractions) if s < b and e > a]
    if not tubes:
        return ''
    return str(tubes[0]) if len(tubes) == 1 else f'{tubes[0]}–{tubes[-1]}'


def draw_fractions(ax, v0, v1, fractions, ms=False):
    """Numbered tubes along the bottom of ax (and faint bands over the plot)."""
    if not frac_wanted(fractions, ms):
        return
    from matplotlib.patches import Rectangle
    f = STYLE['frac']; col = frac_color(); tr = ax.get_xaxis_transform(); h = f['strip']
    fig = ax.get_figure()
    axw_pt = fig.get_size_inches()[0] * ax.get_position().width * 72.0
    fs = STYLE['annot_size'] * 0.95
    for k, (n, a, b) in enumerate(frac_list(fractions)):
        if b < v0 or a > v1:
            continue
        odd = k % 2
        if f['shade'] and f['alpha'] > 0:
            ax.axvspan(a, b, color=col, alpha=f['alpha'] * (0.55 if odd else 1.0), lw=0, zorder=0.3)
        ax.add_patch(Rectangle((a, 0), b - a, h, transform=tr, facecolor=col, alpha=0.22 if odd else 0.42, lw=0,
                               zorder=0.6))
        for x in (a, b):
            ax.plot([x, x], [0, h], transform=tr, color=col, lw=0.7 * STYLE['line_scale'], zorder=0.7, solid_capstyle='butt')
        if f['numbers']:
            c0, c1 = max(a, v0), min(b, v1)
            if (c1 - c0) / (v1 - v0) * axw_pt >= 0.62 * fs * len(str(n)) + 2:
                ax.text((c0 + c1) / 2, h / 2, str(n), transform=tr, ha='center', va='center', fontsize=fs, zorder=0.8,
                        clip_on=True)



# ------------------------------------------------------------------------------------------------ reference spectra
# Stored in STYLE['refs'] (name, wavelengths, absorbances, colour, line style, ...) so they travel with the saved style.
REF_OPTS = dict(scale=True, lo=220.0, hi=700.0, sim=True)
REF_COLORS = ['#d62728', '#1f77b4', '#9467bd', '#ff7f0e', '#17becf', '#8c564b']

# ------------------------------------------------------------------------------------------------ comparison runs
# Other data files drawn over the chromatograms of the open one (tab 'Compare runs'). Module level, so they stay when
# another file is opened. Each: dict(ds (Dataset), name, color, ls, lw, shift (min), factor, on, cache).
COMPARE = []
CMP_OPTS = dict(pda=True, ms=True, spec=True, mss=True, mode='overlay')   # where they show; 'overlay' or 'stack'
CMP_COLORS = ['#D55E00', '#0072B2', '#009E73', '#CC79A7', '#E69F00', '#56B4E9', '#882255', '#999933']


def _clean_refs(v):
    out = []
    for r in list(v or [])[:12]:
        try:
            x = np.asarray(r['wl'], float); y = np.asarray(r['a'], float)
            if len(x) != len(y):
                continue
            ok = np.isfinite(x) & np.isfinite(y); x, y = x[ok], y[ok]
            o = np.argsort(x); x, y = x[o], y[o]
            keep = np.concatenate([[True], np.diff(x) > 0]); x, y = x[keep], y[keep]
            if len(x) < 5:
                continue
            ls = r.get('ls', '-')
            out.append(dict(name=str(r.get('name', 'reference'))[:60] or 'reference', wl=[round(float(a), 3) for a in x],
                            a=[round(float(b), 5) for b in y], color=mcolors.to_hex(r.get('color', '#d62728')),
                            ls=ls if ls in ('-', '--', ':', '-.') else '-', lw=float(np.clip(float(r.get('lw', 1.2)), 0.2, 6)),
                            show=bool(r.get('show', True)), src='pda' if r.get('src') == 'pda' else 'csv'))
        except (KeyError, TypeError, ValueError, AttributeError):
            continue
    return out


def _clean_refopts(v):
    o = dict(REF_OPTS)
    try:
        v = dict(v or {})
        o['scale'] = bool(v.get('scale', o['scale'])); o['sim'] = bool(v.get('sim', o['sim']))
        lo, hi = float(v.get('lo', o['lo'])), float(v.get('hi', o['hi']))
        if hi - lo >= 10:
            o['lo'], o['hi'] = float(np.clip(lo, 150, 1200)), float(np.clip(hi, 150, 1200))
    except (TypeError, ValueError):
        pass
    return o


def spec_similarity(g, v, x, y, lo, hi):
    # cosine of the angle between two spectra over [lo, hi] nm on a 1 nm grid: 1 = identical shape
    grid = np.arange(lo, hi + 0.5, 1.0)
    a = np.interp(grid, g, v, left=np.nan, right=np.nan); b = np.interp(grid, x, y, left=np.nan, right=np.nan)
    ok = np.isfinite(a) & np.isfinite(b)
    if ok.sum() < 5:
        return float('nan')
    a, b = a[ok], b[ok]; d = float(np.linalg.norm(a) * np.linalg.norm(b))
    return float(a @ b / d) if d > 0 else float('nan')


# each integrated peak its own colour (Display > Each peak its own colour): distinct, none black or close to the cursor
PEAK_COLORS = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd', '#8c564b', '#e377c2', '#17becf', '#bcbd22',
               '#0b5394', '#e6550d', '#31a354']


def mz_text(mz):
    """m/z as typed for an EIC: up to 4 decimals, no trailing zeros (432.2799, 301.1)."""
    return f'{mz:.4f}'.rstrip('0').rstrip('.')


def peak_color(k, fallback):
    """Colour of the k-th peak (0-based, in retention order) of a trace whose own colour is `fallback`."""
    return PEAK_COLORS[k % len(PEAK_COLORS)] if STYLE['peak_colors'] else fallback


STYLE_DEFAULT = dict(
    font=FONT, font_size=10.0, label_size=11.0, title_size=11.0, legend_size=8.0, annot_size=7.5,
    line_scale=1.0, axes_width=1.0, tick_dir='in', mirror=True, minor=True, grid=False,
    titles=True, legends=True, bands=True,
    chrom_w=9.4, fig_h=4.4, spec_aspect=1.18, ms_h=3.4, heat_h=2.3, unit='in',
    accent='#8C2155', ink='#222222', ms_color='#000000',
    palette=list(PALETTES['Tableau (default)']), pins=list(PIN_PALETTES['Default']),
    cmap='viridis', fill_alpha=0.18, peak_colors=False,
    spec={}, mss={}, grad=dict(GRAD_DEFAULT), frac=dict(FRAC_DEFAULT), refs=[], refs_opts=dict(REF_OPTS))                                         # per-plot settings of the UV-Vis and mass spectra (see PANEL_KEYS)
STYLE_PRESETS = {                                           # applied on top of the default style
    'Default (screen)': {},
    'Publication (small, 8 pt)': dict(font_size=8.0, label_size=9.0, title_size=8.0, legend_size=7.0, annot_size=6.5,
                                      line_scale=0.8, axes_width=0.75, chrom_w=5.0, fig_h=2.6, ms_h=2.4, heat_h=1.8,
                                      titles=False),
    'Presentation (large)': dict(font_size=15.0, label_size=17.0, title_size=15.0, legend_size=12.0, annot_size=11.0,
                                 line_scale=1.7, axes_width=1.6, chrom_w=11.0, fig_h=5.6, ms_h=4.6, heat_h=3.2),
}
# Settings of one spectrum plot ('spec' = UV-Vis, 'mss' = mass spectrum) that differ from the general style. Only
# keys present in STYLE['spec'] / STYLE['mss'] are specific; everything else follows the general style (panel_style).
PANEL_KEYS = ('w', 'h', 'font', 'font_size', 'label_size', 'title_size', 'legend_size', 'annot_size', 'axes_width',
              'line', 'pin_line', 'color', 'raw_color', 'label_color')
_PANEL_RANGE = dict(w=(1.0, 40), h=(1.0, 40), font_size=(3, 40), label_size=(3, 40), title_size=(3, 40), legend_size=(3, 40),
                    annot_size=(3, 40), axes_width=(0.1, 5), line=(0.05, 12), pin_line=(0.05, 12))
STYLE_FILE = os.path.join(USER_DIR, 'pda_style.json')
# limits applied to every style (inches or points)
_STYLE_RANGE = dict(font_size=(4, 40), label_size=(4, 40), title_size=(4, 40), legend_size=(4, 40), annot_size=(3, 40),
                    line_scale=(0.1, 6), axes_width=(0.1, 5), chrom_w=(2, 40), fig_h=(1.2, 20), spec_aspect=(0.3, 4),
                    ms_h=(1.2, 20), heat_h=(0.8, 15), fill_alpha=(0, 1))


def clean_style(s):
    """A complete, valid style from a (possibly partial or hand-edited) dict: unknown keys are dropped,
    missing ones come from the default, numbers are clipped, colours checked."""
    st = copy.deepcopy(STYLE_DEFAULT)
    for k, v in (s or {}).items():
        if k not in st:
            continue
        d = STYLE_DEFAULT[k]
        try:
            if isinstance(d, bool): v = bool(v)
            elif isinstance(d, float): v = float(np.clip(float(v), *_STYLE_RANGE[k]))
            elif k == 'grad': v = _clean_grad(v)
            elif k == 'frac': v = _clean_frac(v)
            elif k == 'refs': v = _clean_refs(v)
            elif k == 'refs_opts': v = _clean_refopts(v)
            elif isinstance(d, dict):                         # per-plot settings
                v = {pk: pv for pk, pv in ((pk, _clean_panel_value(pk, pv)) for pk, pv in dict(v).items()
                                           if pk in PANEL_KEYS) if pv is not None}
            elif k in ('palette', 'pins'):
                v = [mcolors.to_hex(c) for c in v][:len(d)]
                v = (v * len(d))[:len(d)] if v else list(d)
            elif k in ('accent', 'ink', 'ms_color'): v = mcolors.to_hex(v)
            elif k == 'font': v = v if v in _fonts else FONT
            elif k == 'cmap': v = v if v in mpl.colormaps else d
            elif k == 'tick_dir': v = v if v in ('in', 'out', 'inout') else d
            elif k == 'unit': v = v if v in ('in', 'cm') else d
            st[k] = v
        except (TypeError, ValueError):
            pass
    return st


def _clean_panel_value(k, v):
    try:
        if k in _PANEL_RANGE: return float(np.clip(float(v), *_PANEL_RANGE[k]))
        if k == 'font': return v if v in _fonts else None
        return mcolors.to_hex(v)                            # colours
    except (TypeError, ValueError):
        return None


def panel_style(p):
    """Settings in use for plot p ('spec' or 'mss'): its own values where set, otherwise the general style."""
    st, lw = STYLE, STYLE['line_scale']
    s = dict(font=st['font'], font_size=st['font_size'], label_size=st['label_size'], title_size=st['title_size'],
             legend_size=st['legend_size'], axes_width=st['axes_width'], label_color=None)
    if p == 'spec':
        s.update(w=SPEC_W, h=FIG_H, annot_size=st['font_size'], line=1.6 * lw, pin_line=1.1 * lw, color=INK, raw_color='0.78')
    else:
        s.update(w=SPEC_W, h=MS_H, annot_size=st['annot_size'] + 0.5, line=0.8 * lw, color=st['ms_color'])
    s.update(st.get(p) or {})
    if p == 'mss':
        s['color'] = theme.lighten_ink(s['color'])          # black stems turn light on the dark theme
    return s


def panel_geom(p):
    """Figure size and axes box (inches) of plot p. Without specific fonts or size the plot is laid out exactly as
    before: same height and margins as the chromatogram next to it, width from the spectrum w/h ratio."""
    o, s = STYLE.get(p) or {}, panel_style(p)
    own_font = any(k in o for k in ('font_size', 'label_size', 'title_size', 'legend_size'))
    own_size = 'w' in o or 'h' in o
    dbot = 0.07 if p == 'mss' else 0.0                     # the MS plots sit a little lower
    if not own_font and not own_size:
        if p == 'spec':
            return dict(W=SPEC_W, H=FIG_H, left=M_LEFT, bot=M_BOT, top=M_TOP, axw=SPEC_ASPECT * AX_H, axh=AX_H)
        bot = M_BOT - 0.07
        return dict(W=SPEC_W, H=MS_H, left=M_LEFT, bot=bot, top=M_TOP, axw=SPEC_ASPECT * AX_H, axh=MS_H - bot - M_TOP)
    if own_font:
        left, bot, top = _margins(dict(STYLE, **{k: s[k] for k in ('font_size', 'label_size', 'title_size', 'legend_size')}))
    else:
        left, bot, top = M_LEFT, M_BOT, M_TOP
    bot -= dbot
    H = max(s['h'], bot + top + 0.5); axh = H - bot - top
    if own_size:
        W = max(s['w'], left + 0.75); axw = W - left - 0.25
    else:
        axw = SPEC_ASPECT * axh; W = round(left + axw + 0.25, 2)
    return dict(W=W, H=H, left=left, bot=bot, top=top, axw=axw, axh=axh)


def panel_rc(p):
    """Matplotlib rc settings for plot p (the general RC with this plot's font and axes line width)."""
    s = panel_style(p); fs, aw = s['font_size'], s['axes_width']
    return dict(RC, **{'font.sans-serif': [s['font'], 'DejaVu Sans'], 'font.size': fs, 'axes.linewidth': aw,
                       'axes.labelsize': s['label_size'], 'xtick.labelsize': fs, 'ytick.labelsize': fs,
                       'xtick.major.size': 0.5 * fs, 'ytick.major.size': 0.5 * fs, 'xtick.minor.size': 0.25 * fs,
                       'ytick.minor.size': 0.25 * fs, 'xtick.major.width': aw, 'ytick.major.width': aw,
                       'xtick.minor.width': 0.6 * aw, 'ytick.minor.width': 0.6 * aw, 'legend.fontsize': s['legend_size'],
                       'grid.linewidth': 0.6 * aw})


def styled_as(p):
    """Like `styled`, with the settings of plot p."""
    def deco(fn):
        def run(*a, **k):
            with mpl.rc_context(panel_rc(p)):
                return fn(*a, **k)
        return run
    return deco


def _margins(st):
    """Margins (inches) that leave room for the tick labels, axis titles, panel title and legend. They grow with the
    fonts from the default layout (left 0.9, bottom 0.62, top 0.42 in at 10 / 11 pt)."""
    tick_out = {'in': 0.0, 'inout': 0.5, 'out': 1.0}[st['tick_dir']] * 0.5 * st['font_size']
    left = lambda fs, ls, to: (3.5 + 3.0 * fs + 4 + 1.2 * ls + to) / 72
    bot = lambda fs, ls, to: (3.5 + 1.2 * fs + 4 + 1.2 * ls + to) / 72
    top = lambda ts, lg: max(1.25 * ts if st['titles'] else 0.0, 1.9 * lg if st['legends'] else 0.0) / 72
    m_left = 0.9 + left(st['font_size'], st['label_size'], tick_out) - left(10, 11, 0)
    m_bot = 0.62 + bot(st['font_size'], st['label_size'], tick_out) - bot(10, 11, 0)
    m_top = max(0.42 + top(st['title_size'], st['legend_size']) - max(1.25 * 11, 1.9 * 8) / 72, 0.12)
    return round(m_left, 3), round(m_bot, 3), round(m_top, 3)


def apply_style(s):
    """Make `s` the current style: sets the module-level geometry, colours and rc settings the drawing code reads."""
    global STYLE, PALETTE, PIN_COLORS, ACCENT, INK, RC, CSS
    global FIG_H, M_BOT, M_TOP, M_LEFT, AX_H, SPEC_ASPECT, SPEC_W, CHROM_W, AXW_C, MS_H, HEAT_H, COL_L, COL_R
    STYLE = st = clean_style(s)
    PALETTE, PIN_COLORS, ACCENT, INK = list(st['palette']), list(st['pins']), st['accent'], theme.lighten_ink(st['ink'])
    # Figure geometry in inches. Chromatogram and spectrum share height and margins so their axes line up side by side.
    M_LEFT, M_BOT, M_TOP = _margins(st)
    FIG_H = max(st['fig_h'], M_BOT + M_TOP + 0.8)
    AX_H = FIG_H - M_BOT - M_TOP
    SPEC_ASPECT = st['spec_aspect']                        # axes width / height of the spectrum panel
    SPEC_W = round(M_LEFT + SPEC_ASPECT * AX_H + 0.25, 2)
    CHROM_W = max(st['chrom_w'], M_LEFT + 1.25)
    AXW_C = CHROM_W - M_LEFT - 0.25
    MS_H = max(st['ms_h'], M_BOT + M_TOP + 0.6)
    HEAT_H = max(st['heat_h'], M_BOT + 0.6)
    COL_L = 100 * CHROM_W / (CHROM_W + SPEC_W)              # % of the width taken by the left (time) column
    COL_R = 100 - COL_L
    st.update(fig_h=FIG_H, chrom_w=CHROM_W, ms_h=MS_H, heat_h=HEAT_H)   # sizes actually used (room for the fonts)
    fs, aw = st['font_size'], st['axes_width']
    RC = {'font.family': 'sans-serif', 'font.sans-serif': [st['font'], 'DejaVu Sans'], 'font.size': fs,
          'axes.linewidth': aw, 'axes.labelsize': st['label_size'], 'axes.labelpad': 4, 'xtick.labelsize': fs,
          'ytick.labelsize': fs, 'xtick.direction': st['tick_dir'], 'ytick.direction': st['tick_dir'],
          'xtick.top': st['mirror'], 'ytick.right': st['mirror'],
          'xtick.major.size': 0.5 * fs, 'ytick.major.size': 0.5 * fs, 'xtick.minor.size': 0.25 * fs, 'ytick.minor.size': 0.25 * fs,
          'xtick.major.width': aw, 'ytick.major.width': aw, 'xtick.minor.width': 0.6 * aw, 'ytick.minor.width': 0.6 * aw,
          'legend.frameon': False, 'legend.fontsize': st['legend_size'],
          'axes.grid': st['grid'], 'grid.color': '0.88', 'grid.linewidth': 0.6 * aw}
    RC.update(theme.mpl_rc())                               # dark / light plot colours
    CSS = make_css(ACCENT)
    w.set_accent(ACCENT)
    return st


def load_style(path):
    with open(path, encoding='utf-8') as fh:
        return clean_style(json.load(fh))


def make_css(accent):
    r, g, b = (int(round(255 * x)) for x in mcolors.to_rgb(accent))
    return f"""<style>
.pda-app {{ --jp-brand-color1: {accent}; --pda-accent: {accent};
  --pda-panel: var(--jp-layout-color2, #F4F3F6); --pda-rule: var(--jp-border-color2, #D8D4DD);
  --pda-muted: var(--jp-content-font-color2, #6B6F78); }}
.pda-app .pda-head .pda-meta {{ line-height: 1.4; }}
.pda-app .pda-head {{ align-items: center; border-bottom: 2px solid var(--pda-accent); padding: 0 2px 4px; margin-bottom: 4px; }}
.pda-app .pda-title {{ font-size: 1.35em; font-weight: 600; line-height: 1.3; }}
.pda-app .pda-meta, .pda-app .pda-note {{ color: var(--pda-muted); }}
.pda-app .pda-nav {{ background: var(--pda-panel); border: 1px solid var(--pda-rule); border-radius: 6px; padding: 4px 6px; margin: 2px 0 6px; }}
.pda-app .widget-button.pda-primary {{ background: var(--pda-accent); color: #fff; }}
.pda-app .widget-button.pda-primary:hover:enabled {{ filter: brightness(1.15); }}
.pda-app .widget-button.pda-step {{ padding: 0; font-size: 1.15em; }}
.pda-app .pda-section {{ font-weight: 600; font-size: 1.1em; margin-top: 10px; }}
.pda-app .pda-sub {{ font-weight: 600; margin: 4px 0 2px; }}
.pda-app .pda-scroll {{ max-height: 340px; overflow: auto; border: 1px solid var(--pda-rule); border-radius: 6px; }}
.pda-app .pda-lines, .pda-app .pda-note, .pda-app .pda-table {{ line-height: 1.5; white-space: normal; }}
.pda-app table.pda-table {{ border-collapse: collapse; font-size: 12px; font-variant-numeric: tabular-nums; width: 100%; }}
.pda-app table.pda-table th {{ position: sticky; top: 0; background: var(--pda-panel); font-weight: 600; text-align: right;
  padding: 4px 10px; border-bottom: 1px solid var(--pda-rule); white-space: nowrap; }}
.pda-app table.pda-table td {{ text-align: right; padding: 2px 10px; border-bottom: 1px solid var(--pda-rule); white-space: nowrap; }}
.pda-app table.pda-table .l {{ text-align: left; }}
.pda-app table.pda-table tbody tr:hover td {{ background: rgba({r}, {g}, {b}, 0.07); }}
.pda-app .pda-err {{ color: #B3261E; }}
.pda-app .pda-sw {{ display: inline-block; width: 10px; height: 10px; border-radius: 2px; margin-right: 7px; vertical-align: -1px; }}
.pda-app .pda-swatches .widget-colorpicker {{ width: 34px; margin: 1px; }}
</style>"""


_startup_style = STYLE_DEFAULT
if os.path.isfile(STYLE_FILE):
    try:
        _startup_style = load_style(STYLE_FILE)
        log.info('Display style loaded from %s', STYLE_FILE)
    except Exception:
        log.warning('%s could not be read; using the default style.', STYLE_FILE, exc_info=True)
apply_style(_startup_style)

# CSV dialects for the data export: (label, field separator, decimal mark)
CSV_DIALECTS = {'comma': ('Comma separated, decimal point', ',', '.'),
                'semicolon': ('Semicolon separated, decimal comma (Excel in FR, DE, IT, …)', ';', ','),
                'tab': ('Tab separated, decimal point', '\t', '.')}


def y_unit(source):
    return getattr(source, 'unit_label', 'Absorbance (mAU)')


def y_norm(source):
    return 'Normalized absorbance' if y_unit(source).startswith('Absorbance') else 'Normalized signal'


def to_png(fig):
    """The rendered canvas for the Qt image view: raw RGBA, so there is no PNG encode / decode round trip."""
    arr = np.ascontiguousarray(np.asarray(fig.canvas.buffer_rgba()))
    return ('rgba', arr.shape[1], arr.shape[0], arr.tobytes())


def styled(fn):
    """Draw with the publication-style rc settings (inward ticks on four sides, Arial-like font)."""
    def run(*a, **k):
        with mpl.rc_context(RC):
            return fn(*a, **k)
    return run


def fig_inches(fig):
    """(width, height) in inches of a Figure, or of a SubFigure (a panel of the combined PDA + MS figure)."""
    return fig.bbox.width / fig.dpi, fig.bbox.height / fig.dpi


def place(fig, left, bottom, width, height):
    """Axes at a fixed position in inches, so panels keep their geometry between redraws."""
    W, H = fig_inches(fig)
    return fig.add_axes([left / W, bottom / H, width / W, height / H])


def panel_label(fig, text, left=None, size=None):
    if not STYLE['titles']:
        return
    W, H = fig_inches(fig)
    fig.text((M_LEFT if left is None else left) / W, 1 - 0.13 / H, text, ha='left', va='top',
             fontsize=STYLE['title_size'] if size is None else size)


def mark_band(ax, x, y, text, up=True, fs=None, color=None):
    """Arrow + wavelength label, like the 474 nm marker of the reference figure."""
    fs = STYLE['font_size'] if fs is None else fs; s = (1 if up else -1) * max(fs / 10, 0.6)
    ax.annotate('', xy=(x, y), xytext=(0, 26 * s), textcoords='offset points',
                arrowprops=dict(arrowstyle='-|>', color=color or INK, lw=1.2 * STYLE['line_scale'], shrinkA=0, shrinkB=3,
                                mutation_scale=9 * max(fs / 10, 0.6)))
    kw = dict(color=color) if color else {}
    ax.annotate(text, xy=(x, y), xytext=(5, 19 * s), textcoords='offset points', ha='left', va='center', fontsize=fs, **kw)


def label_peaks(ax, marks, x0, x1, y0, y1, axw, axh, fs=None, fmt='{:.2f}', lift=False):
    """Peak labels (priority, x, y, colour, below[, text]), most important first; a label that would overlap one
    already drawn is skipped (the peak is still in the table), or with lift=True raised on a leader line."""
    fs = STYLE['annot_size'] if fs is None else fs
    cw, ch, off = fs * 0.56 / 72 / axw, fs * 1.2 / 72 / axh, 2.5 / 72 / axh
    placed = []
    for m in sorted(marks, key=lambda m: -m[0]):
        _, x, y, col, neg = m[:5]
        fx, fy = (x - x0) / (x1 - x0), (y - y0) / (y1 - y0)
        txt = m[5] if len(m) > 5 else fmt.format(x); hw = len(txt) * cw / 2
        box = None
        for lev in range(6 if lift else 1):
            d = off + lev * ch * 1.15
            b = (fx - hw, fx + hw, fy - d - ch, fy - d) if neg else (fx - hw, fx + hw, fy + d, fy + d + ch)
            if lev and (b[3] > 1.0 or b[2] < 0.0):
                break
            if not any(b[0] < p[1] and p[0] < b[1] and b[2] < p[3] and p[2] < b[3] for p in placed):
                box = b; break
        if box is None:
            continue
        placed.append(box); pt = d * axh * 72
        col = readable(col)                                  # light palette colours (olive, cyan) as text: darkened
        ax.annotate(txt, (x, y), ha='center', va='top' if neg else 'bottom', fontsize=fs, color=col,
                    xytext=(0, -pt if neg else pt), textcoords='offset points',
                    arrowprops=dict(arrowstyle='-', lw=0.5, color=col, shrinkA=0, shrinkB=1.5,
                                    relpos=(0.5, 1.0 if neg else 0.0)) if lev else None)


def minor_ticks(ax, x=True, y=True):
    if STYLE['minor']:
        if x: ax.xaxis.set_minor_locator(AutoMinorLocator(2))
        if y: ax.yaxis.set_minor_locator(AutoMinorLocator(2))


def legend(ax, fontsize=None, **kw):
    if STYLE['legends']:
        ax.legend(fontsize=STYLE['legend_size'] if fontsize is None else fontsize, **kw)


def nice_ylim(arrays, top=0.05, bottom=0.05):
    a = np.concatenate([np.ravel(x) for x in arrays if np.size(x)]) if any(np.size(x) for x in arrays) else np.array([0.0, 1.0])
    lo, hi = float(np.nanmin(a)), float(np.nanmax(a)); r = (hi - lo) or 1.0
    return lo - bottom * r, hi + top * r


_SUP = str.maketrans('-0123456789', '⁻⁰¹²³⁴⁵⁶⁷⁸⁹')


def _lum(c):
    r, g, b = (v / 12.92 if v <= 0.04045 else ((v + 0.055) / 1.055) ** 2.4 for v in mcolors.to_rgb(c))
    return 0.2126 * r + 0.7152 * g + 0.0722 * b


def readable(color, min_ratio=3.0):
    """`color` moved towards the text colour until it has a contrast ratio of at least min_ratio (WCAG, large text /
    graphics) against the plot background: peak labels in the light palette colours stay legible on both themes."""
    bg = theme.T['fig_bg']; fg = theme.T['fig_fg']
    lb = _lum(bg)
    ratio = lambda c: (max(_lum(c), lb) + 0.05) / (min(_lum(c), lb) + 0.05)
    c = np.array(mcolors.to_rgb(color)); f = np.array(mcolors.to_rgb(fg))
    for _ in range(12):
        if ratio(c) >= min_ratio:
            break
        c = c + 0.15 * (f - c)
    return mcolors.to_hex(c)


MERGE_PPM = 5.0                                 # centroids closer than this (ppm) in an averaged spectrum are one ion


def merge_lines(mz, it, ppm=MERGE_PPM, nscans=1):
    """Average of centroided (line) spectra: lines of several scans closer than `ppm` are the same ion, which moves by
    about 1 ppm from scan to scan; they become one line at their intensity-weighted m/z, with the summed intensity
    divided by the number of scans. (A fixed 0.0001 m/z grid would split one ion into several lines.)"""
    mz = np.asarray(mz, float); it = np.asarray(it, float)
    if len(mz) == 0:
        return mz, it
    o = np.argsort(mz); mz, it = mz[o], it[o]
    new = np.r_[True, np.diff(mz) > ppm * 1e-6 * mz[1:]]
    grp = np.cumsum(new) - 1
    w = np.bincount(grp, weights=it)
    m = np.bincount(grp, weights=mz * it) / np.where(w > 0, w, 1)
    plain = np.bincount(grp, weights=mz) / np.bincount(grp)
    m = np.where(w > 0, m, plain)
    return m, w / max(int(nscans), 1)


def counts_scale(vmax):
    """Scale factor and axis-label suffix, so large counts read as 'x10^n counts' instead of an offset text."""
    p = int(np.floor(np.log10(vmax))) if vmax > 0 else 0
    return (10.0 ** p, f' (×10{str(p).translate(_SUP)} counts)') if p >= 4 else (1.0, ' (counts)')


def band_extrema(g, v, lo=210.0, hi=750.0):
    """Absorption bands to mark: up to two local maxima (and one minimum, for difference spectra) with the apex
    inside lo-hi nm. Peaks are found on the whole spectrum, so the rising far-UV end is not reported as a band."""
    m = (g >= lo) & (g <= hi)
    if m.sum() < 5:
        return [], []
    big = float(np.abs(v[m]).max()) or 1.0
    found = []
    for sgn in (1, -1):
        p, pr = find_peaks(sgn * v, prominence=0.06 * big)
        ok = [(pr['prominences'][i], k) for i, k in enumerate(p) if m[k] and sgn * v[k] > 0.25 * big]
        out = []
        for _, k in sorted(ok, reverse=True):
            if all(abs(g[k] - x) > 40 for x, _ in out):
                out.append((float(g[k]), float(v[k])))
            if len(out) == (2 if sgn > 0 else 1): break
        found.append(out)
    return found[0], found[1]


class Dataset:
    """One open data file: the reader (`source`, with the LCDFile interface), the PDA matrix (t in min, wl in nm,
    A = time x wavelength) and the %B programme stored in the file's method (`grad`, or None)."""

    def __init__(self, source, t, wl, A, grad=None, fractions=None):
        self.source, self.t, self.wl, self.A, self.grad = source, t, wl, A, grad
        self.fractions = list(fractions or [])               # [dict(tube, start, end), ...] from the fraction collector

    @classmethod
    def load(cls, path):
        """Read `path` (any format datasources.open_data knows). Touches no GUI, so it can run on a worker thread."""
        src = open_data(path)
        try:
            t, wl, A = src.pda()
            if len(t) < 8:
                raise ValueError(f'Only {len(t)} time points in this file: too few for a chromatogram.')
        except Exception:
            src.close(); raise
        try:
            grad = src.method_gradient()
        except Exception:
            log.warning('Could not read the %%B programme of %s', path, exc_info=True)
            grad = None
        try:
            fr = src.fractions() if hasattr(src, 'fractions') else []
        except Exception:
            log.warning('Could not read the fractions of %s', path, exc_info=True)
            fr = []
        return cls(src, t, wl, A, grad, fr)

    def close(self):
        self.source.close()


def close_tree(wd):
    for c in getattr(wd, 'children', ()):
        close_tree(c)
    for k in ('layout', 'style'):                            # these are small widgets of their own
        sub = getattr(wd, k, None)
        if isinstance(sub, w.Widget): sub.close()
    wd.close()


def fmt_num(v, nd):
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return '&ndash;'
    if abs(v) >= 1e4:
        return f'{v:,.0f}'
    return f'{v:.{nd}f}'


class PDAApp:
    TABLE_DEC = {'RT (min)': 3, 'start (min)': 3, 'end (min)': 3, 'height': 3, 'area (unit*min)': 4,
                 'area (unit*s)': 3, 'area %': 2, 'FWHM (s)': 1, 'S/N': 1, 'Rs': 2, 'tailing': 2, 'N': 0, 'purity': 0}

    # widget values carried over to the next file when "Keep channels and settings" is ticked
    SETTINGS = ('wl_s', 'bw', 'ref_on', 'ref_wl', 'ref_bw', 'blm', 'lam', 'pasym', 'pol', 'show_bl', 'show_live', 'mode',
                'labels', 'auto_on', 'prom_auto', 'k', 'prom', 'minw', 'smooth', 'base', 'win', 'sp_bw', 'sp_avg',
                'sp_norm', 'sp_mask', 'ev', 'tic_on', 'eic_txt', 'eic_tol', 'ms_norm', 'ms_avg', 'ms_link', 'ms_delay',
                'ms_bgm', 'ms_bg_gap', 'ms_bg_w', 'ms_bg_t0', 'ms_bg_t1', 'ms_bg_f', 'ms_bg_clean', 'ms_bg_show',
                'fb_keep', 'fb_sort', 'sv_fmt', 'sv_dpi', 'sv_transp', 'sv_cursor', 'sv_dir',
                'ex_chrom', 'ex_spec', 'ex_mss', 'ex_msc', 'ex_peaks', 'ex_mode', 'ex_range', 'ex_raw', 'ex_pins', 'ex_fmt',
                'ms_under', 'lab_where', 'lab_text', 'lab_min', 'lab_max', 'lab_match', 'lab_tol', 'lab_lift', 'ms_k', 'ms_floor',
                'lib_auto', 'lib_rt', 'lib_sim', 'lib_mz', 'fit_n', 'fit_auto', 'fit_shape', 'fm_txt', 'fm_add', 'fm_iso')

    def __init__(self, ds, dpi=100, shell=None, settings=None):
        """Viewer for the Dataset `ds`. `shell` is the output container shared by successive files; `settings`
        comes from settings() of the previous viewer."""
        self.ds = ds
        self.shell = shell if shell is not None else w.VBox(layout=w.Layout(width='100%'))
        self._root = None; self._links = []; self._pylinks = []; self._mslock = False; self._slock = False; self._cols = []
        self.manual = []; self.channels = []; self.res = []; self.rows = []; self.ms_res = []; self.ms_rows = []
        self.names = []                                      # [dict(rt (PDA time), name, src 'user' / 'library', ...)]
        self.fits = []                                       # [dict(win=(a, b), n, shape)]: windows split into fitted curves
        self.pins = []; self.bg = {}; self.dpi = dpi; self._lock = False; self._vlock = False; self._jlock = False
        self._lmax = None; self._row_colors = []; self._peak_rts = np.zeros(0); self._jump_rts = []; self._ready = False
        self.ms_ok = bool(getattr(self.ds.source, 'has_ms', False)) and len(self.ds.source.events) > 0
        self.clim = (float(np.percentile(self.ds.A, 1)), float(np.percentile(self.ds.A, 99.5)))
        self.dt = dt = float(np.median(np.diff(self.ds.t)))
        t0, t1, w0, w1 = float(self.ds.t[0]), float(self.ds.t[-1]), float(self.ds.wl[0]), float(self.ds.wl[-1])
        px = lambda v: w.Layout(width=f'{v}px')
        grow = lambda **k: w.Layout(flex='1 1 auto', width='auto', **k)
        D = lambda d, dw=150: dict(description=d, style={'description_width': f'{dw}px'})
        self.log = w.Output()

        # ---- channel (the live channel follows these controls)
        self.wl_s = w.FloatSlider(value=float(self.ds.wl[np.argmin(abs(self.ds.wl - 254))]), min=w0, max=w1, step=0.5,
                                  continuous_update=False, readout=False, layout=grow(), **D('Wavelength (nm)'))
        self.wl_t = w.BoundedFloatText(value=self.wl_s.value, min=w0, max=w1, step=0.5, layout=px(80))
        self._links.append(w.jslink((self.wl_s, 'value'), (self.wl_t, 'value')))
        self.wl_v = w.FloatSlider(value=self.wl_s.value, min=w0, max=w1, step=0.5, continuous_update=False, readout=False,
                                  orientation='vertical', description='λ (nm)', layout=w.Layout(flex='1 1 auto'))
        self.wl_v.tooltip = 'Wavelength of the live channel (drag, or click on the bar)'
        self.wl_vt = w.BoundedFloatText(value=self.wl_s.value, min=w0, max=w1, step=0.5, layout=px(WLCOL_PX))
        self.wl_vt.tooltip = 'Wavelength of the live channel (nm)'
        self._links += [w.jslink((self.wl_s, 'value'), (self.wl_v, 'value')), w.jslink((self.wl_s, 'value'), (self.wl_vt, 'value'))]
        self.bw = w.FloatSlider(value=4, min=1, max=60, step=1, continuous_update=False, layout=grow(), **D('Band width (nm)'))
        self.ref_on = w.Checkbox(False, description='Subtract reference at', indent=False, layout=px(170))
        self.ref_wl = w.BoundedFloatText(value=float(self.ds.wl[np.argmin(abs(self.ds.wl - 360))]), min=w0, max=w1, step=1, layout=px(75))
        self.ref_bw = w.BoundedFloatText(value=20, min=1, max=100, step=1, layout=px(65))
        self.btn_addch = w.Button(description='Add channel', tooltip='Keep the live channel as a fixed trace', layout=px(120))
        self.btn_rmch = w.Button(description='Remove last', layout=px(105))
        self.btn_clrch = w.Button(description='Clear', layout=px(70))
        self.chsel = w.SelectMultiple(options=[], rows=5, layout=w.Layout(width='100%'))
        self.chsel.placeholder = 'No saved channels yet. Add channel keeps the live trace here as a coloured channel.'
        self.chsel.options = []                              # shows the hint
        self.show_live = w.Checkbox(True, description='Show live channel', indent=False, layout=px(150))
        self.mode = w.Dropdown(options=['overlay', 'normalize', 'stack'], value='overlay', layout=px(120))
        self.labels = w.Checkbox(True, description='Label peaks', indent=False, layout=px(110))
        self.pk_colors = w.Checkbox(STYLE['peak_colors'], description='Each peak its own colour', indent=False, layout=px(190))
        # ---- what the peak labels show (every peak stays in the table)
        self.lab_where = w.Dropdown(options=[('UV and MS', 'both'), ('UV only', 'uv'), ('MS only', 'ms')], value='both',
                                    layout=px(215), **D('Label', 45))
        self.lab_text = w.Dropdown(options=[('retention time', 'rt'), ('peak number', 'num'), ('number + time', 'both')],
                                   value='rt', layout=px(215), **D('as', 25))
        self.lab_min = w.BoundedFloatText(value=0, min=0, max=100, step=1, layout=px(285),
                                          **D('Only peaks above (% of tallest in view)', 215))
        self.lab_max = w.BoundedIntText(value=0, min=0, max=500, layout=px(215), **D('At most (0 = all)', 140))
        self.lab_match = w.Checkbox(False, description='MS: only peaks that have a UV peak within ±', indent=False, layout=px(300))
        self.lab_tol = w.BoundedFloatText(value=0.15, min=0.01, max=2, step=0.05, layout=px(70))
        self.lab_lift = w.Checkbox(False, description='Lift crowded labels on a leader line instead of leaving them out',
                                   indent=False, layout=px(440))
        # ---- baseline + polarity (stored with each channel when you press 'Add channel')
        self.blm = w.Dropdown(options=['none', 'asls'], value='asls', layout=px(255), **D('Baseline'))
        self.lam = w.FloatSlider(value=7, min=3, max=10, step=0.5, continuous_update=False, readout_format='.1f',
                                 layout=px(450), **D('Smoothness (log₁₀ λ)'))
        self.lam.tooltip = ('Stiffness of the baseline, per second of data: the same value gives the same baseline at '
                            'any sampling rate. Higher = straighter (follows only slow drift).')
        self.pasym = w.BoundedFloatText(value=0.001, min=1e-5, max=0.5, step=0.001, layout=px(255), **D('Asymmetry p'))
        self.pol = w.Dropdown(options=['positive', 'negative', 'both'], value='positive', layout=px(185), **D('Peaks', 60))
        self.show_bl = w.Checkbox(False, description='Show raw trace and fitted baseline', indent=False, layout=px(260))
        # ---- detection / integration
        self.auto_on = w.Checkbox(True, description='Auto-integrate', indent=False, layout=px(130))
        self.prom_auto = w.Checkbox(True, description='Threshold = k × noise σ, k =', indent=False, layout=px(215))
        self.k = w.BoundedFloatText(value=8, min=1, max=100, layout=px(65))
        self.prom = w.BoundedFloatText(value=0.5, min=1e-6, max=1e6, disabled=True, layout=px(80))
        self.minw = w.BoundedFloatText(value=3, min=0, max=600, layout=px(220), **D('Min width (s)'))
        self.smooth = w.IntSlider(value=5, min=1, max=41, step=2, continuous_update=False, layout=px(450), **D('Smoothing (points)'))
        self.base = w.Dropdown(options=['linear', 'zero'], value='linear', layout=px(255), **D('Integration baseline'))
        self.win = w.FloatRangeSlider(value=[t0, t1], min=t0, max=t1, step=dt, continuous_update=False, readout_format='.2f',
                                      layout=grow(), **D('Detection window (min)'))
        self.btn_win_view = w.Button(description='Use view range', layout=px(125))
        self.btn_win_full = w.Button(description='Whole run', layout=px(90))
        # ---- manual windows
        self.mwin = w.FloatRangeSlider(value=[t0, t0 + 1], min=t0, max=t1, step=dt, continuous_update=False,
                                       readout_format='.3f', layout=grow(), **D('Window (min)'))
        self.btn_mwin_view = w.Button(description='Use view range', layout=px(125))
        self.btn_add = w.Button(description='Integrate window', layout=px(140))
        self.btn_undo = w.Button(description='Remove last', layout=px(105))
        self.btn_clr = w.Button(description='Clear all', layout=px(85))
        self.manual_info = w.HTML()
        # ---- splitting overlapping peaks (the manual window is split into fitted curves)
        self.fit_n = w.BoundedIntText(value=2, min=1, max=8, layout=px(150), **D('Split into', 75))
        self.fit_auto = w.Checkbox(True, description='Find the number of curves', indent=False, layout=px(210))
        self.fit_shape = w.Dropdown(options=[('Gaussian curves', 'gauss'), ('EMG curves (tailing)', 'emg')], value='gauss',
                                    layout=px(190))
        self.btn_fit = w.Button(description='Deconvolve this window', layout=px(200))
        self.btn_fit_undo = w.Button(description='Undo last', layout=px(100))
        self.btn_fit_clr = w.Button(description='Clear all', layout=px(90))
        self.fit_info = w.HTML()
        # ---- peak names and the compound library
        self.nm_info = w.HTML()
        self.btn_lib_name = w.Button(description='Name peaks from the library', layout=px(220))
        self.btn_names_clr = w.Button(description='Clear all names', layout=px(130))
        self.lib_auto = w.Checkbox(False, description='Name peaks from the library when a file opens', indent=False,
                                   layout=px(340))
        self.lib_rt = w.BoundedFloatText(value=1.0, min=0, max=60, step=0.1, layout=px(265), **D('RT tolerance (min, 0 = any)', 185))
        self.lib_sim = w.BoundedFloatText(value=950, min=0, max=1000, step=5, layout=px(265), **D('Min. UV-vis similarity (of 1000)', 185))
        self.lib_mz = w.BoundedFloatText(value=0.5, min=0.001, max=5, step=0.05, layout=px(265), **D('m/z tolerance', 185))
        self.lib_list = w.Select(options=[], rows=6, layout=w.Layout(width='100%'))
        self.btn_lib_del = w.Button(description='Remove from the library', layout=px(190))
        self.lib_info = w.HTML()
        # ---- spectrum display
        self.sp_bw = w.BoundedFloatText(value=4.0, min=0, max=30, step=1, layout=px(240), **D('Smoothing (nm)'))
        self.sp_avg = w.BoundedIntText(value=1, min=0, max=20, layout=px(240), **D('Average ± spectra'))
        self.sp_norm = w.Checkbox(False, description='Normalize (220–700 nm max)', indent=False, layout=px(230))
        self.sp_mask = w.Checkbox(True, description='Mask D₂ lamp lines (486, 656 nm)', indent=False, layout=px(260))
        self.sp_bg = w.Checkbox(False, description='Subtract spectrum at (min)', indent=False, layout=px(205))
        self.sp_bgt = w.BoundedFloatText(value=t0, min=t0, max=t1, step=dt, layout=px(85))
        self.btn_bg_cur = w.Button(description='Use cursor time', layout=px(130))
        # ---- MS
        if self.ms_ok:
            hires = getattr(self.ds.source, 'mz_grid', 20) > 100      # high-resolution MS: a narrower EIC window
            self.ev = w.Dropdown(options=[(self.ev_name(e), e) for e in sorted(self.ds.source.events)], value=min(self.ds.source.events),
                                 layout=px(230), **D('MS event', 100))
            self.ms_prec = w.Dropdown(options=[('all scans', -1)], value=-1, layout=px(300), **D('Precursor', 100))
            self.ms_prec.tooltip = 'MSn events: only the scans that isolated this ion (TIC, EIC, stepping and the mass spectrum)'
            self.ms_prof = w.Checkbox(False, description='Profile spectrum', indent=False, layout=px(140))
            self.ms_prof.tooltip = 'Draw the stored profile instead of the centroided lines (Bruker ion traps)'
            self.ms_prof.disabled = not getattr(self.ds.source, 'has_profile', False)
            self.ms_annot = w.Checkbox(False, description='Suggest ion types', indent=False, layout=px(150))
            self.ms_annot.tooltip = 'Isotope peaks, adducts, water loss and dimers, judged from mass differences only'
            self.ms_notes = w.HTML()
            self.eic_clip = w.Button(description='m/z from clipboard', layout=px(150),
                                     tooltip='Adds the m/z values on the clipboard, e.g. the adduct table copied from Kekulex')
            self.sr_target = w.Text(value='', placeholder='any', continuous_update=False, layout=px(220), **D('Precursor m/z', 110))
            self.sr_frag = w.Text(value='', placeholder='any', continuous_update=False, layout=px(220), **D('Fragment m/z', 110))
            self.sr_loss = w.Text(value='', placeholder='any', continuous_update=False, layout=px(220), **D('Neutral loss', 110))
            self.sr_tol = w.BoundedFloatText(value=0.02 if hires else 0.5, min=0.001, max=5, step=0.01, layout=px(170), **D('± m/z', 60))
            self.sr_go = w.Button(description='Search', layout=px(90)); self.sr_go.add_class('pda-primary')
            self.sr_list = w.Select(options=[], rows=6, layout=w.Layout(width='100%'))
            self.sr_info = w.HTML()
            self._sr_rows = {}
            self.tic_on = w.Checkbox(True, description='TIC', indent=False, layout=px(60))
            self.eic_txt = w.Text(value='', placeholder='e.g. 303.1, 505.2', continuous_update=False,
                                  layout=px(420), **D('EIC m/z', 100))
            self.eic_tol = w.BoundedFloatText(value=0.01 if hires else 0.5, min=0.001, max=5, step=0.005 if hires else 0.05,
                                              layout=px(70))
            self.ms_norm = w.Checkbox(True, description='Normalize traces', indent=False, layout=px(140))
            self.ms_k = w.BoundedFloatText(value=8, min=1, max=100, layout=px(65))
            self.ms_floor = w.BoundedFloatText(value=2, min=0, max=100, step=1, layout=px(65))
            self.fm_txt = w.Text(value='', placeholder='e.g. C24H26N2O13', continuous_update=False, layout=px(330),
                                 **D('Formula', 100))
            self.fm_add = w.Dropdown(options=formula.POSITIVE + formula.NEGATIVE, value='[M+H]+', layout=px(130))
            self.fm_eic = w.Button(description='Add its EIC', layout=px(100))
            self.fm_iso = w.Checkbox(True, description='Isotope pattern on the mass spectrum', indent=False, layout=px(270))
            self.fm_info = w.HTML()
            self.ms_blm = w.Dropdown(options=[('none', 'none'), ('asls', 'asls'), ('asls by segments', 'seg')], value='seg',
                                     layout=px(330), **D('MS baseline', 100))
            self.ms_p = w.BoundedFloatText(value=0.001, min=1e-5, max=0.5, step=0.001, layout=px(255), **D('Asymmetry p', 100))
            self.ms_lam = w.FloatSlider(value=5.0, min=2, max=9, step=0.5, continuous_update=False, readout_format='.1f',
                                        layout=px(450), **D('Smoothness (log₁₀ λ)', 150))
            self.ms_lam.tooltip = 'Stiffness of the MS baseline, per second of data (the same at any scan rate).'
            self.ms_breaks = w.Text(value='', placeholder='empty = automatic;  e.g. 46.8, 57.5;  none = no breaks',
                                    continuous_update=False, layout=px(450), **D('Break points (min)', 150))
            self.ms_showbl = w.Checkbox(False, description='Show raw trace and fitted baseline', indent=False, layout=px(260))
            self.ms_blinfo = w.HTML()
            # MS cursor (under the MS plots): follows the PDA cursor + delay, or moves on its own
            tms = self.ds.source.t_min
            _first = tms[self.ds.source.events[min(self.ds.source.events)]]
            self.ms_t = w.FloatSlider(value=t0, min=float(min(t0, tms.min())), max=float(max(t1, tms.max())),
                                      step=float(np.median(np.diff(_first))) if len(_first) > 1 else 0.01,
                                      continuous_update=True, readout_format='.3f', layout=grow(),
                                      style={'handle_color': ACCENT})
            self.ms_b10, self.ms_b1, self.ms_f1, self.ms_f10 = [
                w.Button(description=s, tooltip=tip, layout=px(34)) for s, tip in
                (('«', 'Back 10 scans'), ('‹', 'Back 1 scan'), ('›', 'Forward 1 scan'), ('»', 'Forward 10 scans'))]
            self.ms_link = w.Checkbox(True, description='Follow PDA cursor', indent=False, layout=px(150))
            self.ms_delay = w.BoundedFloatText(value=0.0, min=-5, max=5, step=0.01, layout=px(200), **D('MS delay (min)', 105))
            self.ms_avg = w.BoundedIntText(value=0, min=0, max=10, layout=px(200), **D('Average ± scans', 105))
            self.ms_under = w.Checkbox(True, description='MS plots right under the PDA plots (one picture)', indent=False,
                                       layout=px(380))
            # mass spectrum background: averaged scans on both sides of the cursor, or of a time range, subtracted
            self.ms_bgm = w.Dropdown(options=[('none', 'none'), ('scans on both sides of the cursor', 'around'),
                                              ('scans of a time range', 'range')], value='none',
                                     layout=px(450), **D('Subtract background', 150))
            self.ms_bg_gap = w.BoundedFloatText(value=0.3, min=0.0, max=10.0, step=0.05, layout=px(230), **D('Gap (min)', 150))
            self.ms_bg_w = w.BoundedFloatText(value=0.3, min=0.01, max=10.0, step=0.05, layout=px(180), **D('Width (min)', 95))
            t_ms0, t_ms1 = float(tms.min()), float(tms.max())
            self.ms_bg_t0 = w.BoundedFloatText(value=t_ms0, min=t_ms0, max=t_ms1, step=0.01, layout=px(230), **D('From (min)', 150))
            self.ms_bg_t1 = w.BoundedFloatText(value=min(t_ms0 + 0.5, t_ms1), min=t_ms0, max=t_ms1, step=0.01, layout=px(180),
                                               **D('to (min)', 95))
            self.btn_bg_ms = w.Button(description='Just before the cursor', tooltip='0.6 to 0.1 min before the MS cursor',
                                      layout=px(170))
            self.ms_bg_f = w.BoundedFloatText(value=1.0, min=0.0, max=10.0, step=0.1, layout=px(230), **D('Background ×', 150))
            self.ms_bg_clean = w.BoundedFloatText(value=1.0, min=0.0, max=50.0, step=0.5, layout=px(420),
                                                  **D('Then drop ions below (% of base peak)', 300))
            self.ms_bg_show = w.Checkbox(False, description='Show the subtracted background (grey)', indent=False, layout=px(300))
            self.ms_bg_info = w.HTML()
        # ---- time navigation (under the plots)
        self.tsel = w.FloatSlider(value=t0, min=t0, max=t1, step=dt, continuous_update=True, readout_format='.3f',
                                  layout=grow(), style={'handle_color': ACCENT})
        self.btn_b10, self.btn_b1, self.btn_f1, self.btn_f10 = [
            w.Button(description=s, tooltip=tip, layout=px(34)) for s, tip in
            (('«', 'Back 10 spectra'), ('‹', 'Back 1 spectrum'), ('›', 'Forward 1 spectrum'), ('»', 'Forward 10 spectra'))]
        self.view = w.FloatRangeSlider(value=[t0, t1], min=t0, max=t1, step=dt, continuous_update=False,
                                       readout_format='.2f', layout=grow())
        self.zoom = w.Dropdown(options=[('whole run', 0.0), ('± 0.5 min', 0.5), ('± 1 min', 1.0), ('± 2 min', 2.0),
                                        ('± 5 min', 5.0), ('custom', -1.0)], value=0.0, layout=px(110))
        self.btn_prev = w.Button(description='‹ Peak', tooltip='Previous peak apex', layout=px(72))
        self.btn_next = w.Button(description='Peak ›', tooltip='Next peak apex', layout=px(72))
        self.jump = w.Dropdown(options=[('Jump to peak…', -1)], value=-1, layout=grow())
        self.btn_pin = w.Button(description='Pin spectrum', tooltip='Keep this spectrum on the plot for comparison', layout=px(105))
        self.btn_unpin = w.Button(description='Clear pins', layout=px(85))
        self.btn_lmax = w.Button(description='Use λmax for channel', tooltip='Set the channel wavelength to the marked maximum',
                                 layout=px(160))
        # ---- files
        self.btn_open = w.Button(description='Open file…', tooltip='Browse for another data file', layout=px(100))
        self.btn_prevf = w.Button(description='‹', tooltip='Previous data file in this folder', layout=px(34))
        self.btn_nextf = w.Button(description='›', tooltip='Next data file in this folder', layout=px(34))
        self.fb_path = w.Text(value=os.path.dirname(os.path.abspath(self.ds.source.path)), continuous_update=False,
                              layout=grow(), **D('Folder', 60))
        self.fb_list = w.Select(options=[], rows=8, layout=w.Layout(width='100%'))
        self.fb_list.icon_for = self._fb_icon                # yellow folders, a chromatogram glyph for data files
        self.fb_list._lw.setIconSize(QtCore.QSize(20, 20))
        self._fb_icons = {}
        self.fb_keep = w.Checkbox(True, description='Keep channels and settings', indent=False, layout=px(210))
        self.fb_open = w.Button(description='Open', layout=px(90))
        self.fb_close = w.Button(description='Close', layout=px(80))
        self.fb_info = w.HTML()
        self._fb_kind = {}; self._fb_folder = self.fb_path.value
        # ---- explorer-style file browser (extra controls)
        self.fb_up = w.Button(description='↑', tooltip='Parent folder', layout=px(40))
        self.fb_refresh = w.Button(description='↻', tooltip='Refresh the list', layout=px(40))
        self.fb_quick = w.Dropdown(options=self._quick_places(), value=None, layout=px(200))
        self.fb_find = w.Text(value='', placeholder='Search data files by name (* works as wildcard)', continuous_update=False,
                              layout=grow())
        self.fb_sub = w.Checkbox(False, description='Include subfolders', indent=False, layout=px(160))
        self.fb_sort = w.Dropdown(options=[('Name', 'name'), ('Date modified (newest first)', 'date'), ('Size (largest first)', 'size')],
                                  value='name', layout=px(260), **D('Sort by', 60))
        self.fb_native = w.Button(description='File dialog…', tooltip='System file dialog (Windows Explorer on Windows)', layout=px(115))
        self.btn_native = w.Button(description='Explorer…', tooltip='Pick a data file in the system file dialog', layout=px(100))
        # ---- UV-vis axes: sliders (always) and mouse (needs ipyevents)
        xa, xb = max(SPEC_RANGE[0], w0), min(SPEC_RANGE[1], w1)
        self.sp_xlim = (xa, xb); self.sp_ylim = None; self._sp_cur = None; self._alock = False; self._drag = None
        self._mouse = None
        self.sp_x = w.FloatRangeSlider(value=[xa, xb], min=w0, max=w1, step=1.0, continuous_update=True, readout_format='.0f',
                                       layout=grow())
        self.sp_y = w.FloatRangeSlider(value=[0.0, 1.0], min=-1.0, max=2.0, step=0.005, continuous_update=True,
                                       readout_format='.3g', layout=grow())
        self.sp_yauto = w.Checkbox(True, description='Auto Y', indent=False, layout=px(80))
        self.sp_reset = w.Button(description='Reset axes', tooltip='Full wavelength range, automatic Y', layout=px(95))
        self.sp_xmin = w.FloatText(value=xa, layout=px(175), **D('X from (nm)', 85))
        self.sp_xmax = w.FloatText(value=xb, layout=px(175), **D('to', 85))
        self.sp_ymin = w.FloatText(value=0.0, layout=px(175), **D('Y from', 85))
        self.sp_ymax = w.FloatText(value=1.0, layout=px(175), **D('to', 85))
        self.sp_mouse = w.Checkbox(True, description='Mouse on the plots: wheel = zoom, drag = zoom to a range, right-drag = pan, click = cursor',
                                   indent=False, layout=px(480))
        self.sp_mouse_note = w.HTML()
        # ---- save figures
        sv_opts = [('Chromatogram', 'chrom'), ('UV-Vis spectrum', 'spec')]
        if self.ms_ok:
            sv_opts += [('Mass spectrum', 'mss'), ('MS chromatograms', 'msc'), ('PDA + MS (one figure)', 'combo')]
        sv_opts.append(('Time × wavelength map', 'heat'))
        self.sv_what = w.SelectMultiple(options=sv_opts, value=('chrom', 'spec') + (('mss',) if self.ms_ok else ()),
                                        rows=len(sv_opts), layout=px(220))
        self.sv_fmt = w.Dropdown(options=['png', 'pdf', 'svg', 'tiff', 'jpg'], value='png', layout=px(160), **D('Format', 60))
        self.sv_dpi = w.BoundedIntText(value=300, min=50, max=2400, step=50, layout=px(190), **D('Resolution (dpi)', 115))
        self.sv_preset = w.Dropdown(options=[('Preset…', 0), ('Screen, 100 dpi', 100), ('Web, 150 dpi', 150), ('Print, 300 dpi', 300),
                                             ('Print, 600 dpi', 600), ('Line art, 1200 dpi', 1200)], value=0, layout=px(160))
        self.sv_transp = w.Checkbox(False, description='Transparent background', indent=False, layout=px(220))
        self.sv_cursor = w.Checkbox(False, description='Include the time cursor', indent=False, layout=px(220))
        self.sv_dir = w.Text(value=os.path.dirname(os.path.abspath(self.ds.source.path)), continuous_update=False, layout=grow(), **D('Save to folder', 100))
        self.sv_browse = w.Button(description='Browse…', layout=px(90))
        self.sv_btn = w.Button(description='Save figures', layout=px(130))
        self.sv_info = w.HTML()
        # ---- data export (CSV)
        ck = lambda d, v=True, wd=300: w.Checkbox(v, description=d, indent=False, layout=px(wd))
        self.ex_chrom = ck('Chromatogram (displayed channels)')
        self.ex_spec = ck('UV-Vis spectrum (cursor + pinned)')
        self.ex_mss = ck('Mass spectrum (at the MS cursor)')
        self.ex_msc = ck('MS chromatograms (TIC / EIC)')
        self.ex_peaks = ck('Peak table')
        self.ex_mode = w.ToggleButtons(options=[('Separate files', 'sep'), ('One combined file', 'one'), ('Both', 'both')],
                                       value='sep', style={'button_width': '135px'},
                                       tooltips=['One CSV per dataset', 'All ticked datasets side by side in one CSV',
                                                 'Separate files and the combined file'])
        self.ex_fmt = w.Dropdown(options=[(v[0], k) for k, v in CSV_DIALECTS.items()], value='comma', layout=px(480),
                                 **D('CSV style', 75))
        self.ex_range = ck('Only the zoomed range (time view, λ range of the spectrum plot)', False, 450)
        self.ex_raw = ck('Add raw trace + fitted baseline columns and the unsmoothed spectrum', False, 470)
        self.ex_pins = ck('Include pinned spectra', True, 200)
        self.ex_dir = w.Text(value=self.sv_dir.value, continuous_update=False, layout=grow(), **D('Save to folder', 100))
        self._pylinks.append(w.link((self.sv_dir, 'value'), (self.ex_dir, 'value')))    # one folder for figures and data
        self.ex_browse = w.Button(description='Browse…', layout=px(90))
        self.ex_btn = w.Button(description='Export CSV', tooltip='Export the ticked datasets', layout=px(130))
        quick = [('chrom', 'Chromatogram', 115), ('spec', 'UV-Vis', 80)]
        if self.ms_ok:
            quick += [('mss', 'Mass spectrum', 120), ('msc', 'MS chromatograms', 145)]
        quick.append(('peaks', 'Peaks', 70))
        self.ex_quick = {k: w.Button(description=d, tooltip=f'Export only this dataset (one CSV file)', layout=px(wd))
                         for k, d, wd in quick}
        self.ex_info = w.HTML()
        # ---- display style (fonts, proportions, colours). Lives in the module-level STYLE, so it stays when another
        #      file is opened; Save style writes it to a .json file.
        st = STYLE
        fl = lambda d, lo, hi, step, dw=135, wd=215: w.BoundedFloatText(min=lo, max=hi, step=step, layout=px(wd), **D(d, dw))
        ck2 = lambda d, wd=190: w.Checkbox(True, description=d, indent=False, layout=px(wd))
        self.st_font = w.Dropdown(options=FONT_LIST, value=st['font'], layout=px(355), **D('Font', 135))
        self.st_fs, self.st_ls = fl('Tick labels (pt)', 4, 40, 0.5), fl('Axis titles (pt)', 4, 40, 0.5)
        self.st_ts, self.st_lg = fl('Panel titles (pt)', 4, 40, 0.5), fl('Legends (pt)', 4, 40, 0.5)
        self.st_an = fl('Peak labels (pt)', 3, 40, 0.5)
        self.st_lw, self.st_aw = fl('Line width ×', 0.1, 6, 0.1), fl('Axes + ticks (pt)', 0.1, 5, 0.05)
        self.st_tick = w.Dropdown(options=[('inside', 'in'), ('outside', 'out'), ('crossing', 'inout')], layout=px(215),
                                  **D('Ticks', 135))
        self.st_mirror, self.st_minor, self.st_grid = ck2('Ticks on all four sides'), ck2('Minor ticks', 110), ck2('Grid', 70)
        self.st_titles, self.st_legends = ck2('Panel titles', 110), ck2('Legends', 90)
        self.st_bands = ck2('Mark λmax on the UV-Vis spectrum', 260)
        self.st_unit = w.ToggleButtons(options=[('inches', 'in'), ('cm', 'cm')], style={'button_width': '70px'})
        self.st_cw, self.st_h = fl('Chromatogram width', 0.5, 120, 0.1), fl('Plot height', 0.5, 60, 0.1)
        self.st_asp = fl('Spectrum w / h', 0.3, 4, 0.02)
        self.st_asp.tooltip = 'Width / height of the UV-Vis (and mass spectrum) axes'
        self.st_msh, self.st_hh = fl('MS plots height', 0.5, 60, 0.1), fl('Map height', 0.5, 40, 0.1)
        self.st_size = w.HTML()
        cp = lambda d, dw=135, wd=250: w.ColorPicker(concise=False, layout=px(wd), **D(d, dw))
        self.st_accent, self.st_ink = cp('Cursor / accent'), cp('Live trace')
        self.st_ink.tooltip = 'Live channel, cursor spectrum, TIC and labels'
        self.st_pal = w.Dropdown(options=list(PALETTES) + ['custom'], layout=px(355), **D('Channel colours', 135))
        self.st_palc = [w.ColorPicker(concise=True, value=c, layout=px(34)) for c in st['palette']]
        self.st_pin = w.Dropdown(options=list(PIN_PALETTES) + ['custom'], layout=px(355), **D('Pinned spectra', 135))
        self.st_pinc = [w.ColorPicker(concise=True, value=c, layout=px(34)) for c in st['pins']]
        self.st_cmap = w.Dropdown(options=CMAPS if st['cmap'] in CMAPS else CMAPS + [st['cmap']], layout=px(355),
                                  **D('Map colour scale', 135))
        self.st_alpha = w.FloatSlider(min=0, max=1, step=0.05, continuous_update=False, layout=px(355), **D('Peak area fill', 135))
        self.st_preset = w.Dropdown(options=[('Preset…', '')] + [(k, k) for k in STYLE_PRESETS], value='', layout=px(230),
                                    tooltip='Font sizes, line widths and proportions for a purpose (colours are kept)')
        self.st_file = w.Text(value=STYLE_FILE, continuous_update=False, layout=grow(), **D('Style file', 70))
        self.st_save = w.Button(description='Save style', tooltip=f'{STYLE_FILE} in your user folder loads automatically',
                                layout=px(100))
        self.st_load = w.Button(description='Load style', layout=px(100))
        self.st_reset = w.Button(description='Reset to default', layout=px(130))
        self.st_info = w.HTML()
        # per-plot settings of the UV-Vis and mass spectra (fields show the values in use)
        self.pw = {'spec': self._panel_widgets('spec', fl, cp)}
        if self.ms_ok:
            self.pw['mss'] = self._panel_widgets('mss', fl, cp)
        self._push_style()
        # ---- header, output
        self.btn_exp = w.Button(description='Export CSV', tooltip='Export the datasets ticked in the Export data tab',
                                layout=px(110))
        self.msg = w.HTML(layout=w.Layout(margin='0 8px 0 0'))
        self.status = w.HTML(); self.table_box = w.DataTable(layout=w.Layout(width='100%', margin='0'))
        for b in (self.btn_addch, self.btn_add, self.btn_exp, self.fb_open, self.sv_btn, self.ex_btn):
            b.add_class('pda-primary')
        steps = [self.btn_b10, self.btn_b1, self.btn_f1, self.btn_f10, self.btn_prevf, self.btn_nextf]
        if self.ms_ok:
            steps += [self.ms_b10, self.ms_b1, self.ms_f1, self.ms_f10]
        for b in steps:
            b.add_class('pda-step')
        if settings:
            self.apply_settings(settings)
        own = getattr(self.ds.source, 'defaults', None)     # detection defaults of the file type (GC-MS: narrow peaks),
        if own and (not settings or settings.get('src_format') != getattr(self.ds.source, 'format', '')):   # unless the last file was the same type
            for k, val in own.items():
                getattr(self, k).value = val
        self.trace_only = not self._has_pda()               # detector trace(s) / TIC only: the layout drops the spectrum
        # ---- figures
        img = lambda pct: w.Image(format='png', layout=w.Layout(width=f'{pct:.3f}%', height='auto', margin='0'))
        self.img_chrom, self.img_spec, self.img_heat = img(COL_L), img(COL_R), img(100)
        self.figC = Figure(facecolor=theme.T['fig_bg'], figsize=(CHROM_W, FIG_H), dpi=dpi); FigureCanvasAgg(self.figC)
        self.figS = Figure(facecolor=theme.T['fig_bg'], figsize=(SPEC_W, FIG_H), dpi=dpi); FigureCanvasAgg(self.figS)
        self.figH = Figure(facecolor=theme.T['fig_bg'], figsize=(CHROM_W + SPEC_W, HEAT_H), dpi=dpi); FigureCanvasAgg(self.figH)
        if self.ms_ok:
            self.img_msc, self.img_mss = img(COL_L), img(COL_R)
            self.figMC = Figure(facecolor=theme.T['fig_bg'], figsize=(CHROM_W, MS_H), dpi=dpi); FigureCanvasAgg(self.figMC)
            self.figMS = Figure(facecolor=theme.T['fig_bg'], figsize=(SPEC_W, MS_H), dpi=dpi); FigureCanvasAgg(self.figMS)
        self.tabs = self._build_tabs()
        if settings and settings.get('tab') is not None:
            self.tabs.selected_index = min(settings['tab'], len(self.tabs.children) - 1)
        self._make_tab_groups()
        self._wire()
        self._hook_mouse()
        self.update_save_info()
        self.refresh(first=True)
        self._push_names()
        if self.lib_auto.value:
            self.name_from_library(quiet=True)
        self._ready = True
        self.update_export_info(); self.update_style_info()

    # ------------------------------------------------------------------- layout
    def _build_tabs(self):
        row = lambda *c, **k: w.HBox(list(c), layout=w.Layout(align_items='center', flex_flow='row wrap', **k))
        note = lambda s: w.HTML(f"<div class='pda-note' style='margin-top:4px'>{s}</div>")
        page = lambda *c: w.VBox(list(c), layout=w.Layout(min_height='190px', padding='10px 12px 10px 12px'))
        cols = lambda a, b: w.HBox([w.VBox(a, layout=w.Layout(width='56%')), w.VBox(b, layout=w.Layout(width='42%'))],
                                   layout=w.Layout(justify_content='space-between'))
        channel = page(cols(
            [row(self.wl_s, self.wl_t), row(self.bw),
             row(self.ref_on, self.ref_wl, w.Label('nm, width'), self.ref_bw, w.Label('nm')),
             note('The “live” trace (black, white on the dark theme) follows these controls. Add channel keeps it, together with the '
                  'baseline and peak settings, as a coloured trace.')],
            [row(self.btn_addch, self.btn_rmch, self.btn_clrch), self.chsel,
             row(self.show_live, self.labels, self.pk_colors, w.Label('Display'), self.mode)]))
        baseline = page(row(self.blm, self.pol), self.lam, self.pasym, self.show_bl,
                        note('asls fits a smooth baseline under the trace: higher smoothness gives a stiffer line, '
                             'lower p makes it follow the lower envelope.'))
        detect = page(row(self.auto_on, self.prom_auto, self.k, w.Label('or fixed prominence (mAU)'), self.prom),
                      row(self.minw, self.base), self.smooth,
                      row(self.win, self.btn_win_view, self.btn_win_full),
                      *([row(w.Label('MS traces: threshold = k × noise σ, k ='), self.ms_k, w.Label('and at least'), self.ms_floor,
                             w.Label('% of the tallest peak'))] if self.ms_ok else []),
                      w.HTML("<div class='pda-sub'>Peak labels</div>"),
                      row(self.lab_where, self.lab_text), row(self.lab_min, self.lab_max),
                      *([row(self.lab_match, self.lab_tol, w.Label('min (after the MS delay)'))] if self.ms_ok else []),
                      row(self.lab_lift),
                      note('These only thin out the labels: every peak stays in the table. Peak numbers go in time order and '
                           'are shared, so a UV peak and an MS peak within the ± tolerance get the same number.'))
        manual = page(row(self.mwin, self.btn_mwin_view),
                      row(self.btn_add, self.btn_undo, self.btn_clr), self.manual_info,
                      note('Manual windows are integrated on every channel and on the MS traces, and replace the automatic '
                           'peaks whose apex lies inside them (no peak is counted twice in the area %). '
                           'The pending window is shaded on the chromatogram while this tab is open.'),
                      w.HTML("<div class='pda-sub'>Deconvolution of overlapping peaks</div>"),
                      row(self.fit_auto, self.fit_n, self.fit_shape),
                      row(self.btn_fit, self.btn_fit_undo, self.btn_fit_clr), self.fit_info,
                      note('The window is fitted with a sum of curves on every channel and MS trace; the curves replace the '
                           'automatic peaks inside it, each with its own area, height and width. <i>Find the number of '
                           'curves</i> tries 1 to 6 (at least as many as the peaks found there) and keeps the number the '
                           'data support best (BIC); every curve must hold at least 1 % of the area. EMG curves suit '
                           'tailing peaks. Quicker: right-click a peak on the chromatogram and choose '
                           '<i>Deconvolve the overlapping peaks here</i>.'))
        peaknames = page(row(self.btn_lib_name, self.btn_names_clr, self.lib_auto), self.nm_info,
                         row(self.lib_rt, self.lib_sim, self.lib_mz),
                         w.HTML("<div class='pda-sub'>Compound library</div>"), self.lib_list, row(self.btn_lib_del), self.lib_info,
                         note('Right click a peak on a chromatogram to name it, and then to add it to the library (its UV-vis '
                              'spectrum, λmax, retention time and main m/z). A library compound names a peak of another run '
                              'when the retention time, the UV-vis spectrum and the m/z all fit.'))
        spectrum = page(row(self.sp_bw, self.sp_avg), row(self.sp_norm, self.sp_mask),
                        row(self.sp_bg, self.sp_bgt, self.btn_bg_cur),
                        w.HTML("<div class='pda-note' style='margin-top:6px'><b>Axes.</b> Drag the two range sliders under the "
                               "plot, or type exact limits here. Y limits switch off Auto Y.</div>"),
                        row(self.sp_xmin, self.sp_xmax), row(self.sp_ymin, self.sp_ymax),
                        row(self.sp_mouse), self.sp_mouse_note,
                        note('Pinned spectra are drawn with the same smoothing, averaging and subtraction as the cursor spectrum.'))
        pages, names = [channel, baseline, detect, manual, spectrum, peaknames], ['Channel', 'Baseline', 'Peak detection',
                                                                                 'Manual windows', 'Spectrum', 'Peak names']
        if self.trace_only:                                  # a detector trace: no spectra to look at
            del pages[4], names[4]
            names[0] = 'Trace'
        if self.ms_ok:
            pages.append(page(row(self.ev, self.ms_prec, self.tic_on, self.ms_norm), row(self.eic_txt, w.Label('± m/z'), self.eic_tol, self.eic_clip),
                              row(self.fm_txt, self.fm_add, self.fm_eic, self.fm_iso), self.fm_info,
                              row(self.ms_prof, self.ms_annot), self.ms_notes,
                              row(self.ms_blm, self.ms_p), self.ms_lam, self.ms_breaks, row(self.ms_showbl), self.ms_blinfo,
                              w.HTML("<div class='pda-sub'>Mass spectrum background</div>"), self.ms_bgm,
                              row(self.ms_bg_gap, self.ms_bg_w), row(self.ms_bg_t0, self.ms_bg_t1, self.btn_bg_ms),
                              row(self.ms_bg_f), self.ms_bg_clean, row(self.ms_bg_show), self.ms_bg_info,
                              row(self.ms_under),
                              w.HTML("<div class='pda-sub'>Search the MSn scans of this run</div>"),
                              row(self.sr_target, self.sr_frag), row(self.sr_loss, self.sr_tol, self.sr_go), self.sr_info, self.sr_list,
                              note('The MS cursor, scan averaging and the PDA-to-MS delay are in the bar under the MS plots. '
                                   'To save the four plots as one figure, tick <i>PDA + MS (one figure)</i> in Save figures.')))
            names.append('MS')
        pages.append(self._grad_page(page, row, note)); names.append('Gradient (%B)')
        if self.ds.fractions:
            pages.append(self._frac_page(page, row, note)); names.append('Fractions')
        if not self.trace_only:
            pages.append(self._ref_page(page, row, note)); names.append('Reference spectra')
        else:
            self._ref_page(page, row, note)                  # its widgets exist (styles, sessions) but are not shown
        pages.append(self._cmp_page(page, row, note)); names.append('Compare runs')
        # display style
        sub = lambda s: w.HTML(f"<div class='pda-sub'>{s}</div>")
        def swatches(ws):
            box = w.HBox(ws, layout=w.Layout(flex_flow='row wrap', margin='0 0 4px 139px')); box.add_class('pda-swatches')
            return box
        top = lambda *c: w.HBox(list(c), layout=w.Layout(align_items='flex-start', flex_flow='row wrap',
                                                        justify_content='space-between'))
        colours = [self.st_accent, self.st_ink]
        general = w.VBox([
            top(w.VBox([sub('Fonts'), self.st_font, row(self.st_fs, self.st_ls), row(self.st_ts, self.st_lg), row(self.st_an),
                        sub('Lines and ticks'), row(self.st_lw, self.st_aw), row(self.st_tick, self.st_minor, self.st_grid),
                        row(self.st_mirror), sub('Show'), row(self.st_titles, self.st_legends, self.st_bands)],
                       layout=w.Layout(width='49%', min_width='460px')),
                w.VBox([sub('Proportions'), row(w.Label('Units', layout=w.Layout(width='135px')), self.st_unit),
                        row(self.st_cw, self.st_h), row(self.st_asp), row(self.st_msh, self.st_hh), self.st_size,
                        sub('Colours')] + colours + [self.st_pal, swatches(self.st_palc), self.st_pin, swatches(self.st_pinc),
                                                     self.st_cmap, self.st_alpha],
                       layout=w.Layout(width='49%', min_width='460px'))),
            note('Changes apply at once to every plot and to saved figures. Margins follow the font sizes. Proportions are the '
                 'printed size of the figures (plot height is shared by the chromatogram and the UV-Vis spectrum). The live '
                 'trace colour is also used for the cursor spectrum and the TIC. Click a colour square to change one channel '
                 'or pin colour. The UV-Vis and mass spectra can have their own settings in the next tabs.')])
        sub_pages, sub_names = [general], ['All plots']
        for p, nm in (('spec', 'UV-Vis spectrum'), ('mss', 'Mass spectrum')):
            if p in self.pw:
                sub_pages.append(self._panel_page(p, sub, row, note)); sub_names.append(nm)
        for sp in sub_pages:                                 # room inside the inner tab panel
            sp.layout.padding = '8px 10px 8px 10px'
        self.st_tabs = w.Tab(children=sub_pages)
        for i, n in enumerate(sub_names):
            self.st_tabs.set_title(i, n)
        pages.append(page(
            self.st_tabs,
            row(self.st_preset, self.st_file, self.st_save, self.st_load, self.st_reset), self.st_info,
            note(f'The style stays when you open another file; <i>Save style</i> to <code>{os.path.basename(STYLE_FILE)}</code> '
                 f'(the default file name) makes it load automatically next time.')))
        names.append('Display'); self.DISPLAY_TAB = len(pages) - 1
        pages.append(page(row(self.sv_what, w.VBox([row(self.sv_fmt), row(self.sv_dpi), row(self.sv_preset),
                                                    self.sv_transp, self.sv_cursor])),
                          row(self.sv_dir, self.sv_browse), row(self.sv_btn), self.sv_info,
                          note('The figures are saved exactly as drawn above, at the chosen resolution. Resolution sets the pixel size '
                               'of PNG / JPG / TIFF; PDF and SVG stay vector (dpi only affects the heat map image inside them). '
                               'Fonts, sizes and colours are set in the Display tab.')))
        names.append('Save figures')
        # data export
        what = [sub('Data'), self.ex_chrom, self.ex_spec] + ([self.ex_mss, self.ex_msc] if self.ms_ok else []) + [self.ex_peaks]
        pages.append(page(
            top(w.VBox(what, layout=w.Layout(width='320px')),
                w.VBox([sub('Files'), self.ex_mode, self.ex_fmt, self.ex_range, self.ex_raw, self.ex_pins],
                       layout=w.Layout(flex='1 1 auto', min_width='480px'))),
            row(self.ex_dir, self.ex_browse),
            row(self.ex_btn, w.HTML("<span class='pda-note' style='margin:0 6px 0 14px'>Quick export of one dataset:</span>"),
                *self.ex_quick.values()),
            self.ex_info,
            note('<b>Separate files</b>: one CSV per dataset, named <code>&lt;file&gt;_chromatogram_254nm.csv</code>, '
                 '<code>&lt;file&gt;_UV-Vis_5.23min.csv</code>, … <b>One combined file</b> (<code>&lt;file&gt;_combined.csv</code>): '
                 'the datasets side by side, each with its own x column, under a title row and a column-name row, separated by '
                 'an empty column. Chromatograms are exported baseline-corrected in mAU, spectra averaged, smoothed and '
                 'background-subtracted as on the plot (mAU), MS data in counts; normalize and stack only change the display. '
                 'The folder is shared with Save figures and files are never overwritten (a number is added).')))
        names.append('Export data'); self.EXPORT_TAB = len(pages) - 1
        self.MANUAL_TAB = 3
        tabs = w.Tab(children=pages)
        for i, n in enumerate(names):
            tabs.set_title(i, n)
        self._tab_names = list(names)
        return tabs

    # the tabs in five groups: a row of group buttons above, the group's own tabs below (indices stay the same)
    TAB_GROUPS = (('Trace', ('Channel', 'Trace', 'Baseline')),
                  ('Peaks', ('Peak detection', 'Manual windows', 'Peak names', 'Fractions')),
                  ('Spectra', ('Spectrum', 'MS', 'Reference spectra')),
                  ('Overlays', ('Gradient (%B)', 'Compare runs')),
                  ('Output', ('Display', 'Save figures', 'Export data')))

    def _group_of(self, i):
        n = self._tab_names[i] if 0 <= i < len(self._tab_names) else ''
        return next((g for g, members in self.TAB_GROUPS if n in members), self.TAB_GROUPS[0][0])

    def _make_tab_groups(self):
        groups = [g for g, members in self.TAB_GROUPS if any(n in members for n in self._tab_names)]
        self.tab_group = w.ToggleButtons(options=groups, value=self._group_of(self.tabs.selected_index),
                                         style={'button_width': '96px'})
        self.tab_group.qw.setObjectName('pdaGroups')           # styled as the upper level of tabs (theme.stylesheet)
        self._glock_tabs = False

        def show(group, keep=False):
            members = dict(self.TAB_GROUPS)[group]
            bar = self.tabs.qw
            first = None
            for i, n in enumerate(self._tab_names):
                vis = n in members
                bar.setTabVisible(i, vis)
                if vis and first is None:
                    first = i
            if not keep and self._tab_names[self.tabs.selected_index] not in members and first is not None:
                self.tabs.selected_index = first

        def on_group(ch):
            if not self._glock_tabs:
                show(ch['new'])

        def on_tab(ch):                                      # a tab chosen from code (a menu, a session): follow it
            g = self._group_of(ch['new'])
            if g != self.tab_group.value:
                self._glock_tabs = True
                try:
                    self.tab_group.value = g; show(g, keep=True)
                finally:
                    self._glock_tabs = False
        self.tab_group.observe(self._safe(on_group), 'value')
        self.tabs.observe(self._safe(on_tab), 'selected_index')
        show(self.tab_group.value, keep=True)

    @staticmethod
    def _split(p):
        """% of the page width for the time column next to plot p, so both figures show at the same scale."""
        return 100 * CHROM_W / (CHROM_W + panel_geom(p)['W'])

    def _apply_layout(self):
        cl = self._split('spec')
        if self.trace_only and not self.ms_ok:               # the side list is narrower than a spectrum
            cl = cl + 0.42 * (100 - cl)
        self.img_chrom.layout.width = f'{cl:.3f}%'
        if self._root is not None:
            self.speccol.layout.width = f'{100 - cl:.3f}%'
        if self.ms_ok:
            cm = self._split('mss')
            self.img_msc.layout.width, self.img_mss.layout.width = f'{cm:.3f}%', f'{100 - cm:.3f}%'
        for (a, b), c in zip(self._cols, (cl, cm if self.ms_ok else cl)):
            a.layout.width, b.layout.width = f'{c - 0.6:.2f}%', f'{100 - c - 0.6:.2f}%'

    def ui(self):
        """The viewer widget (a container that later files are loaded into)."""
        if self._root is None:
            self._root = self._build_ui()
        self.shell.children = (self._root,)
        return self.shell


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
        self.g_ms = w.Checkbox(True, description='Also on the MS chromatograms', indent=False, layout=px(250))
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

    # ---- fraction collector (tab 'Fractions', only for files that record fractions)
    _FRAC_WIDGETS = (('f_show', 'show'), ('f_ms', 'ms'), ('f_num', 'numbers'), ('f_shade', 'shade'), ('f_color', 'color'),
                     ('f_alpha', 'alpha'), ('f_strip', 'strip'), ('f_delay', 'delay'), ('f_first', 'first'),
                     ('f_table', 'table'), ('f_csv', 'csv'))

    def _frac_page(self, page, row, note):
        px = lambda v: w.Layout(width=f'{v}px')
        D = lambda d, dw=150: dict(description=d, style={'description_width': f'{dw}px'})
        sub = lambda s: w.HTML(f"<div class='pda-sub'>{s}</div>")
        self._flock = True
        self.f_show = w.Checkbox(True, description='Show the fractions on the chromatogram', indent=False, layout=px(310))
        self.f_ms = w.Checkbox(True, description='Also on the MS chromatograms', indent=False, layout=px(250))
        self.f_num = w.Checkbox(True, description='Tube numbers', indent=False, layout=px(150))
        self.f_shade = w.Checkbox(True, description='Bands over the plot', indent=False, layout=px(180))
        self.f_color = w.ColorPicker(concise=False, layout=px(250), **D('Colour', 150))
        self.f_alpha = w.FloatSlider(value=0.1, min=0.0, max=0.8, step=0.01, continuous_update=False, readout_format='.2f',
                                     layout=px(380), **D('Band opacity', 150))
        self.f_strip = w.FloatSlider(value=0.06, min=0.02, max=0.25, step=0.01, continuous_update=False, readout_format='.2f',
                                     layout=px(380), **D('Strip height (of plot)', 150))
        self.f_delay = w.BoundedFloatText(value=0.0, min=-30, max=30, step=0.01, layout=px(250), **D('Shift (min)', 150))
        self.f_delay.tooltip = ('Moves the fractions on the time axis, e.g. by the detector-to-collector delay when the '
                                'times in the file are the valve times.')
        self.f_first = w.BoundedIntText(value=1, min=0, max=9999, step=1, layout=px(250), **D('First tube number', 150))
        self.f_table = w.Checkbox(True, description='“fraction” column in the peak table', indent=False, layout=px(300))
        self.f_csv = w.Checkbox(True, description='Tube column in the chromatogram CSV', indent=False, layout=px(300))
        self.f_copy = w.Button(description='Copy the fraction table', layout=px(180))
        self.f_reset = w.Button(description='Reset fraction style', layout=px(160))
        self.f_list = w.HTML()
        for a, k in self._FRAC_WIDGETS:
            getattr(self, a).observe(self._safe(lambda ch, k=k: self._on_frac(k, ch)), 'value')
        self.f_copy.on_click(self._safe(lambda _b: self._copy_fractions()))
        self.f_reset.on_click(self._safe(lambda _b: self._frac_reset()))
        self._flock = False
        self._frac_ready = True
        self._push_frac()
        return page(row(self.f_show, self.f_ms), row(self.f_num, self.f_shade),
                    w.HBox([w.VBox([sub('Look'), self.f_color, self.f_alpha, self.f_strip],
                                   layout=w.Layout(width='49%', min_width='420px')),
                            w.VBox([sub('Timing and numbering'), self.f_delay, self.f_first, row(self.f_table), row(self.f_csv),
                                    row(self.f_copy, self.f_reset)], layout=w.Layout(width='49%', min_width='420px'))],
                           layout=w.Layout(align_items='flex-start', flex_flow='row wrap', justify_content='space-between')),
                    sub('Fractions collected in this run'), self.f_list,
                    note('Read from the fraction collector report stored in the .lcd file (start and end of every tube). '
                         'These settings are part of the style (<i>Save style</i> in the Display tab); saved figures include the strip.'))

    def fraction_rows(self):
        """[(tube, start, end, volume mL or None, peaks), ...] of the open file, as drawn."""
        flow = (self.ds.grad or {}).get('flow')
        peaks = [q for q in getattr(self, 'rows', []) if q.get('sign', 1) > 0]
        out = []
        for n, a, b in frac_list(self.ds.fractions):
            inside = [q for q in peaks if a <= q['rt'] < b]
            lab = ', '.join(self.name_of(q) or f"{q['rt']:.2f}" for q in inside)
            out.append((n, a, b, (b - a) * flow if flow else None, lab))
        return out

    def _fraction_html(self):
        rows = self.fraction_rows()
        vol = any(r[3] is not None for r in rows)
        head = ('<th>tube</th><th>start (min)</th><th>end (min)</th><th>duration (s)</th>' + ('<th>volume (mL)</th>' if vol else '')
                + "<th class='l'>peak apexes inside</th>")
        body = ''.join(f"<tr><td>{n}</td><td>{a:.3f}</td><td>{b:.3f}</td><td>{60 * (b - a):.0f}</td>"
                       + (f"<td>{v:.3f}</td>" if vol else '') + f"<td class='l'>{html.escape(p)}</td></tr>"
                       for n, a, b, v, p in rows)
        try:
            prog = self.ds.source.fraction_program() if hasattr(self.ds.source, 'fraction_program') else []
        except Exception:
            prog = []
        txt = f"{len(rows)} fraction(s), {rows[0][1]:.2f}–{rows[-1][2]:.2f} min." if rows else 'No fractions.'
        if prog:
            txt += ' Collector programme: ' + ', '.join(f'{c} at {t:g} min' for t, c in prog) + '.'
        elif rows:
            txt += ' No time programme: the collector was triggered by the peaks (level / slope).'
        return (f"<div class='pda-note' style='margin:2px 0 4px'>{html.escape(txt)}</div>"
                f"<table class='pda-table'><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table>")

    def fraction_text(self):
        lines = ['tube\tstart (min)\tend (min)\tvolume (mL)\tpeaks']
        for n, a, b, v, p in self.fraction_rows():
            lines.append(f"{n}\t{a:.3f}\t{b:.3f}\t{'' if v is None else f'{v:.3f}'}\t{p}")
        return '\n'.join(lines)

    def _copy_fractions(self):
        from PyQt6.QtWidgets import QApplication
        QApplication.clipboard().setText(self.fraction_text())

    def _on_frac(self, key, ch):
        if self._flock:
            return
        f = dict(STYLE['frac']); f[key] = ch['new']
        STYLE['frac'] = _clean_frac(f)
        self._push_frac(); self._redraw_frac()

    def _frac_reset(self):
        STYLE['frac'] = dict(FRAC_DEFAULT)
        self._push_frac(); self._redraw_frac()

    def _redraw_frac(self):
        self.draw_main()
        if self.ms_ok:
            self.draw_ms_chrom()
        self.table_box.value = self.table_view()
        self._export_preview()

    def _push_frac(self):
        """STYLE['frac'] -> the Fractions tab (no redraw)."""
        if not getattr(self, '_frac_ready', False):
            return
        f = STYLE['frac']; self._flock = True
        try:
            for a, k in self._FRAC_WIDGETS:
                wd = getattr(self, a)
                if wd.value != f[k]:
                    wd.value = f[k]
            self.f_alpha.disabled = not f['shade']
            self.f_list.value = self._fraction_html()
        finally:
            self._flock = False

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
        """STYLE['grad'] -> the Gradient tab widgets (no redraw)."""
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
            elif self.ds.grad:
                fl = self.ds.grad.get('flow')
                msg = ("<span class='pda-note'>From the method stored in the file: " + self._grad_text(self.ds.grad['points'])
                       + (f'; flow {fl:g} mL/min' if fl else '') + '.</span>')
            else:
                msg = ("<span class='pda-err'>No %B programme was found in this file.</span> "
                       "<span class='pda-note'>Choose “Typed in” and enter it.</span>")
            self.g_info.value = f"<div style='margin:2px 0 4px'>{msg}</div>"
        finally:
            self._glock = False

    # ---- %B at the time cursor: guide line + dot + label on the graph (animated, so cheap to move) and a readout in the control bar
    def _make_gcur(self, ax2, v0, v1, key='C'):
        """The %B guide of chromatogram `key` ('C' = PDA, 'MC' = MS) on its %B axis ax2 (None: no overlay there)."""
        g = STYLE['grad']
        self._gcurs = dict(getattr(self, '_gcurs', {}), **{key: None})   # a new dict: a combined figure must not touch these
        if ax2 is None or not g['cursor']:
            return
        col = grad_color() if g['cfollow'] else g['ccolor']                # the guide follows the gradient colour
        line = ax2.plot([], [], color=col, lw=g['cwidth'] * STYLE['line_scale'], ls=g['cls'], animated=True, zorder=20,
                        solid_capstyle='butt')[0]
        dot = ax2.plot([], [], 'o', color=col, ms=5.5, animated=True, zorder=21, clip_on=False)[0] if g['cdot'] else None
        txt = ax2.text(v1, 0, '', color=col, fontsize=STYLE['font_size'], ha='right', va='bottom', animated=True,
                       zorder=22) if g['clabel'] else None
        self._gcurs[key] = ([a for a in (line, dot, txt) if a is not None], (line, dot, txt, v0, v1))

    def _gcur_artists(self, key='C'):
        ent = getattr(self, '_gcurs', {}).get(key)
        return ent[0] if ent else []

    def _gcur_update(self, tt, key='C'):
        """Move the %B guide of chromatogram `key` to time tt (and, for the PDA one, the control-bar readout);
        returns the artists to draw."""
        g = STYLE['grad']; gc = grad_curve(self.ds.grad)
        y = float(np.interp(tt, gc[0], gc[1], left=np.nan, right=np.nan)) if gc is not None else float('nan')
        ok = y == y
        if key == 'C' and getattr(self, 'g_now', None) is not None:
            col = grad_color()
            s = f"<span style='color:{col};font-weight:600'>%B {y:.{g['cdec']}f}</span>" if (ok and g['nav']) else ''
            if self.g_now.value != s:
                self.g_now.value = s
        ent = getattr(self, '_gcurs', {}).get(key)
        if not ent:
            return []
        arts, (line, dot, txt, v0, v1) = ent
        show = ok and g['show']
        for a in arts:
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
        return [a for a in arts if a.get_visible()]

    @staticmethod
    def _grad_text(pts):
        return ' → '.join(f'{b:g}% at {a:g} min' for a, b in pts[:12]) + (' …' if len(pts) > 12 else '')


    # ---- reference spectra: tab 'Reference spectra'
    _RF_WIDGETS = (('rf_scale', 'scale'), ('rf_lo', 'lo'), ('rf_hi', 'hi'), ('rf_sim', 'sim'))

    # ---- compare other runs: their chromatograms over this file's (tab 'Compare runs')
    def _cmp_pda_traces(self):
        """(run, time, chromatogram) of each shown comparison run at the live channel: its wavelength, band, reference
        band and baseline correction, so the runs are treated exactly like this file's live trace."""
        if not COMPARE or not CMP_OPTS['pda']:
            return []
        c = self.live_channel(); key = ('pda',) + tuple(sorted(c.items()))
        out = []
        for run in COMPARE:
            if not run['on']:
                continue
            ds = run['ds']; y = run['cache'].get(key)
            if y is None:
                if not (float(ds.wl[0]) - 2 <= c['center'] <= float(ds.wl[-1]) + 2):
                    y = False                                # this wavelength is outside that detector's range
                else:
                    y = extract_chromatogram(ds.wl, ds.A, c['center'], c['bw'], c.get('ref'), c.get('ref_bw'))
                    if c['bl_method'] != 'none':
                        y = correct_baseline(y, c['bl_method'], c['lam'], c['p_asym'], c['polarity'], t=ds.t)[0]
                if len(run['cache']) > 24:
                    run['cache'].clear()
                run['cache'][key] = y
            if y is not False:
                out.append((run, ds.t + run['shift'], y * run['factor']))
        return out

    def _cmp_pda_lines(self, mode, span):
        """The comparison runs on the PDA chromatogram, scaled as the channels are (normalize), each on a level of its
        own above this file's traces when stacked (Compare runs: Stack, or the Stack display mode)."""
        tr = self._cmp_pda_traces()
        if not tr:
            return []
        norm = lambda y: 1.0 / (float(np.abs(y).max()) or 1.0) if mode == 'normalize' else 1.0
        stack = mode == 'stack' or CMP_OPTS['mode'] == 'stack'
        if stack:                                            # the level step: the tallest trace as drawn
            step = 1.1 * max([float(np.ptp(r['y'] * norm(r['y']))) for r in self.res]
                             + [float(np.ptp(y2 * norm(y2))) for _r, _t, y2 in tr] + [1e-12])
            base = len(self.res) if mode == 'stack' else 1   # Stack mode: after the stacked channels
        out = []
        for k, (run, t2, y2) in enumerate(tr):
            o = (base + k) * step if stack else 0.0
            out.append((run, t2, y2 * norm(y2) + o))
        return out

    def _cmp_ms_traces(self):
        """(run, label, time, intensity) for the MS traces of the comparison runs: same event, TIC / EIC m/z and MS
        baseline as this file."""
        if not COMPARE or not CMP_OPTS['ms'] or not self.ms_ok:
            return []
        eics = tuple(self.eic_values())
        key = ('ms', self.ev.value, self.tic_on.value, eics, self.eic_tol.value, self.ms_blm.value, self.ms_lam.value,
               self.ms_p.value, self.ms_breaks.value)
        out = []
        for run in COMPARE:
            src = run['ds'].source
            if not run['on'] or not getattr(src, 'has_ms', False) or not src.events:
                continue
            items = run['cache'].get(key)
            if items is None:
                e = self.ev.value if self.ev.value in src.events else sorted(src.events)[0]
                sel = src.events[e]; tm = src.t_min[sel]; tic = src.tic[sel].astype(float)
                raw = ([('TIC', tic)] if self.tic_on.value else []) + [('m/z ' + mz_text(mz), src.eic(e, mz, self.eic_tol.value)[1])
                                                                      for mz in eics]
                mode = self.ms_blm.value; txt = (self.ms_breaks.value or '').strip().lower()
                brk = ([] if txt in ('none', 'no', '-') else sorted(float(x) for x in re.findall(r'[-+]?\d+\.?\d*', txt))
                       if txt else find_steps(tm, tic)) if mode == 'seg' else []
                items = []
                for label, y in raw:
                    y = np.asarray(y, float)
                    if mode != 'none' and len(y) > 8 and y.max() > 0:
                        y = y - segmented_baseline(tm, y, brk, 10 ** self.ms_lam.value, self.ms_p.value)
                    items.append((label, tm, y))
                if len(run['cache']) > 24:
                    run['cache'].clear()
                run['cache'][key] = items
            out += [(run, label, tm + run['shift'], y * run['factor']) for label, tm, y in items]
        return out

    def _cmp_ms_lines(self, norm, cs):
        tr = self._cmp_ms_traces()
        sc = lambda y: 1.0 / (float(y.max()) or 1.0) if norm else 1.0 / cs
        if not tr or CMP_OPTS['mode'] != 'stack':
            return [(run, label, t2, y2 * sc(y2)) for run, label, t2, y2 in tr]
        step = 1.1 * max([float(np.ptp(r['y'] * sc(r['y']))) for r in self.ms_res]
                         + [float(np.ptp(y2 * sc(y2))) for _r, _l, _t, y2 in tr] + [1e-12])
        runs = []                                            # a level per run (its TIC and EICs together)
        for run, *_ in tr:
            if run not in runs:
                runs.append(run)
        return [(run, label, t2, y2 * sc(y2) + (runs.index(run) + 1) * step) for run, label, t2, y2 in tr]

    def _cmp_spec_lines(self, scale):
        """(run, wavelength, spectrum, time) of each comparison run at the cursor (less its time shift), processed like
        the cursor spectrum (averaging, lamp lines, smoothing; scale = this plot's normalisation)."""
        if not COMPARE or not CMP_OPTS['spec']:
            return []
        out = []
        for run in COMPARE:
            ds = run['ds']
            if not run['on'] or len(ds.wl) < 5:
                continue
            tr = self.tsel.value - run['shift']
            if not ds.t[0] - 0.05 <= tr <= ds.t[-1] + 0.05:
                continue
            j = int(np.argmin(abs(ds.t - tr))); n = self.sp_avg.value
            u = ds.A[max(0, j - n):j + n + 1].astype(float).mean(axis=0)
            g, v = clean_spectrum(ds.wl, u, self.sp_bw.value, self.sp_mask.value, 1.0 if self.sp_bw.value else None)
            v = v * run['factor']
            out.append((run, g, v * scale(g, v), float(ds.t[j])))
        return out

    def _cmp_mss_lines(self, cs):
        """(run, m/z, intensity / cs, time) of each comparison run at the MS cursor (less its time shift): same event and
        scan averaging as this file."""
        if not COMPARE or not CMP_OPTS['mss'] or not self.ms_ok:
            return []
        out = []
        for run in COMPARE:
            src = run['ds'].source
            if not run['on'] or not getattr(src, 'has_ms', False) or not src.events:
                continue
            e = self.ev.value if self.ev.value in src.events else sorted(src.events)[0]
            sel = src.events[e]; tm = src.t_min[sel]; tr = self.ms_t.value - run['shift']
            if not tm[0] - 0.1 <= tr <= tm[-1] + 0.1:
                continue
            j = int(np.argmin(abs(tm - tr))); n = self.ms_avg.value
            sel, tm, j = self._same_precursor(src, sel, tm, j)
            mz, it = self.ms_spectrum(sel[max(0, j - n):j + n + 1], src)
            mz, it, _bg, _n = self.ms_clean(src, sel, tm, j, mz, it, shift=run['shift'])
            if len(mz):
                out.append((run, mz, it * run['factor'] / cs, float(tm[j])))
        return out

    def _cmp_page(self, page, row, note):
        px = lambda v: w.Layout(width=f'{v}px')
        D = lambda d, dw=110: dict(description=d, style={'description_width': f'{dw}px'})
        sub = lambda s: w.HTML(f"<div class='pda-sub'>{s}</div>")
        self._clock = True
        self.cm_add = w.Button(description='Add data file…', tooltip='Another run to draw over the chromatograms of this one',
                               layout=px(140))
        self.cm_add.add_class('pda-primary')
        self.cm_dir = w.Button(description='… a .D / .raw folder', layout=px(160))
        self.cm_pda = w.Checkbox(CMP_OPTS['pda'], description='Show on the PDA chromatogram', indent=False, layout=px(250))
        self.cm_ms = w.Checkbox(CMP_OPTS['ms'], description='Show on the MS chromatograms', indent=False, layout=px(250))
        self.cm_ms.disabled = not self.ms_ok
        self.cm_spec = w.Checkbox(CMP_OPTS['spec'], description='Show on the UV-vis spectrum', indent=False, layout=px(230))
        self.cm_mss = w.Checkbox(CMP_OPTS['mss'], description='Show on the mass spectrum', indent=False, layout=px(220))
        self.cm_mss.disabled = not self.ms_ok
        self.cm_mode = w.ToggleButtons(options=[('Overlay', 'overlay'), ('Stack', 'stack')], value=CMP_OPTS['mode'],
                                       style={'button_width': '90px'})
        self.cm_mode.tooltip = 'Draw the runs over this file (overlay) or each on its own level above it (stack), on every plot'
        self.cm_list = w.Select(options=[], rows=6, layout=w.Layout(width='100%'))
        self.cm_del = w.Button(description='Remove', layout=px(90)); self.cm_clear = w.Button(description='Clear all', layout=px(90))
        self.cm_on = w.Checkbox(True, description='Show this run', indent=False, layout=px(200))
        self.cm_name = w.Text(value='', continuous_update=False, layout=px(330), **D('Name'))
        self.cm_color = w.ColorPicker(concise=False, layout=px(250), **D('Colour'))
        self.cm_ls = w.Dropdown(options=[('solid', '-'), ('dashed', '--'), ('dotted', ':'), ('dash-dot', '-.')], value='-',
                                layout=px(250), **D('Line style'))
        self.cm_lw = w.BoundedFloatText(value=1.0, min=0.2, max=6, step=0.1, layout=px(250), **D('Line width ×'))
        self.cm_shift = w.BoundedFloatText(value=0.0, min=-60, max=60, step=0.01, layout=px(250), **D('Time shift (min)'))
        self.cm_shift.tooltip = 'Moves this run along the time axis (e.g. to line up retention times)'
        self.cm_factor = w.BoundedFloatText(value=1.0, min=0.001, max=1000, step=0.1, layout=px(250), **D('Scale ×'))
        self.cm_factor.tooltip = 'Multiplies the intensities of this run (overlay mode; Normalize scales every trace to 1)'
        self.cm_align = w.Button(description='Align this run', layout=px(120),
                                 tooltip='Sets the time shift that best lines this run up with the open file (cross-correlation)')
        self.cm_align_all = w.Button(description='Align all', layout=px(90))
        self.cm_info = w.HTML()
        S = self._safe
        self.cm_list.observe(S(lambda ch: None if self._clock else self._push_cmp()), 'value')
        for a, k in (('cm_on', 'on'), ('cm_name', 'name'), ('cm_color', 'color'), ('cm_ls', 'ls'), ('cm_lw', 'lw'),
                     ('cm_shift', 'shift'), ('cm_factor', 'factor')):
            getattr(self, a).observe(S(lambda ch, k=k: self._on_cm_edit(k, ch)), 'value')
        for a, k in (('cm_pda', 'pda'), ('cm_ms', 'ms'), ('cm_spec', 'spec'), ('cm_mss', 'mss')):
            getattr(self, a).observe(S(lambda ch, k=k: (CMP_OPTS.__setitem__(k, bool(ch['new'])), self._cmp_redraw())), 'value')
        self.cm_mode.observe(S(lambda ch: (CMP_OPTS.__setitem__('mode', ch['new']), self._cmp_redraw())), 'value')
        for b, fn in ((self.cm_add, self._cm_add), (self.cm_dir, lambda: self._cm_add(True)),
                      (self.cm_del, self._cm_remove), (self.cm_clear, self._cm_clear),
                      (self.cm_align, lambda: self._cm_align(False)), (self.cm_align_all, lambda: self._cm_align(True))):
            b.on_click(S(lambda _b, fn=fn: fn()))
        self._clock = False
        self._push_cmp()
        return page(row(self.cm_add, self.cm_dir),
                    row(w.Label('Show on', layout=px(70)), self.cm_pda, self.cm_ms, self.cm_spec, self.cm_mss),
                    row(w.Label('Display', layout=px(70)), self.cm_mode),
                    w.HBox([w.VBox([sub('Runs'), self.cm_list, row(self.cm_del, self.cm_clear)],
                                   layout=w.Layout(width='49%', min_width='400px')),
                            w.VBox([sub('Selected run'), self.cm_on, self.cm_name, self.cm_color, self.cm_ls, self.cm_lw,
                                    self.cm_shift, self.cm_factor, row(self.cm_align, self.cm_align_all)], layout=w.Layout(width='49%', min_width='400px'))],
                           layout=w.Layout(align_items='flex-start', flex_flow='row wrap', justify_content='space-between')),
                    self.cm_info,
                    note('Other runs are drawn with this file. On the PDA chromatogram each run is taken at the live channel '
                         '(wavelength - also the slider left of the chromatogram -, band width, reference band and baseline), on '
                         'the MS chromatograms with the same event, TIC / EIC m/z and MS baseline; the UV-vis and mass spectra are '
                         'those at the cursor (minus the run\'s time shift), averaged and smoothed like this file\'s. Change '
                         'the settings and the runs follow. <i>Stack</i> puts each run on its own level above this file on every '
                         'plot. The runs stay when you open another file, and are part of saved figures. <i>Align</i> finds the '
                         'time shift by cross-correlation, up to 2 min; check it against a peak you know.'))

    def _cmp_sel(self):
        v = self.cm_list.value
        return v if isinstance(v, int) and 0 <= v < len(COMPARE) else None

    def _push_cmp(self, keep=None):
        """COMPARE -> the tab's widgets (no redraw)."""
        self._clock = True
        try:
            self.cm_list.options = [(f"{r['name']}" + ('' if r['on'] else '  (hidden)'), i) for i, r in enumerate(COMPARE)]
            i = keep if keep is not None else self._cmp_sel()
            if i is None and COMPARE:
                i = 0
            self.cm_list.value = i if i is not None and i < len(COMPARE) else None
            r = COMPARE[i] if i is not None and i < len(COMPARE) else None
            for wd in (self.cm_on, self.cm_name, self.cm_color, self.cm_ls, self.cm_lw, self.cm_shift, self.cm_factor, self.cm_del,
                       self.cm_align, self.cm_align_all):
                wd.disabled = r is None
            self.cm_clear.disabled = not COMPARE
            if r is not None:
                self.cm_on.value, self.cm_name.value, self.cm_color.value = r['on'], r['name'], r['color']
                self.cm_ls.value, self.cm_lw.value = r['ls'], r['lw']
                self.cm_shift.value, self.cm_factor.value = r['shift'], r['factor']
                ds = r['ds']; src = ds.source
                ms = f"MS: {len(src.events)} event(s)" if getattr(src, 'has_ms', False) and src.events else 'no MS data'
                pda = (f"{len(ds.t)} spectra, {ds.wl[0]:.0f}–{ds.wl[-1]:.0f} nm" if len(ds.wl) > 2 else 'single trace')
                c = self.wl_s.value
                warn = ('' if ds.wl[0] - 2 <= c <= ds.wl[-1] + 2 else
                        f" <span class='pda-err'>{c:.0f} nm is outside this run's range: not shown on the PDA chromatogram.</span>")
                self.cm_info.value = (f"<div class='pda-note'>{html.escape(src.path)}<br>{ds.t[0]:.1f}–{ds.t[-1]:.1f} min, "
                                      f"{pda}, {ms}.{warn}</div>")
            else:
                self.cm_info.value = "<div class='pda-note'>No runs yet: <i>Add data file…</i> to compare another run.</div>"
        finally:
            self._clock = False

    def _align_trace(self, ds):
        """The trace used to line a run up: the live wavelength when its detector has it, else the TIC of the first event."""
        c = self.wl_s.value
        if ds.wl[0] - 2 <= c <= ds.wl[-1] + 2 and ds.source.unit_label != 'TIC (counts)':
            return ds.t, extract_chromatogram(ds.wl, ds.A, c, self.bw.value)
        src = ds.source
        if getattr(src, 'has_ms', False) and src.events:
            sel = src.events[min(src.events)]
            return src.t_min[sel], src.tic[sel].astype(float)
        return ds.t, ds.A.mean(axis=1).astype(float)

    def _cm_align(self, every):
        i = self._cmp_sel()
        runs = list(COMPARE) if every else ([COMPARE[i]] if i is not None else [])
        tr, yr = self._align_trace(self.ds)
        for r in runs:
            t, y = self._align_trace(r['ds'])
            r['shift'] = round(align_shift(tr, yr, t, y), 3)
        self._push_cmp(); self._cmp_redraw()

    def _cmp_redraw(self):
        self.draw_main(); self.draw_spec()
        if self.ms_ok:
            self.draw_ms_chrom(); self.draw_ms_spec()
        self.update_status(); self._export_preview()

    def _cm_add(self, folder=False):
        from PyQt6.QtWidgets import QApplication, QFileDialog
        parent = QApplication.activeWindow(); start = os.path.dirname(os.path.abspath(self.ds.source.path))
        if folder:
            paths = [QFileDialog.getExistingDirectory(parent, 'Agilent .D or Waters .raw folder to compare', start)]
        else:
            paths = QFileDialog.getOpenFileNames(parent, 'Data file(s) to compare', start, DATA_FILTER)[0]
        for path in [p for p in paths if p]:
            self.add_compare(path)

    def add_compare(self, path_or_ds):
        """Add a run (a path, read like any data file, or a Dataset) to the comparison."""
        def done(ds):
            COMPARE.append(dict(ds=ds, name=ds.source.name, color=CMP_COLORS[len(COMPARE) % len(CMP_COLORS)], ls='-', lw=1.0,
                                shift=0.0, factor=1.0, on=True, cache={}))
            self._push_cmp(keep=len(COMPARE) - 1); self._cmp_redraw()

        def fail(ex):
            log.warning('Could not read %s for comparison', path_or_ds, exc_info=ex)
            self.cm_info.value = f"<span class='pda-err'>Could not read {html.escape(str(path_or_ds))}: {html.escape(str(ex))}</span>"
        if isinstance(path_or_ds, Dataset):
            return done(path_or_ds)
        if load_async is not None:
            return load_async(path_or_ds, done, fail)
        try:
            ds = Dataset.load(path_or_ds)
        except Exception as ex:
            return fail(ex)
        done(ds)

    def _on_cm_edit(self, key, ch):
        if self._clock:
            return
        i = self._cmp_sel()
        if i is None:
            return
        v = ch['new']
        if key in ('lw', 'shift', 'factor'):
            v = float(v)
        COMPARE[i][key] = v
        if key in ('name', 'on'):
            self._push_cmp(keep=i)
        self._cmp_redraw()

    def _cm_remove(self):
        i = self._cmp_sel()
        if i is None:
            return
        run = COMPARE.pop(i)
        try:
            run['ds'].close()
        except Exception:
            log.debug('closing a compared run', exc_info=True)
        self._push_cmp(keep=min(i, len(COMPARE) - 1) if COMPARE else None); self._cmp_redraw()

    def _cm_clear(self):
        while COMPARE:
            self.cm_list.value = 0; self._cm_remove()

    def _ref_page(self, page, row, note):
        px = lambda v: w.Layout(width=f'{v}px')
        D = lambda d, dw=150: dict(description=d, style={'description_width': f'{dw}px'})
        sub = lambda s: w.HTML(f"<div class='pda-sub'>{s}</div>")
        self._rlock = True
        self.rf_file = w.Button(description='Load from file…', tooltip='CSV / TXT with wavelength (nm) and absorbance columns', layout=px(150))
        self.rf_cur = w.Button(description='Use cursor spectrum', tooltip='Keep the spectrum shown now as a reference: it stays when you open another file', layout=px(170))
        self.rf_run = w.Button(description='From a data file…', tooltip='The spectrum at a retention time of another data file', layout=px(150))
        self.rf_dir = w.Button(description='… from a .D / .raw folder', layout=px(180))
        self.rf_list = w.Select(options=[], rows=6, layout=w.Layout(width='100%'))
        self.rf_del = w.Button(description='Remove', layout=px(90)); self.rf_clear = w.Button(description='Clear all', layout=px(90))
        self.rf_show = w.Checkbox(True, description='Show on the UV-vis plot', indent=False, layout=px(250))
        self.rf_name = w.Text(value='', continuous_update=False, layout=px(320), **D('Name', 100))
        self.rf_color = w.ColorPicker(concise=False, layout=px(250), **D('Colour', 100))
        self.rf_ls = w.Dropdown(options=[('solid', '-'), ('dashed', '--'), ('dotted', ':'), ('dash-dot', '-.')], value='-', layout=px(250), **D('Line style', 100))
        self.rf_lw = w.BoundedFloatText(value=1.2, min=0.2, max=6, step=0.1, layout=px(250), **D('Line width', 100))
        self.rf_scale = w.Checkbox(True, description='Scale references to the cursor spectrum (same height at the strongest band)', indent=False, layout=px(520))
        self.rf_sim = w.Checkbox(True, description='Show the match (similarity) in the legend', indent=False, layout=px(340))
        self.rf_lo = w.BoundedFloatText(value=220, min=150, max=1100, step=10, layout=px(250), **D('Compare from (nm)', 150))
        self.rf_hi = w.BoundedFloatText(value=700, min=200, max=1200, step=10, layout=px(250), **D('to (nm)', 150))
        self.rf_find = w.Button(description='Find best match', tooltip='Compare every integrated peak with the selected reference and jump to the best one; press again for the next', layout=px(150))
        self.rf_find.add_class('pda-primary')
        self.rf_info = w.HTML()
        S = self._safe
        self.rf_list.observe(S(lambda ch: None if self._rlock else self._push_refs()), 'value')
        for a, k in (('rf_show', 'show'), ('rf_name', 'name'), ('rf_color', 'color'), ('rf_ls', 'ls'), ('rf_lw', 'lw')):
            getattr(self, a).observe(S(lambda ch, k=k: self._on_rf_edit(k, ch)), 'value')
        for a, k in self._RF_WIDGETS:
            getattr(self, a).observe(S(lambda ch, k=k: self._on_rf_opt(k, ch)), 'value')
        for b, fn in ((self.rf_file, self._rf_from_file), (self.rf_cur, self._rf_from_cursor), (self.rf_run, self._rf_from_run),
                      (self.rf_dir, lambda: self._rf_from_run(True)), (self.rf_del, self._rf_remove), (self.rf_clear, self._rf_clear),
                      (self.rf_find, self._rf_find)):
            b.on_click(S(lambda _b, fn=fn: fn()))
        self._rlock = False
        self._ref_ready = True
        self._push_refs()
        return page(row(self.rf_file, self.rf_cur, self.rf_run, self.rf_dir),
                    w.HBox([w.VBox([sub('References'), self.rf_list, row(self.rf_del, self.rf_clear)], layout=w.Layout(width='49%', min_width='400px')),
                            w.VBox([sub('Selected reference'), self.rf_show, self.rf_name, self.rf_color, self.rf_ls, self.rf_lw],
                                   layout=w.Layout(width='49%', min_width='400px'))],
                           layout=w.Layout(align_items='flex-start', flex_flow='row wrap', justify_content='space-between')),
                    row(self.rf_scale), row(self.rf_sim), row(self.rf_lo, self.rf_hi), row(self.rf_find), self.rf_info,
                    note('A reference is drawn over the UV-vis spectrum of the cursor (legend shows its similarity: 1.000 = identical shape over the '
                         'compared range). With <i>Normalize</i> on in the Spectrum tab everything is scaled to 1. References are kept with the style '
                         '(<i>Save style</i> in the Display tab), so they stay when you open another file.'))

    def _rf_sel(self):
        v = self.rf_list.value
        return v if isinstance(v, int) and 0 <= v < len(STYLE['refs']) else None

    def _on_rf_edit(self, key, ch):
        if self._rlock:
            return
        i = self._rf_sel()
        if i is None:
            return
        refs = [dict(r) for r in STYLE['refs']]; refs[i][key] = ch['new']
        STYLE['refs'] = _clean_refs(refs)
        self._push_refs(keep=i); self.draw_spec()

    def _on_rf_opt(self, key, ch):
        if self._rlock:
            return
        o = dict(STYLE['refs_opts']); o[key] = ch['new']
        STYLE['refs_opts'] = _clean_refopts(o)
        self._push_refs(); self.draw_spec()

    def _push_refs(self, keep=None):
        # STYLE['refs'] -> the Reference tab widgets (no redraw)
        if not getattr(self, '_ref_ready', False):
            return
        refs, o = STYLE['refs'], STYLE['refs_opts']; self._rlock = True
        try:
            cur = keep if keep is not None else self._rf_sel()
            self.rf_list.options = [(('● ' if r['show'] else '○ ') + r['name'], i) for i, r in enumerate(refs)]
            if refs:
                cur = min(cur if cur is not None else 0, len(refs) - 1); self.rf_list.value = cur
            sel = refs[cur] if refs else None
            for wd in (self.rf_show, self.rf_name, self.rf_color, self.rf_ls, self.rf_lw, self.rf_del):
                wd.disabled = sel is None
            if sel:
                for a, k in (('rf_show', 'show'), ('rf_name', 'name'), ('rf_color', 'color'), ('rf_ls', 'ls'), ('rf_lw', 'lw')):
                    if getattr(self, a).value != sel[k]:
                        getattr(self, a).value = sel[k]
            for a, k in self._RF_WIDGETS:
                if getattr(self, a).value != o[k]:
                    getattr(self, a).value = o[k]
            self.rf_clear.disabled = self.rf_find.disabled = not refs
        finally:
            self._rlock = False
        self._ref_info_update()

    def _ref_info_update(self, error=None):
        if getattr(self, 'rf_info', None) is None:
            return
        parts = []
        if error:
            parts.append(f"<span class='pda-err'>{html.escape(error)}</span>")
        sims = [(n, s) for n, s in getattr(self, '_rf_sims', []) if s == s]
        o = STYLE['refs_opts']
        if sims:
            parts.append(f"Match with the cursor spectrum ({o['lo']:.0f}–{o['hi']:.0f} nm): " + ' · '.join(f"<b>{html.escape(n)}</b> {s:.3f}" for n, s in sims))
        rank = getattr(self, '_rf_rank', None)
        if rank:
            k = getattr(self, '_rf_rank_i', 0)
            parts.append(f"Best-matching peaks (showing {k + 1} of {len(rank)}): " + ', '.join(f"{tt:.2f} min ({s:.3f})" for s, tt in rank[:6]))
        self.rf_info.value = ("<div class='pda-note'>" + '<br>'.join(parts) + '</div>') if parts else ''

    def _rf_add(self, name, x, y, src):
        refs = [dict(r) for r in STYLE['refs']]
        refs.append(dict(name=name, wl=[float(a) for a in x], a=[float(b) for b in y], color=REF_COLORS[len(refs) % len(REF_COLORS)],
                         ls='-', lw=1.2, show=True, src=src))
        new = _clean_refs(refs)
        if len(new) != len(refs):
            self._ref_info_update('This spectrum could not be added (at least 5 wavelength points are needed; at most 12 references).')
            return
        STYLE['refs'] = new
        self._rf_rank = None
        self._push_refs(keep=len(new) - 1); self.draw_spec()

    def _rf_from_file(self):
        from PyQt6.QtWidgets import QApplication, QFileDialog, QInputDialog
        from advisor_core import load_table
        parent = QApplication.activeWindow()
        path = QFileDialog.getOpenFileName(parent, 'Reference spectrum (wavelength, absorbance)', os.path.dirname(os.path.abspath(self.ds.source.path)),
                                           'Spectra (*.csv *.txt *.tsv *.asc *.dat);;All files (*.*)')[0]
        if not path:
            return
        try:
            df = load_table(path)
            if df.shape[1] < 2:
                raise ValueError('need a wavelength column and an absorbance column')
            col = 1
            if df.shape[1] > 2:
                names = [str(c) for c in df.columns[1:]]
                pick, ok = QInputDialog.getItem(parent, 'Reference spectrum', 'Absorbance column', names, 0, False)
                if not ok:
                    return
                col = 1 + names.index(pick)
            self._rf_add(os.path.splitext(os.path.basename(path))[0], df.iloc[:, 0].to_numpy(float), df.iloc[:, col].to_numpy(float), 'csv')
        except Exception as ex:
            log.warning('Could not read reference %s', path, exc_info=True)
            self._ref_info_update(f'Could not read {os.path.basename(path)}: {ex}')

    def _rf_from_run(self, folder=False):
        from PyQt6.QtWidgets import QApplication, QFileDialog, QInputDialog
        parent = QApplication.activeWindow(); start = os.path.dirname(os.path.abspath(self.ds.source.path))
        path = (QFileDialog.getExistingDirectory(parent, 'Agilent .D or Waters .raw folder', start) if folder else
                QFileDialog.getOpenFileName(parent, 'Data file with the reference spectrum', start, DATA_FILTER)[0])
        if not path:
            return
        try:
            src = open_data(path)
            try:
                t2, wl2, A2 = src.pda(); nm = src.name
            finally:
                src.close()
            if len(wl2) < 5 or wl2[-1] - wl2[0] < 20:
                raise ValueError('this file has no PDA spectra')
            band = A2[:, (wl2 >= self.wl_s.value - 2) & (wl2 <= self.wl_s.value + 2)]
            default = float(t2[int(np.argmax(band.mean(axis=1)))]) if band.size else float(t2[len(t2) // 2])
            tt, ok = QInputDialog.getDouble(parent, 'Reference spectrum', f'Retention time in {nm} (min)', round(default, 3), float(t2[0]), float(t2[-1]), 3)
            if not ok:
                return
            j = int(np.argmin(abs(t2 - tt)))
            self._rf_add(f'{nm} @ {t2[j]:.2f} min', wl2, A2[max(j - 1, 0):j + 2].astype(float).mean(axis=0), 'pda')
        except Exception as ex:
            log.warning('Could not use reference file %s', path, exc_info=True)
            self._ref_info_update(f'Could not use {os.path.basename(path)}: {ex}')

    def _rf_from_cursor(self):
        j, n, jb, u, g, v = self.processed_spectrum(self.tsel.value)
        self._rf_add(f'{self.ds.source.name} @ {self.ds.t[j]:.2f} min', g, v, 'csv')

    def _rf_remove(self):
        i = self._rf_sel()
        if i is not None:
            refs = [r for k, r in enumerate(STYLE['refs']) if k != i]
            STYLE['refs'] = _clean_refs(refs); self._rf_rank = None
            self._push_refs(keep=max(i - 1, 0)); self.draw_spec()

    def _rf_clear(self):
        STYLE['refs'] = []; self._rf_rank = None
        self._push_refs(); self.draw_spec()

    def _rf_find(self):
        refs, o = STYLE['refs'], STYLE['refs_opts']
        i = self._rf_sel()
        if i is None:
            i = next((k for k, r in enumerate(refs) if r['show']), 0)
        if not refs:
            return
        r = refs[i]
        rts = np.unique(np.round([q['rt'] for q in self.rows], 4))
        if not len(rts):
            self._ref_info_update('No integrated peaks to compare: detect peaks first (Peak detection tab).')
            return
        key = (i, r['name'], len(rts))
        if getattr(self, '_rf_rank_key', None) == key and getattr(self, '_rf_rank', None):
            self._rf_rank_i = (self._rf_rank_i + 1) % len(self._rf_rank)
        else:
            idx = np.array([int(np.argmin(abs(self.ds.t - x))) for x in rts])
            S = np.stack([self.ds.A[max(j - 1, 0):j + 2].astype(float).mean(axis=0) for j in idx])
            m = (self.ds.wl >= o['lo']) & (self.ds.wl <= o['hi'])
            rv = np.interp(self.ds.wl[m], r['wl'], r['a'], left=np.nan, right=np.nan); ok = np.isfinite(rv)
            S, rv = S[:, m][:, ok], rv[ok]
            if rv.size < 5:
                self._ref_info_update('The reference does not cover the compared wavelength range.')
                return
            cos = (S @ rv) / (np.linalg.norm(S, axis=1) * np.linalg.norm(rv) + 1e-12)
            order = np.argsort(-cos)
            self._rf_rank = [(float(cos[k]), float(self.ds.t[idx[k]])) for k in order]
            self._rf_rank_i = 0; self._rf_rank_key = key
        self.tsel.value = self._rf_rank[self._rf_rank_i][1]
        self._ref_info_update()

    def _draw_refs(self, ax, g, v, sc, x0, x1, seen):
        # reference spectra on the UV-vis plot; returns how many were drawn
        refs = [r for r in STYLE['refs'] if r['show']]
        self._rf_sims = []
        if not refs:
            self._ref_info_update()
            return 0
        o = STYLE['refs_opts']; norm = self.sp_norm.value; LW = STYLE['line_scale']
        mv = (g >= o['lo']) & (g <= o['hi'])
        live_max = float(np.abs(v[mv]).max()) if mv.any() else float(np.abs(v).max() or 1.0)
        for r in refs:
            x, y = np.asarray(r['wl'], float), np.asarray(r['a'], float)
            if r['src'] == 'pda' and (self.sp_bw.value or self.sp_mask.value):
                bw_ = self.sp_bw.value
                x, y = clean_spectrum(x, y, bw_, self.sp_mask.value, 1.0 if bw_ else None)
            m = (x >= o['lo']) & (x <= o['hi'])
            peak = float(np.abs(y[m]).max()) if m.any() else float(np.abs(y).max())
            peak = peak or 1.0
            k = 1.0 / peak if norm else (live_max / peak if o['scale'] else 1.0)
            sim = spec_similarity(g, v, x, y, o['lo'], o['hi'])
            self._rf_sims.append((r['name'], sim))
            lab = r['name'] + (f' · {sim:.3f}' if o['sim'] and sim == sim else '')
            ax.plot(x, y * k, color=r['color'], lw=r['lw'] * LW, ls=r['ls'], label=lab, zorder=2.5)
            seen.append((y * k)[(x >= x0) & (x <= x1)])
        self._ref_info_update()
        return len(refs)

    def _head_html(self):
        src = self.ds.source
        kind = ('GC-MS' if 'GC-MS' in getattr(self.ds.source, 'format', '') else 'LC-MS') if self.ms_ok else ('PDA' if len(self.ds.wl) > 2 else 'Trace')
        fmt = getattr(src, 'format', '') or KIND_NAMES.get(kind_of(src.path) or '', '')
        bits = ([f"{len(self.ds.t):,} points", f"{self.ds.t[0]:.1f}–{self.ds.t[-1]:.1f} min"] if self.trace_only else
                [f"{len(self.ds.t):,} spectra", f"{self.ds.t[0]:.1f}–{self.ds.t[-1]:.1f} min", f"{self.ds.wl[0]:.0f}–{self.ds.wl[-1]:.0f} nm"])
        if self.ms_ok:
            bits.append(f"MS: {len(src.events)} event{'s' if len(src.events) != 1 else ''}")
        if fmt:
            bits.append(html.escape(fmt))
        return (CSS + f"<div class='pda-title'>{html.escape(src.name)}</div>"
                f"<div class='pda-meta'><span class='pda-chip'>&nbsp;{kind}&nbsp;</span>&nbsp;&nbsp;"
                + '&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;'.join(bits) + '</div>')   # plain gaps between the facts, no bullets

    @staticmethod
    def _section(title):
        """A section title on a card (with an accent mark)."""
        h = w.HTML(title); h.add_class('pda-h')
        return h

    @staticmethod
    def _card(kids=()):
        c = w.VBox(list(kids), layout=w.Layout(width='100%')); c.add_class('pda-card')
        return c

    def _build_ui(self):
        self.head_html = w.HTML(self._head_html())
        # in the desktop program the file buttons are in the window's toolbar and messages in its status bar
        tools = [] if HOSTED else [self.msg, self.btn_prevf, self.btn_open, self.btn_nextf, self.btn_native, self.btn_exp]
        head = w.HBox([self.head_html, w.HBox(tools, layout=w.Layout(align_items='center'))],
                      layout=w.Layout(justify_content='space-between', width='100%', padding='2px 4px 0 4px'))
        head.add_class('pda-head')
        lab = lambda s: w.Label(s, layout=w.Layout(width='104px'))     # one width: the PDA and MS sliders line up
        left = w.VBox([w.HBox([lab('Time (min)'), self.btn_b10, self.btn_b1, self.tsel, self.btn_f1, self.btn_f10],
                              layout=w.Layout(align_items='center')),
                       w.HBox([lab('View (min)'), self.view, self.zoom], layout=w.Layout(align_items='center'))],
                      layout=w.Layout(width=f'{COL_L - 0.6:.2f}%'))
        right = w.VBox([w.HBox([self.btn_prev, self.btn_next, self.jump], layout=w.Layout(align_items='center')),
                        w.HBox(([] if self.trace_only else [self.btn_pin, self.btn_unpin, self.btn_lmax]) + [self.g_now],
                               layout=w.Layout(align_items='center', flex_flow='row wrap'))],
                       layout=w.Layout(width=f'{COL_R - 0.6:.2f}%'))
        nav = w.HBox([left, right], layout=w.Layout(justify_content='space-between'))
        nav.add_class('pda-nav'); self._cols = [(left, right)]
        rowf = lambda *c: w.HBox(list(c), layout=w.Layout(align_items='center', flex_flow='row wrap'))
        self.fb_panel = w.VBox([rowf(self.fb_up, self.fb_refresh, self.fb_path, self.fb_quick),
                                rowf(self.fb_find, self.fb_sub, self.fb_sort), self.fb_list,
                                rowf(self.fb_open, self.fb_close, self.fb_native, self.fb_keep), self.fb_info],
                               layout=w.Layout(display='none'))
        self.fb_panel.add_class('pda-nav')
        sec = self._section
        self.img_spec.layout.width = '100%'
        axl = lambda s: w.Label(s, layout=w.Layout(width='62px'))
        # the Y row wraps (Auto Y / Reset under the slider) in narrow windows rather than widening the spectrum column:
        # a wider column would shrink the chromatogram next to it, and the two plots would no longer be the same height
        axes_box = w.VBox([w.HBox([axl('λ range'), self.sp_x], layout=w.Layout(align_items='center')),
                           w.HBox([axl('Y range'), self.sp_y, self.sp_yauto, self.sp_reset],
                                  layout=w.Layout(align_items='center', flex_flow='row wrap'))],
                          layout=w.Layout(padding='0 4px'))
        if self.trace_only:
            speccol = self.speccol = self._side_panel()
        else:
            speccol = self.speccol = w.VBox([self.img_spec, axes_box], layout=w.Layout(width=f'{COL_R:.3f}%'))
        table = w.VBox([self.table_box])                    # the table scrolls itself, under a fixed header
        # the wavelength column is as tall as the chromatogram picture: label by the title, slider along the plot, value
        # by the time axis (the 3 columns share the width so the chromatogram and the spectrum keep the same height)
        wlcol = w.VBox([self.wl_v, self.wl_vt], layout=w.Layout(width=f'{WLCOL_PX}px', padding='6px 0 4px 0'))
        self.img_chrom.on_resize(lambda _w, h: setattr(wlcol.layout, 'height', f'{max(int(h), 120)}px'))
        P = self._ui_parts = dict(
            top=[head, self.fb_panel, self.log],
            pda=w.HBox(([w.Label('', layout=w.Layout(width=f'{WLCOL_PX}px'))] if self.ms_ok else []) + [self.img_chrom, speccol]
                       if self.trace_only else [wlcol, self.img_chrom, speccol],
                       layout=w.Layout(width='100%', align_items='flex-start')),
            nav=nav, tabs=w.VBox([self.tab_group, self.tabs], layout=w.Layout(gap='4px')), table=table, plots=self._card(),
            peaks=self._card([sec('Peaks'), self.status, table]),
            heat=self._card([sec('Time × wavelength map'), self.img_heat]))
        if self.ms_ok:
            msl = w.VBox([w.HBox([lab('MS time (min)'), self.ms_b10, self.ms_b1, self.ms_t, self.ms_f1, self.ms_f10],
                                 layout=w.Layout(align_items='center'))], layout=w.Layout(width=f'{COL_L - 0.6:.2f}%'))
            msr = w.VBox([w.HBox([self.ms_link, self.ms_delay], layout=w.Layout(align_items='center', flex_flow='row wrap')),
                          self.ms_avg], layout=w.Layout(width=f'{COL_R - 0.6:.2f}%'))
            msnav = w.HBox([msl, msr], layout=w.Layout(justify_content='space-between'))
            msnav.add_class('pda-nav'); self._cols.append((msl, msr))
            P.update(ms_sec=sec('Mass spectrometry'), msnav=msnav, ms_card=self._card(),
                     ms=w.HBox([w.Label('', layout=w.Layout(width=f'{WLCOL_PX}px')), self.img_msc, self.img_mss],
                               layout=w.Layout(width='100%', align_items='flex-start')))     # same columns: time axes line up
        fmt, nt = getattr(self.ds.source, 'format', '') or '', getattr(self.ds.source, 'note', '') or ''
        if self.trace_only:
            nt = self._trace_banner()
        if fmt or nt:
            P['top'].insert(1, w.HTML("<div class='pda-note'>" + ': '.join(html.escape(x) for x in (fmt, nt) if x) + '</div>'))
        app = w.VBox(self._arrangement(), layout=w.Layout(width='100%', padding='8px 12px 12px 12px', gap='10px'))
        app.add_class('pda-app')
        self._root = app; self._apply_layout()
        return app

    def _trace_banner(self):
        """One line for files without spectra: what the plot shows."""
        src = self.ds.source
        if self.ms_ok and 'TIC' in (getattr(src, 'note', '') or ''):
            return 'MS only: the chromatogram shows the TIC; there are no UV-vis spectra in this file.'
        m = re.search(r'channel\(s\) (.*?) (?:is|are) shown', getattr(src, 'note', '') or '')
        what = m.group(1) if m else 'the detector trace'
        return f'Detector trace only ({what}): no spectra in this file.'

    def _side_panel(self):
        """Peaks / fractions list next to the chromatogram (files without spectra). A click moves the time cursor."""
        px = lambda v: w.Layout(width=f'{v}px')
        opts = [('Peaks', 'peaks')] + ([('Fractions', 'frac')] if self.ds.fractions else [])
        self.sd_mode = w.ToggleButtons(options=opts, value='frac' if self.ds.fractions else 'peaks',
                                       style={'button_width': '90px'})
        self.sd_list = w.Select(options=[], rows=16, layout=w.Layout(width='100%'))
        self.sd_info = w.HTML()
        self._sd_lock = False
        self.sd_mode.observe(self._safe(lambda ch: self._side_fill()), 'value')
        self.sd_list.observe(self._safe(self._on_side_pick), 'value')
        box = w.VBox([self.sd_mode, self.sd_list, self.sd_info], layout=w.Layout(width=f'{COL_R:.3f}%', padding='4px 6px'))
        if len(opts) == 1:
            self.sd_mode.layout.display = 'none'
        self._side_fill()
        return box

    def _side_fill(self):
        if not hasattr(self, 'sd_list'):
            return
        frac = self.sd_mode.value == 'frac'
        items = []
        if frac:
            for n, a, b, v, pk in self.fraction_rows():
                items.append((f"Tube {n}   {a:.2f}–{b:.2f} min" + (f"   {pk}" if pk else ''), ('t', (a + b) / 2)))
            info = 'Click a tube to put the time cursor in it.'
        else:
            peaks = sorted((q for q in getattr(self, 'rows', []) if q.get('sign', 1) > 0), key=lambda q: q['rt'])
            for q in peaks:
                nm = self.name_of(q) or ''
                tb = fraction_of(self.ds.fractions, q['start'], q['end']) if self.ds.fractions else ''
                items.append((f"{q['rt']:.2f} min   {q['area_s']:.0f}" + (f'   {nm}' if nm else '') + (f'   tube {tb}' if tb else ''),
                              ('t', float(q['rt']))))
            info = 'Retention time, area (unit·s)' + (', name' if getattr(self, 'names', None) else '') + \
                   (', fraction tube' if self.ds.fractions else '') + '. Click a peak to go to it.'
        self._sd_lock = True
        try:
            self.sd_list.options = [(lab, (i, v)) for i, (lab, v) in enumerate(items)]
        finally:
            self._sd_lock = False
        self.sd_info.value = f"<div class='pda-note'>{html.escape(info) if items else ('No fractions.' if frac else 'No peaks.')}</div>"

    def _on_side_pick(self, ch):
        if self._sd_lock or ch['new'] is None:
            return
        self.tsel.value = float(ch['new'][1][1])

    def _arrangement(self):
        """Top-to-bottom order of the page: header, the plots card, the control tabs, the peaks card, the map card.
        With 'MS plots right under the PDA plots' the plots card holds all four plots as one picture (chromatogram +
        UV-vis over MS chromatograms + mass spectrum) with both cursor bars under them; otherwise the MS plots get a
        card of their own below the peaks."""
        P = self._ui_parts
        under = self.ms_ok and self.ms_under.value
        if self.ms_ok:
            P['ms_card'].children = []                       # release the MS plots before another card takes them
        P['plots'].children = [P['pda']] + ([P['ms'], P['nav'], P['msnav']] if under else [P['nav']])
        order = P['top'] + [P['plots'], P['tabs'], P['peaks']]
        if self.ms_ok and not under:
            P['ms_card'].children = [P['ms_sec'], P['ms'], P['msnav']]
            order.append(P['ms_card'])
        return order + ([] if self.trace_only else [P['heat']])

    def _rearrange(self, ch=None):
        if self._root is not None:
            self._root.children = self._arrangement()
            self.redraw()                                    # the time axes line up only when the plots are together

    # ------------------------------------------------------------------- events
    def _safe(self, fn):
        def run(*a, **k):
            try:
                return fn(*a, **k)
            except Exception:
                log.exception('Error in %s', getattr(fn, '__name__', fn))
                self.log.clear_output()
                with self.log:
                    traceback.print_exc()
        return run

    def _wire(self):
        S = self._safe
        compute = [self.wl_s, self.bw, self.ref_on, self.ref_wl, self.ref_bw, self.smooth, self.auto_on, self.prom_auto,
                   self.k, self.prom, self.minw, self.base, self.win, self.show_live, self.blm, self.lam, self.pasym, self.pol]
        if self.ms_ok:
            self.ev.observe(S(lambda ch: self._push_prec()), 'value')
            compute += [self.ev, self.ms_prec, self.tic_on, self.eic_txt, self.eic_tol]
        for c in compute:
            c.observe(S(lambda ch: self.refresh()), 'value')
        self.pk_colors.observe(S(lambda ch: self._set_peak_colors(ch['new'])), 'value')
        for img, k in ((self.img_chrom, 'chrom'), (self.img_spec, 'spec'), (self.img_heat, 'heat'))  + (
                ((self.img_msc, 'msc'), (self.img_mss, 'mss')) if self.ms_ok else ()):
            img.on_context(S(lambda pos, e=None, k=k: self._plot_menu(k, pos, e)))
        for c in (self.lab_where, self.lab_text, self.lab_min, self.lab_max, self.lab_match, self.lab_tol, self.lab_lift):
            c.observe(S(lambda ch: self._labels_changed()), 'value')
        for c in (self.mode, self.show_bl, self.labels) + ((self.ms_norm,) if self.ms_ok else ()):
            c.observe(S(lambda ch: self.redraw()), 'value')
        if self.ms_ok:
            self.ms_avg.observe(S(lambda ch: self.draw_ms_spec()), 'value')
            for c in (self.ms_prof, self.ms_annot):
                c.observe(S(lambda ch: self.draw_ms_spec()), 'value')
            self.eic_clip.on_click(S(lambda _: self._eic_from_clipboard()))
            self.sr_go.on_click(S(lambda _: self._ms_search()))
            self.sr_list.observe(S(self._on_search_pick), 'value')
            self._push_prec()
            for c in (self.ms_bgm, self.ms_bg_gap, self.ms_bg_w, self.ms_bg_t0, self.ms_bg_t1, self.ms_bg_f, self.ms_bg_clean,
                      self.ms_bg_show):
                c.observe(S(lambda ch: self._ms_bg_changed()), 'value')
            self.btn_bg_ms.on_click(S(lambda _: self._ms_bg_before()))
            self._ms_bg_enable()
            for c in (self.ms_blm, self.ms_lam, self.ms_p, self.ms_breaks, self.ms_k, self.ms_floor):
                c.observe(S(lambda ch: self.refresh_ms()), 'value')
            self.ms_delay.observe(S(lambda ch: self._labels_changed() if self.lab_text.value != 'rt' or self.lab_match.value
                                    else None), 'value')
            self.ms_showbl.observe(S(lambda ch: self.draw_ms_chrom()), 'value')
            self.ms_under.observe(S(self._rearrange), 'value')
            self.ms_t.observe(S(self._on_ms_t), 'value')
            for c in (self.ms_link, self.ms_delay):
                c.observe(S(lambda ch: self.resync_ms()), 'value')
            click_ = lambda b, n: b.on_click(S(lambda _: self.ms_step(n)))
            click_(self.ms_b10, -10); click_(self.ms_b1, -1); click_(self.ms_f1, 1); click_(self.ms_f10, 10)
        self.fb_path.observe(S(lambda ch: None if self._lock else self.list_folder()), 'value')
        self.fb_list.observe(S(self._on_fb_select), 'value')
        self.fb_list.on_double_click(S(lambda: self._open_selected() if self._fb_kind.get(self.fb_list.value) == 'file' else None))
        self.chsel.observe(S(lambda ch: None if self._lock else self.refresh()), 'value')
        self.prom_auto.observe(lambda ch: setattr(self.prom, 'disabled', ch['new']), 'value')
        self.tsel.observe(S(lambda ch: self.update_time()), 'value')
        for c in (self.sp_bw, self.sp_mask, self.sp_avg, self.sp_bg, self.sp_bgt, self.sp_norm):
            c.observe(S(lambda ch: self.draw_spec()), 'value')
        self.view.observe(S(self._on_view), 'value')
        self.zoom.observe(S(self._on_zoom), 'value')
        self.jump.observe(S(self._on_jump), 'value')
        self.table_box.on_row(S(self._table_row_clicked))   # a click on a peak's row goes to it
        self.mwin.observe(S(lambda ch: self.draw_main() if self.tabs.selected_index == self.MANUAL_TAB else None), 'value')
        self.tabs.observe(S(lambda ch: self.draw_main() if self.MANUAL_TAB in (ch['old'], ch['new']) else None),
                          'selected_index')
        self.tabs.observe(S(lambda ch: self.update_export_info() if ch['new'] == self.EXPORT_TAB else None), 'selected_index')
        click = lambda b, f: b.on_click(S(lambda _: f()))
        click(self.btn_b10, lambda: self.step(-10)); click(self.btn_b1, lambda: self.step(-1))
        click(self.btn_f1, lambda: self.step(1)); click(self.btn_f10, lambda: self.step(10))
        click(self.btn_prev, lambda: self.goto_peak(-1)); click(self.btn_next, lambda: self.goto_peak(1))
        click(self.btn_pin, self.pin); click(self.btn_unpin, lambda: (self.pins.clear(), self.draw_spec()))
        click(self.btn_lmax, self.lambda_max)
        click(self.btn_add, self.add_manual)
        click(self.btn_undo, lambda: (self.manual.pop() if self.manual else None, self.refresh()))
        click(self.btn_clr, lambda: (self.manual.clear(), self.refresh()))
        click(self.btn_mwin_view, lambda: setattr(self.mwin, 'value', tuple(self.view.value)))
        click(self.btn_fit, self.add_fit)
        click(self.btn_fit_undo, lambda: (self.fits.pop() if self.fits else None, self.refresh()))
        click(self.btn_fit_clr, lambda: (self.fits.clear(), self.refresh()))
        click(self.btn_lib_name, self.name_from_library)
        click(self.btn_names_clr, lambda: (self.names.clear(), self._names_changed()))
        click(self.btn_lib_del, self._lib_remove)
        if self.ms_ok:
            click(self.fm_eic, self._formula_eic)
            for c in (self.fm_txt, self.fm_add, self.fm_iso):
                c.observe(S(lambda ch: self.draw_ms_spec()), 'value')
        click(self.btn_win_view, lambda: setattr(self.win, 'value', tuple(self.view.value)))
        click(self.btn_win_full, lambda: setattr(self.win, 'value', (float(self.ds.t[0]), float(self.ds.t[-1]))))
        click(self.btn_bg_cur, lambda: setattr(self.sp_bgt, 'value', float(self.tsel.value)))
        click(self.btn_exp, self.export)
        click(self.btn_addch, self.add_channel); click(self.btn_rmch, self.remove_channel)
        click(self.btn_clrch, self.clear_channels)
        click(self.btn_open, self.toggle_browser); click(self.fb_close, self.toggle_browser)
        click(self.fb_open, self._open_selected)
        click(self.btn_prevf, lambda: self.neighbour_file(-1)); click(self.btn_nextf, lambda: self.neighbour_file(1))
        # explorer-style browser
        click(self.btn_native, self.native_open); click(self.fb_native, self.native_open)
        click(self.fb_up, self.fb_go_up); click(self.fb_refresh, self.list_folder)
        self.fb_quick.observe(S(self._on_quick), 'value')
        for c in (self.fb_find, self.fb_sub, self.fb_sort):
            c.observe(S(lambda ch: self.list_folder()), 'value')
        # UV-vis axes
        self.sp_x.observe(S(lambda ch: None if self._alock else self.set_axes(x=ch['new'], src='x')), 'value')
        self.sp_y.observe(S(lambda ch: None if self._alock else self.set_axes(y=ch['new'], src='y')), 'value')
        for c in (self.sp_xmin, self.sp_xmax):
            c.observe(S(lambda ch: None if self._alock else self.set_axes(x=(self.sp_xmin.value, self.sp_xmax.value), src='xf')), 'value')
        for c in (self.sp_ymin, self.sp_ymax):
            c.observe(S(lambda ch: None if self._alock else self.set_axes(y=(self.sp_ymin.value, self.sp_ymax.value), src='yf')), 'value')
        self.sp_yauto.observe(S(self._on_yauto), 'value')
        click(self.sp_reset, self.reset_axes)
        self.sp_mouse.observe(S(self._on_mouse_toggle), 'value')
        # save figures
        click(self.sv_btn, self.save_figures); click(self.sv_browse, self.choose_folder)
        for c in (self.sv_what, self.sv_fmt, self.sv_dpi):
            c.observe(S(lambda ch: self.update_save_info()), 'value')
        self.sv_preset.observe(S(self._on_preset), 'value')
        # data export
        click(self.ex_btn, self.export); click(self.ex_browse, lambda: self.choose_folder(self.ex_info))
        for k, b in self.ex_quick.items():
            click(b, lambda k=k: self.export(only=k))
        for c in (self.ex_chrom, self.ex_spec, self.ex_mss, self.ex_msc, self.ex_peaks, self.ex_mode, self.ex_range,
                  self.ex_raw, self.ex_pins, self.ex_fmt, self.ex_dir):
            c.observe(S(lambda ch: self.update_export_info()), 'value')
        # display style
        for c in (self.st_font, self.st_fs, self.st_ls, self.st_ts, self.st_lg, self.st_an, self.st_lw, self.st_aw, self.st_tick,
                  self.st_mirror, self.st_minor, self.st_grid, self.st_titles, self.st_legends, self.st_bands, self.st_cw,
                  self.st_h, self.st_asp, self.st_msh, self.st_hh, self.st_accent, self.st_ink, self.st_cmap,
                  self.st_alpha):
            c.observe(S(self._on_style), 'value')
        for c in self.st_palc + self.st_pinc:
            c.observe(S(self._on_swatch), 'value')
        for c in (self.st_pal, self.st_pin):
            c.observe(S(self._on_palette), 'value')
        self.st_unit.observe(S(self._on_unit), 'value')
        for p, ws in self.pw.items():
            for k, wd in ws.items():
                if k == 'reset':
                    wd.on_click(S(lambda _, p=p: self.panel_reset(p)))
                elif k != 'info':
                    wd.observe(S(lambda ch, p=p, k=k: self._on_panel(p, k, ch)), 'value')
        self.st_preset.observe(S(self._on_style_preset), 'value')
        click(self.st_save, self.save_style); click(self.st_load, self.load_style_file)
        click(self.st_reset, lambda: self.set_style(STYLE_DEFAULT, 'Default style restored.'))

    # ---------------------------------------------------------------- navigation
    def step(self, n):
        j = int(np.argmin(abs(self.ds.t - self.tsel.value)))
        self.tsel.value = float(self.ds.t[int(np.clip(j + n, 0, len(self.ds.t) - 1))])

    def goto_peak(self, direction):
        rts, tt = self._peak_rts, self.tsel.value
        cand = rts[rts > tt + self.dt / 2] if direction > 0 else rts[rts < tt - self.dt / 2]
        if len(cand):
            self.tsel.value = float(cand[0] if direction > 0 else cand[-1])

    def _on_jump(self, ch):
        if self._jlock or ch['new'] is None or ch['new'] < 0:
            return
        self.tsel.value = float(self._jump_rts[ch['new']])
        self._jlock = True; self.jump.value = -1; self._jlock = False

    def set_view(self, a, b, mark_custom=False, draw=True):
        self._pv_cancel()
        t0, t1 = float(self.ds.t[0]), float(self.ds.t[-1]); width = max(b - a, 10 * self.dt)
        a = min(max(a, t0), t1 - width); b = min(a + width, t1)
        self._vlock = True
        self.view.value = (a, b)
        if mark_custom:
            self.zoom.value = -1.0
        self._vlock = False
        if draw:
            self.redraw()

    def _on_view(self, ch):
        if self._vlock:
            return
        self._pv_cancel()
        a, b = ch['new']
        if b - a < 10 * self.dt:
            return self.set_view(a, b, mark_custom=True)
        self._vlock = True; self.zoom.value = 0.0 if (a <= self.ds.t[0] and b >= self.ds.t[-1]) else -1.0; self._vlock = False
        self._fast = True
        self.redraw()

    def _on_zoom(self, ch):
        if self._vlock or ch['new'] < 0:
            return
        hw, tt = ch['new'], self.tsel.value
        if hw == 0:
            self.set_view(float(self.ds.t[0]), float(self.ds.t[-1]))
        else:
            self.set_view(tt - hw, tt + hw)

    def _draw_spectra(self):
        self.draw_spec()
        if self.ms_ok and self.ms_link.value:
            self.draw_ms_spec()

    def update_time(self):
        if not self._ready:
            return
        tt = self.tsel.value; a, b = self.view.value
        linked = self.ms_ok and self.ms_link.value
        if linked:
            self._ms_set(tt + self.ms_delay.value)
        if not a <= tt <= b:                                 # cursor left the zoomed view: follow it
            self.set_view(tt - (b - a) / 2, tt + (b - a) / 2)
        else:
            self.blit_all()
        w.call_later('spectra', 15, self._safe(self._draw_spectra))

    # ------------------------------------------------------------------ MS cursor
    def _ms_set(self, v):
        v = float(np.clip(v, self.ms_t.min, self.ms_t.max))
        if abs(v - self.ms_t.value) > 1e-9:
            self._mslock = True; self.ms_t.value = v; self._mslock = False

    def _on_ms_t(self, ch):
        if self._mslock or not self._ready:
            return
        if self.ms_link.value:                               # move the PDA cursor too (update_time draws both)
            target = float(np.clip(self.ms_t.value - self.ms_delay.value, self.ds.t[0], self.ds.t[-1]))
            if abs(target - self.tsel.value) > 1e-9:
                self.tsel.value = target
                return
        self.ms_update()

    def ms_update(self):
        tt = self.ms_t.value; a, b = self.view.value
        if not a <= tt <= b:                                 # MS cursor left the zoomed view: follow it
            self.set_view(tt - (b - a) / 2, tt + (b - a) / 2)
        else:
            self.blit('MC', self.figMC, [self.cur_ms], self.img_msc, tt)
        w.call_later('mspec', 15, self._safe(self.draw_ms_spec))

    def resync_ms(self):
        if self.ms_link.value:
            self._ms_set(self.tsel.value + self.ms_delay.value)
        self.ms_update()

    def ms_step(self, n):
        tm = self.ds.source.t_min[self._ev_sel()]
        j = int(np.argmin(abs(tm - self.ms_t.value)))
        self.ms_t.value = float(tm[int(np.clip(j + n, 0, len(tm) - 1))])

    # ---------------------------------------------------------------------- files
    def toggle_browser(self):
        show = self.fb_panel.layout.display == 'none'
        if show:
            self.list_folder()
        self.fb_panel.layout.display = None if show else 'none'

    FB_MAX = 1500

    def _quick_places(self):
        home = os.path.expanduser('~')
        cand = [('Documents', os.path.join(os.path.expanduser('~'), 'Documents')), ('Folder of the open file', os.path.dirname(os.path.abspath(self.ds.source.path))),
                ('Home', home)] + [(n, os.path.join(home, n)) for n in ('Desktop', 'Documents', 'Downloads')]
        if os.name == 'nt':
            try:
                import ctypes
                mask = ctypes.windll.kernel32.GetLogicalDrives()
                cand += [(f'Drive {chr(65 + i)}:', f'{chr(65 + i)}:\\') for i in range(26) if mask >> i & 1]
            except Exception:
                cand += [('Drive C:', 'C:\\')]
        else:
            cand += [('/ (root)', '/')] + [(p, p) for p in ('/Volumes', '/mnt', '/media') if os.path.isdir(p)]
        seen, opts = set(), [('Go to…', None)]
        for n, p in cand:
            if os.path.isdir(p) and p not in seen:
                seen.add(p); opts.append((n, p))
        return opts

    def _on_quick(self, ch):
        if ch['new'] is None:
            return
        self.fb_path.value = ch['new']
        self.fb_quick.unobserve_all('value'); self.fb_quick.value = None
        self.fb_quick.observe(self._safe(self._on_quick), 'value')

    def fb_go_up(self):
        self.fb_path.value = os.path.dirname(self._fb_folder) or self._fb_folder
        if self.fb_path.value == self._fb_folder:
            self.list_folder()

    def list_folder(self):
        path = os.path.expanduser(self.fb_path.value.strip().strip('"'))
        if not os.path.isabs(path):                          # relative paths start from the folder shown
            path = os.path.join(self._fb_folder, path)
        if os.path.isfile(path) or is_data_path(path):       # a full file path was typed: show its folder
            folder, pick = os.path.dirname(os.path.abspath(path)), os.path.abspath(path)
        else:
            folder, pick = os.path.abspath(path), None
        if not os.path.isdir(folder):
            self.fb_info.value = "<span class='pda-err'>Folder not found.</span>"; return
        folder = os.path.normpath(folder)
        q = self.fb_find.value.strip().lower(); sub = self.fb_sub.value
        pat = (q if any(c in q for c in '*?') else f'*{q}*') if q else None
        match = (lambda n: fnmatch.fnmatch(n.lower(), pat)) if pat else (lambda n: True)
        cur = os.path.abspath(self.ds.source.path)
        dirs, files, scanned, truncated = [], [], 0, False
        try:
            if sub:                                          # search this folder and everything below it
                for root, dnames, fnames in os.walk(folder):
                    scanned += 1
                    dd = [d for d in dnames if is_data_path(os.path.join(root, d))]          # .D / .raw folders are data files
                    dnames[:] = sorted(d for d in dnames if not d.startswith('.') and d not in dd) if root[len(folder):].count(os.sep) < 6 else []
                    files += [os.path.join(root, n) for n in list(fnames) + dd if is_data_path(os.path.join(root, n)) and match(n)]
                    if len(files) >= self.FB_MAX:
                        truncated = True; break
            else:
                for n in sorted(os.listdir(folder), key=str.lower):
                    pth = os.path.join(folder, n)
                    if n.startswith('.'):
                        continue
                    if os.path.isdir(pth) and not is_data_path(pth):
                        if match(n): dirs.append(pth)
                    elif is_data_path(pth) and match(n):
                        files.append(pth)
        except OSError as ex:
            self.fb_info.value = f"<span class='pda-err'>Cannot read this folder: {html.escape(str(ex))}</span>"; return
        stats = {}
        for p in files:
            try:
                st = os.stat(p); stats[p] = (st.st_mtime, dir_size(p) if os.path.isdir(p) else st.st_size)
            except OSError:
                stats[p] = (0.0, 0)
        key = {'name': lambda p: os.path.relpath(p, folder).lower(), 'date': lambda p: -stats[p][0],
               'size': lambda p: -stats[p][1]}[self.fb_sort.value]
        files.sort(key=key)
        opts, kind = [], {}
        parent = os.path.dirname(folder)
        if parent != folder:
            opts.append(('..  (parent folder)', parent)); kind[parent] = 'parent'
        for p in dirs:
            opts.append((os.path.basename(p), p)); kind[p] = 'dir'
        for p in files:
            m, sz = stats[p]; stamp = time.strftime('%d %b %Y %H:%M', time.localtime(m)) if m else ''
            opts.append((f"{os.path.relpath(p, folder)}   ({sz / 1e6:.1f} MB, {stamp})" + ('   open now' if p == cur else ''), p))
            kind[p] = 'file'
        self._fb_kind = kind; self._fb_folder = folder
        self._lock = True
        if self.fb_path.value != folder:
            self.fb_path.value = folder
        self.fb_list.options = opts
        self.fb_list.value = pick if pick in kind else None
        self._lock = False
        n = len(files)
        if sub or q:
            where = f'in {folder} and its subfolders ({scanned} folders searched)' if sub else 'in this folder'
            msg = f"{n} data file(s) match {where}" + (f'; stopped at {self.FB_MAX}' if truncated else '') + '.'
        else:
            msg = f"{n} data file(s) here. Select one and press Open." if n else 'No supported data files in this folder.'
        self.fb_info.value = f"<span class='pda-note'>{html.escape(msg)}</span>"

    @staticmethod
    def file_info(path):
        """One-line summary of an .lcd file without loading it: which detectors it has, size, date."""
        if kind_of(path) not in (None, 'lcd'):
            return (f"<span class='pda-note'><b>{html.escape(os.path.basename(path.rstrip('/' + os.sep)))}</b> &ndash; " + ' &middot; '.join(describe(path)) + '</span>')
        import olefile as _ole
        st = os.stat(path)
        bits = [f'{st.st_size / 1e6:.1f} MB', time.strftime('%d %b %Y %H:%M', time.localtime(st.st_mtime))]
        try:
            o = _ole.OleFileIO(path)
            try:
                if o.exists('PDA 3D Raw Data/Max Plot'):
                    itv, n = struct.unpack_from('<II', o.openstream('PDA 3D Raw Data/Max Plot').read(16), 4)
                    pda = f'PDA: {n} spectra, {n * itv / 60000:.1f} min'
                else:
                    pda = 'PDA' if o.exists('PDA 3D Raw Data/3D Raw Data') else 'no PDA'
                ms = (f"MS: {o.get_size('Mass Raw Data/Retention Time') // 4} scans"
                      if o.exists('Mass Raw Data/Retention Time') else 'no MS')
            finally:
                o.close()
            bits = [pda, ms] + bits
        except Exception:
            log.debug('No .lcd summary for %s', path, exc_info=True)
        return f"<span class='pda-note'><b>{html.escape(os.path.basename(path))}</b> &ndash; " + ' &middot; '.join(bits) + '</span>'

    def _fb_icon(self, path):
        name = {'dir': 'folder', 'parent': 'parent', 'file': 'data'}.get(self._fb_kind.get(path))
        if name is None:
            return None
        key = (name, theme.T['name'])
        if key not in self._fb_icons:
            self._fb_icons[key] = icons.list_icon(name)
        return self._fb_icons[key]

    def _on_fb_select(self, ch):
        if self._lock or ch['new'] is None:
            return
        kind = self._fb_kind.get(ch['new'])
        if kind in ('dir', 'parent'):
            self.fb_path.value = ch['new']                   # navigates (list_folder runs on the path change)
        elif kind == 'file':
            self.fb_info.value = self.file_info(ch['new'])

    def _tk_dialog(self, kind, **kw):
        """System file / folder dialog (Qt: the native Windows Explorer dialog on Windows)."""
        from PyQt6.QtWidgets import QApplication, QFileDialog
        parent = QApplication.activeWindow()
        if kind == 'file':
            return QFileDialog.getOpenFileName(parent, kw.get('title', ''), kw.get('initialdir', ''),
                                               DATA_FILTER)[0]
        return QFileDialog.getExistingDirectory(parent, kw.get('title', ''), kw.get('initialdir', ''))

    def native_open(self):
        """System file dialog (the real Windows Explorer dialog on Windows)."""
        try:
            p = self._tk_dialog('file', title='Open a chromatography data file', initialdir=self._fb_folder,
                                filetypes=[('Shimadzu LabSolutions data', '*.lcd'), ('All files', '*.*')])
        except Exception as ex:
            self.msg.value = (f"<span class='pda-err'>The system file dialog is not available here ({html.escape(type(ex).__name__)}). "
                              "Use Open file… instead.</span>")
            return
        if p:
            self.open_file(os.path.abspath(p), keep=self.fb_keep.value)

    def _open_selected(self):
        pth = self.fb_list.value
        if pth is None or self._fb_kind.get(pth) != 'file':
            self.fb_info.value = "<span class='pda-err'>Select a data file first.</span>"; return
        self.open_file(pth, keep=self.fb_keep.value)

    def neighbour_file(self, step):
        folder = os.path.dirname(os.path.abspath(self.ds.source.path))
        files = sorted([n for n in os.listdir(folder) if is_data_path(os.path.join(folder, n))], key=str.lower)
        cur = os.path.basename(self.ds.source.path.rstrip('/' + os.sep))
        j = (files.index(cur) if cur in files else -1) + step
        if 0 <= j < len(files):
            self.open_file(os.path.join(folder, files[j]), keep=self.fb_keep.value)
        else:
            self.msg.value = f"<span class='pda-meta'>No {'next' if step > 0 else 'previous'} data file in this folder.</span>"

    def settings(self):
        s = {k: getattr(self, k).value for k in self.SETTINGS if hasattr(self, k)}
        s.update(channels=[dict(c) for c in self.channels], shown=tuple(self.chsel.value), tab=self.tabs.selected_index,
                 src_format=getattr(self.ds.source, 'format', ''))
        return s

    def apply_settings(self, s):
        for k in self.SETTINGS:
            if k in s and hasattr(self, k):
                try:
                    getattr(self, k).value = s[k]
                except Exception:                            # e.g. an MS event this file does not have
                    log.debug('Setting %s=%r not carried over', k, s[k], exc_info=True)
        self.channels = [dict(c) for c in s.get('channels', []) if self.ds.wl[0] <= c['center'] <= self.ds.wl[-1]]
        labs = [c['label'] for c in self.channels]
        self._lock = True
        self.chsel.options = labs; self.chsel.value = tuple(l for l in s.get('shown', ()) if l in labs)
        self._lock = False
        self.prom.disabled = self.prom_auto.value

    def open_file(self, path, keep=True):
        """Load another data file into the same output area; `app` then points to the new viewer. The file is read
        by `load_async` (on a worker thread) when the program has set one, else right here."""
        if getattr(self, '_opening', False):                  # a file is already being read
            return
        self._opening = True
        name = os.path.basename(path.rstrip('/' + os.sep))
        busy = (self.btn_open, self.btn_prevf, self.btn_nextf, self.fb_open, self.btn_native, self.fb_native)
        self.msg.value = self.fb_info.value = f"<span class='pda-meta'>Opening {html.escape(name)}…</span>"
        for b in busy: b.disabled = True
        w.process_events()
        settings = self.settings() if keep else {'fb_keep': self.fb_keep.value}

        def fail(ex):
            log.warning('Could not open %s', path, exc_info=ex)
            self._opening = False
            for b in busy: b.disabled = False
            self.msg.value = self.fb_info.value = (f"<span class='pda-err'>Could not open {html.escape(name)}: "
                                                   f"{html.escape(str(ex))}</span>")

        def done(ds):
            try:
                new = PDAApp(ds, self.dpi, shell=self.shell, settings=settings)
            except Exception as ex:
                ds.close(); fail(ex); return
            self._switch_to(new)

        if load_async is not None:
            load_async(path, done, fail)
            return
        try:
            ds = Dataset.load(path)
        except Exception as ex:
            fail(ex); return
        done(ds)

    def _switch_to(self, new):
        """Show the viewer `new` in place of this one and close this one with its file."""
        global app
        new.ui()                                              # swap the new viewer into the shared container
        app = new
        if on_open: on_open(new.ds.source)
        self.close()
        self.ds.close()

    def close(self):
        """Close this viewer's widgets and free its figures (the shared container stays)."""
        w.cancel_later()
        with w.quiet():                                      # Qt emits change signals while widgets are deleted
            for l in self._links: l.close()
            for l in self._pylinks: l.unlink()
            self._mouse = None
            if self._root is not None:
                close_tree(self._root); self._root = None
        for k in ('figC', 'figS', 'figH', 'figMC', 'figMS'):
            if hasattr(self, k): getattr(self, k).clear()

    def pin(self):
        j = int(np.argmin(abs(self.ds.t - self.tsel.value))); tp = float(self.ds.t[j])
        if tp not in self.pins:
            self.pins = (self.pins + [tp])[-len(PIN_COLORS):]
        self.draw_spec()

    def lambda_max(self):
        if self._lmax is not None:
            self.wl_s.value = float(np.clip(round(self._lmax * 2) / 2, self.ds.wl[0], self.ds.wl[-1]))

    # ------------------------------------------------------------- UV-vis axes
    def _xfull(self):
        return (max(SPEC_RANGE[0], float(self.ds.wl[0])), min(SPEC_RANGE[1], float(self.ds.wl[-1])))

    def set_axes(self, x=None, y=None, auto=None, src=None, draw=True):
        """Set the UV-vis limits (x, y = (low, high)); auto=True returns Y to automatic. `src` names the widget the
        change came from, so that widget is not rewritten while it is being dragged."""
        self._sv_end('S')
        if x is not None:
            a, b = sorted((float(x[0]), float(x[1]))); lo, hi = float(self.ds.wl[0]), float(self.ds.wl[-1])
            if b - a < 5.0:
                m = (a + b) / 2; a, b = m - 2.5, m + 2.5
            if a < lo: a, b = lo, min(lo + (b - a), hi)
            if b > hi: a, b = max(hi - (b - a), lo), hi
            self.sp_xlim = (a, b)
        if y is not None:
            a, b = sorted((float(y[0]), float(y[1])))
            if b - a > 1e-12:
                self.sp_ylim = (a, b)
        if auto:
            self.sp_ylim = None
        self._sync_axes(src)
        if draw:
            self.draw_spec()

    def _sync_axes(self, src=None, auto_y=None):
        self._alock = True
        try:
            x0, x1 = self.sp_xlim
            if src != 'x': self.sp_x.value = (x0, x1)
            if src != 'xf': self.sp_xmin.value, self.sp_xmax.value = round(x0, 1), round(x1, 1)
            y = self.sp_ylim if self.sp_ylim is not None else auto_y
            self.sp_yauto.value = self.sp_ylim is None
            if y is not None:
                y0, y1 = y; span = (y1 - y0) or 1.0
                if src != 'y':
                    with self.sp_y.hold_trait_notifications():
                        self.sp_y.min, self.sp_y.max = y0 - 1.5 * span, y1 + 1.5 * span
                        self.sp_y.step = span / 400
                        self.sp_y.value = (y0, y1)
                if src != 'yf':
                    self.sp_ymin.value, self.sp_ymax.value = float(f'{y0:.4g}'), float(f'{y1:.4g}')
        finally:
            self._alock = False

    def _on_yauto(self, ch):
        if self._alock:
            return
        if ch['new']:
            self.set_axes(auto=True)
        elif self._sp_cur is not None:
            self.set_axes(y=self._sp_cur[2:4])               # freeze the current automatic limits

    def reset_axes(self):
        self.set_axes(x=self._xfull(), auto=True)

    # direct mouse control on the UV-vis plot (wheel = zoom, drag = pan, double-click = reset)
    def _hook_mouse(self):
        self._mouse = True
        self._mouse_handlers(self.sp_mouse.value)
        self.sp_mouse_note.value = ("<div class='pda-note'>The same on every plot (chromatograms, UV-vis and mass spectrum): the wheel zooms "
                                    "time / wavelength / m/z around the pointer and Y follows the data; ctrl+wheel or the wheel over "
                                    "the axis numbers zooms Y. Drag with the left button across a range to zoom into it; drag with "
                                    "the right button to pan; a click on a chromatogram moves the cursor; double-click resets that "
                                    "plot, the F key every plot.</div>")

    def _on_mouse_toggle(self, ch):
        self._mouse_handlers(ch['new'])
        self._drag = self._gdrag = None

    # -------------------------------------------------------------- display style
    _STYLE_W = (('st_font', 'font'), ('st_fs', 'font_size'), ('st_ls', 'label_size'), ('st_ts', 'title_size'),
                ('st_lg', 'legend_size'), ('st_an', 'annot_size'), ('st_lw', 'line_scale'), ('st_aw', 'axes_width'),
                ('st_tick', 'tick_dir'), ('st_mirror', 'mirror'), ('st_minor', 'minor'), ('st_grid', 'grid'),
                ('st_titles', 'titles'), ('st_legends', 'legends'), ('st_bands', 'bands'), ('st_asp', 'spec_aspect'),
                ('st_accent', 'accent'), ('st_ink', 'ink'), ('st_cmap', 'cmap'),
                ('st_alpha', 'fill_alpha'), ('st_unit', 'unit'), ('pk_colors', 'peak_colors'))
    _STYLE_LEN = (('st_cw', 'chrom_w'), ('st_h', 'fig_h'), ('st_msh', 'ms_h'), ('st_hh', 'heat_h'))     # inches in STYLE

    def _ucf(self):
        return 2.54 if STYLE['unit'] == 'cm' else 1.0

    def _read_style(self):
        """Display-tab widgets -> style dict (lengths back to inches)."""
        s = dict(STYLE, **{k: getattr(self, a).value for a, k in self._STYLE_W})
        s.update({k: getattr(self, a).value / self._ucf() for a, k in self._STYLE_LEN})
        s['palette'] = [c.value for c in self.st_palc]; s['pins'] = [c.value for c in self.st_pinc]
        return s

    @staticmethod
    def _palette_name(cols, table):
        return next((n for n, p in table.items() if [c.lower() for c in p] == [c.lower() for c in cols]), 'custom')

    def _push_style(self):
        """STYLE -> Display-tab widgets, without redrawing."""
        st, u = STYLE, self._ucf(); self._slock = True
        try:
            for a, k in self._STYLE_W:
                wd = getattr(self, a)
                if k == 'cmap' and st[k] not in wd.options:
                    wd.options = list(wd.options) + [st[k]]
                if wd.value != st[k]: wd.value = st[k]
            for a, k in self._STYLE_LEN:
                wd = getattr(self, a); v = round(st[k] * u, 3)
                wd.description = wd.description.split(' (')[0] + f" ({st['unit']})"
                if abs(wd.value - v) > 1e-9: wd.value = v
            for ws, key, table, dd in ((self.st_palc, 'palette', PALETTES, self.st_pal), (self.st_pinc, 'pins', PIN_PALETTES, self.st_pin)):
                for c, v in zip(ws, st[key]):
                    if c.value.lower() != v.lower(): c.value = v
                dd.value = self._palette_name(st[key], table)
            for p in self.pw:
                self._push_panel(p)
            self._push_grad()
            self._push_frac()
            self._push_refs()
        finally:
            self._slock = False

    _PANEL_LABELS = {'w': 'size', 'h': 'size', 'font': 'font', 'font_size': 'font sizes', 'label_size': 'font sizes',
                     'title_size': 'font sizes', 'legend_size': 'font sizes', 'annot_size': 'font sizes',
                     'axes_width': 'line widths', 'line': 'line widths', 'pin_line': 'line widths', 'color': 'colours',
                     'raw_color': 'colours', 'label_color': 'colours'}

    def _panel_widgets(self, p, fl, cp):
        """Fields of the UV-Vis (p='spec') or mass spectrum (p='mss') page."""
        uv = p == 'spec'
        W = dict(w=fl('Width', 0.5, 120, 0.1), h=fl('Height', 0.5, 120, 0.1),
                 font=w.Dropdown(options=FONT_LIST, layout=w.Layout(width='355px'),
                                 description='Font', style={'description_width': '135px'}),
                 font_size=fl('Tick labels (pt)', 3, 40, 0.5), label_size=fl('Axis titles (pt)', 3, 40, 0.5),
                 title_size=fl('Title (pt)', 3, 40, 0.5),
                 annot_size=fl('λmax labels (pt)' if uv else 'Ion labels (pt)', 3, 40, 0.5),
                 line=fl('Spectrum line (pt)' if uv else 'Stem lines (pt)', 0.05, 12, 0.1),
                 axes_width=fl('Axes + ticks (pt)', 0.1, 5, 0.05),
                 color=cp('Spectrum' if uv else 'Stems'),
                 label_color=cp('λmax arrows + labels' if uv else 'Ion labels'))
        if uv:
            W.update(legend_size=fl('Legend (pt)', 3, 40, 0.5), pin_line=fl('Pinned spectra (pt)', 0.05, 12, 0.1),
                     raw_color=cp('Unsmoothed trace'))
        W['reset'] = w.Button(description='Use the general style', layout=w.Layout(width='170px'),
                              tooltip='Forget the settings specific to this plot')
        W['info'] = w.HTML()
        return W

    def _panel_page(self, p, sub, row, note):
        W = self.pw[p]; uv = p == 'spec'
        g = lambda *ks: [W[k] for k in ks if k in W]
        left = w.VBox([sub('Size'), row(*g('w', 'h')), sub('Fonts'), W['font'], row(*g('font_size', 'label_size')),
                       row(*g('title_size', 'annot_size')), row(*g('legend_size'))],
                      layout=w.Layout(width='49%', min_width='460px'))
        right = w.VBox([sub('Lines'), row(*g('line', 'pin_line')), row(W['axes_width']), sub('Colours')]
                       + g('color', 'raw_color', 'label_color'), layout=w.Layout(width='49%', min_width='460px'))
        what = 'UV-Vis spectrum' if uv else 'mass spectrum'
        return w.VBox([w.HBox([left, right], layout=w.Layout(align_items='flex-start', flex_flow='row wrap',
                                                              justify_content='space-between')),
                       row(W['reset'], W['info']),
                       note(f'The fields show what the {what} uses now. Change one and it applies to this plot only; the rest '
                            f'keeps following the general style (All plots tab). Width and height are the printed size: '
                            f'setting them frees the {what} from the chromatogram height and the w / h ratio.'
                            + (' Pinned spectra keep the colours of the All plots tab.' if uv else ''))])

    def _push_panel(self, p):
        """Values in use for plot p -> its fields (call with _slock set)."""
        W, s, G, u = self.pw[p], panel_style(p), panel_geom(p), self._ucf()
        vals = dict(s, w=round(G['W'] * u, 3), h=round(G['H'] * u, 3), label_color=s['label_color'] or INK)
        for k, wd in W.items():
            if k in ('reset', 'info'):
                continue
            v = vals[k]
            if k in ('w', 'h'):
                wd.description = wd.description.split(' (')[0] + f" ({STYLE['unit']})"
            elif isinstance(v, float) and k != 'font':
                v = round(v, 3)
            elif k in ('color', 'raw_color', 'label_color'):
                v = mcolors.to_hex(v)
            if wd.value != v:
                wd.value = v
        own = sorted({self._PANEL_LABELS[k] for k in STYLE[p]}, key=['size', 'font', 'font sizes', 'line widths', 'colours'].index)
        W['info'].value = ("<span class='pda-note'>" + ('Own settings: ' + ', '.join(own) if own else
                                                        'Follows the general style.') + '</span>')
        W['reset'].disabled = not own

    def _on_panel(self, p, k, ch):
        if self._slock:
            return
        o = STYLE[p]; v = ch['new']
        if k in ('w', 'h'):                                  # both become fixed, starting from the current size
            G = panel_geom(p); o.setdefault('w', G['W']); o.setdefault('h', G['H'])
            v = v / self._ucf()
        o[k] = v
        apply_style(STYLE); self._push_style(); self.restyle()

    def panel_reset(self, p):
        STYLE[p] = {}
        self.set_style(STYLE, f"The {'UV-Vis spectrum' if p == 'spec' else 'mass spectrum'} follows the general style again.")

    def update_style_info(self):
        u, un = self._ucf(), STYLE['unit']
        S_, M_ = panel_geom('spec'), panel_geom('mss')
        figs = [('Chromatogram', CHROM_W, FIG_H), ('UV-Vis spectrum', S_['W'], S_['H'])]
        if self.ms_ok:
            figs += [('MS chromatograms', CHROM_W, MS_H), ('mass spectrum', M_['W'], M_['H'])]
        figs.append(('map', CHROM_W + SPEC_W, HEAT_H))
        self.st_size.value = ("<div class='pda-note'>Figure sizes: " + ', '.join(f'{n} {a * u:.1f} × {b * u:.1f} {un}' for n, a, b in figs)
                              + '.</div>')

    def set_style(self, s, msg=None):
        """Make `s` (a full or partial style dict) the current style and redraw. Also usable from code:
        app.set_style(dict(STYLE, font_size=12))."""
        apply_style(s); self._push_style(); self.restyle()
        if msg:
            self.st_info.value = f"<div class='pda-note'>{msg}</div>"

    def _on_style(self, ch):
        if self._slock:
            return
        apply_style(self._read_style())
        self._push_style()                                   # shows clipped values, e.g. a width below the minimum
        self.restyle()

    def _on_swatch(self, ch):
        if self._slock:
            return
        self._slock = True
        self.st_pal.value = self._palette_name([c.value for c in self.st_palc], PALETTES)
        self.st_pin.value = self._palette_name([c.value for c in self.st_pinc], PIN_PALETTES)
        self._slock = False
        self._on_style(ch)

    def _on_palette(self, ch):
        if self._slock or ch['new'] == 'custom':
            return
        ws, table = (self.st_palc, PALETTES) if ch['owner'] is self.st_pal else (self.st_pinc, PIN_PALETTES)
        self._slock = True
        for c, v in zip(ws, table[ch['new']]):
            c.value = v
        self._slock = False
        self._on_style(ch)

    def _on_unit(self, ch):
        if self._slock:
            return
        STYLE['unit'] = ch['new']; self._push_style(); self.update_style_info()

    def _on_style_preset(self, ch):
        if self._slock or not ch['new']:
            return
        keep = {k: STYLE[k] for k in ('font', 'unit', 'accent', 'ink', 'ms_color', 'palette', 'pins', 'cmap', 'fill_alpha', 'peak_colors', 'grad', 'frac', 'refs', 'refs_opts')}
        keep.update({p: {k: v for k, v in STYLE[p].items() if k in ('color', 'raw_color', 'label_color')} for p in ('spec', 'mss')})
        self._slock = True; self.st_preset.value = ''; self._slock = False
        self.set_style(dict(STYLE_DEFAULT, **keep, **STYLE_PRESETS[ch['new']]), f"Preset “{html.escape(ch['new'])}” applied (colours and font kept).")

    def _style_path(self):
        p = os.path.expanduser(self.st_file.value.strip().strip('"')) or STYLE_FILE
        if not p.lower().endswith('.json'):
            p += '.json'
        return p if os.path.isabs(p) else os.path.join(USER_DIR, p)

    def save_style(self):
        p = self._style_path()
        try:
            os.makedirs(os.path.dirname(p) or '.', exist_ok=True)
            with open(p, 'w', encoding='utf-8') as fh:
                json.dump(STYLE, fh, indent=1)
        except Exception as ex:
            self.st_info.value = f"<span class='pda-err'>Could not save the style: {html.escape(str(ex))}</span>"; return
        auto = os.path.abspath(p) == os.path.abspath(STYLE_FILE)
        self.st_info.value = (f"<div class='pda-note'>Style saved to {html.escape(p)}"
                              + ('; it is loaded automatically when the program starts.' if auto else '.') + '</div>')

    def load_style_file(self):
        p = self._style_path()
        try:
            s = load_style(p)
        except Exception as ex:
            self.st_info.value = f"<span class='pda-err'>Could not load {html.escape(p)}: {html.escape(str(ex))}</span>"; return
        self.set_style(s, f'Style loaded from {html.escape(p)}.')

    def restyle(self):
        """Apply the current STYLE to this viewer: figure sizes, column widths, colours, then redraw everything."""
        G = panel_geom('spec')
        self.figC.set_size_inches(CHROM_W, FIG_H); self.figS.set_size_inches(G['W'], G['H'])
        self.figH.set_size_inches(CHROM_W + SPEC_W, HEAT_H)
        for _f in (self.figC, self.figS, self.figH) + ((self.figMC, self.figMS) if self.ms_ok else ()):
            _f.set_facecolor(theme.T['fig_bg'])
        if self.ms_ok:
            G = panel_geom('mss'); self.figMC.set_size_inches(CHROM_W, MS_H); self.figMS.set_size_inches(G['W'], G['H'])
        self._apply_layout()
        if self._root is not None:
            self.head_html.value = self._head_html()
        for s in (self.tsel,) + ((self.ms_t,) if self.ms_ok else ()):   # only the time cursors wear the accent
            s.style.handle_color = ACCENT
        for i, r in enumerate(self.ms_res):
            r['color'] = INK if r['label'] == 'TIC' else PALETTE[i % len(PALETTE)]
        self._heat_key = None
        self.update_status(); self.table_box.value = self.table_view()
        self.redraw(); self.draw_spec(); self.draw_ms_spec()
        self.update_save_info(); self.update_style_info()

    # ------------------------------------------------------ combined PDA + MS figure
    _compose = None                                          # {'C', 'S', 'MC', 'MS': SubFigure} while one is drawn

    def _target(self, key, fig):
        """Where a draw_* method draws: its own figure, or its panel of the combined figure being built."""
        return self._compose[key] if self._compose else fig

    def _time_axw(self, ms):
        """Width (in) of a chromatogram's axes, less the room of a %B axis. In the combined figure, and on screen when
        the MS plots sit under the PDA plots, both chromatograms take the narrower width so their time axes line up."""
        if self._compose or (self.ms_ok and self.ms_under.value):
            return max(AXW_C - max(grad_margin(self.ds.grad, False), grad_margin(self.ds.grad, True)), 1.0)
        return max(AXW_C - grad_margin(self.ds.grad, ms), 1.0)

    def combined_size(self):
        """(width, height) in inches of the combined figure: the PDA row over the MS row."""
        return CHROM_W + max(panel_geom('spec')['W'], panel_geom('mss')['W']), FIG_H + MS_H

    def combined_figure(self):
        """One figure with the chromatogram and UV-vis spectrum over the MS chromatograms and mass spectrum (LC-MS
        files): drawn by the same code as the four plots on screen, so it looks the same and stays vector in PDF / SVG.
        The cursor marks the time of both spectra. Nothing on screen changes."""
        if not self.ms_ok:
            raise ValueError('This file has no MS data.')
        W, H = self.combined_size(); rw = W - CHROM_W
        fig = Figure(figsize=(W, H), facecolor=theme.T['fig_bg'], dpi=self.dpi); FigureCanvasAgg(fig)
        grid = fig.add_gridspec(2, 2, width_ratios=[CHROM_W, rw], height_ratios=[FIG_H, MS_H],
                                left=0, right=1, bottom=0, top=1, wspace=0, hspace=0)
        subs = {k: fig.add_subfigure(grid[i, j], facecolor='none')
                for k, (i, j) in (('C', (0, 0)), ('S', (0, 1)), ('MC', (1, 0)), ('MS', (1, 1)))}
        saved = dict(self.__dict__); gstate = copy.deepcopy(self.__dict__.get('_gstate'))
        self._compose, self._fast = subs, False
        try:
            self.draw_main(); self.draw_spec(); self.draw_ms_chrom(); self.draw_ms_spec()
        finally:                                             # drawing notes geometry / cursors for the screen: put them back
            self.__dict__.clear(); self.__dict__.update(saved)
            if gstate is not None:
                self._gstate = gstate
        return fig

    # --------------------------------------------------------------- save figures
    def _fig_for(self, k):
        j = int(np.argmin(abs(self.ds.t - self.tsel.value)))
        chs = '_'.join(f"{r['channel']['center']:.0f}nm" for r in self.res) or 'channel'
        if k == 'chrom':
            return dict(fig=self.figC, label='Chromatogram', tag=f'chromatogram_{chs}', cursor=self.cur_c)
        if k == 'spec':
            return dict(fig=self.figS, label='UV-Vis spectrum', tag=f'UV-Vis_{self.ds.t[j]:.2f}min', cursor=None)
        if k == 'heat':
            return dict(fig=self.figH, label='Time × wavelength map', tag='map', cursor=self.cur_h)
        if k == 'msc':
            return dict(fig=self.figMC, label='MS chromatograms', tag=f'MS_chromatograms_event{self.ev.value + 1}', cursor=self.cur_ms)
        if k == 'combo':
            return dict(fig=self.combined_figure(), label='PDA + MS', tag=f'PDA+MS_{self.ds.t[j]:.2f}min', cursor=None)
        _, tm, jm, _, _ = self.ms_scan()
        return dict(fig=self.figMS, label='Mass spectrum', tag=f'MS_spectrum_{tm[jm]:.2f}min', cursor=None)

    def update_save_info(self):
        dpi, fmt = int(self.sv_dpi.value), self.sv_fmt.value
        lines = []
        for k in self.sv_what.value:
            lab = {v: n for n, v in self.sv_what.options}[k]
            if k == 'combo':
                W, H = self.combined_size()
            else:
                fig = {'chrom': self.figC, 'spec': self.figS, 'heat': self.figH,
                       'msc': getattr(self, 'figMC', None), 'mss': getattr(self, 'figMS', None)}[k]
                W, H = fig.get_size_inches()
            lines.append(f'{lab}: {W:.1f} × {H:.1f} in ({W * 2.54:.1f} × {H * 2.54:.1f} cm)'
                         + (f' &rarr; {round(W * dpi)} × {round(H * dpi)} px' if fmt in ('png', 'jpg', 'tiff') else ' (vector)'))
        self.sv_info.value = "<div class='pda-note'>" + '<br>'.join(lines) + '</div>'

    def _on_preset(self, ch):
        if ch['new']:
            self.sv_dpi.value = int(ch['new'])
            self.sv_preset.unobserve_all('value'); self.sv_preset.value = 0
            self.sv_preset.observe(self._safe(self._on_preset), 'value')

    def choose_folder(self, info=None):
        try:
            p = self._tk_dialog('dir', title='Folder for saved figures and data', initialdir=self.sv_dir.value or APP_DIR)
        except Exception as ex:
            (info or self.sv_info).value = f"<span class='pda-err'>The folder dialog is not available here ({html.escape(type(ex).__name__)}). Type the folder instead.</span>"
            return
        if p:
            self.sv_dir.value = os.path.abspath(p)

    # ---- right click on a plot: copy that one plot to the clipboard
    def _plot_name(self, k):
        name = self._fig_for(k)['label']
        return name if name.startswith(('UV', 'MS')) else name[0].lower() + name[1:]

    def _plot_menu(self, k, pos, e=None):
        from PyQt6 import QtWidgets
        name = self._plot_name(k)
        m = QtWidgets.QMenu(); acts = {}
        q = self._peak_at(k, e)
        if q is not None:
            ms = k == 'msc'; nm = self.name_of(q, ms)
            acts[m.addAction(f"Name the peak at {q['rt']:.2f} min…" if not nm else f"Rename “{nm}”…")] = \
                lambda: self._ask_name(q, ms)
            fit = self._fit_of(q, ms)
            if fit is not None:
                acts[m.addAction(f"Undo the deconvolution {fit['win'][0]:.2f}–{fit['win'][1]:.2f} min")] = \
                    lambda: (self.fits.remove(fit), self.refresh())
            else:
                acts[m.addAction('Deconvolve the overlapping peaks here')] = lambda: self.deconvolve_at(q, ms)
            if nm:
                acts[m.addAction(f'Remove the name “{nm}”')] = lambda: self.set_name(self._uv_time(q, ms), '')
                acts[m.addAction(f'Add “{nm}” to the compound library')] = lambda: self.add_to_library(q, ms)
            m.addSeparator()
        shown = m.addAction(f'Copy {name} as shown')
        doc = m.addAction(f'Copy {name} as in Save figures ({int(self.sv_dpi.value)} dpi'
                          + (', light theme)' if theme.is_dark() and SAVE_LIGHT else ')'))
        got = m.exec(pos)
        if got in acts:
            acts[got]()
        elif got is shown or got is doc:
            self._copy_plot(k, got is doc)

    def _copy_plot(self, k, as_saved=False):
        """Put plot k on the clipboard as a picture: the pixels on screen, or rendered like Save figures does."""
        from PyQt6 import QtGui, QtWidgets
        if as_saved:
            buf = io.BytesIO()
            self._export_look(lambda: self._save_one(k, buf, 'png', int(self.sv_dpi.value), False))
            img = QtGui.QImage.fromData(buf.getvalue(), 'PNG')
        else:
            arr = np.ascontiguousarray(np.asarray(self._fig_for(k)['fig'].canvas.buffer_rgba()))
            img = QtGui.QImage(arr.data, arr.shape[1], arr.shape[0], arr.shape[1] * 4, QtGui.QImage.Format.Format_RGBA8888).copy()
        QtWidgets.QApplication.clipboard().setImage(img)
        win = self.img_chrom.qw.window()
        if win is not None and hasattr(win, 'statusBar'):
            win.statusBar().showMessage(f"Copied the {self._plot_name(k)} ({img.width()} × {img.height()} px)", 5000)
        return img

    @staticmethod
    def _unique(path):
        base, ext = os.path.splitext(path); n = 2
        while os.path.exists(path):
            path = f'{base}_{n}{ext}'; n += 1
        return path

    def _export_look(self, fn):
        """Run fn() with the look of saved figures (the light theme), then put the screen back as it was."""
        relight = theme.is_dark() and SAVE_LIGHT              # figures are written with the light theme
        if relight:
            theme.set('light'); apply_style(STYLE); self.restyle()
        try:
            with mpl.rc_context({'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'path'}):
                return fn()
        finally:
            if relight:
                theme.set('dark'); apply_style(STYLE); self.restyle()
            self._heat_key = None                            # saving at another dpi leaves the Agg canvases stale: redraw
            self.redraw(); self.draw_spec(); self.draw_ms_spec()

    def _save_one(self, k, target, fmt, dpi, transparent):
        """Write figure k (see _fig_for) to a path or file object, with the time cursor only if Save figures asks for it."""
        d = self._fig_for(k); cur = d['cursor']; was = cur.get_visible() if cur is not None else None
        if cur is not None: cur.set_visible(bool(self.sv_cursor.value))
        gkey = {'chrom': 'C', 'msc': 'MC'}.get(k)
        gprev = [(a, a.get_visible()) for a in self._gcur_artists(gkey)] if gkey else []
        for a, v in gprev: a.set_visible(v and bool(self.sv_cursor.value))
        try:
            kw = dict(dpi=dpi, format=fmt, facecolor=theme.T['fig_bg'], transparent=transparent and fmt != 'jpg')
            if fmt == 'jpg': kw['pil_kwargs'] = {'quality': 95}
            if fmt == 'tiff': kw['pil_kwargs'] = {'compression': 'tiff_lzw'}
            dest = target(d) if callable(target) else target
            d['fig'].savefig(dest, **kw)
        finally:
            if cur is not None: cur.set_visible(was)
            for a, v in gprev: a.set_visible(v)
        return d, dest

    def save_figures(self):
        w.flush_later()
        kinds = list(self.sv_what.value)
        if not kinds:
            self.sv_info.value = "<span class='pda-err'>Select at least one figure.</span>"; return
        folder = os.path.abspath(os.path.expanduser(self.sv_dir.value.strip().strip('"')))
        fmt, dpi = self.sv_fmt.value, int(self.sv_dpi.value); saved = []

        def write():
            os.makedirs(folder, exist_ok=True)
            for k in kinds:
                d, path = self._save_one(k, lambda d: self._unique(os.path.join(folder, f"{self.ds.source.name}_{d['tag']}.{fmt}")),
                                         fmt, dpi, bool(self.sv_transp.value))
                W, H = d['fig'].get_size_inches()
                saved.append(os.path.basename(path) + (f' ({round(W * dpi)} × {round(H * dpi)} px)' if fmt in ('png', 'jpg', 'tiff') else ''))
        try:
            self._export_look(write)
        except Exception as ex:
            log.warning('Could not save figures', exc_info=True)
            self.sv_info.value = f"<span class='pda-err'>Could not save: {html.escape(str(ex))}</span>"
        if saved:
            self.sv_info.value = ("<div class='pda-note'>Saved in " + html.escape(folder) + ':<br>' + '<br>'.join(html.escape(x) for x in saved) + '</div>')

    # ------------------------------------------------------------------ channels
    KEYS = ('center', 'bw', 'ref', 'ref_bw', 'bl_method', 'lam', 'p_asym', 'polarity')

    def same(self, a, b):
        return all(a.get(k) == b.get(k) for k in self.KEYS)

    def live_channel(self):
        on = self.blm.value != 'none'
        return dict(center=float(self.wl_s.value), bw=float(self.bw.value),
                    ref=float(self.ref_wl.value) if self.ref_on.value else None,
                    ref_bw=float(self.ref_bw.value) if self.ref_on.value else None,
                    bl_method=self.blm.value, lam=10 ** float(self.lam.value) if on else None,
                    p_asym=float(self.pasym.value) if on else None, polarity=self.pol.value)

    def sync_channels(self, select_all=False):
        labs = [c['label'] for c in self.channels]; prev = set(self.chsel.value)
        self._lock = True
        self.chsel.options = labs
        self.chsel.value = tuple(labs) if select_all else tuple(l for l in labs if l in prev)
        self._lock = False

    def add_channel(self):
        c = self.live_channel()
        if any(self.same(c, d) for d in self.channels):
            return
        c['label'] = channel_label(c); self.channels.append(c)
        self.sync_channels(select_all=True); self.refresh()

    def remove_channel(self):
        if self.channels:
            self.channels.pop(); self.sync_channels(); self.refresh()

    def clear_channels(self):
        self.channels.clear(); self.sync_channels(); self.refresh()

    def active(self):
        chs = [dict(c) for c in self.channels if c['label'] in self.chsel.value]
        live = self.live_channel()
        if (self.show_live.value or not chs) and not any(self.same(live, c) for c in chs):
            live['label'] = channel_label(live) + ' [live]'; chs.insert(0, live)
        return chs

    def color(self, c):
        if c['label'].endswith('[live]'):
            return INK
        labs = [d['label'] for d in self.channels]
        return PALETTE[labs.index(c['label']) % len(PALETTE)]

    # ---------------------------------------------------------------- computation
    def refresh(self, first=False):
        self.res = integrate_channels(
            self.ds.t, self.ds.wl, self.ds.A, self.active(), k=self.k.value, prom=None if self.prom_auto.value else self.prom.value,
            min_width_s=self.minw.value, smooth_n=self.smooth.value, t_range=tuple(self.win.value),
            baseline=self.base.value, auto=self.auto_on.value, manual=self.manual)
        pda = self._has_pda()
        for r in self.res:
            self._apply_fits(self.ds.t, r)
            peak_metrics(r['peaks'], r['sigma'])
            for q in r['peaks']:
                q['unit'] = 'mAU'
                pur = peak_purity(self.ds.t, self.ds.wl, self.ds.A, q) if pda else None
                q['purity'] = pur['purity'] if pur else np.nan
        self.rows = [q for r in self.res for q in r['peaks']]
        self.compute_ms()
        if first:                                           # start at the biggest feature of the first channel
            i = int(np.argmax(np.abs(self.res[0]['y'])))
            self.tsel.value = float(self.ds.t[i])
            self.mwin.value = [max(float(self.ds.t[0]), float(self.ds.t[i]) - 0.2), min(float(self.ds.t[-1]), float(self.ds.t[i]) + 0.2)]
        if self.ms_ok and self.ms_link.value:
            self._ms_set(self.tsel.value + self.ms_delay.value)
        self._peak_rts = np.unique(np.round([q['rt'] for q in self.rows + self.ms_rows], 4))
        self.update_jump(); self.update_status()
        self.fit_info.value = self._fit_text()
        self.manual_info.value = ("<div class='pda-lines'>Windows: " + ', '.join(f'{a:.2f}–{b:.2f} min' for a, b in self.manual)
                                  + '</div>' if self.manual else "<div class='pda-note'>No manual windows yet.</div>")
        self.redraw(); self.draw_spec(); self.draw_ms_spec()
        self.table_box.value = self.table_view()

    def update_jump(self):
        items = sorted(self.rows + self.ms_rows, key=lambda q: q['rt'])
        self._jump_rts = [q['rt'] for q in items]
        opts = [('Jump to peak…', -1)] + [(f"{q['rt']:.2f} min, {q['ch'].replace(' [live]', '')}"
                                           + (' (manual)' if q['src'] == 'manual' else ''), i) for i, q in enumerate(items)]
        self._jlock = True; self.jump.options = opts; self.jump.value = -1; self._jlock = False

    def update_status(self):
        out = []
        for r in self.res:
            col = mcolors.to_hex(self.color(r['channel']))
            out.append(f"<div><span class='pda-sw' style='background:{col}'></span><b>{html.escape(r['label'])}</b>"
                       f"<span class='pda-meta'>&ensp;noise σ {r['sigma']:.4f} mAU, threshold {r['thr']:.3f} mAU, "
                       f"{len(r['peaks'])} peak(s)</span></div>")
        if self.ms_ok:
            out.append(f"<div class='pda-meta'>MS: {len(self.ms_res)} trace(s), {len(self.ms_rows)} peak(s)</div>")
        shown = [r for r in COMPARE if r['on']]
        if shown:
            out.append("<div class='pda-meta'>Compared with: " + ', '.join(
                f"<span class='pda-sw' style='background:{r['color']}'></span>{html.escape(r['name'])}" for r in shown) + '</div>')
        self.status.value = "<div class='pda-lines'>" + ''.join(out) + '</div>'

    def eic_values(self):
        out = []
        if self.ms_ok:
            for s in self.eic_txt.value.replace(';', ',').split(','):
                try: out.append(float(s))
                except ValueError: pass
        return out

    def compute_ms(self):
        self.ms_res = []; self.ms_rows = []
        if not self.ms_ok: return
        e = self.ev.value; sel = self._ev_sel(); tm = self.ds.source.t_min[sel]
        keep = np.isin(self.ds.source.events[e], sel)
        if len(tm) > 1:
            self.ms_t.step = float(np.median(np.diff(tm)))   # one scan of this event
        items = []
        if self.tic_on.value: items.append(('TIC', self.ds.source.tic[sel].astype(float)))
        for mz in self.eic_values():
            items.append(('m/z ' + mz_text(mz), self.ds.source.eic(e, mz, self.eic_tol.value)[1][keep]))
        mode = self.ms_blm.value; brk = None
        for i, (label, y) in enumerate(items):
            y_raw, bl = y, np.zeros_like(y)
            if mode != 'none' and len(y) > 8 and y.max() > 0:
                if mode == 'seg' and brk is None: brk = self._ms_breaks(tm, self.ds.source.tic[sel].astype(float))
                bl = segmented_baseline(tm, y, brk if mode == 'seg' else [], 10 ** self.ms_lam.value, self.ms_p.value)
                y = y - bl
            peaks = []
            if self.auto_on.value and len(y) > 5 and y.max() > 0:
                thr = max(self.ms_k.value * noise_sigma(y), self.ms_floor.value / 100 * float(y.max()))
                for q in auto_peaks(tm, y, thr, min_width_s=self.minw.value, smooth_n=self.smooth.value,
                                    t_range=tuple(self.win.value), baseline=self.base.value):
                    q['src'] = 'auto'; peaks.append(q)
            for a, b in self.manual:
                q = integrate_window(tm, y, a, b, baseline=self.base.value); q['src'] = 'manual'; peaks.append(q)
            peaks = replace_covered(peaks)                    # a manual window replaces the automatic peaks it covers
            r = dict(label=label, t=tm, y=y, peaks=peaks, y_raw=y_raw, bl=bl, sigma=noise_sigma(y) if len(y) > 5 else 0.0)
            self._apply_fits(tm, r); peaks = r['peaks']
            for q in peaks: q.update(sign=1, ch=label, unit='counts', purity=np.nan)
            peaks.sort(key=lambda q: q['rt'])
            peak_metrics(peaks, r['sigma'])
            r['color'] = INK if label == 'TIC' else PALETTE[i % len(PALETTE)]
            self.ms_res.append(r)
        self.ms_rows = [q for r in self.ms_res for q in r['peaks']]


    # ---- MS trace baseline: none / asls / asls between break points (steps such as the TIC jump at high %B)
    def _ms_breaks(self, tm, tic):
        txt = (self.ms_breaks.value or '').strip().lower()
        if txt in ('none', 'no', '-'):
            brk, how = [], 'no break points'
        elif txt:
            brk = sorted(float(x) for x in re.findall(r'[-+]?\d+\.?\d*', txt)); how = 'typed'
        else:
            brk, how = find_steps(tm, tic), 'automatic'
        self.ms_blinfo.value = ("<div class='pda-note'>Break points (%s): %s.</div>"
                                % (how, ', '.join(f'{b:.2f} min' for b in brk) if brk else 'none'))
        return brk

    def refresh_ms(self):
        """MS settings changed: recompute the MS traces only (the PDA part is untouched)."""
        mode = self.ms_blm.value
        self.ms_lam.disabled = self.ms_p.disabled = mode == 'none'
        self.ms_breaks.disabled = mode != 'seg'
        self.compute_ms()
        self._peak_rts = np.unique(np.round([q['rt'] for q in self.rows + self.ms_rows], 4))
        self.update_jump(); self.update_status()
        self.draw_ms_chrom(); self._export_preview()
        self.table_box.value = self.table_view()

    # ---- peaks: fitted windows, names, the compound library, the formula on the mass spectrum, sessions, the report
    def add_fit(self, win=None, n=None, n_min=1):
        a, b = win or self.mwin.value
        if b > a:
            n = n if n is not None else ('auto' if self.fit_auto.value else int(self.fit_n.value))
            self.fits.append(dict(win=(float(a), float(b)), n=n, shape=self.fit_shape.value, n_min=int(n_min)))
            self.refresh()

    def _cluster(self, q, ms=False):
        """The window of the group of touching peaks around peak q on its own trace (start of the first, end of the last)."""
        rs = self.ms_res if ms else self.res
        r = next((r for r in rs if r['label'] == q.get('ch')), None)
        pk = sorted((p for p in (r['peaks'] if r else [q]) if p.get('sign', 1) > 0 and p.get('src') != 'fit'),
                    key=lambda p: p['rt'])                   # curves of an earlier deconvolution stay as they are
        if q not in pk:
            pk = sorted(pk + [q], key=lambda p: p['rt'])
        tol = 3 * self.dt
        tt = r.get('t', self.ds.t) if r else self.ds.t
        yy = r['y'] if r else None

        def merged(p1, p2):                                  # touching, and the valley between stays above 40 %
            if p2['start'] > p1['end'] + tol:
                return False
            if yy is None:
                return True
            v = float(np.interp(0.5 * (p1['end'] + p2['start']), tt, yy))
            return v > 0.4 * min(abs(p1['height']), abs(p2['height']))
        i = next(k for k, p in enumerate(pk) if p is q)
        lo = hi = i
        while lo > 0 and merged(pk[lo - 1], pk[lo]):
            lo -= 1
        while hi < len(pk) - 1 and merged(pk[hi], pk[hi + 1]):
            hi += 1
        return float(pk[lo]['start']), float(pk[hi]['end']), hi - lo + 1

    def deconvolve_at(self, q, ms=False):
        """Fit the overlapping group around peak q (right-click menu): the number of curves is found from the data."""
        a, b, n = self._cluster(q, ms)
        if ms and self.ms_ok:                                # the windows are kept on the PDA time axis
            a, b = a - self.ms_delay.value, b - self.ms_delay.value
        self.add_fit((a, b), 'auto', n_min=n)

    def _fit_of(self, q, ms=False):
        t = self._uv_time(q, ms)
        return next((f for f in reversed(self.fits) if f['win'][0] <= t <= f['win'][1]), None)

    def _apply_fits(self, t, r):
        """Replace the automatic peaks of trace r inside each split window by the fitted curves."""
        for f in self.fits:
            a, b = f['win']
            if f['n'] == 'auto':
                comps, r2, used = fit_auto(t, r['y'], a, b, f['shape'], baseline=self.base.value,
                                           n_min=f.get('n_min', 1), n_max=max(6, f.get('n_min', 1) + 2))
            else:
                comps, r2 = fit_window(t, r['y'], a, b, f['n'], f['shape'], baseline=self.base.value); used = f['n']
            f.setdefault('r2', {})[r['label']] = r2
            f.setdefault('used', {})[r['label']] = used
            for q in comps:
                q['ch'] = r['label']
            if comps:
                r['peaks'] = [q for q in r['peaks'] if not (q['src'] in ('auto', 'fit') and a <= q['rt'] <= b)] + comps
        r['peaks'].sort(key=lambda q: q['rt'])

    def _fit_text(self):
        if not self.fits:
            return "<div class='pda-note'>No split windows.</div>"
        out = []
        for f in self.fits:
            r2 = [v for v in f.get('r2', {}).values() if v == v]
            used = sorted({v for v in f.get('used', {}).values() if v})
            nn = (('/'.join(map(str, used)) if used else '?') + ' (found)') if f['n'] == 'auto' else str(f['n'])
            out.append(f"{f['win'][0]:.2f}–{f['win'][1]:.2f} min: {nn} {'EMG' if f['shape'] == 'emg' else 'Gaussian'} "
                       f"curve(s)" + (f", R² {min(r2):.4f}" + ('' if len(r2) == 1 else f'–{max(r2):.4f}') if r2
                                      else ', did not converge'))
        return "<div class='pda-lines'>" + '<br>'.join(html.escape(s) for s in out) + '</div>'

    def _uv_time(self, q, ms=False):
        """The PDA time of a peak (an MS peak less the MS delay)."""
        return q['rt'] - (self.ms_delay.value if ms and self.ms_ok else 0.0)

    def name_of(self, q, ms=False):
        """The name given to the peak, or '' (a name covers every trace within the label tolerance of its time)."""
        if not self.names:
            return ''
        t = self._uv_time(q, ms); tol = self.lab_tol.value
        best = min(self.names, key=lambda n: abs(n['rt'] - t))
        return best['name'] if abs(best['rt'] - t) <= tol else ''

    def set_name(self, t, name, src='user', **extra):
        tol = self.lab_tol.value
        self.names = [n for n in self.names if abs(n['rt'] - t) > tol]
        if name.strip():
            self.names.append(dict(rt=round(float(t), 4), name=name.strip(), src=src, **extra))
            self.names.sort(key=lambda n: n['rt'])
        self._names_changed()

    def _names_changed(self):
        self.redraw()
        self.table_box.value = self.table_view()
        self._push_names()

    def _push_names(self):
        if not self.names:
            self.nm_info.value = "<div class='pda-note'>No named peaks. Right click a peak on a chromatogram to name it.</div>"
        else:
            def how(n):
                if n['src'] != 'library':
                    return 'named by you'
                bits = [f"UV-vis {n['score']:.0f}" if n.get('score') == n.get('score') and n.get('score') is not None else '',
                        f"m/z {n['mz']:.4g}" if n.get('mz') is not None else '']
                return 'from the library (' + ', '.join(b for b in bits if b) + ')'
            self.nm_info.value = ("<div class='pda-lines'>" + '<br>'.join(
                f"<b>{html.escape(n['name'])}</b>&ensp;{n['rt']:.2f} min&ensp;<span class='pda-meta'>{html.escape(how(n))}</span>"
                for n in self.names) + '</div>')
        lib = library.load()
        self._lock = True
        self.lib_list.options = [(f"{e['name']}, {e.get('rt', float('nan')):.2f} min"
                                  + (f", λmax {', '.join(f'{x:.0f}' for x in e['lmax'])} nm" if e.get('lmax') else '')
                                  + (f", m/z {e['mz']:.4g}" if e.get('mz') is not None else ''), e['name']) for e in lib]
        self._lock = False
        self.lib_info.value = (f"<div class='pda-note'>{len(lib)} compound(s) in {html.escape(library.default_path())}</div>")

    def _peak_at(self, k, e):
        """The peak under a right click on a chromatogram ('chrom' / 'msc'), or None."""
        key = {'chrom': 'C', 'msc': 'MC'}.get(k)
        if key is None or not e:
            return None
        p = self._ptr_g(key, e)
        if p is None or p[0] != 'axes':
            return None
        (x0, x1), _ = self._lims_g(key); x = x0 + p[1] * (x1 - x0)
        rows = self.rows if k == 'chrom' else self.ms_rows
        near = [q for q in rows if q['start'] <= x <= q['end']] or [q for q in rows if abs(q['rt'] - x) <= 0.015 * (x1 - x0)]
        return min(near, key=lambda q: abs(q['rt'] - x)) if near else None

    def _ask_name(self, q, ms=False):
        from PyQt6 import QtWidgets
        old = self.name_of(q, ms)
        txt, ok = QtWidgets.QInputDialog.getText(self.img_chrom.qw.window(), 'Peak name',
                                                 f"Name of the peak at {q['rt']:.2f} min:", text=old)
        if ok:
            self.set_name(self._uv_time(q, ms), txt)

    def _ms_ions_at(self, t, n=10):
        """m/z of the n strongest ions of the shown MS event at time t (±1 scan averaged)."""
        if not self.ms_ok:
            return []
        sel = self._ev_sel(); tm = self.ds.source.t_min[sel]
        if not len(tm):
            return []
        j = int(np.argmin(abs(tm - t)))
        sel, tm, j = self._same_precursor(self.ds.source, sel, tm, j)
        mz, it = self.ms_spectrum(sel[max(0, j - 1):j + 2])
        return [float(x) for x in mz[np.argsort(it)[::-1][:n]]] if len(mz) else []

    def _has_pda(self):
        """Real PDA spectra (not a placeholder wavelength axis holding detector traces or the TIC)?"""
        return len(self.ds.wl) >= 5 and 'placeholder' not in (getattr(self.ds.source, 'note', '') or '')

    def _uv_peak_near(self, t):
        near = [q for q in self.rows if abs(q['rt'] - t) <= self.lab_tol.value and q.get('sign', 1) > 0]
        return max(near, key=lambda q: abs(q['height'])) if near else None

    def add_to_library(self, q, ms=False):
        nm = self.name_of(q, ms); t = self._uv_time(q, ms)
        uq = self._uv_peak_near(t) if self._has_pda() else None
        wl, spec = clean_apex(self.ds.t, self.ds.wl, self.ds.A, uq) if uq is not None else (None, None)
        ions = self._ms_ions_at(t + (self.ms_delay.value if self.ms_ok else 0.0))
        mz = None
        if ms and q['ch'].startswith('m/z '):                # an EIC peak: its own m/z
            mz = float(q['ch'][4:])
        elif self.ms_ok and ions:
            eic = [v for v in self.eic_values() if any(abs(v - x) <= self.lib_mz.value for x in ions)]
            mz = eic[0] if eic else ions[0]
        e = library.make_entry(nm, uq['rt'] if uq is not None else t, wl, spec, mz,
                               ions[:5], self._ev_polarity(self.ev.value) if self.ms_ok else '',
                               os.path.basename(self.ds.source.path.rstrip('/' + os.sep)))
        library.save(library.add(library.load(), e))
        self._push_names()
        self.msg.value = (f"<span class='pda-meta'>Added {html.escape(nm)} to the compound library"
                          + (f" (λmax {', '.join(f'{x:.0f}' for x in e.get('lmax', []))} nm" if e.get('lmax') else ' (')
                          + (f", m/z {mz:.4g})" if mz is not None else ')') + '</span>')

    def _lib_remove(self):
        v = self.lib_list.value
        if v:
            library.save([e for e in library.load() if e['name'] != v])
            self._push_names()

    def name_from_library(self, quiet=False):
        """Name this run's peaks after the library: PDA peaks by retention time, UV-vis spectrum and m/z; without a PDA
        the MS peaks by retention time and m/z."""
        entries = library.load()
        if not entries:
            if not quiet:
                self.msg.value = "<span class='pda-meta'>The compound library is empty: right click a named peak to add it.</span>"
            return 0
        d = self.ms_delay.value if self.ms_ok else 0.0; cands = []
        if self._has_pda():
            nums = self._peak_numbers()[0]; best = {}
            for q in self.rows:
                if q.get('sign', 1) > 0:
                    n = nums.get(id(q))
                    if n not in best or abs(q['height']) > abs(best[n]['height']):
                        best[n] = q
            for q in sorted(best.values(), key=lambda q: q['rt']):
                wl, spec = clean_apex(self.ds.t, self.ds.wl, self.ds.A, q)
                cands.append(dict(rt=q['rt'], wl=wl, spec=spec, ions=self._ms_ions_at(q['rt'] + d)))
        elif self.ms_ok:
            tic = [r for r in self.ms_res if r['label'] == 'TIC'] or self.ms_res[:1]
            for q in (tic[0]['peaks'] if tic else []):
                cands.append(dict(rt=q['rt'] - d, wl=None, spec=None, ions=self._ms_ions_at(q['rt'])))
        found = library.match(entries, cands, self.lib_rt.value, self.lib_sim.value, self.lib_mz.value)
        user = [n for n in self.names if n['src'] != 'library']
        self.names = list(user); tol = self.lab_tol.value
        for i, e, sc, hit in found:
            t = cands[i]['rt']
            if all(abs(n['rt'] - t) > tol for n in user):
                self.names.append(dict(rt=round(float(t), 4), name=e['name'], src='library',
                                       score=None if sc != sc else round(float(sc), 1), mz=hit))
        self.names.sort(key=lambda n: n['rt'])
        self._names_changed()
        self.msg.value = f"<span class='pda-meta'>Library: {len(found)} peak(s) named, from {len(entries)} compound(s).</span>"
        return len(found)

    def _formula_ion(self):
        txt = (self.fm_txt.value or '').strip() if self.ms_ok else ''
        if not txt:
            return None
        try:
            return formula.ion(txt, self.fm_add.value)
        except (ValueError, KeyError) as ex:
            return str(ex)

    def _formula_eic(self):
        ion = self._formula_ion()
        if isinstance(ion, dict):
            have = self.eic_values()
            if all(abs(v - ion['mz']) > 1e-4 for v in have):
                self.eic_txt.value = ', '.join([mz_text(v) for v in have] + [mz_text(round(ion['mz'], 4))])

    def _draw_formula(self, ax, mz, it, P):
        """The ion of the typed formula: its m/z (and the error against the spectrum) in the MS tab, its isotope pattern
        (hollow markers, scaled to the measured monoisotopic ion) on the mass spectrum."""
        ion = self._formula_ion()
        if ion is None:
            self.fm_info.value = ''; return
        if isinstance(ion, str):
            self.fm_info.value = f"<div class='pda-err'>{html.escape(ion)}</div>"; return
        hr = getattr(self.ds.source, 'mz_grid', 20) > 100
        tol = self.eic_tol.value; meas = ''
        near = (np.abs(mz - ion['mz']) <= tol) if len(mz) else np.zeros(0, bool)
        ref = float(it[near].max()) if near.any() else 0.0
        if len(it) and ref < 0.01 * float(it.max()):        # noise: the ion is not in this spectrum
            ref = 0.0
        if ref > 0:
            c = float(np.sum(mz[near] * it[near]) / np.sum(it[near])) if not hr else float(mz[near][np.argmax(it[near])])
            meas = (f", measured {c:.4f} ({(c - ion['mz']) / ion['mz'] * 1e6:+.1f} ppm)" if hr
                    else f", measured {c:.2f} (Δ {c - ion['mz']:+.2f})")
        sgn = '+' if ion['z'] > 0 else '−'; z = abs(ion['z'])
        iso = ', '.join(f"M+{k} {p:.1f} %" for k, (_m, p) in enumerate(ion['pattern'][1:4], 1))
        self.fm_info.value = (f"<div class='pda-note'>{html.escape(ion['formula'])}<sup>{z if z > 1 else ''}{sgn}</sup>: "
                              f"m/z {ion['mz']:.4f}{meas}" + (f"; isotopes {iso}" if iso else '')
                              + ('' if ref > 0 or not len(mz) else '; not in this spectrum') + '</div>')
        if ax is None or not self.fm_iso.value or ref <= 0:
            return
        xs = np.array([m for m, _p in ion['pattern']]); ys = np.array([p for _m, p in ion['pattern']]) / 100 * ref
        ax.plot(np.repeat(xs, 3), np.column_stack([np.zeros_like(ys), ys, np.full_like(ys, np.nan)]).ravel(),
                color='#D62728', lw=0.8 * P['line'], ls=':', zorder=2.5)
        ax.plot(xs, ys, 'o', ms=4, mfc='none', mec='#D62728', mew=0.9, zorder=2.6, label=f"{ion['formula']} (calc.)")

    # ---- sessions: the file and everything done on it, in one .lcvs file
    def session(self):
        def plain(o):
            if isinstance(o, dict): return {k: plain(v) for k, v in o.items()}
            if isinstance(o, (list, tuple)): return [plain(v) for v in o]
            if isinstance(o, np.generic): return o.item()
            return o
        s = dict(format='diakris-session', version=1, data=os.path.abspath(self.ds.source.path),
                 saved=time.strftime('%Y-%m-%d %H:%M'), settings=self.settings(), manual=[list(m) for m in self.manual],
                 names=self.names, fits=[dict(win=list(f['win']), n=f['n'], shape=f['shape'], n_min=f.get('n_min', 1)) for f in self.fits],
                 pins=list(self.pins), view=list(self.view.value), tsel=self.tsel.value)
        if self.ms_ok:
            s['ms_t'] = self.ms_t.value
        return plain(s)

    def restore(self, s):
        """Put back what session() saved (the settings went in when the viewer was made)."""
        self.manual = [tuple(m) for m in s.get('manual', [])]
        self.names = [dict(n) for n in s.get('names', [])]
        self.fits = [dict(win=tuple(f['win']), n=f['n'] if f['n'] == 'auto' else int(f['n']), shape=f['shape'],
                          n_min=int(f.get('n_min', 1))) for f in s.get('fits', [])]
        self.pins = [float(p) for p in s.get('pins', [])]
        self.refresh()
        if s.get('view'):
            self.set_view(*s['view'], mark_custom=True)
        if s.get('tsel') is not None:
            self.tsel.value = float(min(max(s['tsel'], self.ds.t[0]), self.ds.t[-1]))
        if self.ms_ok and s.get('ms_t') is not None and not self.ms_link.value:
            self.ms_t.value = float(min(max(s['ms_t'], self.ms_t.min), self.ms_t.max))
        self._names_changed()

    def save_session(self, path):
        with open(path, 'w', encoding='utf-8') as fh:
            json.dump(self.session(), fh, indent=1)

    def report(self, path):
        import report
        return report.write(self, path)

    # ---- peak labels: which peaks, and their text
    def _labels_changed(self):
        self.redraw()
        self.table_box.value = self.table_view()

    def _peak_numbers(self):
        """Shared peak numbers in time order, and the MS peaks that have a UV peak. UV peaks of different channels within
        the label tolerance are one peak; an MS peak takes the number of the nearest such peak (after the MS delay)."""
        tol = self.lab_tol.value; d = self.ms_delay.value if self.ms_ok else 0.0
        groups = []                                          # [time, channels, peaks, has UV]
        for q in sorted(self.rows, key=lambda q: q['rt']):
            g = groups[-1] if groups else None
            if g and q['rt'] - g[0] <= tol and q['ch'] not in g[1]:
                g[1].add(q['ch']); g[2].append(q)
            else:
                groups.append([q['rt'], {q['ch']}, [q], True])
        uv = list(groups); matched = set()
        for q in sorted(self.ms_rows, key=lambda q: q['rt']):
            t = q['rt'] - d
            near = [g for g in uv if abs(g[0] - t) <= tol and q['ch'] not in g[1]]
            if near:
                g = min(near, key=lambda g: abs(g[0] - t)); g[1].add(q['ch']); g[2].append(q); matched.add(id(q))
            else:
                groups.append([t, {q['ch']}, [q], False])
        nums = {id(q): n for n, g in enumerate(sorted(groups, key=lambda g: g[0]), 1) for q in g[2]}
        return nums, matched

    def _label_marks(self, marks, panel):
        """The labels drawn on the 'uv' or 'ms' panel, after the label settings. marks: (priority, x, y, colour, below, peak)."""
        if not marks or not self.labels.value or self.lab_where.value not in ('both', panel):
            return []
        nums, matched = self._peak_numbers()
        name = lambda q: self.name_of(q, ms=panel == 'ms')
        named = [m for m in marks if name(m[5])]               # named peaks are always labelled
        marks = [m for m in marks if not name(m[5])]
        if panel == 'ms' and self.lab_match.value:
            marks = [m for m in marks if id(m[5]) in matched]
        if marks and self.lab_min.value > 0:
            top = max(m[0] for m in marks + named)
            marks = [m for m in marks if m[0] >= self.lab_min.value / 100 * top]
        marks = sorted(marks, key=lambda m: -m[0])[:self.lab_max.value or None]
        how = self.lab_text.value

        def text(q):
            nm = name(q)
            if nm:
                return f"{nm} ({q['rt']:.2f})" if how == 'both' else nm
            return (f"{q['rt']:.2f}" if how == 'rt' else str(nums.get(id(q), '')) if how == 'num'
                    else f"{nums.get(id(q), '')} ({q['rt']:.2f})")
        return [(m[0] * 1e6,) + m[1:5] + (text(m[5]),) for m in named] + [m[:5] + (text(m[5]),) for m in marks]
        self.table_box.value = self.table_view()

    # ---- mouse on the chromatograms and the mass spectrum: wheel = zoom, left drag = zoom to a range, right drag = pan,
    #      click = move the cursor, double-click = reset
    _mss_x = None
    _mss_y = None
    _gdrag = None

    def _g_note(self, key, geo=None, lim=None, xl=None):
        d = self.__dict__.setdefault('_gstate', {}).setdefault(key, {})
        if geo is not None: d['geo'] = geo
        if lim is not None: d['lim'] = lim
        if xl is not None: d['xl'] = xl

    def _y_override(self, key, tag, y0, y1):
        o = self.__dict__.setdefault('_ylim', {}).get(key)
        return (o[1], o[2]) if o and o[0] == tag else (y0, y1)

    def _mouse_handlers(self, on):
        mk = lambda key: self._safe(lambda e: self._on_mouse_g(key, e)) if on else None
        self.img_spec.set_mouse_handler(mk('S'))
        self.img_chrom.set_mouse_handler(mk('C'))
        if self.ms_ok:
            self.img_msc.set_mouse_handler(mk('MC')); self.img_mss.set_mouse_handler(mk('MS'))

    def _ptr_g(self, key, e):
        st = self.__dict__.get('_gstate', {}).get(key, {})
        fig = self._plot_of(key)[0]
        bw, bh = e.get('boundingRectWidth'), e.get('boundingRectHeight')
        if not (st.get('geo') and st.get('lim') and bw and bh and 'relativeX' in e):
            return None
        W, H = fig.get_size_inches(); left, bot, axw, axh = st['geo']
        fx = (e['relativeX'] / bw * W - left) / axw
        fy = ((1 - e['relativeY'] / bh) * H - bot) / axh
        if 0 <= fx <= 1 and 0 <= fy <= 1: region = 'axes'
        elif 0 <= fx <= 1 and fy < 0: region = 'x'
        elif 0 <= fy <= 1 and fx < 0: region = 'y'
        else: region = None
        return region, fx, fy

    def _lims_g(self, key):
        if key in ('S', 'MS'):
            sv = self._svs().get(key)
            if sv:
                (x0, x1), (y0, y1) = sv['xt'], sv['yt']
            else:
                (x0, x1), (y0, y1) = self._gstate[key]['xl'], self._gstate[key]['lim']
        else:
            pv = self._pv
            (x0, x1), (y0, y1) = (pv['xt'], pv['yt'][key]) if pv else (self.view.value, self._gstate[key]['lim'])
        return (x0, x1), (y0, y1)

    def _apply_g(self, key, x=None, y=None, now=False):
        if key in ('S', 'MS'):
            return self._sv_move(key, x=x, y=y, now=now)
        if y is not None:
            tag = self.mode.value if key == 'C' else self.ms_norm.value
            self.__dict__.setdefault('_ylim', {})[key] = (tag, y[0], y[1])
        self._pv_move(x, now=now)                                  # stretch the picture now, draw when the mouse rests

    # ---- smooth zoom / pan of the chromatograms
    # The wheel, drags and range selections move a target view; the view shown eases towards it (PV_TAU) and every
    # step is drawn for real, but cheaply: what does not move (titles, legend, axis titles, frame, the %B axis) is kept
    # as a picture, matplotlib redraws only the traces, fills, spans and the cursor over it, and the tick marks, numbers
    # and peak labels - the slow part of a matplotlib redraw - are painted by Qt (qtwidgets overlay) at the positions,
    # with the number format, font and colours matplotlib uses. At most PV_FPS frames a second and only for plots on
    # screen; the full drawing (peak labels laid out again, map) follows once the view has rested for PV_REST_MS.
    _pv = None                         # dict(xs, xt: shown / target time range; ys, yt: same y per plot; mo: frame state)
    PV_TAU = 0.05                      # s: easing time constant (a wheel step is ~95 % there after 0.15 s)
    PV_FPS = 30
    PV_REST_MS = 140

    def _c_ylim(self, v0, v1):
        """Y limits of the PDA chromatogram for the time range v0..v1 (as draw_main sets them)."""
        mode = self.mode.value
        span = max([float(np.ptp(r['y'])) for r in self.res] or [1.0]) or 1.0
        vis = (self.ds.t >= v0) & (self.ds.t <= v1); seen, lab, neg = [], False, False
        for i, r in enumerate(self.res):
            y = r['y']
            s = 1.0 / (float(np.abs(y).max()) or 1.0) if mode == 'normalize' else 1.0
            o = i * 1.1 * span if mode == 'stack' else 0.0
            if self.show_bl.value and np.any(r['bl']):
                seen += [r['y_raw'][vis] * s + o, r['bl'][vis] * s + o]
            seen.append(y[vis] * s + o)
            for q in r['peaks']:
                if v0 <= q['rt'] <= v1:
                    lab = True; neg = neg or q.get('sign', 1) < 0
        for _run, t2, y2 in self._cmp_pda_lines(mode, span):
            seen.append(y2[(t2 >= v0) & (t2 <= v1)])
        lab = lab and self.labels.value
        y0, y1 = nice_ylim(seen, top=0.13 if lab else 0.05, bottom=0.12 if lab and neg else 0.05)
        return self._y_override('C', mode, y0, y1)

    def _mc_ylim(self, v0, v1):
        """Y limits of the MS chromatograms for the time range v0..v1 (as draw_ms_chrom sets them)."""
        norm = self.ms_norm.value; seen, lab = [], False
        cs, _unit = counts_scale(max([float(r['y'].max()) for r in self.ms_res] or [1.0]))
        for r in self.ms_res:
            y = r['y']; s = 1.0 / (float(y.max()) or 1.0) if norm else 1.0 / cs
            vis = (r['t'] >= v0) & (r['t'] <= v1)
            if self.ms_showbl.value and np.any(r['bl']):
                seen += [r['y_raw'][vis] * s, r['bl'][vis] * s]
            seen.append(y[vis] * s)
            lab = lab or any(v0 <= q['rt'] <= v1 for q in r['peaks'])
        for _run, _label, t2, y2 in self._cmp_ms_lines(norm, cs):
            seen.append(y2[(t2 >= v0) & (t2 <= v1)])
        lab = lab and self.labels.value
        y0, y1 = nice_ylim(seen, top=0.15 if lab else 0.05, bottom=0.03)
        return self._y_override('MC', norm, y0, y1)

    def _pv_plots(self):
        return [('C', self.img_chrom, self.figC)] + ([('MC', self.img_msc, self.figMC)] if self.ms_ok else [])

    def _clamp_view(self, a, b):
        t0, t1 = float(self.ds.t[0]), float(self.ds.t[-1])
        width = min(max(b - a, 10 * self.dt), t1 - t0)
        a = min(max(a, t0), t1 - width)
        return a, a + width

    def _pv_move(self, x=None, now=False):
        """New target view x = (a, b) (None: keep it, e.g. only a y zoom changed). now: no easing (drags follow the
        pointer)."""
        plots = self._pv_plots(); st = getattr(self, '_gstate', {}); axes = getattr(self, '_axes', {})
        if any('xl' not in st.get(k, {}) or k not in axes for k, _i, _f in plots):   # nothing drawn yet: draw directly
            if x is not None:
                self.set_view(x[0], x[1], mark_custom=True)
            else:
                self.redraw()
            return
        pv = self._pv
        if pv is None:                                       # start from what the pictures show
            pv = self._pv = dict(xs=st['C']['xl'], xt=st['C']['xl'], ys={k: st[k]['lim'] for k, _i, _f in plots},
                                 t=time.perf_counter(), last=0.0, mo={})
        if x is not None:
            pv['xt'] = self._clamp_view(*x)
        a, b = pv['xt']
        pv['yt'] = {'C': self._c_ylim(a, b), **({'MC': self._mc_ylim(a, b)} if self.ms_ok else {})}
        if now:
            pv['xs'], pv['ys'] = pv['xt'], dict(pv['yt'])
        self._pv_schedule()
        w.call_later('pv-rest', self.PV_REST_MS, self._safe(self._pv_rest))

    def _pv_schedule(self):
        """Next frame as soon as the frame rate allows (repeated calls before then make one frame)."""
        if self._pv is None:
            return
        wait = max(0.0, 1.0 / self.PV_FPS - (time.perf_counter() - self._pv['last']))
        w.call_later('pv-frame', int(1000 * wait), self._safe(self._pv_frame))

    def _pv_frame(self):
        """One frame: ease the shown view towards the target (by the time passed) and draw it."""
        pv = self._pv
        if pv is None:
            return
        now = time.perf_counter()
        k = 1.0 - float(np.exp(-min(now - pv['t'], 0.1) / self.PV_TAU))
        pv['t'] = pv['last'] = now

        def ease(s, t, span):
            nxt = tuple(a + (b - a) * k for a, b in zip(s, t))
            return (t, True) if max(abs(a - b) for a, b in zip(nxt, t)) < 0.002 * span else (nxt, False)
        pv['xs'], done = ease(pv['xs'], pv['xt'], pv['xt'][1] - pv['xt'][0])
        for key in pv['yt']:
            pv['ys'][key], ok = ease(pv['ys'][key], pv['yt'][key], (pv['yt'][key][1] - pv['yt'][key][0]) or 1.0)
            done = done and ok
        for key, img, fig in self._pv_plots():
            if img.on_screen():                              # a plot scrolled away is drawn when the view rests
                self._mo_frame(key, img, fig, pv['xs'], pv['ys'][key])
        if not done:
            w.call_later('pv-frame', int(1000 / self.PV_FPS), self._safe(self._pv_frame))

    def _mo_begin(self, key, fig, ax, ax2, img):
        """Frame state of one plot: what moves (drawn by matplotlib each frame), the peak labels (painted by Qt), the
        picture of everything else, and how the axis ticks and numbers look. The frames are drawn at the plot's size on
        screen (fewer pixels than the full drawing, and nothing to scale when shown); _pv_cancel puts the dpi back."""
        from matplotlib.text import Annotation
        dyn, labels = [], []
        for a in sorted([x for x in (ax, ax2) if x is not None], key=lambda x: x.get_zorder()):
            for art in sorted(list(a.lines) + list(a.collections) + list(a.patches) + list(a.texts),
                              key=lambda x: x.get_zorder()):           # text labels by Qt; arrows stay matplotlib's
                is_label = isinstance(art, Annotation) and art.arrow_patch is None and art.get_text()
                (labels if is_label else dyn).append(art)
        moving = dyn + labels + [ax.xaxis, ax.yaxis]
        was = [(a, a.get_animated()) for a in moving]
        style = self._axis_style(fig, ax)                    # read from the full drawing, before hiding the axes
        q = img.qw
        if q is not None and q.width() > 20:
            dpi = q.width() * q.devicePixelRatioF() / fig.get_size_inches()[0]
            if abs(dpi - fig.dpi) > 0.5:
                k = dpi / fig.dpi                            # all of the style is in pixels: scale it along
                for d in style.values():
                    for f in ('len', 'width', 'gwidth', 'gap'):
                        d[f] *= k
                    if d['minor']:
                        d['minor'] = {f: v * k for f, v in d['minor'].items()}
                    d['font'] = (d['font'][0], d['font'][1], d['font'][2] * k)
                fig.set_dpi(dpi)
        for a in moving:
            a.set_animated(True)
        fig.canvas.draw()
        for lab in (ax.xaxis.label, ax.yaxis.label):         # the axis titles stay put: into the kept picture
            if lab.get_visible() and lab.get_text():
                fig.draw_artist(lab)
        return dict(ax=ax, fig=fig, dyn=dyn, labels=labels, bg=fig.canvas.copy_from_bbox(fig.bbox), was=was, style=style)

    @staticmethod
    def _axis_style(fig, ax):
        """Tick marks and numbers of ax as matplotlib drew them, in picture pixels (for painting them while zooming)."""
        from matplotlib.ticker import NullLocator
        r = fig.canvas.get_renderer(); px = lambda pt: pt * fig.dpi / 72.0; abb = ax.get_window_extent(r)
        out = {}
        for name, axis in (('x', ax.xaxis), ('y', ax.yaxis)):
            t = axis.get_major_ticks()[0]; ln = t.tick1line
            d = dict(dir=getattr(t, '_tickdir', STYLE['tick_dir']), len=px(ln.get_markersize()),
                     width=px(ln.get_markeredgewidth()), color=mcolors.to_hex(ln.get_markeredgecolor()),
                     both=t.tick2line.get_visible(), grid=t.gridline.get_visible(),
                     gcolor=mcolors.to_hex(t.gridline.get_color()), gwidth=px(t.gridline.get_linewidth()), minor=None)
            if not isinstance(axis.get_minor_locator(), NullLocator) and axis.get_minor_ticks():
                m = axis.get_minor_ticks()[0].tick1line
                d['minor'] = dict(len=px(m.get_markersize()), width=px(m.get_markeredgewidth()))
            labs = [l for l in axis.get_ticklabels() if l.get_visible() and l.get_text()]
            lab = labs[0] if labs else t.label1
            if labs:
                boxes = [l.get_window_extent(r) for l in labs]
                d['gap'] = abb.y0 - max(b.y1 for b in boxes) if name == 'x' else abb.x0 - max(b.x1 for b in boxes)
            else:
                d['gap'] = px(t.get_pad()) + (d['len'] if d['dir'] != 'in' else 0)
            d['font'] = (mcolors.to_hex(lab.get_color()), lab.get_fontname(), px(lab.get_fontsize()))
            out[name] = d
        return out

    def _mo_frame(self, key, img, fig, x, y, store=None):
        store = self._pv['mo'] if store is None else store; ax, ax2 = self._axes[key]
        m = store.get(key)
        if m is None or m['ax'] is not ax:                   # first frame (or the plot was drawn anew meanwhile)
            m = store[key] = self._mo_begin(key, fig, ax, ax2, img)
        ax.set_xlim(*x); ax.set_ylim(*y)
        if key == 'S':                                       # the wavelength ticks follow draw_spec's spacing rule
            major = next((v for v in (10, 20, 50, 100, 200) if (x[1] - x[0]) / v <= 7), 200)
            ax.xaxis.set_major_locator(MultipleLocator(major))
            if STYLE['minor']:
                ax.xaxis.set_minor_locator(MultipleLocator(major / 2))
        ent = getattr(self, '_gcurs', {}).get(key)
        if ent:                                              # the %B guide reaches the right edge of the new range
            arts, (line, dot, txt, _v0, _v1) = ent
            self._gcurs = dict(self._gcurs, **{key: (arts, (line, dot, txt, x[0], x[1]))})
            self._gcur_update(self.tsel.value if key == 'C' else self.ms_t.value, key)
        fig.canvas.restore_region(m['bg'])
        for a in m['dyn']:
            if a.get_visible():
                fig.draw_artist(a)
        ov = self._mo_overlay(m, fig, ax)
        for k, v in self._band_items(key).items():
            ov[k] = ov.get(k, []) + v
        img.frame(to_png(fig), ov)

    def _mo_overlay(self, m, fig, ax):
        """Tick marks, numbers and peak labels for the current limits of ax (picture pixels, y down)."""
        H = fig.bbox.height; T = ax.transData; bb = ax.bbox
        L, R, top, bot = bb.x0, bb.x1, H - bb.y1, H - bb.y0
        lines, texts = [], []
        sx, sy = m['style']['x'], m['style']['y']

        def marks(st, ln, w_, pos, horizontal_axis):
            inn = ln if st['dir'] in ('in', 'inout') else 0.0
            out = ln if st['dir'] in ('out', 'inout') else 0.0
            if st['dir'] == 'inout':
                inn = out = ln / 2
            for v in pos:
                if horizontal_axis:                          # time ticks: bottom (and top)
                    lines.append((v, bot + out, v, bot - inn, w_, st['color']))
                    if st['both']:
                        lines.append((v, top - out, v, top + inn, w_, st['color']))
                else:                                        # y ticks: left (and right)
                    lines.append((L - out, v, L + inn, v, w_, st['color']))
                    if st['both']:
                        lines.append((R + out, v, R - inn, v, w_, st['color']))
        (x0, x1), (y0, y1) = sorted(ax.get_xlim()), sorted(ax.get_ylim())
        inside = lambda locs, lo, hi: [v for v in locs if lo - 1e-9 * abs(hi - lo) <= v <= hi + 1e-9 * abs(hi - lo)]
        xl = inside(ax.xaxis.get_majorticklocs(), x0, x1); yl = inside(ax.yaxis.get_majorticklocs(), y0, y1)
        xs = [T.transform((v, y0))[0] for v in xl]; ys = [H - T.transform((x0, v))[1] for v in yl]
        if sx['grid']:
            lines += [(v, top, v, bot, sx['gwidth'], sx['gcolor']) for v in xs]
        if sy['grid']:
            lines += [(L, v, R, v, sy['gwidth'], sy['gcolor']) for v in ys]
        marks(sx, sx['len'], sx['width'], xs, True); marks(sy, sy['len'], sy['width'], ys, False)
        if sx['minor']:
            pos = [T.transform((v, y0))[0] for v in inside(ax.xaxis.get_minorticklocs(), x0, x1)]
            marks(sx, sx['minor']['len'], sx['minor']['width'], pos, True)
        if sy['minor']:
            pos = [H - T.transform((x0, v))[1] for v in inside(ax.yaxis.get_minorticklocs(), y0, y1)]
            marks(sy, sy['minor']['len'], sy['minor']['width'], pos, False)
        col, fam, size = sx['font']
        for v, txt in zip(xs, ax.xaxis.major.formatter.format_ticks(xl)):
            texts.append((v, bot + sx['gap'], txt, col, fam, size, 'center', 'top'))
        col, fam, size = sy['font']
        for v, txt in zip(ys, ax.yaxis.major.formatter.format_ticks(yl)):
            texts.append((L - sy['gap'], v, txt, col, fam, size, 'right', 'center'))
        k = fig.dpi / 72.0
        for ann in m['labels']:                              # peak labels (laid out again by the full drawing)
            px_, py_ = ann.xy
            if not (x0 <= px_ <= x1 and y0 <= py_ <= y1) or not ann.get_visible():
                continue
            dx, dy = ann.xyann if isinstance(ann.xyann, tuple) else (0, 0)
            sxp, syp = T.transform((px_, py_))
            texts.append((sxp + dx * k, H - syp - dy * k, ann.get_text(), mcolors.to_hex(ann.get_color()), ann.get_fontname(),
                          ann.get_fontsize() * k, ann.get_ha(), ann.get_va()))
        return dict(lines=lines, texts=texts)

    def _pv_rest(self):
        """The view has rested: draw it for real (once), then the map and the export preview a moment later."""
        pv = self._pv
        if pv is None:
            return
        if pv['xs'] != pv['xt'] or pv['ys'] != pv['yt']:     # still easing in: wait for the last frame
            w.call_later('pv-rest', 30, self._safe(self._pv_rest))
            return
        a, b = pv['xt']
        whole = a <= float(self.ds.t[0]) + 1e-9 and b >= float(self.ds.t[-1]) - 1e-9
        self.set_view(a, b, mark_custom=not whole, draw=False)   # moves the view slider (and ends the frames)
        if whole:
            self._vlock = True; self.zoom.value = 0.0; self._vlock = False     # 'whole run' in the zoom list
        self._fast = False
        self.draw_main()
        if self.ms_ok:
            self.draw_ms_chrom()
        w.call_later('settle', 150, self._safe(self._after_view))

    def _after_view(self):
        self.draw_heat(); self._export_preview()

    def _pv_cancel(self):
        pv, self._pv = self._pv, None
        if pv is not None:
            for m in pv['mo'].values():
                for a, was in m['was']:
                    a.set_animated(was)
                if m['fig'].dpi != self.dpi:                 # frames were drawn at screen size: back to the full one
                    m['fig'].set_dpi(self.dpi)
            for key, img, _f in self._pv_plots():
                if key in pv['mo']:
                    img.overlay(None)

    # ---- zoom / pan of the UV-vis ('S') and mass ('MS') spectra: each has its own range; frames as for the chromatograms
    def _svs(self):
        return self.__dict__.setdefault('_sv', {})

    def _sv_yfixed(self, key):
        sv = self._svs().get(key)
        if sv is not None:
            return sv['yfix'] is not None
        return (self.sp_ylim if key == 'S' else self._mss_y) is not None

    def _sv_full(self, key):
        if key == 'S':
            return self._xfull()
        mz = self._ms_auto[0]
        return float(mz.min()) - 10, float(mz.max()) + 10

    def _sv_clamp(self, key, a, b):
        a, b = sorted((float(a), float(b)))
        if key == 'S':                                       # as set_axes: at least 5 nm, inside the detector range
            lo, hi = float(self.ds.wl[0]), float(self.ds.wl[-1])
            if b - a < 5.0:
                m = (a + b) / 2; a, b = m - 2.5, m + 2.5
            if a < lo: a, b = lo, min(lo + (b - a), hi)
            if b > hi: a, b = max(hi - (b - a), lo), hi
            return a, b
        lo, hi = self._ms_mzrange                            # as before: at least 2 m/z, a little beyond the ions
        wd = max(b - a, 2.0); a = min(max(a, lo - 20), hi + 20 - wd)
        return a, a + wd

    def _sv_auto_y(self, key, x0, x1):
        """Automatic y range of a spectrum over x0..x1 (as its drawing makes it)."""
        if key == 'S':
            A = self._sp_auto
            seen = [v[(g >= x0) & (g <= x1)] for g, v in A['series']] + [np.zeros(1)]
            return nice_ylim(seen, top=0.2 if A['up'] else 0.05, bottom=0.2 if A['down'] else 0.03)
        mz, it = self._ms_auto
        return 0.0, self._ms_top(mz, it, x0, x1, True) * 1.15

    def _ms_top(self, mz, it, x0, x1, visible):
        """Tallest stem of the mass spectrum (with the comparison runs, stacked or not), in x0..x1 when `visible`."""
        tops = []
        for m, y in [(mz, it)] + list(getattr(self, '_ms_cmp', [])):
            sel = y[(m >= x0) & (m <= x1)] if visible else y
            if len(sel):
                tops.append(float(sel.max()))
        return max(tops) if tops else float(it.max())

    def _sv_move(self, key, x=None, y=None, now=False, auto=False, reset=False):
        st = self._gstate.get(key, {})
        if 'xl' not in st or key not in getattr(self, '_axes', {}):          # not drawn yet: apply directly
            return self._sv_commit(key, self._sv_clamp(key, *x) if x is not None else None, y, auto, reset)
        svs = self._svs(); sv = svs.get(key)
        if sv is None:
            sv = svs[key] = dict(xs=st['xl'], xt=st['xl'], ys=st['lim'], t=time.perf_counter(), last=0.0, mo={},
                                 yfix=self.sp_ylim if key == 'S' else self._mss_y, reset=False)
        if x is not None:
            sv['xt'] = self._sv_clamp(key, *x)
        if y is not None:
            sv['yfix'] = tuple(sorted(y))
        if auto:
            sv['yfix'] = None
        sv['reset'] = reset
        sv['yt'] = sv['yfix'] or self._sv_auto_y(key, *sv['xt'])
        if now:
            sv['xs'], sv['ys'] = sv['xt'], sv['yt']
        self._sv_schedule(key)
        w.call_later('sv-rest-' + key, self.PV_REST_MS, self._safe(lambda: self._sv_rest(key)))

    def _sv_schedule(self, key):
        sv = self._svs().get(key)
        if sv is None:
            return
        wait = max(0.0, 1.0 / self.PV_FPS - (time.perf_counter() - sv['last']))
        w.call_later('sv-frame-' + key, int(1000 * wait), self._safe(lambda: self._sv_frame(key)))

    def _sv_frame(self, key):
        sv = self._svs().get(key)
        if sv is None:
            return
        now = time.perf_counter()
        k = 1.0 - float(np.exp(-min(now - sv['t'], 0.1) / self.PV_TAU))
        sv['t'] = sv['last'] = now
        done = True
        for a, b in (('xs', 'xt'), ('ys', 'yt')):
            span = (sv[b][1] - sv[b][0]) or 1.0
            nxt = tuple(p + (q - p) * k for p, q in zip(sv[a], sv[b]))
            if max(abs(p - q) for p, q in zip(nxt, sv[b])) < 0.002 * span:
                nxt = sv[b]
            else:
                done = False
            sv[a] = nxt
        fig, img = self._plot_of(key)
        if img.on_screen():
            self._mo_frame(key, img, fig, sv['xs'], sv['ys'], sv['mo'])
        if not done:
            w.call_later('sv-frame-' + key, int(1000 / self.PV_FPS), self._safe(lambda: self._sv_frame(key)))

    def _sv_rest(self, key):
        sv = self._svs().get(key)
        if sv is None:
            return
        if sv['xs'] != sv['xt'] or sv['ys'] != sv['yt']:
            w.call_later('sv-rest-' + key, 30, self._safe(lambda: self._sv_rest(key)))
            return
        self._sv_commit(key, sv['xt'], sv['yfix'], sv['yfix'] is None, sv['reset'])

    def _sv_end(self, key):
        sv = self._svs().pop(key, None)
        if sv is not None:
            for m in sv['mo'].values():
                for a, was in m['was']:
                    a.set_animated(was)
                if m['fig'].dpi != self.dpi:
                    m['fig'].set_dpi(self.dpi)
            if sv['mo']:
                self._plot_of(key)[1].overlay(None)

    def _sv_commit(self, key, x, y, auto, reset):
        """Make the range the spectrum's own and draw it in full."""
        self._sv_end(key)
        if key == 'S':
            self.set_axes(x=x, y=None if auto else y, auto=auto)
        else:
            self._mss_x = None if reset else x                # reset: follow each spectrum's ions again
            self._mss_y = None if auto else (tuple(y) if y is not None else self._mss_y)
            self.draw_ms_spec()

    def reset_zoom(self):
        """Every plot back to its whole range with automatic y (key F), eased like a wheel zoom."""
        self.__dict__.setdefault('_ylim', {}).clear()
        self._pv_move((float(self.ds.t[0]), float(self.ds.t[-1])))
        for key in ('S', 'MS'):
            if key in self._gstate and 'xl' in self._gstate[key]:
                self._reset_g(key)

    def _reset_g(self, key):
        if key in ('S', 'MS'):
            return self._sv_move(key, x=self._sv_full(key), auto=True, reset=True)
        self.__dict__.setdefault('_ylim', {}).clear()
        self._vlock = True; self.zoom.value = 0.0; self._vlock = False
        self.set_view(float(self.ds.t[0]), float(self.ds.t[-1]))

    def _on_mouse_g(self, key, e):
        """Mouse on the chromatograms ('C', 'MC') and the mass spectrum ('MS'): wheel = zoom around the pointer (ctrl, or
        over the y numbers: y), left drag = select a range to zoom into, right / middle drag = pan, click = move the
        cursor, double-click = reset."""
        typ = e.get('type')
        if typ in ('mouseup', 'mouseleave'):
            d, self._gdrag = self._gdrag, None
            if d and d.get('band'):
                self._band_clear(key)
                if typ == 'mouseup':
                    a, b = sorted((d['xp'], d['xb']))
                    if b > a:
                        self._apply_g(key, x=(a, b))
                return
            if (typ == 'mouseup' and d and not d['moved'] and d['button'] == 'left' and key in ('C', 'MC')
                    and d['region'] == 'axes'):
                if key == 'C':
                    self.tsel.value = float(self.ds.t[int(np.argmin(abs(self.ds.t - d['xp'])))])
                else:
                    self.ms_t.value = float(min(max(d['xp'], self.ms_t.min), self.ms_t.max))
            return
        p = self._ptr_g(key, e)
        if p is None or p[0] is None:
            return
        region, fx, fy = p
        (x0, x1), (y0, y1) = self._lims_g(key)
        xp, yp = x0 + min(max(fx, 0), 1) * (x1 - x0), y0 + min(max(fy, 0), 1) * (y1 - y0)
        if typ == 'dblclick':
            self._reset_g(key)
        elif typ == 'wheel':
            if 'notches' in e:                                      # wheel up = zoom in; touchpads send fractions
                f = 1.25 ** -float(e['notches'])
            else:
                f = (0.8 if e.get('deltaY', 0) < 0 else 1.25) ** max(int(e.get('steps', 1)), 1)
            zx = region in ('axes', 'x') and not (region == 'axes' and e.get('ctrlKey'))
            zy = region == 'y' or (region == 'axes' and bool(e.get('ctrlKey')))
            self._apply_g(key, x=(xp - (xp - x0) * f, xp + (x1 - xp) * f) if zx else None,
                          y=(yp - (yp - y0) * f, yp + (y1 - yp) * f) if zy else None)
        elif typ == 'mousedown':
            self._gdrag = dict(region=region, fx=min(max(fx, 0), 1), fy=fy, xl=(x0, x1), yl=(y0, y1), xp=xp, moved=False,
                               px=e.get('relativeX', 0), py=e.get('relativeY', 0), button=e.get('button', 'left'))
        elif typ == 'mousemove' and self._gdrag:
            d = self._gdrag
            if not d['moved'] and abs(e.get('relativeX', 0) - d['px']) + abs(e.get('relativeY', 0) - d['py']) < 5:
                return
            d['moved'] = True
            a, b = d['xl']; c, g = d['yl']
            if d['button'] == 'left' and d['region'] in ('axes', 'x'):     # select a range: the band follows the pointer
                d['band'] = True; d['fb'] = min(max(fx, 0), 1); d['xb'] = a + d['fb'] * (b - a)
                self._band_show(key)
                return
            dx, dy = fx - d['fx'], fy - d['fy']
            pan_y = self._sv_yfixed(key) if key in ('S', 'MS') else (self.__dict__.get('_ylim', {}).get(key) is not None)
            self._apply_g(key, now=True, x=(a - dx * (b - a), b - dx * (b - a)) if d['region'] in ('axes', 'x') else None,
                          y=(c - dy * (g - c), g - dy * (g - c)) if (pan_y and d['region'] in ('axes', 'y')) else None)

    # ---- range selection band (left drag)
    def _plot_of(self, key):
        return {'C': (self.figC, self.img_chrom), 'S': (self.figS, self.img_spec),
                'MC': (getattr(self, 'figMC', None), getattr(self, 'img_msc', None)),
                'MS': (getattr(self, 'figMS', None), getattr(self, 'img_mss', None))}[key]

    def _band_items(self, key):
        """Overlay items (picture pixels) of the range being selected on plot `key`, or {}."""
        d = self._gdrag
        if not d or not d.get('band'):
            return {}
        fig, _img = self._plot_of(key)
        left, bot, axw, axh = self._gstate[key]['geo']; W, H = fig.get_size_inches()
        sx, sy = fig.bbox.width / W, fig.bbox.height / H                  # inches -> picture pixels
        f0, f1 = sorted((d['fx'], d['fb']))
        x0, x1, top, h = (left + f0 * axw) * sx, (left + f1 * axw) * sx, (H - bot - axh) * sy, axh * sy
        a, b = sorted((d['xp'], d['xb']))
        text = {'MS': f'm/z {a:.1f} – {b:.1f}', 'S': f'{a:.0f} – {b:.0f} nm'}.get(key, f'{a:.2f} – {b:.2f} min')
        fs = STYLE['font_size'] * fig.dpi / 72
        return dict(rects=[(x0, top, x1 - x0, h, ACCENT, 0.16, ACCENT)],
                    texts=[((x0 + x1) / 2, top + 0.4 * fs, text, theme.T['fig_fg'], STYLE['font'], fs, 'center', 'top')])

    def _band_show(self, key):
        if self._pv is not None and key in self._pv['mo']:   # zooming: the next frame shows the band too
            return self._pv_schedule()
        sv = self._svs().get(key)
        if sv is not None and sv['mo']:
            return self._sv_schedule(key)
        self._plot_of(key)[1].overlay(self._band_items(key))

    def _band_clear(self, key):
        if self._pv is not None and key in self._pv['mo']:
            return self._pv_schedule()
        sv = self._svs().get(key)
        if sv is not None and sv['mo']:
            return self._sv_schedule(key)
        self._plot_of(key)[1].overlay(None)

    def add_manual(self):
        a, b = self.mwin.value
        if b > a: self.manual.append((float(a), float(b))); self.refresh()

    # -------------------------------------------------------------------- drawing
    def redraw(self):
        if getattr(self, '_fast', False):                    # being dragged / zoomed: traces only, the rest follows when it settles
            self.draw_main(); self.draw_ms_chrom()
            w.call_later('settle', 200, self._safe(self._settle))
            return
        self.draw_main(); self.draw_heat(); self.draw_ms_chrom(); self._export_preview()

    def _settle(self):
        self._fast = False
        self.redraw()

    def blit(self, key, fig, lines, img, tt=None):
        tt = self.tsel.value if tt is None else tt
        for ln in lines: ln.set_xdata([tt, tt])
        if self._pv is not None and key in ('C', 'MC'):     # zooming: the next frame draws the cursor
            return
        extra = self._gcur_update(tt, key) if key in ('C', 'MC') else []
        fig.canvas.restore_region(self.bg[key])
        for ln in lines: fig.draw_artist(ln)
        for a in extra: fig.draw_artist(a)
        img.value = to_png(fig)

    def blit_all(self):
        self.blit('C', self.figC, [self.cur_c], self.img_chrom)
        self.blit('H', self.figH, [self.cur_h], self.img_heat)
        if self.ms_ok and self.ms_link.value:
            self.blit('MC', self.figMC, [self.cur_ms], self.img_msc, self.ms_t.value)

    @styled
    def draw_main(self):
        f = self._target('C', self.figC); f.clear(); axw = self._time_axw(False)
        ax = place(f, M_LEFT, M_BOT, axw, AX_H)
        self._g_note('C', geo=(M_LEFT, M_BOT, axw, AX_H))
        ax.set_autoscale_on(False)
        v0, v1 = self.view.value; vis = (self.ds.t >= v0) & (self.ds.t <= v1)
        mode = self.mode.value; LW, FA = STYLE['line_scale'], STYLE['fill_alpha']
        span = max([float(np.ptp(r['y'])) for r in self.res] or [1.0]) or 1.0
        seen, marks = [], []; _pk = {}; fast = getattr(self, '_fast', False)
        for i, r in enumerate(self.res):
            y = r['y']; col = self.color(r['channel'])
            s = 1.0 / (float(np.abs(y).max()) or 1.0) if mode == 'normalize' else 1.0
            o = i * 1.1 * span if mode == 'stack' else 0.0
            if self.show_bl.value and np.any(r['bl']):
                ax.plot(self.ds.t, r['y_raw'] * s + o, color=col, lw=0.6 * LW, alpha=0.35)
                ax.plot(self.ds.t, r['bl'] * s + o, color='0.45', lw=0.9 * LW, ls='-.')
                seen += [r['y_raw'][vis] * s + o, r['bl'][vis] * s + o]
            ax.plot(self.ds.t, y * s + o, color=col, lw=0.9 * LW, label=r['label'])
            seen.append(y[vis] * s + o)
            pk = _pk.setdefault(i, ([], [], [], []))
            for k, q in enumerate(r['peaks']):
                yq, bq = q['ys'] * s + o, q['base'] * s + o; pc = peak_color(k, col)
                pk[0].append(pc)
                pk[1].append(np.column_stack([np.r_[q['ts'], q['ts'][::-1]], np.r_[yq, bq[::-1]]]))
                pk[2].append(np.column_stack([q['ts'], bq])); pk[3].append('--' if q['src'] == 'auto' else ':')
                if v0 <= q['rt'] <= v1:
                    neg = q.get('sign', 1) < 0
                    marks.append((abs(q['height']) * s, q['rt'], (q['ys'].min() if neg else q['ys'].max()) * s + o, pc, neg, q))
        if not fast:
            for cols_, polys, segs, lss in _pk.values():
                if polys:
                    ax.add_collection(PolyCollection(polys, facecolors=cols_, alpha=FA, linewidths=0))
                    ax.add_collection(LineCollection(segs, colors=cols_, linewidths=0.8 * LW, linestyles=lss))
        for run, t2, y2 in self._cmp_pda_lines(mode, span):    # other runs, at the live channel
            ax.plot(t2, y2, color=run['color'], ls=run['ls'], lw=run['lw'] * LW, label=run['name'], zorder=1.9)
        marks = self._label_marks(marks, 'uv'); lab = bool(marks)
        y0, y1 = self._c_ylim(v0, v1)
        ax.set_xlim(v0, v1); ax.set_ylim(y0, y1)
        self._g_note('C', lim=(y0, y1), xl=(v0, v1))
        w0, w1 = self.win.value                              # shade what the detection window leaves out
        for a, b in ((self.ds.t[0], w0), (w1, self.ds.t[-1])):
            if b > a: ax.axvspan(a, b, color='0.5', alpha=0.08, lw=0)
        if self.tabs.selected_index == self.MANUAL_TAB:      # pending manual window
            a, b = self.mwin.value
            ax.axvspan(a, b, color=ACCENT, alpha=0.10, lw=0)
            for x in (a, b): ax.axvline(x, color=ACCENT, lw=0.8, ls=':')
        if lab and not fast:
            label_peaks(ax, marks, v0, v1, y0, y1, axw, AX_H, lift=self.lab_lift.value)
        if not fast: minor_ticks(ax)
        draw_fractions(ax, v0, v1, self.ds.fractions, False)
        ax2 = draw_gradient(ax, v0, v1, self.ds.grad, False)
        self._make_gcur(ax2, v0, v1, 'C')
        ax.set_xlabel('Time (min)')
        ax.set_ylabel({'overlay': y_unit(self.ds.source), 'normalize': y_norm(self.ds.source),
                       'stack': 'Absorbance (mAU, stacked)'}[mode])
        if self.res:
            legend(ax, loc='lower right', bbox_to_anchor=(1.0, 1.0), ncol=min(len(self.res) + len(self._cmp_pda_traces()), 3),
                   borderaxespad=0.15, handlelength=1.6, columnspacing=1.2)
        panel_label(f, self.ds.source.name)
        if self._compose:                                    # combined figure: a plain (drawn) cursor and %B guide
            ax.axvline(self.tsel.value, color=ACCENT, lw=1.3)
            for a in self._gcur_update(self.tsel.value, 'C'):
                a.set_animated(False)
            return
        self.cur_c = ax.axvline(self.tsel.value, color=ACCENT, lw=1.3, animated=True)
        f.canvas.draw(); self.bg['C'] = f.canvas.copy_from_bbox(f.bbox)
        self._axes = dict(getattr(self, '_axes', {}), C=(ax, ax2))      # a new dict: see combined_figure
        self.blit('C', f, [self.cur_c], self.img_chrom)

    def spectrum_at(self, tt):
        j = int(np.argmin(abs(self.ds.t - tt))); n = self.sp_avg.value
        lo, hi = max(0, j - n), min(len(self.ds.t), j + n + 1)
        return j, hi - lo, self.ds.A[lo:hi].astype(float).mean(axis=0)

    def processed_spectrum(self, tt):
        """Spectrum as displayed: averaged, optionally background-subtracted, lamp lines masked, smoothed."""
        j, n, u = self.spectrum_at(tt); jb = None
        if self.sp_bg.value:
            jb, _, ub = self.spectrum_at(self.sp_bgt.value); u = u - ub
        bw_ = self.sp_bw.value
        g, v = clean_spectrum(self.ds.wl, u, bw_, self.sp_mask.value, 1.0 if bw_ else None)
        return j, n, jb, u, g, v

    @staticmethod
    def _fit(fig, G):
        if not hasattr(fig, 'set_size_inches'):               # a panel of the combined figure: sized by its grid
            return
        if tuple(fig.get_size_inches()) != (G['W'], G['H']):
            fig.set_size_inches(G['W'], G['H'])

    @styled_as('spec')
    def draw_spec(self):
        f = self._target('S', self.figS); G = panel_geom('spec'); P = panel_style('spec'); self._fit(f, G); f.clear()
        ax = place(f, G['left'], G['bot'], G['axw'], G['axh'])
        ax.set_autoscale_on(False)
        norm = self.sp_norm.value; LW = STYLE['line_scale']
        x0, x1 = self.sp_xlim
        def scale(g, v):
            m = (g >= 220) & (g <= 700)
            return 1.0 / (float(np.abs(v[m]).max()) or 1.0) if norm and m.any() else 1.0
        for r in self.res:                                   # channel bands underneath
            c = r['channel']; col = self.color(c); live = c['label'].endswith('[live]')
            ax.axvspan(c['center'] - c['bw'] / 2, c['center'] + c['bw'] / 2, color='0.25' if live else col,
                       alpha=0.18 if live else 0.22, lw=0, zorder=0)
            if c.get('ref') is not None:
                rb = c['ref_bw'] or c['bw']
                ax.axvspan(c['ref'] - rb / 2, c['ref'] + rb / 2, facecolor='none', edgecolor='0.6', hatch='////', lw=0, zorder=0)
        seen = []
        jc = int(np.argmin(abs(self.ds.t - self.tsel.value)))
        for k, tp in enumerate(self.pins):
            if int(np.argmin(abs(self.ds.t - tp))) == jc:
                continue                                     # pinned spectrum is the cursor spectrum
            jp, _, _, _, gp, vp = self.processed_spectrum(tp); sp = scale(gp, vp)
            ax.plot(gp, vp * sp, color=PIN_COLORS[k % len(PIN_COLORS)], lw=P['pin_line'], label=f'{self.ds.t[jp]:.2f} min', zorder=2)
            seen.append((vp * sp)[(gp >= x0) & (gp <= x1)])
        j, n, jb, u, g, v = self.processed_spectrum(self.tsel.value); sc = scale(g, v)
        if self.sp_bw.value or self.sp_mask.value:
            raw_lw = 0.375 * P['line'] if 'line' in STYLE['spec'] else 0.6 * LW
            ax.plot(self.ds.wl, u * sc, color=P['raw_color'], lw=raw_lw, zorder=1)
        ax.plot(g, v * sc, color=P['color'], lw=P['line'], label=f'{self.ds.t[j]:.2f} min (cursor)', zorder=3)
        seen.append((v * sc)[(g >= x0) & (g <= x1)])
        cmp_series = []                                      # comparison runs, overlaid or stacked
        cmp = self._cmp_spec_lines(scale)
        step = 1.1 * max([float(np.ptp(v * sc))] + [float(np.ptp(vc)) for _r, _g, vc, _t in cmp] + [1e-12])
        for k, (run, gc, vc, tc) in enumerate(cmp):
            o = (k + 1) * step if CMP_OPTS['mode'] == 'stack' else 0.0
            ax.plot(gc, vc + o, color=run['color'], ls=run['ls'], lw=P['line'] * 0.8 * run['lw'],
                    label=f"{run['name']} ({tc:.2f} min)", zorder=2.5)
            seen.append((vc + o)[(gc >= x0) & (gc <= x1)]); cmp_series.append((gc, vc + o))
        nref = self._draw_refs(ax, g, v, sc, x0, x1, seen)
        maxima, minima = band_extrema(g, v)
        minima = minima if jb is not None else []          # negative bands only mean something in difference spectra
        self._lmax = max(maxima, key=lambda p: p[1])[0] if maxima else None
        if not STYLE['bands']:                               # λmax is still found for 'Use λmax for channel'
            maxima, minima = [], []
        for x, y in maxima:
            mark_band(ax, x, y * sc, f'{x:.0f} nm', up=True, fs=P['annot_size'], color=P['label_color'])
        for x, y in minima:
            mark_band(ax, x, y * sc, f'{x:.0f} nm', up=False, fs=P['annot_size'], color=P['label_color'])
        up, down = bool(maxima), bool(minima)
        y0, y1 = nice_ylim(seen + [np.zeros(1)], top=0.2 if up else 0.05, bottom=0.2 if down else 0.03)
        if self.sp_ylim is not None:
            y0, y1 = self.sp_ylim
        ax.set_xlim(x0, x1); ax.set_ylim(y0, y1)
        self._sp_cur = (x0, x1, y0, y1)
        if y0 < 0:
            ax.axhline(0, color='0.6', lw=0.6, zorder=0)
        major = next((m for m in (10, 20, 50, 100, 200) if (x1 - x0) / m <= 7), 200)
        ax.xaxis.set_major_locator(MultipleLocator(major))
        if STYLE['minor']: ax.xaxis.set_minor_locator(MultipleLocator(major / 2))
        minor_ticks(ax, x=False)
        ax.set_xlabel('Wavelength (nm)')
        yu = y_unit(self.ds.source)
        ax.set_ylabel(y_norm(self.ds.source) if norm else ('Δ' + yu if jb is not None else yu))
        if self.pins or nref or cmp:
            legend(ax, fontsize=P['legend_size'], loc='upper right', handlelength=1.4, borderaxespad=0.6)
        title = f'{self.ds.t[j]:.2f}' + (f' − {self.ds.t[jb]:.2f}' if jb is not None else '') + ' min'
        if n > 1:
            title += f' (mean of {n})'
        panel_label(f, title, G['left'], P['title_size'])
        if self._compose:
            return
        f.canvas.draw(); self.img_spec.value = to_png(f)
        self._g_note('S', geo=(G['left'], G['bot'], G['axw'], G['axh']), lim=(y0, y1), xl=(x0, x1))
        self._axes = dict(getattr(self, '_axes', {}), S=(ax, None))
        self._sp_auto = dict(series=[(g, v * sc)] + self._pin_series(scale, jc) + cmp_series, up=up, down=down)
        if self.sp_ylim is None:
            self._sync_axes(auto_y=(y0, y1))                 # the Y sliders show the automatic limits
        self._export_preview()

    def heat_data(self, v0, v1, ncol=1500):
        """Visible part of the PDA matrix, block-averaged along time to about screen resolution (fast to draw)."""
        i0 = max(int(np.searchsorted(self.ds.t, v0)) - 1, 0); i1 = min(int(np.searchsorted(self.ds.t, v1)) + 1, len(self.ds.t))
        sub = self.ds.A[i0:i1]; b = max(1, len(sub) // ncol); n = len(sub) // b
        if b > 1:
            sub = sub[:n * b].reshape(n, b, -1).mean(axis=1)
        return sub, [float(self.ds.t[i0]) - self.dt / 2, float(self.ds.t[i0 + n * b - 1]) + self.dt / 2, float(self.ds.wl[0]), float(self.ds.wl[-1])]

    def draw_heat(self):
        key = (tuple(self.view.value), tuple((r['channel']['center'], r['channel']['bw'], r['channel'].get('ref'),
                                              r['channel'].get('ref_bw'), self.color(r['channel'])) for r in self.res))
        if key == getattr(self, '_heat_key', None):          # nothing on the map changed: only move the cursor
            return self.blit('H', self.figH, [self.cur_h], self.img_heat)
        self._heat_key = key
        self._draw_heat()

    @styled
    def _draw_heat(self):
        f = self.figH; f.clear(); W = CHROM_W + SPEC_W; fs, ls = STYLE['font_size'], STYLE['label_size']
        right = 1.1 + (3.0 * fs + 1.2 * ls - 3.0 * 10 - 1.2 * 11) / 72      # room for the colour bar and its labels
        bot = M_BOT - 0.12; axh = HEAT_H - bot - 0.15
        ax = place(f, M_LEFT, bot, W - M_LEFT - right, axh)
        cax = place(f, W - right + 0.12, bot, 0.13, axh)
        sub, ext = self.heat_data(*self.view.value)
        im = ax.imshow(sub.T, origin='lower', aspect='auto', cmap=STYLE['cmap'], interpolation='nearest',
                       vmin=self.clim[0], vmax=self.clim[1], extent=ext)
        ax.grid(False)
        for r in self.res:
            c = r['channel']; col = self.color(c); col = 'cyan' if col == INK else col
            for v in (c['center'] - c['bw'] / 2, c['center'] + c['bw'] / 2): ax.axhline(v, color=col, lw=0.8 * STYLE['line_scale'])
            if c.get('ref') is not None:
                rb = c['ref_bw'] or c['bw']
                for v in (c['ref'] - rb / 2, c['ref'] + rb / 2): ax.axhline(v, color='white', lw=0.8 * STYLE['line_scale'], ls='--')
        ax.set_xlim(*self.view.value)
        ax.tick_params(which='both', direction='out', top=False, right=False)
        ax.yaxis.set_major_locator(MultipleLocator(200))
        ax.set_xlabel('Time (min)'); ax.set_ylabel('λ (nm)')
        cb = f.colorbar(im, cax=cax); cb.ax.tick_params(direction='out', right=True, labelsize=fs - 1); cb.set_label('mAU', fontsize=ls - 1)
        self.cur_h = ax.axvline(self.tsel.value, color='white', lw=1, animated=True)
        f.canvas.draw(); self.bg['H'] = f.canvas.copy_from_bbox(f.bbox)
        self.blit('H', f, [self.cur_h], self.img_heat)

    def ms_clean(self, src, sel, tm, j, mz, it, shift=0.0):
        """The mass spectrum (mz, it) at scan j of the event (scans sel, times tm) less its background, as chosen in the
        MS tab. Returns (mz, it, background (mz, it) or None, number of background scans). shift: a comparison run's
        time shift (its time range moves with it)."""
        mode = self.ms_bgm.value
        if mode == 'none' or not len(mz):
            return mz, it, None, 0
        rng = (self.ms_bg_t0.value - shift, self.ms_bg_t1.value - shift)
        k = ms_background_scans(tm, j, mode, self.ms_bg_gap.value, self.ms_bg_w.value, rng)
        if not len(k):
            return mz, it, None, 0
        mzb, itb = self.ms_spectrum(sel[k], src)
        merged = float(getattr(src, 'mz_grid', 20)) > 100 and not (getattr(src, 'has_profile', False) and self.ms_prof.value)
        mz2, it2 = subtract_ms_background(mz, it, mzb, itb, self.ms_bg_f.value, self.ms_bg_clean.value,
                                          grid=float(getattr(src, 'mz_grid', 20)), ppm=MERGE_PPM if merged else None)
        return mz2, it2, (mzb, itb * self.ms_bg_f.value), len(k)

    def _ms_bg_enable(self):
        m = self.ms_bgm.value
        self.ms_bg_gap.disabled = self.ms_bg_w.disabled = m != 'around'
        self.ms_bg_t0.disabled = self.ms_bg_t1.disabled = self.btn_bg_ms.disabled = m != 'range'
        self.ms_bg_f.disabled = self.ms_bg_clean.disabled = self.ms_bg_show.disabled = m == 'none'
        notes = {'none': '',
                 'around': 'The mean of the scans on both sides of the cursor (gap..gap + width away) is subtracted: '
                           'put the cursor on a peak and choose a gap a little larger than half the peak width.',
                 'range': 'The mean of the scans in this time range (e.g. just before the peak, or a blank stretch) is '
                          'subtracted from the spectrum at the cursor, wherever the cursor is.'}
        self.ms_bg_info.value = (f"<div class='pda-note'>{notes[m]} Ions that drop to zero or below are removed; the "
                                 "export (CSV) and saved figures use the cleaned spectrum.</div>") if notes[m] else ''

    def _ms_bg_changed(self):
        self._ms_bg_enable(); self.draw_ms_spec()

    def _ms_bg_before(self):
        t = float(self.ms_t.value)
        self.ms_bg_t0.value = max(self.ms_bg_t0.min, t - 0.6); self.ms_bg_t1.value = max(self.ms_bg_t0.min, t - 0.1)

    def ms_spectrum(self, scan_idx, src=None):
        src = self.ds.source if src is None else src
        prof = getattr(src, 'has_profile', False) and self.ms_prof.value
        rows = [src.profile(i) for i in scan_idx] if prof else [src.scans[i] for i in scan_idx]
        mz = np.concatenate([r[0] for r in rows]) if rows else np.zeros(0)
        it = np.concatenate([r[1] for r in rows]).astype(float) if rows else np.zeros(0)
        if len(mz) == 0: return mz, it
        grid = float(getattr(src, 'mz_grid', 20))            # .lcd: m/z is exactly raw uint16 / 20; high resolution: finer
        if grid > 100 and not prof:                          # centroids: one ion moves by ~1 ppm from scan to scan
            return merge_lines(mz, it, MERGE_PPM, len(scan_idx))
        g = np.round(mz * grid).astype(np.int64); u, inv = np.unique(g, return_inverse=True)
        return u / grid, np.bincount(inv, weights=it) / len(scan_idx)

    @styled
    def draw_ms_chrom(self):
        if not self.ms_ok: return
        f = self._target('MC', self.figMC); f.clear(); bot = M_BOT - 0.07; axh = MS_H - bot - M_TOP; axw = self._time_axw(True)
        ax = place(f, M_LEFT, bot, axw, axh)
        self._g_note('MC', geo=(M_LEFT, bot, axw, axh))
        ax.set_autoscale_on(False)
        v0, v1 = self.view.value; norm = self.ms_norm.value; seen, marks = [], []; _pk = {}; fast = getattr(self, '_fast', False)
        cs, unit = counts_scale(max([float(r['y'].max()) for r in self.ms_res] or [1.0]))
        for r in self.ms_res:
            col = r['color']; y = r['y']; s = 1.0 / (float(y.max()) or 1.0) if norm else 1.0 / cs
            vis = (r['t'] >= v0) & (r['t'] <= v1)
            if self.ms_showbl.value and np.any(r['bl']):
                ax.plot(r['t'], r['y_raw'] * s, color=col, lw=0.6 * STYLE['line_scale'], alpha=0.35)
                ax.plot(r['t'], r['bl'] * s, color='0.45', lw=0.9 * STYLE['line_scale'], ls='-.')
                seen += [r['y_raw'][vis] * s, r['bl'][vis] * s]
            ax.plot(r['t'], y * s, color=col, lw=0.8 * STYLE['line_scale'], label=r['label']); seen.append(y[vis] * s)
            pk = _pk.setdefault(r['label'], ([], []))
            for k, q in enumerate(r['peaks']):
                pc = peak_color(k, col); pk[0].append(pc)
                pk[1].append(np.column_stack([np.r_[q['ts'], q['ts'][::-1]], np.r_[q['ys'] * s, (q['base'] * s)[::-1]]]))
                if v0 <= q['rt'] <= v1:
                    marks.append((q['height'] * s, q['rt'], q['ys'].max() * s, pc, False, q))
        if not fast:
            for cols_, polys in _pk.values():
                if polys:
                    ax.add_collection(PolyCollection(polys, facecolors=cols_, alpha=STYLE['fill_alpha'], linewidths=0))
        for run, label, t2, y2 in self._cmp_ms_lines(norm, cs):
            ax.plot(t2, y2, color=run['color'], ls=run['ls'], lw=0.8 * run['lw'] * STYLE['line_scale'],
                    label=f"{run['name']}: {label}", zorder=1.9)
        marks = self._label_marks(marks, 'ms'); lab = bool(marks)
        y0, y1 = self._mc_ylim(v0, v1)
        ax.set_xlim(v0, v1); ax.set_ylim(y0, y1)
        self._g_note('MC', lim=(y0, y1), xl=(v0, v1))
        if lab and not fast:
            label_peaks(ax, marks, v0, v1, y0, y1, axw, axh, lift=self.lab_lift.value)
        if self.ms_res:
            legend(ax, loc='lower right', bbox_to_anchor=(1.0, 1.0), ncol=min(len(self.ms_res) + len(self._cmp_ms_traces()), 4),
                   borderaxespad=0.15, handlelength=1.6)
        if not fast: minor_ticks(ax)
        draw_fractions(ax, v0, v1, self.ds.fractions, True)
        ax2 = draw_gradient(ax, v0, v1, self.ds.grad, True)
        self._make_gcur(ax2, v0, v1, 'MC')
        ax.set_xlabel('Time (min)'); ax.set_ylabel('Normalized intensity' if norm else 'Intensity' + unit)
        panel_label(f, f'MS chromatograms, {self.ev_name(self.ev.value)}')
        if self._compose:
            ax.axvline(self.ms_t.value, color=ACCENT, lw=1.3)
            for a in self._gcur_update(self.ms_t.value, 'MC'):
                a.set_animated(False)
            return
        self.cur_ms = ax.axvline(self.ms_t.value, color=ACCENT, lw=1.3, animated=True)
        f.canvas.draw(); self.bg['MC'] = f.canvas.copy_from_bbox(f.bbox)
        self._axes = dict(getattr(self, '_axes', {}), MC=(ax, ax2))
        self.blit('MC', f, [self.cur_ms], self.img_msc, self.ms_t.value)

    def ms_scan(self):
        """Scans under the MS cursor: (scan indices of the event, their times, cursor scan j, averaged range lo:hi)."""
        sel = self._ev_sel(); tm = self.ds.source.t_min[sel]
        j = int(np.argmin(abs(tm - self.ms_t.value))); n = self.ms_avg.value
        sel, tm, j = self._same_precursor(self.ds.source, sel, tm, j)
        return sel, tm, j, max(0, j - n), min(len(sel), j + n + 1)

    # ---- MSn: scans of one precursor
    def ev_name(self, e):
        """'event 2: MS2 +' when the reader knows what the event is."""
        lab = getattr(self.ds.source, 'event_labels', None)
        return f'event {e + 1}: {lab[e]}' if lab and e < len(lab) else f'event {e + 1}'

    @staticmethod
    def _prec_groups(src):
        """(group per scan, centres) of a source's MSn scans, within each event's own values; None without precursors."""
        p = getattr(src, 'precursor', None)
        if p is None or not np.any(~np.isnan(p)):
            return None
        cached = getattr(src, '_prec_cache', None)
        if cached is None:
            cached = group_precursors(p, 0.05 if getattr(src, 'mz_grid', 20) > 100 else 0.6)
            src._prec_cache = cached
        return cached

    def _push_prec(self):
        """The precursors of the event -> the Precursor list (off for MS1)."""
        src = self.ds.source; opts = [('all scans', -1)]; gr = self._prec_groups(src)
        if gr is not None:
            g = gr[0][src.events[self.ev.value]]
            ids, n = np.unique(g[g >= 0], return_counts=True)
            opts += [(f'm/z {gr[1][i]:.1f}  ({c} scans)' if getattr(src, 'mz_grid', 20) <= 100 else f'm/z {gr[1][i]:.4f}  ({c} scans)', int(i))
                     for i, c in zip(ids, n)]
        self._lock_prec = True
        self.ms_prec.options = opts
        self._lock_prec = False
        self.ms_prec.disabled = len(opts) < 2

    def _ev_sel(self):
        """The scans of the event, or of the chosen precursor in it."""
        src = self.ds.source; sel = src.events[self.ev.value]; gr = self._prec_groups(src); v = self.ms_prec.value
        if gr is None or v is None or v < 0:
            return sel
        k = sel[gr[0][sel] == v]
        return k if len(k) else sel

    def _same_precursor(self, src, sel, tm, j):
        """Only scans that isolated the same ion as scan j may be averaged or used as its background: a data-dependent
        event holds unrelated fragment spectra side by side. -> (scans, times, position of j among them)."""
        gr = self._prec_groups(src)
        if gr is None or gr[0][sel[j]] < 0:
            return sel, tm, j
        same = gr[0][sel] == gr[0][sel[j]]
        return sel[same], tm[same], int(same[:j].sum())

    def _eic_from_clipboard(self):
        from PyQt6.QtWidgets import QApplication
        new = adducts_from_text(QApplication.clipboard().text())
        if new:
            have = [mz_text(v) for v in self.eic_values()]
            self.eic_txt.value = ', '.join(have + [mz_text(v) for v in new if mz_text(v) not in have])

    @staticmethod
    def _num(txt):
        try:
            return float(str(txt).strip().replace(',', '.'))
        except ValueError:
            return None

    def _ms_search(self):
        src = self.ds.source; p = getattr(src, 'precursor', None)
        target, frag, loss = self._num(self.sr_target.value), self._num(self.sr_frag.value), self._num(self.sr_loss.value)
        if p is None or not np.any(~np.isnan(p)):
            self.sr_info.value = "<div class='pda-note'>This file has no precursor information (no MSn scans, or a format that does not give it).</div>"
            self.sr_list.options = []; return
        rows = ms2_search(src.scans, src.t_min, p, target=target, fragment=frag, loss=loss, tol=self.sr_tol.value)[:500]
        self._sr_rows = {q['scan']: q for q in rows}
        dec = 1 if getattr(src, 'mz_grid', 20) <= 100 else 4
        self.sr_list.options = [(f"{q['t']:7.3f} min   precursor {q['precursor']:.{dec}f}   ion {q['mz']:.{dec}f}   {q['rel']:.0f}% of the scan   "
                                 f"{self.ev_name(int(src.scan_event[q['scan']]))}", q['scan']) for q in rows]
        self.sr_info.value = f"<div class='pda-note'>{len(rows)}{' (the first 500)' if len(rows) == 500 else ''} scan(s). Pick one to show it.</div>"

    def _on_search_pick(self, ch):
        q = self._sr_rows.get(ch['new'])
        if q is None:
            return
        src = self.ds.source
        self.ms_link.value = False
        e = int(src.scan_event[q['scan']])
        if self.ev.value != e:
            self.ev.value = e
        self.ms_prec.value = -1
        self.ms_t.value = float(q['t'])

    def _pin_series(self, scale, jc):
        out = []
        for tp in self.pins:
            if int(np.argmin(abs(self.ds.t - tp))) != jc:
                _jp, _, _, _, gp, vp = self.processed_spectrum(tp); out.append((gp, vp * scale(gp, vp)))
        return out

    @styled_as('mss')
    def draw_ms_spec(self):
        if not self.ms_ok: return
        f = self._target('MS', self.figMS); G = panel_geom('mss'); P = panel_style('mss'); self._fit(f, G); f.clear()
        axh = G['axh']; ax = place(f, G['left'], G['bot'], G['axw'], axh)
        self._g_note('MS', geo=(G['left'], G['bot'], G['axw'], axh))
        ax.set_autoscale_on(False)
        sel, tm, j, lo, hi = self.ms_scan()
        mz, it = self.ms_spectrum(sel[lo:hi])
        scan_rng = (float(mz.min()), float(mz.max())) if len(mz) else None       # the x range stays that of the scan
        hr = getattr(self.ds.source, 'mz_grid', 20) <= 100   # unit resolution: labels with 1 decimal, at least 5 m/z apart
        mz, it, bg, nbg = self.ms_clean(self.ds.source, sel, tm, j, mz, it)
        unit = ' (counts)'
        if len(mz):
            cs, unit = counts_scale(float(it.max())); it = it / cs
            if bg is not None and self.ms_bg_show.value and len(bg[0]):          # what was taken away, behind the spectrum
                bst = np.column_stack([np.zeros_like(bg[1]), bg[1] / cs, np.full_like(bg[1], np.nan)]).ravel()
                ax.plot(np.repeat(bg[0], 3), bst, color='#9E9E9E', lw=P['line'], alpha=0.6, zorder=1.5)
            if getattr(self.ds.source, 'has_profile', False) and self.ms_prof.value:   # a curve, down to zero across gaps
                gap = np.where(np.diff(mz) > 0.06)[0]
                xs = np.insert(np.r_[mz[0] - 0.03, mz, mz[-1] + 0.03], np.r_[gap + 2, gap + 2], np.r_[mz[gap] + 0.03, mz[gap + 1] - 0.03])
                ys = np.insert(np.r_[0.0, it, 0.0], np.r_[gap + 2, gap + 2], 0.0)
                ax.plot(xs, ys, color=P['color'], lw=P['line'])
            else:
                stems = np.column_stack([np.zeros_like(it), it, np.full_like(it, np.nan)]).ravel()   # one path: fast
                ax.plot(np.repeat(mz, 3), stems, color=P['color'], lw=P['line'])
            cmpl = self._cmp_mss_lines(cs); self._ms_cmp = []
            step = 1.1 * max([float(it.max())] + [float(c[2].max()) for c in cmpl])
            for k, (run, mzc, itc, tc) in enumerate(cmpl):   # comparison runs: overlaid stems, or each on its level
                o = (k + 1) * step if CMP_OPTS['mode'] == 'stack' else 0.0
                st_ = np.column_stack([np.full_like(itc, o), itc + o, np.full_like(itc, np.nan)]).ravel()
                ax.plot(np.repeat(mzc, 3), st_, color=run['color'], lw=P['line'], label=f"{run['name']} ({tc:.2f} min)",
                        zorder=1.9)
                if o:
                    ax.axhline(o, color=run['color'], lw=0.5 * P['line'], alpha=0.5)
                self._ms_cmp.append((mzc, itc + o))
            if cmpl:
                legend(ax, fontsize=P['legend_size'], loc='upper right', handlelength=1.2, borderaxespad=0.6)
            lo_, hi_ = min([scan_rng[0]] + [c[1].min() for c in cmpl]), max([scan_rng[1]] + [c[1].max() for c in cmpl])
            x0, x1, y0 = lo_ - 10, hi_ + 10, 0.0
            self._ms_mzrange = (float(lo_), float(hi_))
            if self._mss_x: x0, x1 = self._mss_x
            vis_ = (mz >= x0) & (mz <= x1)
            y1 = self._ms_top(mz, it, x0, x1, bool(self._mss_x)) * 1.15    # zoomed: fit the tallest visible ion
            if self._mss_y: y0, y1 = self._mss_y
            ax.set_xlim(x0, x1); ax.set_ylim(y0, y1)
            self._g_note('MS', lim=(y0, y1), xl=(x0, x1))
            self._ms_auto = (mz, it)
            chosen = []
            for k in np.argsort(it)[::-1]:                   # strongest ions, at least 5 m/z apart
                if len(chosen) >= 12: break
                if not vis_[k]: continue
                if all(abs(mz[k] - mz[c]) >= (5 if hr else 0.5 * (x1 - x0) / 60) for c in chosen): chosen.append(k)
            label_peaks(ax, [(it[k], mz[k], it[k], P['label_color'] or INK, False) for k in chosen], x0, x1, y0, y1,
                        G['axw'], axh, fs=P['annot_size'], fmt='{:.4f}' if not hr else '{:.1f}')
            self._ms_ion_notes(ax, mz, it, vis_, y1, P, hr, tm[j])
            self._draw_formula(ax, mz, it, P)
        else:
            self.ms_notes.value = ''
            self._draw_formula(None, mz, it, P)
        eic_cols = [r['color'] for r in self.ms_res if r['label'] != 'TIC']     # same colour as the EIC trace
        for i, v in enumerate(self.eic_values()):
            ax.axvline(v, color=eic_cols[i] if i < len(eic_cols) else 'tab:orange', lw=0.8 * STYLE['line_scale'], ls='--')
        minor_ticks(ax)
        ax.set_xlabel('m/z'); ax.set_ylabel('Intensity' + unit)
        pre = getattr(self.ds.source, 'precursor', None)
        pre = pre[sel[j]] if pre is not None else np.nan
        panel_label(f, f'{tm[j]:.2f} min, ' + (f'precursor m/z {pre:.{1 if hr else 4}f}, ' if pre == pre else '') + f'scan {j + 1}' + (f' (mean of {hi - lo})' if hi - lo > 1 else '')
                    + (f', less background ({nbg} scans)' if bg is not None else ''), G['left'], P['title_size'])
        if self._compose:
            return
        f.canvas.draw(); self.img_mss.value = to_png(f)
        if len(mz):
            self._axes = dict(getattr(self, '_axes', {}), MS=(ax, None))
        self._export_preview()

    def _ev_polarity(self, e):
        lab = getattr(self.ds.source, 'event_labels', None)
        s = lab[e] if lab and e < len(lab) else ''
        return s[-1] if s[-1:] in '+-' and s else ''

    def _ms_ion_notes(self, ax, mz, it, vis, top, P, hr, t):
        """Suggest ion types (MS tab): a tag on the spectrum, a list in the tab, and the ions of the opposite polarity scan
        that may be the same molecule."""
        if not self.ms_annot.value:
            self.ms_notes.value = ''
            return
        src = self.ds.source; pol = self._ev_polarity(self.ev.value) or '+'; tol = 0.3 if hr else 0.01
        notes = annotate_ions(mz, it, pol, tol)
        x0, x1 = ax.get_xlim(); shown = []                   # on the plot only the strongest, never crowded; the tab lists all
        for i in sorted((i for i in notes if vis[i] and not notes[i].startswith('M+1')), key=lambda i: -it[i]):
            if len(shown) < 6 and all(abs(mz[i] - m) > 0.04 * (x1 - x0) for m in shown):
                shown.append(mz[i])
                ax.annotate(notes[i], (mz[i], it[i]), xytext=(0, 14), textcoords='offset points', rotation=90, ha='center', va='bottom',
                            fontsize=max(P['annot_size'] - 1.5, 5), color='#555555', annotation_clip=True)
        lines = [f'{mz[i]:.{1 if hr else 4}f}: {html.escape(txt)}' for i, txt in sorted(notes.items(), key=lambda kv: mz[kv[0]])]
        pairs = []
        lab = getattr(src, 'event_labels', None)
        if lab and pol in '+-' and self.ev.value < len(lab):
            other = lab[self.ev.value][:-1] + ('-' if pol == '+' else '+')
            if other in lab and lab.index(other) in src.events:
                s2 = src.events[lab.index(other)]; j2 = int(np.argmin(abs(src.t_min[s2] - t)))
                m2, i2 = self.ms_spectrum(s2[[j2]])
                pairs = polarity_pairs(mz, it, m2, i2, tol) if pol == '+' else [(a, b, c) for a, c, b in
                                                                                  polarity_pairs(m2, i2, mz, it, tol)]
        extra = ''.join(f'<br>M = {a:.{1 if hr else 4}f}: m/z {b:.{1 if hr else 4}f} here and {c:.{1 if hr else 4}f} in the opposite polarity'
                        for a, b, c in pairs[:8])
        self.ms_notes.value = ("<div class='pda-note'>Suggestions from mass differences only, not identifications."
                               + ('<br>' + '<br>'.join(lines[:20]) if lines else ' Nothing matched.') + extra + '</div>')

    # ----------------------------------------------------------------------- table
    def _set_peak_colors(self, on):
        STYLE['peak_colors'] = bool(on)
        self.redraw(); self.draw_ms_chrom(); self.table_box.value = self.table_view()

    def table(self):
        rows = self.rows + self.ms_rows
        colors = {r['label']: mcolors.to_hex(self.color(r['channel'])) for r in self.res}
        colors.update({r['label']: mcolors.to_hex(r['color']) for r in self.ms_res})
        tot = {}
        for q in rows: tot[q['ch']] = tot.get(q['ch'], 0) + abs(q['area_min'])
        n = {}; out = []; self._row_colors = []
        nums = self._peak_numbers()[0] if self.lab_text.value != 'rt' else None
        named = bool(self.names); ms_ids = {id(q) for q in self.ms_rows}
        for q in rows:
            n[q['ch']] = n.get(q['ch'], 0) + 1
            self._row_colors.append(peak_color(n[q['ch']] - 1, colors.get(q['ch'], INK)))
            out.append({'channel': q['ch'].replace(' [live]', ''), 'unit': q['unit'], '#': n[q['ch']], 'source': q['src'],
                        'RT (min)': round(q['rt'], 3), 'start (min)': round(q['start'], 3), 'end (min)': round(q['end'], 3),
                        'height': round(q['height'], 3), 'area (unit*min)': round(q['area_min'], 4),
                        'area (unit*s)': round(q['area_s'], 3),
                        'area %': round(100 * abs(q['area_min']) / (tot[q['ch']] or 1), 2),   # % within its own channel
                        'FWHM (s)': round(q['fwhm_s'], 1)})
            out[-1].update({'S/N': q.get('sn', np.nan), 'Rs': q.get('rs', np.nan), 'tailing': q.get('tailing', np.nan),
                            'N': q.get('plates', np.nan), 'purity': q.get('purity', np.nan)})
            if self.ds.fractions and STYLE['frac']['table']:
                out[-1]['fraction'] = fraction_of(self.ds.fractions, q['start'], q['end'])
            if named:
                out[-1] = {'name': self.name_of(q, id(q) in ms_ids), **out[-1]}
            if nums is not None:
                out[-1] = {'peak no.': nums.get(id(q), ''), **out[-1]}
        return pd.DataFrame(out)

    TABLE_TIPS = {'S/N': 'height / noise σ of the trace', 'Rs': 'resolution to the next peak of the same trace',
                  'tailing': 'USP tailing factor (at 5 % of the height)',
                  'fraction': 'fraction collector tube(s) that collected part of the peak (start to end)',
                  'N': 'theoretical plates, 5.54 (tR / w½)²',
                  'purity': f'PDA peak purity: spectra on both slopes vs the apex (1000 = same shape); flagged under '
                            f'{PURITY_FLAG} when S/N ≥ {PURITY_MIN_SN}'}

    def table_view(self):
        """The peak table for the table widget: cells as (text, sort value, style), a colour swatch per row."""
        df = self.table()
        if getattr(self, '_frac_ready', False):              # the fraction list names the peaks inside each tube
            self.f_list.value = self._fraction_html()
        self._side_fill()
        left = ('channel', 'unit', 'source', 'name', 'fraction')
        rows = []
        for rec in df.to_dict('records'):
            row = []
            for c, v in rec.items():
                if c == 'purity' and v == v and v < PURITY_FLAG and rec.get('S/N', 0) >= PURITY_MIN_SN:
                    row.append((f'{v:.0f}', float(v), 'err'))      # in the error colour, bold; the tip says why
                elif c in left:
                    row.append((str(v), str(v), None))
                elif c in ('#', 'peak no.'):
                    row.append((str(v), float(v) if isinstance(v, (int, float)) else str(v), None))
                else:
                    num = float(v) if isinstance(v, (int, float, np.floating)) else float('nan')
                    row.append((html.unescape(fmt_num(v, self.TABLE_DEC.get(c, 3))), num, None))
            rows.append(row)
        return dict(columns=list(df.columns), rows=rows, swatches=list(self._row_colors), tips=self.TABLE_TIPS, left=left,
                    err_color=theme.T['err'], err_tip='The spectrum changes across the peak: another compound may co-elute',
                    empty='No peaks above the threshold. Lower k in Peak detection, widen the detection window, or '
                          'integrate a manual window.')

    def _table_row_clicked(self, i):
        """A click on a row of the peak table puts the time cursor on that peak (and brings it into view)."""
        allq = self.rows + self.ms_rows
        if not 0 <= i < len(allq):
            return
        q = allq[i]; t = self._uv_time(q, i >= len(self.rows))
        a, b = self.view.value
        if not a <= t <= b:                                  # outside the zoomed range: centre the view on it
            half = (b - a) / 2
            self.set_view(t - half, t + half, mark_custom=True)
        self.tsel.value = float(t)

    def table_html(self):
        df = self.table()
        if getattr(self, '_frac_ready', False):              # the fraction list names the peaks inside each tube
            self.f_list.value = self._fraction_html()
        self._side_fill()
        if not len(df):
            return ("<div class='pda-note' style='padding:8px 10px'>No peaks above the threshold. Lower k in Peak detection, "
                    "widen the detection window, or integrate a manual window.</div>")
        left = ('channel', 'unit', 'source', 'name', 'fraction')
        tips = {'S/N': 'height / noise σ of the trace', 'Rs': 'resolution to the next peak of the same trace',
                'tailing': 'USP tailing factor (at 5 % of the height)',
                'fraction': 'fraction collector tube(s) that collected part of the peak (start to end)', 'N': 'theoretical plates, 5.54 (tR / w½)²',
                'purity': f'PDA peak purity: spectra on both slopes vs the apex (1000 = same shape); flagged under '
                          f'{PURITY_FLAG} when S/N ≥ {PURITY_MIN_SN}'}
        head = ''.join(f"<th class='{'l' if c in left else ''}' title='{html.escape(tips.get(c, ''))}'>{html.escape(c)}</th>"
                       for c in df.columns)
        body = []
        for rec, col in zip(df.to_dict('records'), self._row_colors):
            cells = []
            for c, v in rec.items():
                if c == 'channel':
                    cells.append(f"<td class='l'><span class='pda-sw' style='background:{col}'></span>{html.escape(str(v))}</td>")
                elif c == 'purity' and v == v and v < PURITY_FLAG and rec.get('S/N', 0) >= PURITY_MIN_SN:
                    cells.append(f"<td class='pda-err' title='The spectrum changes across the peak: another compound may "
                                 f"co-elute'>{v:.0f} ⚠</td>")
                elif c in left or c in ('#', 'peak no.'):
                    cells.append(f"<td class='{'l' if c in left else ''}'>{html.escape(str(v))}</td>")
                else:
                    cells.append(f'<td>{fmt_num(v, self.TABLE_DEC.get(c, 3))}</td>')
            body.append('<tr>' + ''.join(cells) + '</tr>')
        return f"<table class='pda-table'><thead><tr>{head}</tr></thead><tbody>{''.join(body)}</tbody></table>"

    # ------------------------------------------------------------- data export (CSV)
    EX_KEYS = ('chrom', 'spec', 'mss', 'msc', 'peaks')

    def _ex_selected(self):
        return [k for k in self.EX_KEYS if getattr(self, f'ex_{k}').value and (self.ms_ok or k not in ('mss', 'msc'))]

    @staticmethod
    def _uniq(names):
        seen, out = {}, []
        for n in names:
            seen[n] = seen.get(n, 0) + 1
            out.append(n if seen[n] == 1 else f'{n} ({seen[n]})')
        return out

    def _frame(self, cols):
        """DataFrame from (column name, values) pairs; repeated names get a number."""
        return pd.DataFrame({n: np.asarray(v) for n, (_, v) in zip(self._uniq([c for c, _ in cols]), cols)})

    def _tmask(self, x):
        if not self.ex_range.value:
            return np.ones(len(x), bool)
        a, b = self.view.value
        return (x >= a) & (x <= b)

    def _chs_tag(self):
        return '_'.join(f"{r['channel']['center']:.0f}nm" for r in self.res) or 'channel'

    def data_chrom(self):
        """Displayed channels (baseline-corrected, mAU) on the PDA time axis."""
        m = self._tmask(self.ds.t); cols = [('Time (min)', self.ds.t[m])]
        for r in self.res:
            lab = r['label'].replace(' [live]', '')
            cols.append((f'{lab} (mAU)', r['y'][m]))
            if self.ex_raw.value:
                cols += [(f'{lab} raw (mAU)', r['y_raw'][m]), (f'{lab} baseline (mAU)', r['bl'][m])]
        if grad_wanted(self.ds.grad, False) and STYLE['grad']['csv']:
            gt, gy = grad_curve(self.ds.grad)
            cols.append(('B (%)', np.interp(self.ds.t[m], gt, gy, left=np.nan, right=np.nan)))
        if self.ds.fractions and STYLE['frac']['csv']:
            tube = np.full(m.sum(), np.nan); tt = self.ds.t[m]
            for n, a, b in frac_list(self.ds.fractions):
                tube[(tt >= a) & (tt < b)] = n
            cols.append(('Fraction (tube)', tube))
        rng = ', zoomed range' if self.ex_range.value else ''
        return dict(title=f'Chromatogram{rng}', tag=f'chromatogram_{self._chs_tag()}', df=self._frame(cols))

    def data_spec(self):
        """Cursor spectrum (+ pinned spectra), processed as displayed, on a common wavelength column."""
        name = lambda j, n, jb: (f'{self.ds.t[j]:.3f} min' + (f' minus {self.ds.t[jb]:.3f} min' if jb is not None else '')
                                 + (f', mean of {n}' if n > 1 else ''))
        j, n, jb, u, g, v = self.processed_spectrum(self.tsel.value)
        series = [(f'{name(j, n, jb)} (mAU)', g, v)]
        if self.ex_pins.value:
            for tp in self.pins:
                jp, n_p, jbp, _, gp, vp = self.processed_spectrum(tp)
                if jp != j:
                    series.append((f'{name(jp, n_p, jbp)} (mAU)', gp, vp))
        if self.ex_raw.value:
            series.append((f'{name(j, n, jb)}, unsmoothed (mAU)', self.ds.wl, u))
        x0, x1 = self.sp_xlim if self.ex_range.value else (-np.inf, np.inf)
        groups = {}                                          # spectra on the same wavelength grid share one x column
        for nm, (_, x, y) in zip(self._uniq([s[0] for s in series]), series):
            x, y = np.asarray(x, float), np.asarray(y, float); k = (x >= x0) & (x <= x1)
            groups.setdefault(tuple(np.round(x[k], 4)), []).append((nm, y[k]))
        frames = []
        for i, (x, ys) in enumerate(groups.items()):
            xname = 'Wavelength (nm)' if i == 0 else ('Wavelength, detector grid (nm)' if 'unsmoothed' in ys[0][0]
                                                      else f'Wavelength {i + 1} (nm)')
            frames.append(self._frame([(xname, np.array(x))] + ys))
        df = pd.concat(frames, axis=1) if len(frames) > 1 else frames[0]   # shorter grids end with empty cells
        title = ('UV-Vis spectra' if len(series) > 1 else 'UV-Vis spectrum') + (', zoomed range' if self.ex_range.value else '')
        return dict(title=title, tag=f'UV-Vis_{self.ds.t[j]:.2f}min', df=df)

    def data_mss(self):
        """Mass spectrum at the MS cursor (averaged as displayed), in counts."""
        sel, tm, j, lo, hi = self.ms_scan()
        mz, it = self.ms_spectrum(sel[lo:hi])
        mz, it, bg, nbg = self.ms_clean(self.ds.source, sel, tm, j, mz, it)
        lab = (f'{tm[j]:.3f} min' + (f', mean of {hi - lo} scans' if hi - lo > 1 else '')
               + (f', less background of {nbg} scans' if bg is not None else ''))
        kind = self.ms_spectrum_kind()
        return dict(title=f'Mass spectrum, event {self.ev.value + 1}, scan {j + 1}' + (f' ({kind})' if kind else ''),
                    tag=f'MS_spectrum_{tm[j]:.2f}min',
                    df=self._frame([('m/z', mz), (f'Intensity at {lab} (counts' + (f'; {kind}' if kind else '') + ')', it)]))

    def ms_spectrum_kind(self, src=None):
        """What the shown mass spectrum is made of: profile, line spectra or profile maxima (Bruker), or '' when the
        file does not say."""
        src = self.ds.source if src is None else src
        if getattr(src, 'has_profile', False) and self.ms_prof.value:
            return 'profile spectra'
        kinds = getattr(src, 'spectrum_kinds', None)
        e = self.ev.value
        if kinds and 0 <= e < len(kinds):
            import bruker_baf
            txt = bruker_baf.kind_text(*kinds[e])
        else:
            return ''
        if float(getattr(src, 'mz_grid', 20)) > 100:
            txt += f'; lines within {MERGE_PPM:g} ppm averaged as one ion'
        return txt

    def data_msc(self):
        """TIC and EIC traces of the MS event, in counts."""
        if not self.ms_res:
            return 'MS chromatograms: none shown (tick TIC or enter an m/z in the MS tab)'
        tm = self.ms_res[0]['t']; m = self._tmask(tm)
        cols = [('Time (min)', tm[m])] + [(f"{r['label']} (counts)", r['y'][m]) for r in self.ms_res]
        if self.ex_raw.value:
            for r in self.ms_res:
                cols += [(f"{r['label']} raw (counts)", r['y_raw'][m]), (f"{r['label']} baseline (counts)", r['bl'][m])]
        e = self.ev.value + 1
        return dict(title=f'MS chromatograms, event {e}' + (', zoomed range' if self.ex_range.value else ''),
                    tag=f'MS_chromatograms_event{e}', df=self._frame(cols))

    def data_peaks(self):
        df = self.table()
        if not len(df):
            return 'Peak table: no peaks'
        return dict(title='Peak table', tag=f'peaks_{self._chs_tag()}', df=df)

    def export_data(self, keys):
        """Datasets for `keys` as dicts (title, tag, df); datasets with nothing to export come back as notes."""
        blocks, notes = [], []
        for k in keys:
            d = getattr(self, f'data_{k}')()
            if isinstance(d, str):
                notes.append(d)
            else:
                d['key'] = k; blocks.append(d)
        return blocks, notes

    def _dialect(self):
        _, sep, dec = CSV_DIALECTS[self.ex_fmt.value]
        return sep, dec

    def write_csv(self, path, df):
        sep, dec = self._dialect()
        with open(path, 'w', newline='', encoding='utf-8-sig') as fh:      # BOM: Excel then reads λ and ± correctly
            df.to_csv(fh, sep=sep, decimal=dec, index=False, na_rep='', float_format='%.7g', lineterminator='\n')

    def write_combined(self, path, blocks):
        """Datasets side by side in one CSV: a title row, a column-name row, then the data. Each dataset keeps its
        own x column; an empty column separates them and shorter ones end with empty cells."""
        sep, dec = self._dialect(); parts, titles, names = [], [], []
        for i, b in enumerate(blocks):
            df = b['df'].reset_index(drop=True)
            if i:
                parts.append(pd.Series([], dtype=float)); titles.append(''); names.append('')
            parts.append(df); titles += [b['title']] + [''] * (df.shape[1] - 1); names += [str(c) for c in df.columns]
        body = pd.concat(parts, axis=1, ignore_index=True)
        with open(path, 'w', newline='', encoding='utf-8-sig') as fh:
            wr = csv.writer(fh, delimiter=sep, lineterminator='\n')
            wr.writerow(titles); wr.writerow(names)
            body.to_csv(fh, sep=sep, decimal=dec, index=False, header=False, na_rep='', float_format='%.7g', lineterminator='\n')
        return body.shape

    def _ex_folder(self):
        return os.path.abspath(os.path.expanduser(self.ex_dir.value.strip().strip('"')))

    def export(self, only=None):
        """Write the datasets ticked in the Export data tab as CSV (separate files, one combined file, or both).
        only='chrom' / 'spec' / 'mss' / 'msc' / 'peaks' writes just that dataset to its own file."""
        w.flush_later()
        keys = [only] if only else self._ex_selected()
        if not keys:
            self.ex_info.value = self.msg.value = "<span class='pda-err'>Tick at least one dataset in the Export data tab.</span>"
            return
        mode = 'sep' if only else self.ex_mode.value
        folder = self._ex_folder(); saved = []
        try:
            blocks, notes = self.export_data(keys)
            if blocks:
                os.makedirs(folder, exist_ok=True)
            if mode in ('sep', 'both'):
                for b in blocks:
                    p = self._unique(os.path.join(folder, f"{self.ds.source.name}_{b['tag']}.csv"))
                    self.write_csv(p, b['df']); saved.append((os.path.basename(p), b['df'].shape))
            if mode in ('one', 'both') and blocks:
                p = self._unique(os.path.join(folder, f'{self.ds.source.name}_combined.csv'))
                saved.append((os.path.basename(p), self.write_combined(p, blocks)))
        except Exception as ex:
            log.warning('Could not export data', exc_info=True)
            self.ex_info.value = self.msg.value = f"<span class='pda-err'>Could not export: {html.escape(str(ex))}</span>"
            return
        lines = [f'{html.escape(n)} ({r} rows × {c} columns)' for n, (r, c) in saved]
        lines += [f"<span class='pda-err'>{html.escape(x)}, not exported</span>" for x in notes]
        self.ex_info.value = ("<div class='pda-note'>" + (f'Saved in {html.escape(folder)}:<br>' if saved else '')
                              + '<br>'.join(lines) + '</div>')
        self.msg.value = ("<span class='pda-meta'>Saved " + ', '.join(html.escape(n) for n, _ in saved) + '</span>' if saved
                          else "<span class='pda-err'>Nothing to export.</span>")

    def update_export_info(self):
        """Preview in the Export data tab: what each file will contain."""
        keys = self._ex_selected()
        if not keys:
            self.ex_info.value = "<div class='pda-note'>Tick at least one dataset.</div>"; return
        blocks, notes = self.export_data(keys)
        mode = self.ex_mode.value; lines = []
        if mode in ('sep', 'both'):
            lines += [f"{html.escape(b['title'])}: {len(b['df'])} rows × {b['df'].shape[1]} columns &rarr; "
                      f"{html.escape(self.ds.source.name)}_{html.escape(b['tag'])}.csv" for b in blocks]
        if mode in ('one', 'both') and blocks:
            nr = max(len(b['df']) for b in blocks); nc = sum(b['df'].shape[1] for b in blocks) + len(blocks) - 1
            lines.append(f"Combined ({', '.join(html.escape(b['title']) for b in blocks)}): 2 header rows + {nr} rows × {nc} "
                         f"columns &rarr; {html.escape(self.ds.source.name)}_combined.csv")
        lines += [f"<span class='pda-err'>{html.escape(x)}</span>" for x in notes]
        self.ex_info.value = "<div class='pda-note'>" + '<br>'.join(lines) + '</div>'

    def _export_preview(self):
        """Keep the preview current while the Export data tab is open."""
        if self._ready and self.tabs.selected_index == self.EXPORT_TAB:
            try:
                self.update_export_info()
            except Exception as ex:
                self.ex_info.value = f"<span class='pda-err'>{html.escape(str(ex))}</span>"


def refresh_theme():
    """Re-apply the style after theme.set(...) (plot colours follow the light / dark theme) and redraw."""
    apply_style(STYLE)
    w.refresh_theme()                                       # panels, sliders and labels with their own colours
    if app is not None and app._root is not None:
        app.restyle()


def start(ds, dpi=120, settings=None):
    """The viewer of `ds` (a Dataset, or a path to read); call .ui() for its widget."""
    global app
    if not isinstance(ds, Dataset):
        ds = Dataset.load(ds)
    try:
        app = PDAApp(ds, dpi=dpi, settings=settings)
    except Exception:
        ds.close(); raise
    return app


def open_session(ds, sess):
    """Show `ds` with a saved session (see PDAApp.session): in place of the open viewer, or as the first one.
    Returns (viewer, first) - first: the caller still has to show viewer.ui()."""
    global app
    if app is None:
        v = start(ds, settings=sess.get('settings')); first = True
    else:
        try:
            v = PDAApp(ds, app.dpi, shell=app.shell, settings=sess.get('settings'))
        except Exception:
            ds.close(); raise
        app._switch_to(v); first = False
    v.restore(sess)
    return v, first
