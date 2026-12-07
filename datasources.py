"""
datasources.py - open chromatography data from several instruments through the interface of lcd_reader.LCDFile.

    src = open_data(path)      # .lcd, Agilent .D / .dx, Waters .raw folder, ANDI .cdf, mzML, CSV/TXT, Thermo .raw / Bruker .d (via a converter)
    t, wl, A = src.pda()       # UV/PDA as time (min) x wavelength (nm) matrix in mAU
    src.events, src.scans, src.t_min, src.tic    # MS data, the same layout LCDFile uses
    src.method_gradient()      # {'points': [(min, %B), ...], 'flow': mL/min} when the file records the pump programme
    src.note                   # a remark for the user (what is approximate / missing in this file)

Support level (see README):  .lcd (own reader, tested) - Agilent .D / .dx and Waters .raw (via the `rainbow` library, tested on
its sample files) - ANDI/netCDF .cdf, mzML, CSV/TXT (own readers) - Thermo .raw and Bruker .d (only through ThermoRawFileParser /
ProteoWizard msconvert when installed; not testable here).
"""
import base64
import glob
import logging
import os
import re
import shutil
import struct
import subprocess
import sys
import tempfile
import warnings
import zlib

import numpy as np

from lcd_reader import LCDFile

log = logging.getLogger('diakris')

ORGANIC = re.compile(r'acetonitrile|methanol|isopropanol|propanol|ethanol|tetrahydrofuran|thf|mecn|meoh|acn|organic', re.I)
ASCII_EXT = ('.csv', '.txt', '.tsv', '.asc')
DATA_FILTER = ('Chromatography data (*.lcd *.qgd *.cdf *.mzML *.raw *.dx *.csv *.txt *.tsv);;Shimadzu LabSolutions (*.lcd);;'
               'Shimadzu GCMSsolution (*.qgd);;'
               'ANDI / netCDF (*.cdf);;mzML (*.mzML);;ASCII tables (*.csv *.txt *.tsv);;All files (*.*)')


# ================================================================================================== recognising paths
def data_root(path):
    """A file picked inside a vendor data folder (e.g. analysis.baf in a Bruker .d, or a file of a Waters .raw) stands for
    that folder: the folder is what the readers open."""
    p = os.path.normpath(path)
    if os.path.isfile(p):
        parent = os.path.dirname(p)
        if os.path.basename(p) == 'Analysis.yep':           # also alone, without its .d folder (the tablet opens single files)
            return parent
        if parent.lower().endswith(('.d', '.raw')) and _kind(parent) is not None and _kind(p) in (None, 'ascii'):
            return parent
    return p


def kind_of(path):
    """'lcd' | 'agilent' | 'waters' | 'bruker' | 'dx' | 'thermo' | 'andi' | 'mzml' | 'labsolutions' | 'ascii' | None."""
    return _kind(data_root(path))


def _kind(path):
    p = os.path.normpath(path)
    low = p.lower()
    if os.path.isdir(p):
        if os.path.isfile(os.path.join(p, 'Analysis.yep')):
            return 'bruker'
        if low.endswith('.raw'):
            return 'waters' if (glob.glob(os.path.join(p, '_FUNC*')) or glob.glob(os.path.join(p, '_func*')) or
                                glob.glob(os.path.join(p, '_HEADER*'))) else None
        if low.endswith('.d'):
            if any(os.path.exists(os.path.join(p, n)) for n in ('analysis.tdf', 'analysis.baf', 'analysis.yep', 'Analysis.tdf', 'Analysis.baf',
                                                                'Analysis.yep')):
                return 'bruker'
            return 'agilent'
        return None
    if not os.path.isfile(p):
        return None
    if low.endswith('.lcd'): return 'lcd'
    if low.endswith('.qgd'): return 'qgd'
    if low.endswith('.cdf'): return 'andi'
    if low.endswith('.mzml'): return 'mzml'
    if low.endswith('.dx'): return 'dx'
    if low.endswith('.raw'): return 'thermo'
    if low.endswith(ASCII_EXT): return 'labsolutions' if is_labsolutions_ascii(p) else 'ascii'
    return None


def is_data_path(path):
    return kind_of(path) is not None


KIND_NAMES = {'lcd': 'Shimadzu LabSolutions .lcd', 'qgd': 'Shimadzu GCMSsolution .qgd', 'agilent': 'Agilent .D folder', 'waters': 'Waters .raw folder',
              'bruker': 'Bruker .d folder', 'dx': 'Agilent OpenLab .dx', 'thermo': 'Thermo .raw', 'andi': 'ANDI/netCDF .cdf',
              'mzml': 'mzML', 'labsolutions': 'LabSolutions ASCII export', 'ascii': 'ASCII table'}


def describe(path):
    """One-line summary without parsing the data."""
    k = kind_of(path)
    try:
        if os.path.isdir(path):
            size = sum(os.path.getsize(os.path.join(r, f)) for r, _d, fs in os.walk(path) for f in fs)
            names = sorted({os.path.splitext(f)[1].lower().lstrip('.') for f in os.listdir(path)} & {'uv', 'ch', 'ms', 'dat', 'sp', 'cg'})
            extra = f"contains {', '.join('.' + n for n in names)}" if names else ''
        else:
            size = os.path.getsize(path); extra = ''
    except OSError:
        size, extra = 0, ''
    return [KIND_NAMES.get(k, '?'), f'{size / 1e6:.1f} MB'] + ([extra] if extra else [])


def dir_size(path):
    return sum(os.path.getsize(os.path.join(r, f)) for r, _d, fs in os.walk(path) for f in fs)


# ====================================================================================================== base class
class Source:
    """The LCDFile interface for everything that is not an .lcd file."""
    format = ''
    ms_matrix = LCDFile.ms_matrix                           # same implementations: they only use events / scans / t_min
    eic = LCDFile.eic

    def __init__(self, path):
        self.path = os.path.normpath(path)
        b = os.path.basename(self.path)
        self.name = os.path.splitext(b)[0]
        self.has_ms = False
        self.scans, self.events = [], {}
        self.t_min = np.zeros(0); self.tic = np.zeros(0, dtype=np.int64); self.scan_event = np.zeros(0, dtype=int)
        self.note = ''
        self.unit_label = 'Absorbance (mAU)'
        self._pda = None

    def close(self): pass
    def __enter__(self): return self
    def __exit__(self, *a): self.close()
    def streams(self): return {}
    def method_gradient(self): return None

    def pda(self):
        if self._pda is None:
            self._pda = self._make_pda()
        return self._pda

    def _make_pda(self):
        raise NotImplementedError

    # --- helpers shared by the readers
    def _set_ms(self, events):
        """events: list of (t_min array, [(mz, intensity), ...])."""
        scans, tmins, ev = [], [], []
        for e, (tt, sc) in enumerate(events):
            scans += sc; tmins.append(np.asarray(tt, float)); ev += [e] * len(sc)
        if not scans:
            return
        self.scans = scans
        self.t_min = np.concatenate(tmins)
        self.scan_event = np.array(ev, dtype=int)
        self.tic = np.array([int(np.sum(i)) for _m, i in scans], dtype=np.int64)
        self.events = {int(e): np.where(self.scan_event == e)[0] for e in np.unique(self.scan_event)}
        self.has_ms = True


def _pseudo_pda(channels, fallback_note=''):
    """Single-wavelength traces -> a time x wavelength matrix with those wavelengths as columns.
    channels: list of (t_min, y_mAU, wavelength or None). Returns (t, wl, A, note)."""
    chans = sorted(channels, key=lambda c: -len(c[0]))
    t = np.asarray(chans[0][0], float)
    cols, wls, unknown = [], [], 0
    for tt, y, w_ in chans:
        y = np.interp(t, np.asarray(tt, float), np.asarray(y, float)) if len(tt) != len(t) or not np.allclose(tt, t) else np.asarray(y, float)
        if w_ is None:
            w_ = 200.0 + 2 * unknown; unknown += 1
        cols.append(y); wls.append(float(w_))
    order = np.argsort(wls); wls = np.array(wls)[order]; cols = [cols[i] for i in order]
    if len(wls) == 1:                                       # the viewer needs a wavelength axis with some width
        wls = np.array([wls[0] - 1.0, wls[0] + 1.0]); cols = [cols[0], cols[0]]
    else:
        for i in range(1, len(wls)):                        # strictly increasing
            if wls[i] <= wls[i - 1]: wls[i] = wls[i - 1] + 0.5
    A = np.stack(cols, axis=1).astype(np.float32)
    return t, wls, A


def _organic_points(rows, names):
    """rows: [(time or None for initial, [%A, %B, %C, %D...]), ...]; names: solvent name per channel. -> [(min, %organic)]"""
    idx = [i for i, n in enumerate(names) if n and ORGANIC.search(n)]
    if not idx:
        idx = [1] if len(names) > 1 else [0]                # conventional: channel B
    pts = []
    for tm, vals in rows:
        pts.append((0.0 if tm is None else float(tm), float(sum(vals[i] for i in idx if i < len(vals)))))
    pts.sort(key=lambda p: p[0])
    if pts and pts[0][0] > 0:
        pts.insert(0, (0.0, pts[0][1]))
    return pts


def agilent_method(folder):
    """Pump timetable from the method report acq.txt of an Agilent .D folder (None when there is none)."""
    f = next((os.path.join(folder, n) for n in os.listdir(folder) if n.lower() == 'acq.txt'), None)
    if not f:
        return None
    raw = open(f, 'rb').read()
    for enc in ('utf-16', 'utf-8', 'latin-1'):
        try:
            txt = raw.decode(enc); break
        except UnicodeError:
            continue
    names = {}
    for m in re.finditer(r'^\s*([A-D])\s+[\d.]+\s*%\s*(.*?)\s+(?:Yes|No)\s*$', txt, re.M):
        names[m.group(1)] = m.group(2)
    ch_names = [names.get(c, '') for c in 'ABCD']
    m = re.search(r'Timetable\s*\r?\n\s*Time\s+(.*?)\r?\n.*?\r?\n\s*-+\s*\r?\n((?:\s*[\d.]+\s+.*\r?\n)+)', txt, re.S)
    head = re.search(r'Timetable\s*\r?\n(.*?)\r?\n', txt)
    if not m:
        return None
    cols = m.group(1).split()
    rows = []
    for line in m.group(2).splitlines():
        parts = line.split()
        if not parts: continue
        try:
            vals = [float(x) for x in parts if x != '---']
        except ValueError:
            continue
        d = dict(zip(['Time'] + cols, vals))
        rows.append((d['Time'], [d.get(c, 0.0) for c in 'ABCD']))
    if not rows:
        return None
    flow = None
    fm = re.findall(r'^\s*[\d.]+\s+(?:[\d.]+\s+){4}([\d.]+)\s', m.group(2), re.M)
    if fm: flow = float(fm[0])
    # composition before the first timetable line: the 'Percent' block lists A, B, C, D (blank when unused)
    pre = re.search(r'Percent\s*\r?\n\s*%\s*\r?\n-+\r?\n((?:.*\r?\n){4})', txt)
    initial = None
    if pre:
        vals = []
        for l in pre.group(1).splitlines()[:4]:
            try: vals.append(float(l.strip()))
            except ValueError: vals.append(0.0)
        initial = (None, vals)
    pts = _organic_points(([initial] if initial else []) + rows, ch_names)
    return dict(points=pts, flow=flow, temperature=None)


def waters_method(folder):
    """Gradient table from _INLET.INF of a Waters .raw folder."""
    f = next((os.path.join(folder, n) for n in os.listdir(folder) if n.lower() == '_inlet.inf'), None)
    if not f:
        return None
    txt = open(f, 'rb').read().decode('latin-1', 'replace')
    names = [re.search(r'Solvent %s Name:\s*(.*)' % c, txt).group(1).strip() if re.search(r'Solvent %s Name:\s*(.*)' % c, txt) else '' for c in 'ABCD']
    g = re.search(r'\[Gradient Table\]\s*\r?\n\s*Time\(min\).*?\r?\n((?:\s*\d+\.\s+.*\r?\n)+)', txt)
    if not g:
        return None
    rows, flow = [], None
    for line in g.group(1).splitlines():
        parts = line.split()
        if len(parts) < 7: continue
        tm = None if parts[1].lower() == 'initial' else float(parts[1])
        try:
            flow = flow or float(parts[2])
            rows.append((tm, [float(x) for x in parts[3:7]]))
        except ValueError:
            continue
    if not rows:
        return None
    return dict(points=_organic_points(rows, names), flow=flow, temperature=None)


# ========================================================================================= Agilent / Waters (rainbow)
class RainbowSource(Source):
    def __init__(self, path, kind):
        super().__init__(path)
        try:
            import rainbow as rb
        except ImportError as ex:                           # pragma: no cover
            raise ImportError("Reading Agilent / Waters folders needs the 'rainbow-api' package (pip install rainbow-api).") from ex
        self.kind = kind; self.format = KIND_NAMES.get(kind, kind)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            self._d = rb.read(self.path)
        files = list(self._d.datafiles)
        two = lambda f: getattr(f.data, 'ndim', 0) == 2
        self._uv = [f for f in files if f.detector == 'UV' and two(f) and f.data.shape[1] >= 5]
        self._ch = [f for f in files if two(f) and f.data.shape[1] == 1]
        self._few = [f for f in files if f.detector == 'UV' and two(f) and 2 <= f.data.shape[1] < 5]
        ms = [f for f in files if f.detector == 'MS' and two(f) and f.data.shape[1] >= 2]
        events = []
        for f in ms:
            mz = np.asarray(f.ylabels, float)
            sc = []
            for row in f.data:
                nz = np.nonzero(row)[0]
                sc.append((mz[nz], row[nz].astype(np.int64)))
            events.append((np.asarray(f.xlabels, float), sc))
        self._set_ms(events)
        if not self._uv and not self._ch and not self._few and not self.has_ms:
            raise ValueError('No UV, MS or chromatogram data could be read from this folder.')
        self._grad = None

    def _make_pda(self):
        scale = 1e-3 if self.kind == 'waters' else 1.0          # Waters stores micro-absorbance units; the viewer works in mAU
        unit_note = ' Waters values are taken as micro-AU (converted to mAU).' if self.kind == 'waters' else ''
        if self._uv:
            f = max(self._uv, key=lambda f: f.data.size)
            wl = np.asarray(f.ylabels, float); t = np.asarray(f.xlabels, float); A = np.asarray(f.data, float) * scale
            o = np.argsort(wl)
            self.note = ((f'{len(self._uv)} UV data files found; showing {f.name}.' if len(self._uv) > 1 else '') + unit_note).strip()
            return t, wl[o], A[:, o].astype(np.float32)
        chans, kinds = [], set()
        for f in self._ch:                                      # single-column traces: one channel each
            sig = str(f.metadata.get('signal', '')) + ' ' + f.name
            m = re.search(r'Sig\s*=\s*(\d+)', sig) or re.search(r'(\d{3})\s*nm', sig)
            wv = float(m.group(1)) if m and f.detector == 'UV' else None
            chans.append((np.asarray(f.xlabels, float), np.asarray(f.data, float)[:, 0] * (scale if f.detector == 'UV' else 1.0), wv))
            kinds.add(f.detector)
        if not chans and self._few:                             # a few-column UV file: each column is a wavelength channel
            f = max(self._few, key=lambda f: f.data.shape[0])
            for k, wv in enumerate(f.ylabels):
                try: wv = float(wv)
                except (TypeError, ValueError): wv = None
                chans.append((np.asarray(f.xlabels, float), np.asarray(f.data, float)[:, k] * scale, wv)); kinds.add('UV')
        if chans:
            t, wl, A = _pseudo_pda(chans)
            what = '/'.join(sorted(kinds)) or 'detector'
            self.note = (f'No PDA spectra in this file: the chromatogram panel shows the {what} trace(s); the wavelength axis is a '
                         'placeholder (spectra are not meaningful).' + unit_note)
            if kinds != {'UV'}: self.unit_label = 'Signal (a.u.)'
            return t, wl, A
        t = self.t_min[self.events[0]]; y = self.tic[self.events[0]].astype(float)
        t2, wl, A = _pseudo_pda([(t, y, None)])
        self.note = 'MS-only file: the chromatogram panel shows the TIC (the wavelength axis is a placeholder).'
        self.unit_label = 'TIC (counts)'
        return t2, wl, A

    def method_gradient(self):
        try:
            return agilent_method(self.path) if self.kind == 'agilent' else waters_method(self.path) if self.kind == 'waters' else None
        except Exception:
            log.warning('Could not read the pump programme of %s', self.path, exc_info=True)
            return None


# ================================================================================================ ANDI / netCDF (.cdf)
class AndiSource(Source):
    format = 'ANDI/netCDF'

    def __init__(self, path):
        super().__init__(path)
        from scipy.io import netcdf_file
        nc = netcdf_file(self.path, 'r', mmap=False)
        try:
            v = nc.variables
            get = lambda k: np.array(v[k].data) if k in v else None     # .data: scalars too ([:] fails on 0-d variables)
            if 'mass_values' in v and 'scan_index' in v:
                self.kind = 'ms'
                idx = get('scan_index').astype(np.int64); mz = get('mass_values').astype(float); it = get('intensity_values').astype(float)
                cnt = get('point_count'); n = len(idx)
                end = np.append(idx[1:], len(mz)) if cnt is None else idx + cnt.astype(np.int64)
                tt = get('scan_acquisition_time').astype(float) / 60.0
                self._set_ms([(tt, [(mz[a:b], it[a:b].astype(np.int64)) for a, b in zip(idx, end)])])
                tic = get('total_intensity')
                if tic is not None and len(tic) == n:
                    self.tic = tic.astype(np.int64)
            elif 'ordinate_values' in v:
                self.kind = 'chrom'
                y = get('ordinate_values').astype(float)
                f = lambda a: float(getattr(v['ordinate_values'], a, 1.0)) if hasattr(v['ordinate_values'], a) else None
                sc, off = f('scale_factor'), f('add_offset')
                if sc is not None: y = y * sc
                if off is not None: y = y + off
                dt = float(np.atleast_1d(get('actual_sampling_interval'))[0]) if 'actual_sampling_interval' in v else 1.0
                t0 = float(np.atleast_1d(get('actual_delay_time'))[0]) if 'actual_delay_time' in v else 0.0
                self._chrom = (t0 / 60.0 + np.arange(len(y)) * dt / 60.0, y)
                self._det = ''.join(chr(c) for c in get('detector_name').ravel() if c) .strip() if 'detector_name' in v else ''
            else:
                raise ValueError('This .cdf is neither ANDI-MS (mass_values) nor ANDI-Chromatography (ordinate_values).')
        finally:
            nc.close()

    def _make_pda(self):
        if self.kind == 'chrom':
            m = re.search(r'(\d{3})', self._det or '')
            t, wl, A = _pseudo_pda([(self._chrom[0], self._chrom[1], float(m.group(1)) if m else None)])
            self.note = 'Single-channel chromatogram (no spectra): the wavelength axis is a placeholder.'
            self.unit_label = 'Signal (a.u.)'
            return t, wl, A
        t, wl, A = _pseudo_pda([(self.t_min[self.events[0]], self.tic[self.events[0]].astype(float), None)])
        self.note = 'MS-only file: the chromatogram panel shows the TIC (the wavelength axis is a placeholder).'
        self.unit_label = 'TIC (counts)'
        return t, wl, A


class QgdSource(Source):
    """Shimadzu GCMSsolution .qgd (GC-MS), read by shimadzu_qgd.py: the scans of one MS event; the chromatogram panel
    shows the TIC."""
    format = 'Shimadzu GCMSsolution (GC-MS)'
    defaults = dict(minw=0.5, smooth=3)                     # GC peaks are 1-3 s wide: the LC defaults (3 s, 5 points) miss them

    def __init__(self, path):
        super().__init__(path)
        import shimadzu_qgd
        r = shimadzu_qgd.read_qgd(self.path)
        if not r['scans']:
            raise ValueError('No scans in this .qgd file.')
        self._set_ms([(r['t_min'], r['scans'])])
        self.tic = r['tic']
        self.sample = r['sample']
        self.event_labels = ['MS scan']
        self.unit_label = 'TIC (counts)'
        self.note = 'GC-MS: the chromatogram panel shows the TIC (the wavelength axis is a placeholder).'

    def _make_pda(self):
        return _pseudo_pda([(self.t_min, self.tic.astype(float), None)])


# ======================================================================================================== mzML
_CV = {'ms level': 'MS:1000511', 'scan time': 'MS:1000016', 'positive': 'MS:1000130', 'negative': 'MS:1000129',
       'mz': 'MS:1000514', 'inten': 'MS:1000515', 'wave': 'MS:1000617', 'time': 'MS:1000595', 'f32': 'MS:1000521', 'f64': 'MS:1000523',
       'zlib': 'MS:1000574', 'none': 'MS:1000576', 'pda': 'MS:1000804', 'uv': 'MS:1000811'}


class MzmlSource(Source):
    format = 'mzML'

    def __init__(self, path):
        super().__init__(path)
        import xml.etree.ElementTree as ET
        ev_order, ev = [], {}
        pda_t, pda_wl, pda_rows = [], None, []
        self._chroms = {}
        for _e, el in ET.iterparse(self.path, events=('end',)):
            tag = el.tag.rsplit('}', 1)[-1]
            if tag == 'spectrum':
                self._spectrum(el, ev_order, ev, pda_t, pda_rows)
                el.clear()
            elif tag == 'chromatogram':
                self._chromatogram(el); el.clear()
        self._set_ms([(np.array(ev[k][0]), ev[k][1]) for k in ev_order])
        if pda_rows:
            wl = pda_rows[0][0]
            A = np.stack([np.interp(wl, w_, y) for w_, y in pda_rows])
            self._pda_raw = (np.array(pda_t), wl, A.astype(np.float32))
        else:
            self._pda_raw = None
        if not self.has_ms and not self._pda_raw and not self._chroms:
            raise ValueError('No spectra or chromatograms found in this mzML file.')

    @staticmethod
    def _arrays(el):
        out = {}
        for ba in (e for e in el.iter() if e.tag.rsplit('}', 1)[-1] == 'binaryDataArray'):
            acc = {c.get('accession') for c in ba if c.tag.rsplit('}', 1)[-1] == 'cvParam'}
            b = next((e for e in ba if e.tag.rsplit('}', 1)[-1] == 'binary'), None)
            data = base64.b64decode(b.text or '') if b is not None else b''
            if _CV['zlib'] in acc:
                data = zlib.decompress(data)
            arr = np.frombuffer(data, dtype='<f8' if _CV['f64'] in acc else '<f4').astype(float)
            for k in ('mz', 'inten', 'wave', 'time'):
                if _CV[k] in acc:
                    out[k] = arr
        return out

    @staticmethod
    def _cv(el):
        return {c.get('accession'): c for c in el.iter() if c.tag.rsplit('}', 1)[-1] == 'cvParam'}

    def _spectrum(self, el, ev_order, ev, pda_t, pda_rows):
        cv = self._cv(el); arr = self._arrays(el)
        st = cv.get(_CV['scan time'])
        tm = float(st.get('value', 0)) if st is not None else 0.0
        if st is not None and 'second' in (st.get('unitName') or '').lower():
            tm /= 60.0
        if 'wave' in arr and 'inten' in arr:                 # a PDA / UV spectrum
            pda_t.append(tm); pda_rows.append((arr['wave'], arr['inten']))
            return
        if 'mz' not in arr or 'inten' not in arr:
            return
        lvl = cv.get(_CV['ms level']); lvl = int(lvl.get('value', 1)) if lvl is not None else 1
        pol = '+' if _CV['positive'] in cv else '-' if _CV['negative'] in cv else ''
        key = (lvl, pol)
        if key not in ev:
            ev[key] = ([], []); ev_order.append(key)
        keep = arr['inten'] > 0
        ev[key][0].append(tm); ev[key][1].append((arr['mz'][keep], arr['inten'][keep].astype(np.int64)))

    def _chromatogram(self, el):
        arr = self._arrays(el)
        if 'time' in arr and 'inten' in arr:
            cv = self._cv(el)
            unit = next((c.get('unitName', '') for a, c in cv.items() if a == _CV['time']), '')
            tt = arr['time'] / 60.0 if 'second' in (unit or '').lower() else arr['time']       # the viewer works in minutes
            self._chroms[el.get('id', f'chrom{len(self._chroms)}')] = (tt, arr['inten'])

    def _make_pda(self):
        if self._pda_raw is not None:
            return self._pda_raw
        uv = {k: v for k, v in self._chroms.items() if 'tic' not in k.lower() and 'bpc' not in k.lower()}
        if uv:
            chans = []
            for k, (tt, y) in uv.items():
                m = re.search(r'(\d{3})', k)
                chans.append((tt, y, float(m.group(1)) if m else None))
            t, wl, A = _pseudo_pda(chans)
            self.note = 'UV chromatograms from the mzML (no PDA spectra): the wavelength axis holds those channels only.'
            self.unit_label = 'Signal (a.u.)'
            return t, wl, A
        if self.has_ms:
            t, wl, A = _pseudo_pda([(self.t_min[self.events[0]], self.tic[self.events[0]].astype(float), None)])
        else:
            tt, y = next(iter(self._chroms.values())); t, wl, A = _pseudo_pda([(tt, y, None)])
        self.note = 'MS-only file: the chromatogram panel shows the TIC (the wavelength axis is a placeholder).'
        self.unit_label = 'TIC (counts)'
        return t, wl, A


# ========================================================================================== ASCII (CSV / TXT / TSV)
class AsciiSource(Source):
    format = 'ASCII table'

    def __init__(self, path):
        super().__init__(path)
        from advisor_core import load_table
        df = load_table(self.path)
        if df.shape[1] < 2:
            raise ValueError('Need at least two numeric columns (time, signal).')
        self._matrix = None
        cols = list(df.columns)
        num_hdr = []
        for c in cols[1:]:
            try: num_hdr.append(float(str(c).replace(',', '.')))
            except ValueError: num_hdr = []; break
        if df.shape[1] >= 9 and len(num_hdr) == df.shape[1] - 1 and np.all(np.diff(num_hdr) > 0):     # header row = wavelengths
            self._matrix = (df.iloc[:, 0].to_numpy(float), np.array(num_hdr), df.iloc[:, 1:].to_numpy(float))
        elif df.shape[1] >= 9:                                                                         # first data row = wavelengths
            r0 = df.iloc[0, 1:].to_numpy(float)
            if np.all(np.diff(r0) > 0) and 150 <= r0[0] and r0[-1] <= 1200:
                self._matrix = (df.iloc[1:, 0].to_numpy(float), r0, df.iloc[1:, 1:].to_numpy(float))
        self._df = df

    def _make_pda(self):
        df = self._df
        if self._matrix is not None:
            t, wl, A = self._matrix
            t = t / 60.0 if t.max() > 240 else t
            return t, wl, A.astype(np.float32)
        t = df.iloc[:, 0].to_numpy(float); sec = t.max() > 240
        t = t / 60.0 if sec else t
        chans = []
        for c in df.columns[1:]:
            m = re.search(r'(\d{3})', str(c))
            chans.append((t, df[c].to_numpy(float), float(m.group(1)) if m else None))
        t2, wl, A = _pseudo_pda(chans)
        self.note = (f'ASCII chromatogram ({len(chans)} signal column(s), time read as {"seconds" if sec else "minutes"}): '
                     'no spectra, the wavelength axis is a placeholder.')
        self.unit_label = 'Signal'
        return t2, wl, A


# ==================================================================================== LabSolutions ASCII export
def read_text(path):
    """A text file as str: UTF-8 (with or without BOM), UTF-16 only when it has a BOM or NUL bytes, else Windows-1252
    (what LabSolutions writes, e.g. accented folder names in the header)."""
    with open(path, 'rb') as fh:
        raw = fh.read()
    if raw[:2] in (b'\xff\xfe', b'\xfe\xff') or b'\x00' in raw[:400]:
        return raw.decode('utf-16', 'replace')
    try:
        return raw.decode('utf-8-sig')
    except UnicodeDecodeError:
        return raw.decode('cp1252', 'replace')


def is_labsolutions_ascii(path):
    """LabSolutions 'ASCII output' (File > Export Data > ASCII): starts with a [Header] section."""
    try:
        with open(path, 'rb') as fh:
            head = fh.read(4096)
    except OSError:
        return False
    if b'\x00' in head[:400]:
        head = head.decode('utf-16', 'ignore').encode('ascii', 'ignore')
    head = head.lstrip(b'\xef\xbb\xbf \r\n\t')
    return head.startswith(b'[Header]') and b'LabSolutions' in head


def _num(v):
    try: return float(str(v).strip().replace(',', '.'))
    except ValueError: return None


def parse_labsolutions(text):
    """{section name: [lines]} in file order (repeated names get ' #2', ' #3')."""
    out, name = {}, None
    for line in text.splitlines():
        m = re.match(r'^\[(.+)\]\s*$', line)
        if m:
            name = m.group(1).strip(); k = 2
            while name in out:
                name = f'{m.group(1).strip()} #{k}'; k += 1
            out[name] = []
        elif name is not None:
            out[name].append(line.rstrip('\r\n'))
    return out


def _ls_blocks(lines):
    """Data blocks of one section: each 'R.Time (min)' header row with the numeric rows under it, plus the
    'key<TAB>value' parameters above it. Yields (params, header cells, rows array)."""
    params, i = {}, 0
    while i < len(lines):
        cells = lines[i].split('\t')
        if cells[0].strip().lower().startswith('r.time'):
            rows, j = [], i + 1
            while j < len(lines):
                vals = [_num(x) for x in lines[j].split('\t') if x.strip() != '']
                if not vals or any(v is None for v in vals):
                    break
                rows.append(vals); j += 1
            if rows:
                n = min(len(r) for r in rows)
                yield dict(params), [x.strip() for x in cells], np.array([r[:n] for r in rows], float)
            params, i = {}, j
            continue
        if len(cells) >= 2 and cells[0].strip():
            params[cells[0].strip()] = cells[1].strip()
        i += 1


def _corners(t, y, tol=0.6):
    """A sampled piecewise-linear trace (e.g. the pump's %B, often in whole %) -> its corner points [(t, y), ...]
    (Ramer-Douglas-Peucker: keep the point farthest from the chord while it is more than `tol` away)."""
    t = np.asarray(t, float); y = np.asarray(y, float)
    if len(t) < 2:
        return None
    keep, stack = {0, len(t) - 1}, [(0, len(t) - 1)]
    while stack:
        a, b = stack.pop()
        if b - a < 2:
            continue
        line = y[a] + (y[b] - y[a]) * (t[a:b + 1] - t[a]) / ((t[b] - t[a]) or 1)
        k = int(np.argmax(np.abs(y[a:b + 1] - line)))
        if abs(y[a + k] - line[k]) > tol:
            keep.add(a + k); stack += [(a, a + k), (a + k, b)]
    return [(round(float(t[i]), 4), round(float(y[i]), 3)) for i in sorted(keep)]


class LabSolutionsAsciiSource(Source):
    """Shimadzu LabSolutions ASCII export (.txt): every chromatogram section ([LC Chromatogram(...)], [PDA Multi
    Chromatogram(...)], [MS Chromatogram], ...) becomes a channel; a [PDA 3D] section, when exported, is the PDA matrix.
    Values = raw x 'Intensity Multiplier', except PDA sections: their intensities are written in uAU although labelled
    mAU with multiplier 1 (checked against the .lcd of the same run), so they are divided by 1000. The %B comes from an
    'LC Status Trace' of the B concentration when one was exported."""
    format = 'LabSolutions ASCII export'

    def __init__(self, path):
        super().__init__(path)
        sec = parse_labsolutions(read_text(self.path))
        smp = dict(l.split('\t', 1) for l in sec.get('Sample Information', []) if '\t' in l)
        self.sample = (smp.get('Sample Name') or '').strip()
        self.channels, self.matrix, self.grad_pts = [], None, None
        for name, lines in sec.items():
            low = name.lower()
            if 'status trace' in low:
                if re.search(r'b\.?\s*conc', low):
                    for _p, _h, rows in _ls_blocks(lines):
                        self.grad_pts = _corners(rows[:, 0], rows[:, 1])
                continue
            if 'chromatogram' not in low and not low.startswith('pda 3d'):
                continue
            pda = low.startswith('pda')
            for p, head, rows in _ls_blocks(lines):
                if len(rows) < 2:
                    continue
                mult = _num(p.get('Intensity Multiplier', '1')) or 1.0
                scale = mult * (1e-3 if pda and mult == 1.0 else 1.0)
                units = p.get('Intensity Units', '') or ('mAU' if pda else '')
                wls = [_num(x) for x in head[1:rows.shape[1]]]
                if rows.shape[1] > 8 and all(w is not None for w in wls):           # PDA 3D: the header row holds the nm
                    self.matrix = (rows[:, 0], np.array(wls, float), (rows[:, 1:] * scale).astype(np.float32))
                    continue
                self.channels.append(self._channel(name, p, rows[:, 0], rows[:, 1] * scale, units))
        if self.matrix is None and not self.channels:
            raise ValueError('No chromatogram in this LabSolutions export (export it with the chromatogram / PDA data ticked).')

    @staticmethod
    def _channel(name, p, t, y, units):
        inner = re.search(r'\((.*)\)', name); det = inner.group(1) if inner else name
        if name.lower().startswith('pda') and not det.lower().startswith('pda'):
            det = 'PDA ' + det
        wl = _num(p.get('Wavelength(nm)', '')); ex = _num(p.get('Ex. Wavelength(nm)', '')); em = _num(p.get('Em. Wavelength(nm)', ''))
        mz = p.get('m/z') or p.get('M/Z')
        if wl:
            label = f'{det} {wl:g} nm'
        elif ex and em:
            label = f'{det} Ex {ex:g} / Em {em:g} nm'
        elif mz:
            label = f'{det} m/z {mz}'
        else:
            label = det
        return dict(label=label, t=np.asarray(t, float), y=np.asarray(y, float), units=units.strip(), wl=wl or ex or None)

    def method_gradient(self):
        return dict(points=self.grad_pts, flow=None, temperature=None) if self.grad_pts and len(self.grad_pts) >= 2 else None

    def _make_pda(self):
        if self.matrix is not None:
            if self.channels:
                self.note = 'Also in the file: ' + ', '.join(c['label'] for c in self.channels) + ' (the PDA 3D data is shown).'
            return self.matrix
        t, wl, A = _pseudo_pda([(c['t'], c['y'], c['wl']) for c in self.channels])
        where = []
        for c in self.channels:                                  # which column of the wavelength axis holds which trace
            y = np.interp(t, c['t'], c['y'])
            j = int(np.argmin([np.abs(y - A[:, k]).max() for k in range(A.shape[1])]))
            where.append(f"{wl[j]:g} nm = {c['label']}" + (f" ({c['units']})" if c['units'] else ''))
        units = {c['units'] for c in self.channels}
        u = units.pop() if len(units) == 1 else ''
        self.unit_label = 'Absorbance (mAU)' if u == 'mAU' else f'Signal ({u})' if u else 'Signal'
        self.note = (f'LabSolutions ASCII export, {len(self.channels)} chromatogram(s), no spectra; on the wavelength axis: '
                     + '; '.join(where) + '.')
        return t, wl, A


# ============================================================================== Thermo .raw / Bruker .d (converters)
def _find_tool(names, extra_globs=()):
    for n in names:
        p = shutil.which(n)
        if p: return p
    here = os.path.dirname(os.path.abspath(sys.executable if getattr(sys, 'frozen', False) else __file__))
    for g in list(extra_globs) + [os.path.join(here, '*', n) for n in names] + [os.path.join(here, n) for n in names]:
        hit = sorted(glob.glob(g))
        if hit: return hit[-1]
    return None


def convert_to_mzml(path, kind):
    """Convert a Thermo .raw / Bruker .d to mzML with ThermoRawFileParser or ProteoWizard msconvert (must be installed).
    Returns the mzML path."""
    out = tempfile.mkdtemp(prefix='diakris_')
    try:
        return _convert_into(path, kind, out)
    except BaseException:
        shutil.rmtree(out, ignore_errors=True)
        raise


def _convert_into(path, kind, out):
    if kind == 'thermo':
        exe = _find_tool(['ThermoRawFileParser.exe', 'ThermoRawFileParser', 'thermorawfileparser'])
        if exe:
            cmd = ([exe] if not exe.lower().endswith('.exe') or sys.platform == 'win32' else ['mono', exe]) + ['-i', path, '-o', out, '-f', '1']
            subprocess.run(cmd, check=True, capture_output=True, timeout=1800)
            hit = glob.glob(os.path.join(out, '*.mzML')) + glob.glob(os.path.join(out, '*.mzml'))
            if hit: return hit[0]
    pf = [os.path.join(os.environ.get('ProgramFiles', 'C:\\Program Files'), 'ProteoWizard', '*', 'msconvert.exe'),
          os.path.join(os.environ.get('LOCALAPPDATA', ''), 'Apps', 'ProteoWizard*', 'msconvert.exe')]
    exe = _find_tool(['msconvert.exe', 'msconvert'], pf)
    if exe:
        subprocess.run([exe, path, '--mzML', '--zlib', '-o', out], check=True, capture_output=True, timeout=3600)
        hit = glob.glob(os.path.join(out, '*.mzML'))
        if hit: return hit[0]
    what = 'Thermo .raw' if kind == 'thermo' else 'Bruker .d'
    raise ValueError(f'{what} is a vendor format that needs the vendor\'s own libraries. Convert it to mzML first with ProteoWizard '
                     'MSConvert (https://proteowizard.sourceforge.io) or, for Thermo, ThermoRawFileParser '
                     '(https://github.com/compomics/ThermoRawFileParser), then open the .mzML file. If either tool is installed '
                     '(msconvert on the PATH, or ThermoRawFileParser.exe next to this program) the conversion is done for you.')


def _bruker_tic(path):
    """Bruker timsTOF .d: the TIC per frame straight from analysis.tdf (SQLite), no spectra."""
    import sqlite3
    f = next((os.path.join(path, n) for n in os.listdir(path) if n.lower() == 'analysis.tdf'), None)
    if not f:
        return None
    con = sqlite3.connect(f'file:{f}?mode=ro', uri=True)
    try:
        rows = con.execute('SELECT Time, SummedIntensities FROM Frames WHERE MsMsType = 0 ORDER BY Time').fetchall()
    finally:
        con.close()
    if not rows:
        return None
    a = np.array(rows, float)
    return a[:, 0] / 60.0, a[:, 1]


class ConvertedSource(MzmlSource):
    def __init__(self, path, kind):
        try:
            mz = convert_to_mzml(os.path.normpath(path), kind)
        except ValueError as ex:
            tic = _bruker_tic(path) if kind == 'bruker' else None
            if tic is None:
                if kind == 'bruker' and os.path.isfile(os.path.join(path, 'analysis.baf')):
                    import bruker_baf                       # say why the Bruker library route was not taken
                    raise ValueError(f'{ex} ({bruker_baf.why_unavailable()})') from ex
                raise
            Source.__init__(self, path)
            self._tic_only = tic; self._pda_raw = None; self._chroms = {}
            self.format = 'Bruker timsTOF (TIC only)'
            self.note = ('Only the TIC could be read from analysis.tdf (no spectra without Bruker\'s libraries); '
                         'convert with MSConvert to get the MS panels. The wavelength axis is a placeholder.')
            return
        try:
            MzmlSource.__init__(self, mz)                       # reads everything into memory ...
        finally:
            shutil.rmtree(os.path.dirname(mz), ignore_errors=True)  # ... so the converted copy can go at once
        self.path = os.path.normpath(path); self.name = os.path.splitext(os.path.basename(self.path.rstrip('/\\')))[0]
        self.format = KIND_NAMES[kind] + ' (converted to mzML)'

    def _make_pda(self):
        if getattr(self, '_tic_only', None):
            t, wl, A = _pseudo_pda([(self._tic_only[0], self._tic_only[1], None)])
            self.unit_label = 'TIC (counts)'
            return t, wl, A
        return MzmlSource._make_pda(self)


# ================================================================================== Bruker .d with analysis.baf
class BafSource(Source):
    """Bruker .d (micrOTOF / maXis / impact / amaZon ...) read with Bruker's Baf2Sql library (bruker_baf.py): MS scans
    only (centroided line spectra), one MS event per acquisition key; the chromatogram panel shows the TIC."""
    format = 'Bruker .d (BAF)'
    mz_grid = 1e4                                           # high resolution: spectra averaged on a 0.0001 m/z grid

    def __init__(self, path):
        super().__init__(path)
        r = self._read()
        if not r['events']:
            raise ValueError(f'No spectra in {self.data_file}.')
        self._set_ms([(t, [(m.astype(np.float32), i.astype(np.float32)) for m, i in sc]) for t, sc in r['events']])
        self.event_labels = r['labels']
        self.precursor = np.concatenate([np.asarray(p, float) for p in r['precursors']])
        self._profile_at = np.concatenate([np.asarray(p, np.int64) for p in r['profiles']]) if r.get('profiles') else None
        self.has_profile = self._profile_at is not None and bool((self._profile_at >= 0).any())
        self.spectrum_kinds = list(r.get('kinds') or [])    # per event: (line-spectrum scans, profile-maxima scans)
        p = r['props']
        self.instrument = ' '.join(x for x in (p.get('InstrumentVendor'), p.get('InstrumentName')) if x)
        self.sample = p.get('SampleName', '')
        self.format = self._format(p)
        import bruker_uv
        try:
            self._uv = bruker_uv.read_uv(self.path)
        except (OSError, ValueError):
            self._uv = []
        names = ', '.join(f'event {k + 1} = {lab}' for k, lab in enumerate(self.event_labels))
        if self._uv:
            self.unit_label = 'Absorbance (mAU)'
            wls = [f'{w_:.0f} nm' for _t, _y, w_ in self._uv if w_ is not None]
            self.note = f"UV channels from HyStar ({', '.join(wls) or 'wavelength not recorded'}); MS: {names}."
        else:
            self.unit_label = 'TIC (counts)'
            self.note = f'MS only: the chromatogram panel shows the TIC (the wavelength axis is a placeholder); {names}.'

    data_file = 'analysis.baf'

    def _read(self):
        import bruker_baf
        return bruker_baf.read_baf(self.path)

    def _format(self, p):
        return f'Bruker {p.get("InstrumentName") or ".d"} (BAF)'

    def _make_pda(self):
        if self._uv:
            return _pseudo_pda(self._uv)
        e = min(self.events); sel = self.events[e]
        tm, tic = self.t_min[sel], self.tic[sel].astype(float)
        if len(sel) < 8:                                    # an infusion: the mass spectra are the data (the viewer needs 8 points)
            t2 = np.linspace(tm[0], max(tm[-1], tm[0] + 0.07), 8); tic = np.interp(t2, tm, tic); tm = t2
            self.note += f' Only {len(sel)} scan(s) in this event: the chromatogram is just a placeholder.'
        t, wl, A = _pseudo_pda([(tm, tic, None)])
        return t, wl, A


class YepSource(BafSource):
    """Bruker ion-trap .d (amaZon / esquire / HCT) with an Analysis.yep, read by bruker_yep.py (no Bruker library)."""
    format = 'Bruker ion trap (YEP)'
    mz_grid = 100                                           # ion trap: spectra averaged on a 0.01 m/z grid
    data_file = 'Analysis.yep'

    def _read(self):
        import bruker_yep
        r = bruker_yep.read_yep(self.path)
        if not self.path.lower().endswith('.d'):            # Analysis.yep alone: the folder's name says nothing
            self.name = r['props'].get('SampleName') or 'Analysis'
        return r

    def _format(self, p):
        return 'Bruker ion trap (YEP)'

    def profile(self, i):
        """The profile (m/z, intensity) of scan i, read on demand: profile data are bulky and rarely needed."""
        import bruker_yep
        at = int(self._profile_at[i])
        return bruker_yep.read_profile(self.path, at) if at >= 0 else (np.zeros(0), np.zeros(0, np.float32))


# ======================================================================================================== dispatcher
def open_data(path):
    """Open any supported file / folder; returns an object with the LCDFile interface."""
    path = data_root(path)
    k = kind_of(path)
    if k == 'lcd':
        return LCDFile(path)
    if k in ('agilent', 'waters', 'dx'):
        return RainbowSource(path, k)
    if k == 'andi':
        return AndiSource(path)
    if k == 'qgd':
        return QgdSource(path)
    if k == 'mzml':
        return MzmlSource(path)
    if k == 'labsolutions':
        return LabSolutionsAsciiSource(path)
    if k == 'ascii':
        return AsciiSource(path)
    if k == 'bruker' and os.path.isfile(os.path.join(path, 'analysis.baf')):
        import bruker_baf                                  # Bruker's own Baf2Sql library, when it is installed
        if bruker_baf.available():
            return BafSource(path)
        log.info('Bruker .baf without Baf2Sql: %s', bruker_baf.why_unavailable())
    if k == 'bruker':
        import bruker_yep                                  # amaZon / esquire / HCT ion traps: Analysis.yep
        if bruker_yep.is_yep(path):
            return YepSource(path)
    if k in ('thermo', 'bruker'):
        return ConvertedSource(path, k)
    raise ValueError(f'Not a supported data file or folder: {path}')
