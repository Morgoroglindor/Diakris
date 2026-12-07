"""
batch.py - the same peak in every data file of a folder: one table, and an optional calibration line.

    measure(path, target, window)     one file -> dict(file, rt, area, height, fwhm) or dict(file, error)
    BatchDialog(parent, folder)       Tools > Batch peak table

target: dict(kind='uv', wl=, bw=) | dict(kind='eic', mz=, tol=) | dict(kind='tic'). The peak is the tallest one found in the
time window; areas are in the signal's unit x min, after an asls baseline for UV and for MS traces alike.
"""
import csv
import os

import numpy as np
from PyQt6 import QtCore, QtWidgets

from datasources import is_data_path, open_data
from pda_tools import auto_peaks, correct_baseline, extract_chromatogram, integrate_window, linear_fit, noise_sigma


def trace(src, target):
    """(t, y) of the target in an open source."""
    if target['kind'] == 'uv':
        t, wl, A = src.pda()
        if not float(wl[0]) - 2 <= target['wl'] <= float(wl[-1]) + 2:
            raise ValueError(f"{target['wl']:.0f} nm is outside this detector's range")
        return t, extract_chromatogram(wl, A, target['wl'], target.get('bw', 4.0))
    if not getattr(src, 'has_ms', False) or not src.events:
        raise ValueError('no MS data')
    e = min(src.events)
    if target['kind'] == 'tic':
        sel = src.events[e]
        return src.t_min[sel], src.tic[sel].astype(float)
    return src.eic(e, target['mz'], target['tol'])


def measure(path, target, window=None, fixed=False):
    """The peak of `target` in a file. window: (t0, t1) min or None for the whole run; fixed: integrate exactly the window
    instead of looking for the tallest peak inside it."""
    name = os.path.basename(path.rstrip('/\\'))
    try:
        with open_data(path) as src:
            t, y = trace(src, target)
        t = np.asarray(t, float); y = np.asarray(y, float)
        if len(y) < 8:
            raise ValueError('too few points')
        y = correct_baseline(y, 'asls', 1e7, 1e-3, t=t)[0]        # lambda per second: same baseline at any rate
        if fixed and window:
            q = integrate_window(t, y, window[0], window[1])
        else:
            thr = max(4 * noise_sigma(y), 0.02 * float(y.max()), 1e-12)
            peaks = auto_peaks(t, y, thr, t_range=tuple(window) if window else None)
            if not peaks:
                return dict(file=name, path=path, error='no peak in the window')
            q = max(peaks, key=lambda p: p['height'])
        return dict(file=name, path=path, rt=float(q['rt']), area=float(q['area_min']), height=float(q['height']),
                    fwhm=float(q['fwhm_s']))
    except Exception as ex:                                  # one bad file must not stop the batch
        return dict(file=name, path=path, error=str(ex))


def data_files(folder):
    """The data files directly inside a folder (and .d / .raw folders), by name."""
    return [os.path.join(folder, n) for n in sorted(os.listdir(folder), key=str.lower)
            if not n.startswith('.') and is_data_path(os.path.join(folder, n))]


def calibrate(rows):
    """rows: dicts with conc (or None) and area. -> linear_fit of area on concentration, and each file's back-calculated
    concentration under conc_found."""
    known = [(r['conc'], r['area']) for r in rows if r.get('conc') is not None and r.get('area') is not None]
    fit = linear_fit([a for a, _ in known], [b for _, b in known]) if len(known) >= 2 else None
    for r in rows:
        r['conc_found'] = ((r['area'] - fit['intercept']) / fit['slope']
                           if fit and fit['slope'] and r.get('area') is not None else None)
    return fit


class BatchDialog(QtWidgets.QDialog):
    COLS = ('File', 'RT (min)', 'Area', 'Height', 'FWHM (s)', 'Concentration', 'Found', 'Note')

    def __init__(self, parent=None, folder=''):
        super().__init__(parent)
        self.setWindowTitle('Batch peak table')
        self.resize(980, 620)
        self.rows = []
        f = QtWidgets.QFormLayout()
        self.folder = QtWidgets.QLineEdit(folder)
        b = QtWidgets.QPushButton('Choose…'); b.clicked.connect(self._choose)
        r = QtWidgets.QHBoxLayout(); r.addWidget(self.folder, 1); r.addWidget(b)
        f.addRow('Folder', r)
        self.kind = QtWidgets.QComboBox(); self.kind.addItems(['UV wavelength (nm)', 'EIC m/z (first MS event)', 'TIC (first MS event)'])
        self.value = QtWidgets.QDoubleSpinBox(); self.value.setRange(0, 100000); self.value.setDecimals(4); self.value.setValue(254)
        self.band = QtWidgets.QDoubleSpinBox(); self.band.setRange(0.001, 100); self.band.setDecimals(3); self.band.setValue(4)
        self.bandlab = QtWidgets.QLabel('Band width (nm)')
        self.kind.currentIndexChanged.connect(self._kind_changed)
        r = QtWidgets.QHBoxLayout()
        for x in (self.kind, self.value, self.bandlab, self.band):
            r.addWidget(x)
        r.addStretch(1)
        f.addRow('Signal', r)
        self.t0 = QtWidgets.QDoubleSpinBox(); self.t1 = QtWidgets.QDoubleSpinBox()
        for x in (self.t0, self.t1):
            x.setRange(0, 100000); x.setDecimals(3)
        self.fixed = QtWidgets.QCheckBox('Integrate exactly this window (else: the tallest peak in it)')
        r = QtWidgets.QHBoxLayout(); r.addWidget(self.t0); r.addWidget(QtWidgets.QLabel('to')); r.addWidget(self.t1)
        r.addWidget(QtWidgets.QLabel('min (0 to 0 = whole run)')); r.addWidget(self.fixed); r.addStretch(1)
        f.addRow('Time window', r)
        self.table = QtWidgets.QTableWidget(0, len(self.COLS)); self.table.setHorizontalHeaderLabels(self.COLS)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.itemChanged.connect(self._edited)
        self.fit = QtWidgets.QLabel('Type concentrations in the table (at least 2) for a calibration line.')
        run = QtWidgets.QPushButton('Run'); run.setDefault(True); run.clicked.connect(self.run)
        save = QtWidgets.QPushButton('Save CSV…'); save.clicked.connect(self.save)
        close = QtWidgets.QPushButton('Close'); close.clicked.connect(self.accept)
        r = QtWidgets.QHBoxLayout(); r.addWidget(self.fit, 1); r.addWidget(run); r.addWidget(save); r.addWidget(close)
        v = QtWidgets.QVBoxLayout(self); v.addLayout(f); v.addWidget(self.table, 1); v.addLayout(r)

    def _choose(self):
        p = QtWidgets.QFileDialog.getExistingDirectory(self, 'Folder with the data files', self.folder.text())
        if p:
            self.folder.setText(os.path.normpath(p))

    def _kind_changed(self, i):
        self.value.setEnabled(i != 2); self.band.setEnabled(i != 2)
        self.bandlab.setText('Band width (nm)' if i == 0 else '± m/z')
        self.value.setValue(254 if i == 0 else self.value.value()); self.band.setValue(4 if i == 0 else 0.5)

    def target(self):
        i = self.kind.currentIndex()
        if i == 0:
            return dict(kind='uv', wl=self.value.value(), bw=self.band.value())
        return dict(kind='eic', mz=self.value.value(), tol=self.band.value()) if i == 1 else dict(kind='tic')

    def run(self):
        try:
            files = data_files(self.folder.text())
        except OSError as ex:
            QtWidgets.QMessageBox.warning(self, 'Batch peak table', str(ex)); return
        win = (self.t0.value(), self.t1.value()) if self.t1.value() > self.t0.value() else None
        prog = QtWidgets.QProgressDialog('Reading the files…', 'Stop', 0, len(files), self)
        prog.setWindowModality(QtCore.Qt.WindowModality.WindowModal)
        self.rows = []
        for k, p in enumerate(files):
            prog.setValue(k); QtWidgets.QApplication.processEvents()
            if prog.wasCanceled():
                break
            self.rows.append(measure(p, self.target(), win, self.fixed.isChecked()))
        prog.setValue(len(files))
        self._fill()

    def _fill(self):
        fit = calibrate(self.rows)
        self.table.blockSignals(True)
        self.table.setRowCount(len(self.rows))
        fmt = lambda v, d: '' if v is None else f'{v:.{d}f}'
        for i, r in enumerate(self.rows):
            vals = (r['file'], fmt(r.get('rt'), 3), fmt(r.get('area'), 4), fmt(r.get('height'), 3), fmt(r.get('fwhm'), 1),
                    '' if r.get('conc') is None else f"{r['conc']:g}", fmt(r.get('conc_found'), 4), r.get('error', ''))
            for c, v in enumerate(vals):
                it = QtWidgets.QTableWidgetItem(v)
                if c != 5:
                    it.setFlags(it.flags() & ~QtCore.Qt.ItemFlag.ItemIsEditable)
                self.table.setItem(i, c, it)
        self.table.resizeColumnsToContents()
        self.table.blockSignals(False)
        self.fit.setText(f"Area = {fit['slope']:.5g} × conc + {fit['intercept']:.5g};  R² = {fit['r2']:.4f};  {fit['n']} standards"
                         if fit else 'Type concentrations in the table (at least 2) for a calibration line.')

    def _edited(self, item):
        if item.column() != 5 or item.row() >= len(self.rows):
            return
        try:
            self.rows[item.row()]['conc'] = float(item.text().replace(',', '.'))
        except ValueError:
            self.rows[item.row()]['conc'] = None
        self._fill()

    def save(self):
        if not self.rows:
            return
        p, _ = QtWidgets.QFileDialog.getSaveFileName(self, 'Save the table', os.path.join(self.folder.text(), 'batch_peaks.csv'),
                                                     'CSV (*.csv)')
        if p:
            write_csv(p, self.rows, self.fit.text())


def write_csv(path, rows, note=''):
    with open(path, 'w', newline='', encoding='utf-8-sig') as fh:
        w = csv.writer(fh)
        w.writerow(['file', 'RT (min)', 'area (unit*min)', 'height', 'FWHM (s)', 'concentration', 'found', 'note'])
        for r in rows:
            w.writerow([r['file']] + [r.get(k, '') if r.get(k) is not None else '' for k in ('rt', 'area', 'height', 'fwhm', 'conc', 'conc_found', 'error')])
        if note:
            w.writerow([]); w.writerow([note])
