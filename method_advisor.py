"""
Method advisor - suggests gradient (%B window, time, flow) changes for an HPLC / LC-MS method.

    python method_advisor.py [chromatogram.csv | file.lcd]

Input: chromatograms as CSV/TXT (time, signal) or Shimadzu .lcd (PDA wavelength), the gradient and flow used for
each run, and the column / system data. Two ways to get advice, both from the same window:
  * "Advise"   - rule-of-thumb checks on the current run(s) (window, k*, critical pair, flow, pressure, equilibration);
  * "Optimise" - Linear Solvent Strength model fitted to the peaks (1 run: S estimated; 2+ runs with different
                 gradient times: S fitted per compound) and a search for the fastest method that reaches the target Rs.
Predictions are approximate: always confirm with an experiment.
"""
import os
import sys

if sys.stdout is None:
    sys.stdout = open(os.devnull, 'w')
if sys.stderr is None:
    sys.stderr = open(os.devnull, 'w')

import numpy as np
from PyQt6 import QtCore, QtGui, QtWidgets
from PyQt6.QtCore import Qt
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure

import advisor_core as A
import datasources
import theme

ACCENT = '#8C2155'
COLUMN_PRESETS = {
    'C18 150 x 4.6 mm, 5 um': (150, 4.6, 5.0, 0.65),
    'C18 250 x 4.6 mm, 5 um': (250, 4.6, 5.0, 0.65),
    'C18 100 x 4.6 mm, 3 um': (100, 4.6, 3.0, 0.65),
    'C18 150 x 3.0 mm, 2.7 um core-shell': (150, 3.0, 2.7, 0.50),
    'C18 100 x 2.1 mm, 1.8 um': (100, 2.1, 1.8, 0.65),
    'C18 50 x 2.1 mm, 1.7 um': (50, 2.1, 1.7, 0.65),
    'Custom': None,
}


def spin(lo, hi, val, dec=2, step=None, suffix='', width=None):
    s = QtWidgets.QDoubleSpinBox()
    s.setRange(lo, hi); s.setDecimals(dec); s.setValue(val); s.setKeyboardTracking(False)
    s.setSingleStep(step if step else 10 ** -dec)
    if suffix: s.setSuffix(' ' + suffix)
    s.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
    return s


class ColumnPicker(QtWidgets.QDialog):
    """Which columns of a CSV are time and signal, and the time unit."""
    def __init__(self, df, parent=None):
        super().__init__(parent)
        self.setWindowTitle('Choose columns')
        f = QtWidgets.QFormLayout(self)
        self.x = QtWidgets.QComboBox(); self.y = QtWidgets.QComboBox()
        for c in df.columns:
            self.x.addItem(str(c)); self.y.addItem(str(c))
        self.y.setCurrentIndex(1 if df.shape[1] > 1 else 0)
        self.unit = QtWidgets.QComboBox(); self.unit.addItems(['min', 's'])
        self.unit.setCurrentIndex(1 if float(df.iloc[:, 0].max()) > 240 else 0)
        f.addRow('Time column', self.x); f.addRow('Signal column', self.y); f.addRow('Time unit', self.unit)
        b = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok | QtWidgets.QDialogButtonBox.StandardButton.Cancel)
        b.accepted.connect(self.accept); b.rejected.connect(self.reject); f.addRow(b)


class LcdPicker(QtWidgets.QDialog):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle('Chromatogram from the .lcd file (PDA)')
        f = QtWidgets.QFormLayout(self)
        self.wl = spin(190, 800, 254, 1, 1, 'nm'); self.bw = spin(1, 60, 4, 0, 1, 'nm')
        f.addRow('Wavelength', self.wl); f.addRow('Band width', self.bw)
        b = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok | QtWidgets.QDialogButtonBox.StandardButton.Cancel)
        b.accepted.connect(self.accept); b.rejected.connect(self.reject); f.addRow(b)


class OptThread(QtCore.QThread):
    done = QtCore.pyqtSignal(object)
    failed = QtCore.pyqtSignal(str)

    def __init__(self, args):
        super().__init__()
        self.args = args

    def run(self):
        try:
            self.done.emit(A.optimise(*self.args))
        except Exception as ex:                            # pragma: no cover
            self.failed.emit(f'{type(ex).__name__}: {ex}')


class AdvisorWindow(QtWidgets.QMainWindow):
    def __init__(self):
        super().__init__()
        theme.register_window(self)
        self.setWindowTitle('Method advisor')
        if not theme.restore_geometry(self, 'advisor'):
            self.resize(1450, 900)
        self.runs, self.cur = [], -1
        self.fit = self.eff = self.opt = self.sets = None
        self._lock = False
        self._thread = None
        self._advice_html = self._method_html = ''
        self._build()
        self._menu()
        theme.listeners.append(self._theme_changed)
        self.setAcceptDrops(True)

    # ---------------------------------------------------------------------------------------------- layout
    def _menu(self):
        m = self.menuBar().addMenu('&File')
        a = m.addAction('&Add chromatogram (CSV / .lcd)…'); a.setShortcut('Ctrl+O'); a.triggered.connect(self.add_files)
        a = m.addAction('Add Agilent .D / Waters .raw &folder…'); a.triggered.connect(self.add_folder)
        a = m.addAction('&Save suggested method (CSV)…'); a.setShortcut('Ctrl+S'); a.triggered.connect(self.save_method)
        m.addSeparator()
        a = m.addAction('E&xit'); a.triggered.connect(self.close)
        theme.add_menu(self, self.menuBar().addMenu('&View'))

    def _build(self):
        split = QtWidgets.QSplitter(Qt.Orientation.Horizontal)
        self.setCentralWidget(split)
        # ---- left: inputs
        self.tabs = QtWidgets.QTabWidget()
        self.tabs.addTab(self._tab_runs(), '1  Runs')
        self.tabs.addTab(self._tab_system(), '2  Column && system')
        self.tabs.addTab(self._tab_goals(), '3  Goals')
        self.tabs.addTab(self._tab_transfer(), 'Transfer')
        left = QtWidgets.QWidget(); lv = QtWidgets.QVBoxLayout(left); lv.setContentsMargins(4, 4, 4, 4)
        lv.addWidget(self.tabs, 1)
        row = QtWidgets.QHBoxLayout()
        self.btn_adv = QtWidgets.QPushButton('Advise (rules of thumb)'); self.btn_opt = QtWidgets.QPushButton('Optimise (model)')
        for b in (self.btn_adv, self.btn_opt):
            row.addWidget(b)
        self._style_buttons()
        self.btn_adv.clicked.connect(self.advise); self.btn_opt.clicked.connect(self.optimise)
        lv.addLayout(row)
        split.addWidget(left)
        # ---- right: plot + results
        right = QtWidgets.QSplitter(Qt.Orientation.Vertical)
        self.fig = Figure(figsize=(8, 5.2), dpi=100)
        self.canvas = FigureCanvasQTAgg(self.fig)
        right.addWidget(self.canvas)
        self.out = QtWidgets.QTabWidget()
        self.peak_tbl = QtWidgets.QTableWidget(0, 7)
        self.peak_tbl.setHorizontalHeaderLabels(['use', 'tR (min)', 'FWHM (s)', 'area', 'height', 'Rs to next', 'apparent N'])
        self.peak_tbl.itemChanged.connect(self._peak_toggled)
        self.out.addTab(self.peak_tbl, 'Peaks of the selected run')
        self.advice = QtWidgets.QTextBrowser(); self.out.addTab(self.advice, 'Advice')
        self.model_tbl = QtWidgets.QTableWidget(0, 7)
        self.model_tbl.setHorizontalHeaderLabels(['#', 'tR in runs (min)', 'log kw', 'S', 'k* (run 1)', '%B at elution (run 1)', 'misfit (min)'])
        self.out.addTab(self.model_tbl, 'Model fit')
        meth = QtWidgets.QWidget(); mv = QtWidgets.QVBoxLayout(meth)
        self.method_tbl = QtWidgets.QTableWidget(0, 3); self.method_tbl.setHorizontalHeaderLabels(['time (min)', '%B', 'flow (mL/min)'])
        self.method_txt = QtWidgets.QTextBrowser(); self.method_txt.setMaximumHeight(150)
        mv.addWidget(self.method_txt); mv.addWidget(self.method_tbl)
        self.out.addTab(meth, 'Suggested method')
        right.addWidget(self.out)
        right.setSizes([480, 380])
        split.addWidget(right)
        split.setSizes([470, 980])
        for t in (self.peak_tbl, self.model_tbl, self.method_tbl):
            t.horizontalHeader().setStretchLastSection(True)
        self.status = self.statusBar()
        self.status.showMessage('Add a chromatogram: File > Add chromatogram, or drag a CSV / .lcd onto the window.')
        self._redraw()

    def _tab_runs(self):
        w = QtWidgets.QWidget(); v = QtWidgets.QVBoxLayout(w)
        self.run_list = QtWidgets.QListWidget(); self.run_list.setMaximumHeight(110)
        self.run_list.currentRowChanged.connect(self._select_run)
        v.addWidget(QtWidgets.QLabel('Runs (same sample; for the model add runs with different gradient times):'))
        v.addWidget(self.run_list)
        r = QtWidgets.QHBoxLayout()
        b = QtWidgets.QPushButton('Add…'); b.clicked.connect(self.add_files); r.addWidget(b)
        b = QtWidgets.QPushButton('Remove'); b.clicked.connect(self.remove_run); r.addWidget(b)
        v.addLayout(r)
        g = QtWidgets.QGroupBox('Selected run: method used'); f = QtWidgets.QFormLayout(g)
        self.r_flow = spin(0.01, 10, 1.0, 3, 0.05, 'mL/min')
        self.r_flow.valueChanged.connect(self._run_edited)
        f.addRow('Flow', self.r_flow)
        self.grad = QtWidgets.QTableWidget(0, 2); self.grad.setHorizontalHeaderLabels(['time (min)', '%B'])
        self.grad.setMaximumHeight(150); self.grad.itemChanged.connect(self._run_edited)
        f.addRow('Gradient', self.grad)
        r = QtWidgets.QHBoxLayout()
        b = QtWidgets.QPushButton('+ row'); b.clicked.connect(lambda: self._grad_row(None)); r.addWidget(b)
        b = QtWidgets.QPushButton('- row'); b.clicked.connect(self._grad_del); r.addWidget(b)
        f.addRow('', r)
        v.addWidget(g)
        g = QtWidgets.QGroupBox('Peak detection'); f = QtWidgets.QFormLayout(g)
        self.p_k = spin(2, 100, 8, 0, 1); self.p_frac = spin(0, 50, 1.0, 1, 0.5, '% of tallest')
        self.p_w = spin(0, 120, 3, 1, 1, 's'); self.p_sm = spin(1, 41, 5, 0, 2)
        self.p_t0 = spin(0, 1000, 0, 2, 0.5, 'min'); self.p_t1 = spin(0, 1000, 0, 2, 0.5, 'min (0 = end)')
        self.p_bl = QtWidgets.QCheckBox('Remove baseline drift (asls)')
        for lab, wd in (('Threshold (x noise)', self.p_k), ('Minimum height', self.p_frac), ('Minimum width', self.p_w),
                        ('Smoothing (points)', self.p_sm), ('Ignore before', self.p_t0), ('Ignore after', self.p_t1)):
            f.addRow(lab, wd)
            wd.valueChanged.connect(self._detect_selected)
        self.p_bl.toggled.connect(self._detect_selected)
        f.addRow('', self.p_bl)
        v.addWidget(g)
        v.addStretch(1)
        return w

    def _tab_system(self):
        w = QtWidgets.QWidget(); v = QtWidgets.QVBoxLayout(w)
        g = QtWidgets.QGroupBox('Available column'); f = QtWidgets.QFormLayout(g)
        self.c_preset = QtWidgets.QComboBox(); self.c_preset.addItems(list(COLUMN_PRESETS))
        self.c_len = spin(10, 500, 150, 0, 5, 'mm'); self.c_id = spin(0.5, 30, 4.6, 1, 0.1, 'mm')
        self.c_dp = spin(0.5, 20, 5.0, 1, 0.1, 'um'); self.c_eps = spin(0.3, 0.9, 0.65, 2, 0.01)
        self.c_eps.setToolTip('Total porosity: V0 / geometric column volume. ~0.65 fully porous, ~0.5 core-shell. '
                              'Better: type a measured t0 below.')
        for lab, wd in (('Preset', self.c_preset), ('Length', self.c_len), ('Inner diameter', self.c_id),
                        ('Particle size', self.c_dp), ('Total porosity', self.c_eps)):
            f.addRow(lab, wd)
        self.c_preset.currentTextChanged.connect(self._preset)
        v.addWidget(g)
        g = QtWidgets.QGroupBox('System and mobile phase'); f = QtWidgets.QFormLayout(g)
        self.s_org = QtWidgets.QComboBox(); self.s_org.addItems(['ACN', 'MeOH'])
        self.s_dwell = spin(0, 10, 0.8, 2, 0.1, 'mL'); self.s_t0 = spin(0, 30, 0, 3, 0.05, 'min (0 = calculate)')
        self.s_temp = spin(5, 90, 30, 0, 5, 'degC'); self.s_pmax = spin(50, 1500, 400, 0, 50, 'bar')
        self.s_dm = spin(0.1, 5, 1.0, 2, 0.1, 'x 1e-9 m2/s'); self.s_mw = spin(50, 3000, 300, 0, 50, 'g/mol')
        self.s_match = QtWidgets.QComboBox(); self.s_match.addItems(['order of elution', 'peak area x flow'])
        self.s_match.setToolTip('How peaks are paired between runs. Use area when the elution order changes between gradients '
                                '(same injection = same area x flow).')
        for lab, wd in (('Organic modifier (B)', self.s_org), ('Dwell volume', self.s_dwell), ('Measured t0', self.s_t0),
                        ('Temperature', self.s_temp), ('Pressure limit', self.s_pmax), ('Diffusion coefficient', self.s_dm),
                        ('Typical molar mass', self.s_mw), ('Match peaks between runs by', self.s_match)):
            f.addRow(lab, wd)
        v.addWidget(g)
        v.addWidget(QtWidgets.QLabel('Dwell volume: from the instrument manual, or measure it with a 0 -> 100% B step\nof acetone/UV-absorbing B. '
                                     'Measured t0: first disturbance of the baseline\nor an unretained marker (uracil) at the flow of run 1.'))
        v.addStretch(1)
        return w

    def _tab_goals(self):
        w = QtWidgets.QWidget(); v = QtWidgets.QVBoxLayout(w)
        g = QtWidgets.QGroupBox('Targets and limits'); f = QtWidgets.QFormLayout(g)
        self.g_rs = spin(0.8, 5, 1.8, 1, 0.1); self.g_time = spin(2, 240, 30, 0, 5, 'min')
        self.g_fmin = spin(0.01, 10, 0.3, 2, 0.1, 'mL/min'); self.g_fmax = spin(0.01, 10, 1.5, 2, 0.1, 'mL/min')
        self.g_pmin = spin(0, 95, 5, 0, 5, '% B'); self.g_pmax = spin(5, 100, 95, 0, 5, '% B')
        self.g_seg = QtWidgets.QCheckBox('Allow a two-slope gradient (slower slope in the middle)')
        self.g_fix = QtWidgets.QCheckBox('Keep the flow of run 1 (change only the gradient)')
        self.g_eq = spin(2, 30, 8, 0, 1, 'column volumes')
        for lab, wd in (('Minimum resolution (neighbours)', self.g_rs), ('Last peak before', self.g_time),
                        ('Flow range, from', self.g_fmin), ('to', self.g_fmax), ('%B limits, from', self.g_pmin), ('to', self.g_pmax),
                        ('Re-equilibration', self.g_eq)):
            f.addRow(lab, wd)
        f.addRow('', self.g_seg); f.addRow('', self.g_fix)
        v.addWidget(g)
        v.addWidget(QtWidgets.QLabel('Advise: checks the run(s) against rules of thumb.\nOptimise: fits the retention model to your peaks and\n'
                                     'searches %B start/end, gradient time and flow for the\nshortest method that meets the targets within the pressure limit.'))
        v.addStretch(1)
        return w

    def _tab_transfer(self):
        w = QtWidgets.QWidget(); v = QtWidgets.QVBoxLayout(w)
        g = QtWidgets.QGroupBox('Move the selected run\'s method to another column'); f = QtWidgets.QFormLayout(g)
        self.t_len = spin(10, 500, 100, 0, 5, 'mm'); self.t_id = spin(0.5, 30, 2.1, 1, 0.1, 'mm')
        self.t_dp = spin(0.5, 20, 1.8, 1, 0.1, 'um'); self.t_eps = spin(0.3, 0.9, 0.65, 2, 0.01)
        self.t_flow = spin(0, 10, 0, 3, 0.05, 'mL/min (0 = same linear velocity)')
        for lab, wd in (('Length', self.t_len), ('Inner diameter', self.t_id), ('Particle size', self.t_dp),
                        ('Total porosity', self.t_eps), ('New flow', self.t_flow)):
            f.addRow(lab, wd)
        b = QtWidgets.QPushButton('Transfer'); b.clicked.connect(self.do_transfer); f.addRow('', b)
        v.addWidget(g)
        v.addWidget(QtWidgets.QLabel('Keeps the gradient volume per column volume (same k* and\nselectivity); times scale with column volume and flow.'))
        v.addStretch(1)
        return w

    # ------------------------------------------------------------------------------------------------ state
    def column(self):
        return A.Column(self.c_len.value(), self.c_id.value(), self.c_dp.value(), self.c_eps.value())

    def system(self):
        r = self.runs[0] if self.runs else None
        return A.System(self.s_dwell.value(), self.s_temp.value(), self.s_org.currentText(), self.s_dm.value() * 1e-9,
                        self.s_pmax.value(), self.s_mw.value(), self.s_t0.value(), r.flow if r else 0.0)

    def goals(self):
        return A.Goals(self.g_rs.value(), self.g_time.value(), self.g_fmin.value(), self.g_fmax.value(), self.g_pmin.value() / 100,
                       self.g_pmax.value() / 100, self.g_seg.isChecked(), self.g_eq.value(), self.g_fix.isChecked())

    def _preset(self, name):
        p = COLUMN_PRESETS.get(name)
        if p:
            for wd, v in zip((self.c_len, self.c_id, self.c_dp, self.c_eps), p):
                wd.setValue(v)

    # ----------------------------------------------------------------------------------------------- loading
    def dragEnterEvent(self, e):
        if e.mimeData().hasUrls(): e.acceptProposedAction()

    def dropEvent(self, e):
        for u in e.mimeData().urls():
            self.add_path(u.toLocalFile())

    def add_files(self):
        paths, _ = QtWidgets.QFileDialog.getOpenFileNames(self, 'Add chromatogram(s)', '',
                                                          datasources.DATA_FILTER)
        for p in paths:
            self.add_path(p)

    def add_folder(self):
        p = QtWidgets.QFileDialog.getExistingDirectory(self, 'Add an Agilent .D or Waters .raw folder')
        if p:
            self.add_path(p)

    def add_path(self, path):
        try:
            if datasources.kind_of(path) not in (None, 'ascii'):          # .lcd, Agilent / Waters folders, .cdf, mzML, Thermo / Bruker (converted)
                from pda_tools import extract_chromatogram
                with datasources.open_data(path) as src:
                    t, wl, Am = src.pda(); note = src.note; grad = src.method_gradient()
                    if note: self.status.showMessage(note, 12000)
                    d = LcdPicker(self)
                    if not d.exec(): return
                y = extract_chromatogram(wl, Am, d.wl.value(), d.bw.value())
                name = f'{src.name} {d.wl.value():.0f} nm' if wl[-1] - wl[0] > 5 else src.name
                self.add_run_arrays(name, t, y, (grad or {}).get('flow'), (grad or {}).get('points'))
                return
            else:
                df = A.load_table(path)
                if df.shape[1] < 2:
                    raise ValueError('Need at least two numeric columns (time, signal).')
                d = ColumnPicker(df, self)
                if df.shape[1] > 2 and not d.exec(): return
                x = df[df.columns[d.x.currentIndex()]].to_numpy(float); y = df[df.columns[d.y.currentIndex()]].to_numpy(float)
                t = x / 60.0 if d.unit.currentText() == 's' else x
                name = os.path.splitext(os.path.basename(path))[0]
        except Exception as ex:
            QtWidgets.QMessageBox.critical(self, 'Method advisor', f'Could not read {os.path.basename(path)}:\n{ex}')
            return
        self.add_run_arrays(name, t, y)

    def add_run_arrays(self, name, t, y, flow=None, gradient=None):
        """Add a chromatogram given as arrays (also used by the LC viewer's 'Send to method advisor').
        gradient: optional [(min, %B), ...] (the viewer passes the programme stored in the .lcd method)."""
        t = np.asarray(t, float); y = np.asarray(y, float)
        prev = self.runs[-1] if self.runs else None
        prog = (A.Program([(a, b / 100.0) for a, b in gradient]) if gradient else
                A.Program(prev.program.as_table()) if prev else A.Program([(0, 0.05), (min(20.0, float(t[-1]) * 0.8), 0.95)]))
        run = A.Run(name, t, y, flow if flow else (prev.flow if prev else 1.0), prog)
        self.runs.append(run)
        self.run_list.addItem(name)
        self.run_list.setCurrentRow(len(self.runs) - 1)
        self._detect(run)
        self._show_peaks(); self._redraw()
        self.status.showMessage(f'{name}: {len(run.peaks)} peaks. Enter the flow and gradient used for this run (tab 1).')
        self.show(); self.raise_(); self.activateWindow()

    def remove_run(self):
        i = self.run_list.currentRow()
        if i >= 0:
            self.runs.pop(i); self.run_list.takeItem(i)
            self.fit = self.opt = None
            self._select_run(self.run_list.currentRow())

    def _select_run(self, i):
        self.cur = i
        self._lock = True
        if 0 <= i < len(self.runs):
            r = self.runs[i]
            self.r_flow.setValue(r.flow)
            self.grad.setRowCount(0)
            for tt, ph in r.program.as_table():
                self._grad_row((tt, ph * 100))
        else:
            self.grad.setRowCount(0)
        self._lock = False
        self._show_peaks(); self._redraw()

    def _grad_row(self, vals):
        lock = self._lock; self._lock = True
        i = self.grad.rowCount(); self.grad.insertRow(i)
        if vals is None:
            last = [float(self.grad.item(i - 1, c).text()) for c in (0, 1)] if i else [0, 5]
            vals = (last[0] + 5, min(last[1] + 10, 100))
        for c, v in enumerate(vals):
            self.grad.setItem(i, c, QtWidgets.QTableWidgetItem(f'{v:g}'))
        self._lock = lock
        if not lock: self._run_edited()

    def _grad_del(self):
        r = self.grad.currentRow()
        if r >= 0 and self.grad.rowCount() > 2:
            self.grad.removeRow(r); self._run_edited()

    def _run_edited(self, *_):
        if self._lock or not (0 <= self.cur < len(self.runs)):
            return
        try:
            pts = [(float(self.grad.item(i, 0).text()), float(self.grad.item(i, 1).text()) / 100) for i in range(self.grad.rowCount())]
            if len(pts) < 2: return
            r = self.runs[self.cur]
            r.program = A.Program(pts); r.flow = self.r_flow.value()
            self.fit = self.opt = None
            self._redraw()
        except (ValueError, AttributeError):
            pass

    # --------------------------------------------------------------------------------------------- peaks
    def _detect(self, run):
        t1 = self.p_t1.value() or None
        rng = (self.p_t0.value(), t1 if t1 else float(run.t[-1]))
        run.peaks, run.noise = A.detect_peaks(run.t, run.y, self.p_k.value(), self.p_frac.value() / 100, self.p_w.value(),
                                              int(self.p_sm.value()), rng, self.p_bl.isChecked())

    def _detect_selected(self, *_):
        if 0 <= self.cur < len(self.runs):
            self._detect(self.runs[self.cur]); self.fit = self.opt = None
            self._show_peaks(); self._redraw()

    def _show_peaks(self):
        self._lock = True
        t = self.peak_tbl; t.setRowCount(0)
        if 0 <= self.cur < len(self.runs):
            r = self.runs[self.cur]
            ps = sorted(r.peaks, key=lambda p: p['rt'])
            rs, _ = A.resolutions([p['rt'] for p in ps], [p['fwhm_s'] for p in ps]) if len(ps) > 1 else (np.zeros(0), None)
            col = self.column(); N = lambda p: 5.54 * (p['rt'] / (p['fwhm_s'] / 60.0)) ** 2 if p['fwhm_s'] > 0 else float('nan')
            for i, p in enumerate(ps):
                t.insertRow(i)
                it = QtWidgets.QTableWidgetItem(); it.setFlags(Qt.ItemFlag.ItemIsUserCheckable | Qt.ItemFlag.ItemIsEnabled)
                it.setCheckState(Qt.CheckState.Checked if p.get('use', True) else Qt.CheckState.Unchecked); it.setData(Qt.ItemDataRole.UserRole, id(p))
                t.setItem(i, 0, it)
                vals = [p['rt'], p['fwhm_s'], p['area_min'], p['height'], rs[i] if i < len(rs) else float('nan'), N(p)]
                for c, v in enumerate(vals, 1):
                    x = QtWidgets.QTableWidgetItem('' if v != v else f'{v:.3f}' if c < 5 else f'{v:.2f}' if c == 5 else f'{v:.0f}')
                    x.setFlags(Qt.ItemFlag.ItemIsEnabled); x.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
                    t.setItem(i, c, x)
                    if c == 5 and v == v and v < 1.5:
                        x.setForeground(QtGui.QColor(theme.T['err']))
        self._lock = False

    def _peak_toggled(self, item):
        if self._lock or item.column() != 0 or not (0 <= self.cur < len(self.runs)):
            return
        ps = sorted(self.runs[self.cur].peaks, key=lambda p: p['rt'])
        ps[item.row()]['use'] = item.checkState() == Qt.CheckState.Checked
        self.fit = self.opt = None
        self._redraw()

    # --------------------------------------------------------------------------------------------- analysis
    def _need_runs(self):
        if not self.runs:
            QtWidgets.QMessageBox.information(self, 'Method advisor', 'Add a chromatogram first.')
            return False
        for r in self.runs:
            if r.program is None or len(r.used()) < 2:
                QtWidgets.QMessageBox.information(self, 'Method advisor', f'Run "{r.name}": need at least two ticked peaks.')
                return False
        return True

    def _fit(self):
        col, sy = self.column(), self.system()
        fit = A.fit_lss(self.runs, col, sy, match='area' if self.s_match.currentIndex() == 1 else 'order')
        eff = A.efficiency_factor(self.runs, fit, col, sy)
        self.fit, self.eff = fit, eff
        self._show_model()
        return col, sy, fit, eff

    def advise(self):
        if not self._need_runs(): return
        try:
            col, sy, fit, eff = self._fit()
            lines = A.advise(self.runs, fit, col, sy, self.goals(), eff)
        except Exception as ex:
            QtWidgets.QMessageBox.warning(self, 'Method advisor', str(ex)); return
        html = '<h3>Advice from the current run(s)</h3><ul>' + ''.join(f'<li>{_esc(l)}</li>' for l in lines) + '</ul>'
        if fit['notes']:
            html += '<p style="color:#B3261E"><b>Model notes:</b><br>' + '<br>'.join(_esc(n) for n in fit['notes']) + '</p>'
        html += ('<p style="color:#6B6F78">Statements about k*, resolution and elution %B come from the fitted retention model '
                 f'({"S fitted from several runs" if fit["multi"] else "S estimated from the molar mass"}). '
                 f'Efficiency factor used: {eff:.2f} of the theoretical plate number.</p>')
        self._advice_html = html; self.advice.setHtml(_th(html)); self.out.setCurrentWidget(self.advice)
        self._redraw()

    def optimise(self):
        if not self._need_runs(): return
        try:
            col, sy, fit, eff = self._fit()
        except Exception as ex:
            QtWidgets.QMessageBox.warning(self, 'Method advisor', str(ex)); return
        self.btn_opt.setEnabled(False); self.status.showMessage('Optimising… (a few seconds)')
        self._ctx = (col, sy, fit, eff)
        self._thread = OptThread((fit, self.runs[0], col, sy, self.goals(), eff))
        self._thread.done.connect(self._opt_done); self._thread.failed.connect(self._opt_failed)
        self._thread.start()

    def _opt_failed(self, msg):
        self.btn_opt.setEnabled(True); self.status.showMessage('Optimisation failed.')
        QtWidgets.QMessageBox.warning(self, 'Method advisor', msg)

    def _opt_done(self, opt):
        self.btn_opt.setEnabled(True)
        self.opt = opt
        col, sy, fit, eff = self._ctx
        g = self.goals(); pr = opt['pred']; rows = A.method_table(opt['program'], opt['flow'], col, g)
        base = self.runs[0]
        cur = A.predict(fit, base.program, base.flow, col, sy, eff, tmax=max(p['rt'] for p in base.used()) * 1.6 + 10)
        last = float(pr['tR'].max()); tcycle = rows[-1][0]
        ok = pr['rs_min'] >= g.rs_target * 0.98 and last <= g.max_runtime * 1.02
        gt = opt['program']
        txt = (f"<b>Suggested: {gt.phi0 * 100:.0f} -> {gt.phif * 100:.0f}% B in {gt.tend:.1f} min at {opt['flow']:.2f} mL/min</b>"
               + (f" (two-slope: {gt.phi[1] * 100:.0f}% B at {gt.t[1]:.1f} min)" if len(gt.t) == 3 else '') + '<br>'
               f"Predicted: last peak at {last:.1f} min, smallest neighbour Rs {pr['rs_min']:.2f} (target {g.rs_target:g}); "
               f"current method on the same model: last peak {float(cur['tR'].max()):.1f} min, Rs {cur['rs_min']:.2f}.<br>"
               f"Cycle time with wash and {g.reequil_cv:g}-CV re-equilibration: {tcycle:.1f} min. Estimated pressure {opt['pressure']:.0f} bar "
               f"(limit {sy.max_pressure:.0f}); t0 {pr['t0']:.2f} min, dwell {pr['tD']:.2f} min.<br>")
        if not ok:
            txt += ('<span style="color:#B3261E">The target could not be met within the limits: this is the best compromise the model found. '
                    'Relax the run time / flow limits'
                    + (', or add a second run (different gradient time) so the model can judge selectivity.' if not fit['multi'] else
                       ', or the pair is limited by selectivity (change modifier, temperature, pH or column).') + '</span><br>')
        if not fit['multi']:
            txt += '<span style="color:#B3261E">Based on one run (S estimated): treat as a starting point and refine with a second run.</span><br>'
        txt += ('<span style="color:#6B6F78">Confirm experimentally. If Rs differs, enter the new run (tab 1) with its gradient and re-run the model: '
                'more runs make it more accurate. The model does not know about peaks that already co-elute in the data.</span>')
        self._method_html = txt; self.method_txt.setHtml(_th(txt))
        self.method_tbl.setRowCount(0)
        for i, row in enumerate(rows):
            self.method_tbl.insertRow(i)
            for c, v in enumerate(row):
                it = QtWidgets.QTableWidgetItem(f'{v:g}'); it.setFlags(Qt.ItemFlag.ItemIsEnabled); self.method_tbl.setItem(i, c, it)
        self._rows = rows
        self.out.setCurrentIndex(3)
        self.status.showMessage('Done.' if ok else 'Done (target not fully met, see Suggested method).')
        self._redraw()

    def _show_model(self):
        f = self.fit; t = self.model_tbl; t.setRowCount(0)
        base = self.runs[0]; col, sy = self.column(), self.system()
        t0 = A.dead_time(col, base.flow, sy); tD = sy.dwell_volume / base.flow
        m = A.retention(f['logkw'], f['S'], base.program, t0, tD, 1.6 * f['obs'][0].max() + 5)
        for i in range(len(f['logkw'])):
            t.insertRow(i)
            vals = [str(i + 1), ', '.join(f'{x:.2f}' for x in f['obs'][:, i]), f'{f["logkw"][i]:.2f}', f'{f["S"][i]:.2f}' + ('' if f['multi'] else ' (est.)'),
                    f'{m["ke"][i]:.1f}', f'{100 * m["phie"][i]:.0f}', f'{f["residual"][i]:.3f}']
            for c, v in enumerate(vals):
                it = QtWidgets.QTableWidgetItem(v); it.setFlags(Qt.ItemFlag.ItemIsEnabled); t.setItem(i, c, it)

    def do_transfer(self):
        if not (0 <= self.cur < len(self.runs)):
            return
        r = self.runs[self.cur]
        new = A.Column(self.t_len.value(), self.t_id.value(), self.t_dp.value(), self.t_eps.value())
        prog, f = A.transfer(self.column(), r.flow, r.program, self.system(), new, self.t_flow.value() or None)
        rows = A.method_table(prog, f, new, self.goals())
        P = A.pressure(new, f, prog, self.system())
        self._method_html = ''; self.method_txt.setHtml(f'<b>Transferred method for {new.length:g} x {new.id:g} mm, {new.dp:g} um at {f:.3f} mL/min</b><br>'
                                f'Estimated pressure {P:.0f} bar (limit {self.s_pmax.value():.0f}). Remember the dwell volume of that system: '
                                'the gradient delay in time changes with flow, so a short isocratic hold may be needed to match the start.')
        self.method_tbl.setRowCount(0)
        for i, row in enumerate(rows):
            self.method_tbl.insertRow(i)
            for c, v in enumerate(row):
                it = QtWidgets.QTableWidgetItem(f'{v:g}'); it.setFlags(Qt.ItemFlag.ItemIsEnabled); self.method_tbl.setItem(i, c, it)
        self._rows = rows; self.out.setCurrentIndex(3)

    def save_method(self):
        rows = getattr(self, '_rows', None)
        if not rows:
            QtWidgets.QMessageBox.information(self, 'Method advisor', 'Nothing to save yet: run Optimise or Transfer first.'); return
        p, _ = QtWidgets.QFileDialog.getSaveFileName(self, 'Save method', 'suggested_method.csv', 'CSV (*.csv)')
        if p:
            with open(p, 'w', encoding='utf-8') as fh:
                fh.write('# suggested gradient; time (min), %B, flow (mL/min)\ntime_min,percent_B,flow_mL_min\n')
                fh.writelines(f'{a:g},{b:g},{c:g}\n' for a, b, c in rows)
            self.status.showMessage(f'Saved {p}')

    def closeEvent(self, e):
        theme.save_geometry(self, 'advisor')
        super().closeEvent(e)

    def _style_buttons(self):
        import qtwidgets
        for b in (self.btn_adv, self.btn_opt):                 # accent buttons: colours from the application stylesheet
            qtwidgets.style_role(b, 'pdaPrimary')
            b.setMinimumHeight(30)

    def _theme_changed(self):
        if self._advice_html: self.advice.setHtml(_th(self._advice_html))
        if self._method_html: self.method_txt.setHtml(_th(self._method_html))
        if 0 <= self.cur < len(self.runs):
            self._show_peaks()                                 # the low-Rs values are coloured for the theme
        self._redraw()

    # ------------------------------------------------------------------------------------------------ plot
    def _redraw(self):
        import matplotlib
        with matplotlib.rc_context(theme.mpl_rc()):
            self._draw_plots()

    def _draw_plots(self):
        f = self.fig; f.clear(); f.set_facecolor(theme.T['fig_bg'])
        ax = f.add_subplot(211); ax2 = f.add_subplot(212)
        f.subplots_adjust(left=0.07, right=0.93, top=0.94, bottom=0.10, hspace=0.45)
        if 0 <= self.cur < len(self.runs):
            r = self.runs[self.cur]
            ax.plot(r.t, r.y, color=theme.T['fig_fg'], lw=0.9)
            ps = sorted(r.peaks, key=lambda p: p['rt'])
            for p in ps:
                ok = p.get('use', True)
                ax.plot(p['rt'], np.interp(p['rt'], r.t, r.y), 'v', color=theme.T['accent_fg'] if ok else theme.T['disabled'], ms=5)
                if ok: ax.annotate(f"{p['rt']:.2f}", (p['rt'], np.interp(p['rt'], r.t, r.y)), xytext=(0, 5), textcoords='offset points',
                                   ha='center', fontsize=7, color=theme.T['accent_fg'])
            ax.margins(y=0.15); ax.set_xlim(r.t[0], r.t[-1]); ax.set_ylabel('signal'); ax.set_xlabel('time (min)')
            ax.set_title(f'{r.name}: observed, with the gradient entered for this run (dashed, %B at the column inlet)', fontsize=9)
            gb = ax.twinx(); sy = self.system(); tD = sy.dwell_volume / r.flow
            tt = np.linspace(r.t[0], r.t[-1], 400); gb.plot(tt, 100 * r.program(tt - tD), '--', color=theme.T['grad'], lw=1.1)
            gb.set_ylim(0, 105); gb.set_ylabel('%B', color=theme.T['grad'])
        else:
            ax.text(0.5, 0.5, 'Add a chromatogram (File > Add, or drag a CSV / .lcd here)', ha='center', va='center', transform=ax.transAxes, color='#888')
        ax2.set_xlabel('time (min)'); ax2.set_ylabel('predicted (relative)')
        if self.fit is not None and self.runs:
            col, sy, fit, eff = self.column(), self.system(), self.fit, self.eff
            base = self.runs[0]
            tm = max(p['rt'] for p in base.used()) * 1.3
            pc = A.predict(fit, base.program, base.flow, col, sy, eff, tmax=tm + 10)
            amp = np.array([p['area_min'] * base.flow for p in fit['sets'][0]])

            def trace(pred, flow):
                x = np.linspace(0, max(float(np.max(pred['tR'])) * 1.15, 1), 1800); y = np.zeros_like(x)
                for a, mu, s in zip(amp / flow, pred['tR'], pred['sigma']):
                    y += a / (s * np.sqrt(2 * np.pi)) * np.exp(-0.5 * ((x - mu) / s) ** 2)
                return x, y / max(amp.sum() / base.flow / 1.0, 1e-12)
            x, y = trace(pc, base.flow); ymax = y.max()
            ax2.plot(x, y, color='#888888', lw=1.0, label=f'current method (model): Rs min {pc["rs_min"]:.2f}')
            if self.opt:
                po = self.opt['pred']; x2, y2 = trace(po, self.opt['flow'])
                ymax = max(ymax, y2.max())
                ax2.fill_between(x2, y2, color=theme.T['accent_fg'], alpha=0.35, lw=0)
                ax2.plot(x2, y2, color=theme.T['accent_fg'], lw=1.1, label=f'suggested: Rs min {po["rs_min"]:.2f}, last peak {po["tR"].max():.1f} min')
                gb = ax2.twinx(); g = self.opt['program']; tD = po['tD']
                tt = np.linspace(0, x2[-1], 400); gb.plot(tt, 100 * g(tt - tD), '--', color=theme.T['grad'], lw=1.1)
                gb.set_ylim(0, 105); gb.set_ylabel('%B (suggested)', color=theme.T['grad'])
            ax2.set_ylim(0, ymax * 1.5); ax2.legend(fontsize=8, loc='upper left', frameon=False)
            ax2.set_title('Model prediction (gaussian peaks, areas from run 1)', fontsize=9)
        else:
            ax2.text(0.5, 0.5, 'Press Advise or Optimise to fit the retention model', ha='center', va='center', transform=ax2.transAxes, color='#888')
        for a in (ax, ax2):
            a.tick_params(labelsize=8)
        self.canvas.draw_idle()


def _th(html):
    """Message colours (muted / error) for the current theme."""
    return html.replace('#B3261E', theme.T['err']).replace('#6B6F78', theme.T['muted'])


def _esc(s):
    return s.replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;')


_window = None


def launch(parent=None, name=None, t=None, y=None, flow=None, gradient=None):
    """Open (or raise) the advisor window, optionally with a chromatogram (used by the LC viewer)."""
    global _window
    if _window is None or not _window.isVisible():
        _window = AdvisorWindow()
    if t is not None:
        _window.add_run_arrays(name or 'chromatogram', t, y, flow, gradient)
    _window.show(); _window.raise_(); _window.activateWindow()
    return _window


def main(argv=None):
    argv = list(sys.argv if argv is None else argv)
    import applog
    applog.setup()
    app = theme.make_app(argv, 'Method advisor', ACCENT)
    w = launch()
    for a in argv[1:]:
        if os.path.isfile(a) or datasources.is_data_path(a):
            w.add_path(os.path.abspath(a))
    return app.exec()


if __name__ == '__main__':
    sys.exit(main())
