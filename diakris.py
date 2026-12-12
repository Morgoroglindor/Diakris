"""
Diakris - desktop program to view and integrate chromatography data: Shimadzu LabSolutions .lcd (PDA + LC-MS 2020),
Agilent .D / .dx, Waters .raw, ANDI .cdf, mzML, CSV/TXT, Bruker .d (analysis.baf, Analysis.yep), and Thermo .raw / other
Bruker .d through a converter (datasources.py).

    python diakris.py [data file or folder]
    python diakris.py --advisor [chromatogram]      # Pythia instead

Without an argument it starts on a blank page. Drag a file or folder onto the window to open another one.
(Built into Diakris.exe and the installer with BUILD_INSTALLER.bat.)
"""
import os
import time
import sys

# a windowed (no console) .exe has no stdout / stderr: give print() somewhere to go
if sys.stdout is None:
    sys.stdout = open(os.devnull, 'w')
if sys.stderr is None:
    sys.stderr = open(os.devnull, 'w')

import numpy as np
from PyQt6 import QtCore, QtGui, QtWidgets

import applog
import datasources
import qtwidgets
import theme
import viewer_core as core
from version import __version__

APP_NAME = 'Diakris'
SESSION_EXT = ('.dks', '.lcvs')                  # .lcvs: sessions saved before the program was renamed
HELP_HTML = f"""
<h3>Diakris {__version__}</h3>
<p>Reads Shimadzu LabSolutions <code>.lcd</code> files (PDA and LC-MS 2020) directly, plus Bruker, Agilent, Waters, ANDI, mzML and ASCII data (see Open below).</p>
<ul>
<li><b>Open</b>: <i>Ctrl+O</i>, the buttons on the start page, or drag a file or folder onto the window. Supported: Shimadzu .lcd and LabSolutions text exports, Bruker .d folders with analysis.baf or Analysis.yep (with their UV channels), Agilent .D folders (and .dx), Waters .raw folders, ANDI/netCDF .cdf, mzML, CSV/TXT tables; Thermo .raw and timsTOF .d through ProteoWizard msconvert / ThermoRawFileParser when installed (<i>File &gt; Open data folder…</i> for folders).
    The ‹ › buttons (or <i>Ctrl+PgUp / Ctrl+PgDn</i>) open the previous / next file of the same folder; <i>File &gt; Open recent</i> lists the last files.</li>
<li><b>Time cursor</b>: <i>Ctrl+← / Ctrl+→</i> step it (menu <i>Navigate</i>), or click on a chromatogram. <i>F</i> resets the zoom to the whole run.</li>
<li><b>Chromatogram</b>: pick wavelength, band width and an optional reference band in the <i>Channel</i> tab; <i>Add channel</i> keeps a trace.</li>
<li><b>UV-vis spectrum</b>: follows the time cursor. The wavelength of the live channel is set with the slider left of the chromatogram (or in the Channel tab).</li>
<li><b>Compare runs</b> tab: add other data files; their chromatograms (same channel and MS settings) and their UV-vis and mass spectra at the cursor are drawn with this file's, overlaid or stacked (colour, time shift and scale per run).</li>
<li><b>Peaks</b> are integrated automatically (tab <i>Peak detection</i>) or in <i>Manual windows</i>. The same tab has a separate threshold for the MS traces, and <i>Peak labels</i>: label UV, MS or both, only peaks above a % of the tallest or the N largest, by time or by a peak number shared between UV and MS, only MS peaks with a UV peak nearby, or lift crowded labels on a leader line. Every peak stays in the table.</li>
<li><b>Save figures</b> / <b>Export data</b> tabs write PNG, PDF, SVG, TIFF, JPG and CSV files.</li>
<li><b>Mouse on the plots</b> (tab Spectrum, on by default), the same on the chromatograms, the UV-vis and the mass spectrum: the wheel zooms time / m/z around the pointer, ctrl+wheel or the wheel over the axis numbers zooms Y, <i>dragging with the left button across a range zooms into it</i>, dragging with the right button pans, a click on a chromatogram moves the cursor, double-click resets (<i>F</i>: every plot).</li>
<li><b>Peak table</b>: S/N, resolution to the next peak (Rs), USP tailing, plates (N) and PDA <i>purity</i> (the spectra on both slopes against the apex; ⚠ under 990: something may co-elute).</li>
<li><b>Peak names</b>: right click a peak on a chromatogram to name it and to add it to the <i>compound library</i> (retention time, UV-vis spectrum, λmax, m/z). Tab <i>Peak names</i> names the peaks of any run from the library.</li>
<li><b>Formula</b> (tab MS): the m/z of an adduct, the error against the spectrum, its EIC, and the isotope pattern drawn on the mass spectrum.</li>
<li><b>Split overlapping peaks</b> (tab Manual windows): Gaussian or EMG curves fitted in the window, each with its own area.</li>
<li><b>Sessions</b> (File > Save / Open session): the file with everything you set up on it. <b>PDF report</b> (Ctrl+P): chromatograms, peak table and the spectra of every peak.</li>
<li><b>Right click on a plot</b> copies that one plot to the clipboard, as shown on screen or as <i>Save figures</i> renders it (its dpi, light theme), ready to paste into Word or PowerPoint.</li>
<li><b>MSn</b> (tab MS): each event is named (MS2 +). <i>Precursor</i> keeps only the scans of one isolated ion; scans are only ever averaged with scans of the same precursor. The search box finds scans by precursor, fragment or neutral loss; pick a result to show it.</li>
<li><b>Mass spectrum</b> (tab MS): <i>Profile spectrum</i> where the file stores one; <i>Suggest ion types</i> tags isotopes, adducts, water loss and dimers from mass differences, and pairs [M+H]+ with [M-H]- in alternating runs (suggestions only). <i>m/z from clipboard</i> adds the EICs of a table copied from Kekulex. The delay between the UV detector and the MS is <i>MS delay</i>, under the MS plots.</li>
<li><b>Batch</b> (<i>Tools &gt; Batch peak table</i>): the same peak in every file of a folder, one table, optional calibration line.</li>
<li><b>MS baseline</b> (tab MS): the TIC / EIC traces can be baseline-corrected (asls, or asls between break points, which follows steps such as the TIC jump at high %B; break points are found automatically or typed).</li>
<li><b>Gradient (%B)</b> tab: overlays the pump's %B programme (read from the method stored in the .lcd, or typed in) on the chromatogram, with its own axis, and shows the %B at the time cursor (guide line on the graph and a value in the control bar); colour, line, fill, axis, range and delay are adjustable and the overlay is part of saved figures and the CSV export. <i>Tools &gt; Send chromatogram to Pythia</i> passes the run with its gradient, flow, integrated and named peaks, PDA spectra and MS ions; <i>Send this run and the compared runs</i> adds the runs of the Compare runs tab. The advisor matches peaks between runs by spectrum, ions and name, maps the resolution, checks robustness and LC-MS conditions, and writes a PDF report.</li>
<li><b>View &gt; Theme</b>: light, dark or follow the system. Saved figures stay light unless you tick <i>Save figures in the dark theme too</i>.</li>
<li><b>Display</b> tab: fonts, sizes, colours. <i>Save style</i> writes <code>pda_style.json</code> in your user folder (%APPDATA%\\Diakris).</li>
</ul>
<p>Detector values are read as raw/1000 = mAU (see lcd_reader.py).</p>
<p>Log file (send it along when reporting a problem): <code>{applog.LOG_FILE}</code></p>
"""


class LoadThread(QtCore.QThread):
    """Reads a data file (viewer_core.Dataset.load) off the GUI thread, so the window keeps painting."""
    done = QtCore.pyqtSignal(object)
    failed = QtCore.pyqtSignal(object)

    def __init__(self, path, parent=None):
        super().__init__(parent)
        self.path = path

    def run(self):
        try:
            self.done.emit(core.Dataset.load(self.path))
        except Exception as ex:
            self.failed.emit(ex)


class MainWindow(QtWidgets.QMainWindow):
    # commands that need an open file: disabled on the start page
    VIEWER_ACTS = ('browse', 'prev', 'next', 'export', 'figures', 'advisor', 'advisor_all', 'reset', 'save_session', 'report')

    def __init__(self, path=None):
        super().__init__()
        theme.register_window(self)                             # styled before it fills up: the first pass is cheap
        self.setAcceptDrops(True)
        self.setMinimumWidth(900)
        if not theme.restore_geometry(self, 'viewer'):
            self.resize(1400, 920)
        self.setWindowTitle(APP_NAME)
        self.scroll = QtWidgets.QScrollArea()
        self.scroll.setWidgetResizable(True)
        self.scroll.setFrameShape(QtWidgets.QFrame.Shape.NoFrame)
        self.setCentralWidget(self.scroll)
        self._actions()
        self._menu()
        self._toolbar()
        self._statusbar()
        core.HOSTED = True                                      # the viewer's file buttons live in this window's toolbar
        core.on_open = self._opened
        core.load_async = self._load_async
        theme.listeners.append(core.refresh_theme)
        theme.listeners.append(self._retheme)
        self.show_start()
        if path:
            self.load_first(path)

    # ------------------------------------------------------------------------------------------ actions, menu, toolbar
    def _actions(self):
        """The commands, shared by the menu, the toolbar and the keyboard: (text, icon, shortcut, tooltip, slot)."""
        V = lambda name, *a: (lambda: getattr(core.app, name)(*a))
        spec = dict(
            open=('&Open data file…', 'open', QtGui.QKeySequence.StandardKey.Open, 'Open a data file (Ctrl+O)', self.open_dialog),
            folder=('Open data &folder (.d / .raw)…', None, 'Ctrl+Shift+O', None, self.open_folder),
            browse=('&Browse folder', 'browse', 'Ctrl+B', 'Show / hide the file list of this folder (Ctrl+B)',
                    V('toggle_browser')),
            prev=('&Previous file in the folder', 'prev', 'Ctrl+PgUp', 'Previous file in this folder (Ctrl+PgUp)',
                  V('neighbour_file', -1)),
            next=('&Next file in the folder', 'next', 'Ctrl+PgDown', 'Next file in this folder (Ctrl+PgDn)',
                  V('neighbour_file', 1)),
            export=('&Export CSV', 'export', 'Ctrl+E', 'Export the datasets ticked in the Export data tab (Ctrl+E)', V('export')),
            figures=('&Save figures', 'figure', 'Ctrl+S', 'Save the figures ticked in the Save figures tab (Ctrl+S)',
                     self.save_figures),
            advisor=('Send chromatogram to &Pythia…', 'advisor', 'Ctrl+M',
                     'Open Pythia with this chromatogram, its peaks (with their names, spectra and ions) and its '
                     'gradient (Ctrl+M)', self.to_advisor),
            advisor_all=('Send this run and the &compared runs to Pythia…', None, 'Ctrl+Shift+M',
                         'This run and every shown run of the Compare runs tab, at the same channel (Ctrl+Shift+M)',
                         self.to_advisor_all),
            theme=('Switch light / dark', 'theme', 'Ctrl+Shift+L', 'Switch between the light and the dark theme (Ctrl+Shift+L)',
                   self.toggle_theme),
            reset=('&Reset zoom (whole run)', None, 'F', 'Show the whole run again, y automatic (F)', V('reset_zoom')),
            open_session=('Open &session…', None, None, 'Open a saved session: the data file as you left it', self.open_session),
            save_session=('Save s&ession…', None, 'Ctrl+Shift+S',
                          'Save the file with its channels, windows, names, fits and settings as one session (Ctrl+Shift+S)',
                          self.save_session),
            report=('PDF &report…', None, 'Ctrl+P', 'A PDF with the chromatograms, the peak table and the spectra of every peak (Ctrl+P)',
                    self.write_report),
            help=('&About / how to use', 'help', 'F1', 'How to use the program (F1)', self.show_help),
            palette=('&Command palette…', None, 'Ctrl+K', 'Find any command or tab by typing a few letters (Ctrl+K)',
                     self.command_palette),
        )
        self.acts = {}
        for key, (text, ic, sc, tip, slot) in spec.items():
            a = QtGui.QAction(text, self)
            if sc:
                a.setShortcut(QtGui.QKeySequence(sc))
            if tip:
                a.setToolTip(tip); a.setStatusTip(tip)
            a.icon_name = ic
            a.triggered.connect(slot)
            self.acts[key] = a
        self._set_icons()

    def _set_icons(self):
        import icons
        for a in self.acts.values():
            if a.icon_name:
                a.setIcon(icons.icon(a.icon_name))

    def _menu(self):
        A = self.acts
        m = self.menuBar().addMenu('&File')
        m.addAction(A['open']); m.addAction(A['folder']); m.addAction(A['browse'])
        self.recent_menu = m.addMenu('Open &recent')
        self.recent_menu.aboutToShow.connect(self._fill_recent)
        m.addSeparator()
        m.addAction(A['open_session']); m.addAction(A['save_session'])
        m.addSeparator()
        m.addAction(A['export']); m.addAction(A['figures']); m.addAction(A['report'])
        m.addSeparator()
        a = m.addAction('Send to the lab &notebook…'); a.setToolTip('Upload the open file to its sample in the lab notebook')
        a.triggered.connect(self.send_to_notebook)
        m.addSeparator()
        a = m.addAction('E&xit'); a.setShortcut(QtGui.QKeySequence.StandardKey.Quit); a.triggered.connect(self.close)
        nm = self.menuBar().addMenu('&Navigate')                # in a text field these keys keep their usual meaning
        self.nav_acts = []
        for label, key, fn in (('Previous time point', 'Ctrl+Left', lambda: core.app.btn_b1.qw.click()),
                               ('Next time point', 'Ctrl+Right', lambda: core.app.btn_f1.qw.click())):
            a = nm.addAction(label); a.setShortcut(key); a.triggered.connect(fn); self.nav_acts.append(a)
        nm.addAction(A['reset'])
        nm.addSeparator(); nm.addAction(A['prev']); nm.addAction(A['next'])
        vm = self.menuBar().addMenu('&View')
        vm.addAction(A['palette']); vm.addSeparator()
        self.theme_menu = theme.add_menu(self, vm)
        vm.addAction(A['theme'])
        a = vm.addAction('Save figures in the dark theme too'); a.setCheckable(True)
        a.toggled.connect(lambda on: setattr(core, 'SAVE_LIGHT', not on))
        tl = self.menuBar().addMenu('&Tools')
        tl.addAction(A['advisor']); tl.addAction(A['advisor_all'])
        a = tl.addAction('Open &Pythia (no run)'); a.triggered.connect(lambda: self._advisor())
        tl.addSeparator()
        a = tl.addAction('&Batch peak table…'); a.triggered.connect(self.open_batch)
        tl.addAction(A['report'])
        h = self.menuBar().addMenu('&Help')
        h.addAction(A['help'])
        a = h.addAction('Open the &log folder'); a.triggered.connect(
            lambda: QtGui.QDesktopServices.openUrl(QtCore.QUrl.fromLocalFile(applog.LOG_DIR)))

    def command_palette(self):
        """Ctrl+K: every menu command, and with a file open every tab (by its group), found by typing."""
        import palette
        entries = palette.menu_entries(self.menuBar())
        v = core.app
        if v is not None and getattr(v, '_tab_names', None):
            for i, n in enumerate(v._tab_names):
                entries.append((f'{n} tab', f'{v._group_of(i)} settings',
                                lambda i=i, v=v: setattr(v.tabs, 'selected_index', i)))
        palette.CommandPalette(self, entries).exec()

    def _toolbar(self):
        A = self.acts
        tb = self.addToolBar('Main')
        tb.setObjectName('main_toolbar')
        tb.setMovable(False); tb.setFloatable(False)
        tb.setIconSize(QtCore.QSize(18, 18))
        tb.setToolButtonStyle(QtCore.Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        tb.toggleViewAction().setVisible(False)
        short = dict(open='Open', browse='Browse', export='Export CSV', figures='Save figures', advisor='Pythia')
        icon_only = ('prev', 'next', 'theme', 'help')
        for key in ('open', 'browse', 'prev', 'next', None, 'export', 'figures', None, 'advisor', 'stretch', 'theme', 'help'):
            if key is None:
                tb.addSeparator(); continue
            if key == 'stretch':
                sp = QtWidgets.QWidget(); sp.setSizePolicy(QtWidgets.QSizePolicy.Policy.Expanding,
                                                           QtWidgets.QSizePolicy.Policy.Preferred)
                tb.addWidget(sp); continue
            if key in short:
                A[key].setIconText(short[key])                 # the toolbar's label (the menu keeps the full text)
            tb.addAction(A[key])
            if key in icon_only:
                tb.widgetForAction(A[key]).setToolButtonStyle(QtCore.Qt.ToolButtonStyle.ToolButtonIconOnly)
        self.toolbar = tb

    def _statusbar(self):
        sb = self.statusBar()
        sb.setSizeGripEnabled(False)
        self.st_msg = QtWidgets.QLabel(); self.st_msg.setTextFormat(QtCore.Qt.TextFormat.RichText)
        sb.addWidget(self.st_msg, 1)
        self.st_fields = {}
        for key, tip in (('file', 'The open file'), ('time', 'Time cursor'), ('grad', '%B at the time cursor (pump programme)'),
                         ('chan', 'Wavelength of the live channel')):
            lab = QtWidgets.QLabel(); lab.setToolTip(tip)
            sb.addPermanentWidget(lab)
            self.st_fields[key] = lab

    def _hook_viewer(self, v):
        """Status bar fields follow the viewer that was just opened."""
        upd = lambda _ch=None: self._update_status()
        v.tsel.observe(upd, 'value'); v.wl_s.observe(upd, 'value')
        v.msg.observe(lambda ch: self._show_msg(ch['new']), 'value')
        self._show_msg(v.msg.value)
        self._update_status()

    def _show_msg(self, h):
        import qtwidgets
        self.st_msg.setText(qtwidgets._qt_html(h or ''))

    def _update_status(self):
        v = core.app
        if v is None:
            return
        src, f = v.ds.source, self.st_fields
        kind = ('GC-MS' if 'GC-MS' in getattr(v.ds.source, 'format', '') else 'LC-MS') if v.ms_ok else ('PDA' if len(v.ds.wl) > 2 else 'Trace')
        f['file'].setText(f"{kind}, {len(v.ds.t):,} {'points' if getattr(v, 'trace_only', False) else 'spectra'}, {v.ds.t[-1]:.1f} min")
        f['time'].setText(f't = {v.tsel.value:.3f} min')
        gc = core.grad_curve(v.ds.grad)
        y = float(np.interp(v.tsel.value, gc[0], gc[1], left=np.nan, right=np.nan)) if gc is not None else float('nan')
        f['grad'].setText(f'%B {y:.1f}' if y == y else '')
        f['grad'].setVisible(y == y)
        f['chan'].setText(f'λ {v.wl_s.value:.0f} nm')

    def _retheme(self):
        self._set_icons()
        self._show_msg(core.app.msg.value if core.app is not None else '')

    def toggle_theme(self):
        k = 'light' if theme.is_dark() else 'dark'
        theme.save_pref(k); theme.apply(QtWidgets.QApplication.instance(), k)
        for key, a in getattr(self.theme_menu, 'theme_actions', {}).items():
            a.setChecked(key == k)

    def save_figures(self):
        v = core.app
        v.save_figures()
        self.statusBar().showMessage(QtGui.QTextDocumentFragment.fromHtml(v.sv_info.value).toPlainText().replace('\n', ' '), 8000)

    def show_help(self):
        QtWidgets.QMessageBox.about(self, APP_NAME, HELP_HTML)

    def _advisor(self, **kw):
        import method_advisor
        return method_advisor.launch(self, **kw)

    @staticmethod
    def _advisor_extras(ds, delay=0.0):
        """The PDA matrix and MS scans of a dataset for the advisor (it gives each peak its spectrum and main ions)."""
        src = ds.source
        note = getattr(src, 'note', '') or ''
        pda = (ds.t, ds.wl, ds.A) if len(ds.wl) >= 5 and 'placeholder' not in note else None
        ms = None
        if getattr(src, 'has_ms', False) and src.events:
            sel = src.events[min(src.events)]
            ms = (np.asarray(src.t_min)[sel] - delay, [src.scans[i] for i in sel])
        g = ds.grad or {}                                     # flow, %B programme and oven temperature of the file's method
        return dict(pda=pda, ms=ms, flow=g.get('flow'), gradient=g.get('points'), temperature=g.get('temperature'))

    def _advisor_run(self, a):
        """The first displayed channel of viewer a (baseline-corrected trace) with its integrated, named peaks."""
        r = a.res[0]
        peaks = [dict(rt=q['rt'], start=q['start'], end=q['end'], height=q['height'], area_min=q['area_min'],
                      fwhm_s=q['fwhm_s'], name=a.name_of(q)) for q in r['peaks'] if q.get('sign', 1) > 0]
        return dict(name=f"{a.ds.source.name} {r['label'].replace(' [live]', '')}", t=a.ds.t, y=r['y'], peaks=peaks,
                    **self._advisor_extras(a.ds, a.ms_delay.value if a.ms_ok else 0.0))

    def to_advisor(self):
        """Open Pythia with the first displayed channel as a run, with its peaks, spectra and gradient."""
        self._advisor(runs=[self._advisor_run(core.app)])

    def to_advisor_all(self):
        """This run and the shown runs of the Compare runs tab, each at this run's first channel (the advisor finds
        their peaks; their PDA spectra / MS ions match them to this run's)."""
        from pda_tools import extract_chromatogram, correct_baseline
        a = core.app
        runs = [self._advisor_run(a)]
        c = a.res[0]['channel']; skipped = []
        for run in core.COMPARE:
            if not run['on']:
                continue
            ds = run['ds']
            if not (float(ds.wl[0]) - 2 <= c['center'] <= float(ds.wl[-1]) + 2):
                skipped.append(run['name']); continue
            y = extract_chromatogram(ds.wl, ds.A, c['center'], c['bw'], c.get('ref'), c.get('ref_bw'))
            if c.get('bl_method', 'none') != 'none':
                y = correct_baseline(y, c['bl_method'], c['lam'], c['p_asym'], c['polarity'], t=ds.t)[0]
            runs.append(dict(name=f"{run['name']} {c['center']:.0f} nm", t=ds.t, y=y, **self._advisor_extras(ds)))
        if len(runs) == 1:
            self.statusBar().showMessage('No compared runs are shown (tab Compare runs): only this run was sent.', 8000)
        if skipped:
            self.statusBar().showMessage(f"Not sent (no {c['center']:.0f} nm in their data): {', '.join(skipped)}", 10000)
        self._advisor(runs=runs)

    # ------------------------------------------------------------------------------------------ files
    def _busy(self, text):
        dlg = QtWidgets.QProgressDialog(text, None, 0, 0, self)
        dlg.setWindowTitle(APP_NAME)
        dlg.setWindowModality(QtCore.Qt.WindowModality.WindowModal)
        dlg.setMinimumDuration(0)
        dlg.show()
        QtWidgets.QApplication.processEvents()
        return dlg

    def _read(self, path):
        """Dataset.load(path) on a LoadThread; the progress dialog keeps animating meanwhile. Raises what the load raised."""
        dlg = self._busy(f'Reading {os.path.basename(path.rstrip("/" + os.sep))} …')
        th = LoadThread(path, self); out = {}
        loop = QtCore.QEventLoop()
        th.done.connect(lambda ds: out.update(ds=ds))
        th.failed.connect(lambda ex: out.update(ex=ex))
        th.finished.connect(loop.quit)
        th.start()
        loop.exec()
        th.wait(); th.deleteLater(); dlg.close()
        if 'ex' in out:
            raise out['ex']
        return out['ds']

    def _load_async(self, path, done, fail):
        """core.load_async: the viewer's own Open / previous / next file buttons read through here."""
        try:
            ds = self._read(path)
        except Exception as ex:
            fail(ex); return
        done(ds)

    def _open_recent(self, path):
        try:
            self.open_path(path)
        finally:
            self._opening_recent = False

    # ------------------------------------------------------------------------------------------ start page
    def show_start(self):
        """The window without a file: a short start page (Open, Open folder, recent files, drop hint)."""
        page = QtWidgets.QWidget()
        outer = QtWidgets.QVBoxLayout(page); outer.setContentsMargins(64, 56, 64, 40); outer.setSpacing(10)
        col = QtWidgets.QWidget(); col.setMaximumWidth(820)
        lay = QtWidgets.QVBoxLayout(col); lay.setContentsMargins(0, 0, 0, 0); lay.setSpacing(10)
        title = QtWidgets.QLabel(APP_NAME); title.setObjectName('pdaStartTitle')
        sub = QtWidgets.QLabel('Open a run to start, or drop a file on this window. Diakris reads Shimadzu .lcd and .qgd, '
                               'Agilent .D, Waters .raw, Bruker .d, mzML, ANDI .cdf and text tables.')
        sub.setObjectName('pdaStartSub'); sub.setWordWrap(True)
        lay.addWidget(title); lay.addWidget(sub); lay.addSpacing(6)
        row = QtWidgets.QHBoxLayout()
        b_open = QtWidgets.QPushButton('Open file…'); qtwidgets.style_role(b_open, 'pdaPrimary')
        # opening replaces this page and deletes its widgets: never from inside their own signal (Qt would crash
        # finishing the click on a deleted widget), always just after it
        later = lambda fn: (lambda *_a: QtCore.QTimer.singleShot(0, fn))
        b_open.clicked.connect(later(self.open_dialog))
        b_dir = QtWidgets.QPushButton('Open folder (.d, .raw)…'); b_dir.clicked.connect(later(self.open_folder))
        hint = QtWidgets.QLabel('Ctrl+K finds any command'); hint.setObjectName('pdaNote')
        row.addWidget(b_open); row.addWidget(b_dir); row.addSpacing(12); row.addWidget(hint); row.addStretch(1)
        lay.addLayout(row)
        recent = [p for p in recent_files() if os.path.exists(p)]
        if recent:                                           # the recent runs as a small table: name, folder, date
            lay.addSpacing(18)
            h = QtWidgets.QLabel('Recent runs'); h.setObjectName('pdaH'); lay.addWidget(h)
            tree = QtWidgets.QTreeWidget(); tree.setObjectName('pdaRecent')
            tree.setColumnCount(3); tree.setHeaderLabels(['Run', 'Folder', 'Changed'])
            tree.setRootIsDecorated(False); tree.setAlternatingRowColors(True); tree.setUniformRowHeights(True)
            tree.setAccessibleName('Recent runs')
            for p in recent:
                q = p.rstrip('/' + os.sep)
                try:
                    when = time.strftime('%d %b %Y, %H:%M', time.localtime(os.path.getmtime(q)))
                except OSError:
                    when = ''
                folder = os.path.dirname(q)
                home = os.path.expanduser('~')
                shown = ('~' + folder[len(home):]) if folder.lower().startswith(home.lower()) else folder
                it = QtWidgets.QTreeWidgetItem([os.path.basename(q), shown, when]); it.setToolTip(0, p); it.setToolTip(1, folder)
                it.setData(0, QtCore.Qt.ItemDataRole.UserRole, p)
                tree.addTopLevelItem(it)
            for c in range(3):
                tree.resizeColumnToContents(c)
            tree.setColumnWidth(0, max(tree.columnWidth(0) + 24, 220))
            tree.setFixedHeight(tree.header().sizeHint().height() + max(tree.sizeHintForRow(0), 20) * min(len(recent), 10) + 6)
            def pick(it, _c=0):
                p = it.data(0, QtCore.Qt.ItemDataRole.UserRole)
                if p and not getattr(self, '_opening_recent', False):   # a click and an activation: open once
                    self._opening_recent = True
                    QtCore.QTimer.singleShot(0, lambda: self._open_recent(p))
            tree.itemClicked.connect(pick)
            tree.itemActivated.connect(pick)
            lay.addWidget(tree)
        outer.addWidget(col); outer.addStretch(1)
        self.scroll.setWidget(page)
        self.setWindowTitle(APP_NAME)
        self._viewer_acts(False)

    def _viewer_acts(self, on):
        for k in self.VIEWER_ACTS:
            self.acts[k].setEnabled(on)
        for a in self.nav_acts:
            a.setEnabled(on)

    def open_dialog(self):
        if core.app is not None:
            core.app.native_open(); return
        last = next(iter(recent_files()), '')
        p = pick_file(self, os.path.dirname(last) if last else '')
        if p:
            self.open_path(p)

    def open_path(self, path):
        """Open a file or data folder: in the viewer when one is showing, else the first file of this window."""
        path = os.path.abspath(path)
        if core.app is not None:
            core.app.open_file(path, keep=core.app.fb_keep.value)
        else:
            self.load_first(path)

    def load_first(self, path):
        """The first file of the window; an unreadable one leaves the start page up (with a message)."""
        try:
            ds = self._read(path)
            QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
            try:                                          # building the plots of the first file still takes a moment
                viewer = core.start(ds)
                self.scroll.setWidget(viewer.ui().qw)
            finally:
                QtWidgets.QApplication.restoreOverrideCursor()
            self._viewer_acts(True)
            self._opened(viewer.ds.source)
            return True
        except Exception as ex:
            core.log.warning('Could not open %s', path, exc_info=True)
            QtWidgets.QMessageBox.critical(self, APP_NAME, f'Diakris couldn\'t open {os.path.basename(path)}.\n\n{ex}\n\nCheck that the file is complete and in a '
                                           'supported format. Details are in the log (Help > Open the log folder).')
            return False

    def send_to_notebook(self):
        import notebook_client
        notebook_client.send_files(self, [getattr(self, '_current_path', None)], 'Diakris', 'lc')

    def _opened(self, source):
        self._current_path = source.path                    # for "Send to the lab notebook"
        self.setWindowTitle(f'{os.path.basename(source.path.rstrip("/" + os.sep))} - {APP_NAME}')
        add_recent(source.path)
        if core.app is not None:
            self._hook_viewer(core.app)

    def _fill_recent(self):
        self.recent_menu.clear()
        paths = [p for p in recent_files() if os.path.exists(p)]
        for i, p in enumerate(paths):
            a = self.recent_menu.addAction(f'&{i + 1}  {os.path.basename(p.rstrip("/" + os.sep))}')
            a.setToolTip(p); a.setStatusTip(p)
            a.triggered.connect(lambda _c=False, p=p: self.open_path(p))
        if not paths:
            self.recent_menu.addAction('(none yet)').setEnabled(False)
        else:
            self.recent_menu.addSeparator()
            self.recent_menu.addAction('Clear the list').triggered.connect(lambda: theme.settings().remove('recent'))
        self.recent_menu.setToolTipsVisible(True)

    def closeEvent(self, e):
        theme.save_geometry(self, 'viewer')
        super().closeEvent(e)

    def open_batch(self):
        import batch
        start = os.path.dirname(os.path.abspath(core.app.ds.source.path)) if core.app is not None else ''
        batch.BatchDialog(self, start).exec()

    # ------------------------------------------------------------------------------------------ sessions, report
    SESSION_FILTER = 'Diakris session (*.dks *.lcvs);;All files (*)'

    def save_session(self):
        v = core.app
        if v is None:
            return
        src = v.ds.source.path.rstrip('/' + os.sep)
        start = os.path.splitext(src)[0] + '.dks'
        p, _ = QtWidgets.QFileDialog.getSaveFileName(self, 'Save session', start, self.SESSION_FILTER)
        if not p:
            return
        try:
            v.save_session(p)
        except OSError as ex:
            QtWidgets.QMessageBox.critical(self, APP_NAME, f'The session wasn\'t saved: {ex}\n\nChoose another folder or file name.'); return
        self.statusBar().showMessage(f'Session saved: {p}', 6000)

    def open_session(self, path=None):
        import json
        if not path:
            start = os.path.dirname(core.app.ds.source.path) if core.app is not None else ''
            path, _ = QtWidgets.QFileDialog.getOpenFileName(self, 'Open session', start, self.SESSION_FILTER)
            if not path:
                return False
        try:
            with open(path, encoding='utf-8') as fh:
                sess = json.load(fh)
            if sess.get('format') not in ('diakris-session', 'lcviewer-session'):
                raise ValueError('not an Diakris session file')
        except (OSError, ValueError) as ex:
            QtWidgets.QMessageBox.critical(self, APP_NAME, f'{os.path.basename(path)} isn\'t a session Diakris can read.\n\n{ex}'); return False
        data = sess.get('data', '')
        if not os.path.exists(data):                          # moved: next to the session file, or ask
            near = os.path.join(os.path.dirname(os.path.abspath(path)), os.path.basename(data.rstrip('/\\')))
            if os.path.exists(near):
                data = near
            else:
                QtWidgets.QMessageBox.information(self, APP_NAME, f'The data file of this session was not found:\n{data}\n\n'
                                                  'Choose where it is now.')
                data = pick_file(self, os.path.dirname(os.path.abspath(path)))
                if not data:
                    return False
        try:
            ds = self._read(data)
            QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
            try:
                v, first = core.open_session(ds, sess)
                if first:
                    self.scroll.setWidget(v.ui().qw)
                    self._viewer_acts(True)
                    self._opened(v.ds.source)
            finally:
                QtWidgets.QApplication.restoreOverrideCursor()
        except Exception as ex:
            core.log.warning('Could not open session %s', path, exc_info=True)
            QtWidgets.QMessageBox.critical(self, APP_NAME, f'The session {os.path.basename(path)} couldn\'t be opened.\n\n{ex}\n\nDetails are in the log (Help > Open the log folder).')
            return False
        self.statusBar().showMessage(f'Session opened: {path}', 6000)
        return True

    def write_report(self):
        v = core.app
        if v is None:
            return
        src = v.ds.source.path.rstrip('/' + os.sep)
        p, _ = QtWidgets.QFileDialog.getSaveFileName(self, 'PDF report', os.path.splitext(src)[0] + '_report.pdf',
                                                     'PDF (*.pdf)')
        if not p:
            return
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
        try:
            n = v.report(p)
        except Exception as ex:
            core.log.warning('Could not write the report', exc_info=True)
            QtWidgets.QMessageBox.critical(self, APP_NAME, f'The report wasn\'t written: {ex}\n\nClose the PDF if it is open elsewhere, or choose another name.'); return
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        self.statusBar().showMessage(f'Report written ({n} pages): {p}', 8000)
        QtGui.QDesktopServices.openUrl(QtCore.QUrl.fromLocalFile(p))

    def open_folder(self):
        start = core.app._fb_folder if core.app is not None else os.path.dirname(next(iter(recent_files()), ''))
        p = QtWidgets.QFileDialog.getExistingDirectory(self, 'Open a data folder (Bruker / Agilent .d, Waters .raw)', start)
        if p:
            if datasources.is_data_path(p):
                self.open_path(p)
            else:
                QtWidgets.QMessageBox.information(self, APP_NAME, 'That folder is not a Bruker / Agilent .d or Waters .raw data folder.')

    def dragEnterEvent(self, e):
        if e.mimeData().hasUrls() and any(datasources.is_data_path(u.toLocalFile()) or u.toLocalFile().lower().endswith(SESSION_EXT)
                                          for u in e.mimeData().urls()):
            e.acceptProposedAction()

    def dropEvent(self, e):
        for u in e.mimeData().urls():
            p = u.toLocalFile()
            if p.lower().endswith(SESSION_EXT):
                self.open_session(p)
                break
            if datasources.is_data_path(p):
                self.open_path(p)
                break


RECENT_MAX = 8


def recent_files():
    """Most recently opened data files / folders, newest first."""
    v = theme.settings().value('recent', [])
    return [v] if isinstance(v, str) else list(v or [])


def add_recent(path):
    path = os.path.abspath(path)
    key = os.path.normcase(path)
    lst = [path] + [p for p in recent_files() if os.path.normcase(p) != key]
    theme.settings().setValue('recent', lst[:RECENT_MAX])


def pick_file(parent=None, start_dir=''):
    return QtWidgets.QFileDialog.getOpenFileName(parent, 'Open a chromatography data file', start_dir, datasources.DATA_FILTER)[0]


def make_app(argv):
    app = theme.make_app(argv, APP_NAME, core.ACCENT)
    core.refresh_theme()                                    # plot colours for the chosen light / dark theme
    return app


def main(argv=None):
    argv = list(sys.argv if argv is None else argv)
    applog.setup()
    if '--advisor' in argv:                                 # same program, second window: Pythia
        import method_advisor
        argv.remove('--advisor')
        return method_advisor.main(argv)
    app = make_app(argv)
    path = next((a for a in argv[1:] if datasources.is_data_path(a)), None)     # none: the window opens on its start page
    import notebook_client                                   # "Open in Diakris" on the lab notebook: lcviewer://open?…
    link = next((a for a in argv[1:] if notebook_client.is_link(a)), None)
    if link:
        path = notebook_client.open_link(link)
    sess = next((a for a in argv[1:] if a.lower().endswith(SESSION_EXT) and os.path.isfile(a)), None)
    win = MainWindow(os.path.abspath(path) if path and not sess else None)
    win.show()
    if sess:
        QtCore.QTimer.singleShot(0, lambda: win.open_session(os.path.abspath(sess)))
    return app.exec()


if __name__ == '__main__':
    sys.exit(main())
