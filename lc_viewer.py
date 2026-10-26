"""
LC viewer - desktop program to view and integrate chromatography data: Shimadzu LabSolutions .lcd (PDA + LC-MS 2020),
Agilent .D / .dx, Waters .raw, ANDI .cdf, mzML, CSV/TXT, and Thermo .raw / Bruker .d through a converter (datasources.py).

    python lc_viewer.py [data file or folder]
    python lc_viewer.py --advisor [chromatogram]      # the method advisor instead

Without an argument a file dialog opens. Drag a file or folder onto the window to open another one.
(Built into LCViewer.exe and the installer with BUILD_INSTALLER.bat.)
"""
import os
import sys

# a windowed (no console) .exe has no stdout / stderr: give print() somewhere to go
if sys.stdout is None:
    sys.stdout = open(os.devnull, 'w')
if sys.stderr is None:
    sys.stderr = open(os.devnull, 'w')

from PyQt6 import QtCore, QtGui, QtWidgets

import applog
import datasources
import theme
import viewer_core as core
from version import __version__

APP_NAME = 'LC viewer'
HELP_HTML = f"""
<h3>LC viewer {__version__}</h3>
<p>Reads Shimadzu LabSolutions <code>.lcd</code> files (PDA and LC-MS 2020) directly, plus Agilent, Waters, ANDI, mzML and ASCII data (see Open below).</p>
<ul>
<li><b>Open</b>: <i>Ctrl+O</i>, the <i>Explorer…</i> / <i>Open file…</i> buttons (top right), or drag a file or folder onto the window. Supported: Shimadzu .lcd, Agilent .D folders (and .dx), Waters .raw folders, ANDI/netCDF .cdf, mzML, CSV/TXT tables; Thermo .raw and Bruker .d through ProteoWizard msconvert / ThermoRawFileParser when installed (<i>File &gt; Open Agilent .D / Waters .raw folder…</i> for folders).
    The ‹ › buttons (or <i>Ctrl+PgUp / Ctrl+PgDn</i>) open the previous / next file of the same folder; <i>File &gt; Open recent</i> lists the last files.</li>
<li><b>Time cursor</b>: <i>Ctrl+← / Ctrl+→</i> step it (menu <i>Navigate</i>), or click on a chromatogram.</li>
<li><b>Chromatogram</b>: pick wavelength, band width and an optional reference band in the <i>Channel</i> tab; <i>Add channel</i> keeps a trace.</li>
<li><b>UV-vis spectrum</b>: follows the time cursor. Mouse on the plot: wheel = zoom, drag = pan, double-click = reset.</li>
<li><b>Peaks</b> are integrated automatically (tab <i>Peak detection</i>) or in <i>Manual windows</i>.</li>
<li><b>Save figures</b> / <b>Export data</b> tabs write PNG, PDF, SVG, TIFF, JPG and CSV files.</li>
<li><b>Mouse on the plots</b> (tab Spectrum, on by default): on the chromatograms and the mass spectrum the wheel zooms time / m/z around the pointer, ctrl+wheel or the wheel over the axis numbers zooms Y, drag pans, a click on a chromatogram moves the cursor, double-click resets. The UV-vis plot works as before.</li>
<li><b>MS baseline</b> (tab MS): the TIC / EIC traces can be baseline-corrected (asls, or asls between break points, which follows steps such as the TIC jump at high %B; break points are found automatically or typed).</li>
<li><b>Gradient (%B)</b> tab: overlays the pump's %B programme (read from the method stored in the .lcd, or typed in) on the chromatogram, with its own axis, and shows the %B at the time cursor (guide line on the graph and a value in the control bar); colour, line, fill, axis, range and delay are adjustable and the overlay is part of saved figures and the CSV export. <i>Tools &gt; Send chromatogram to method advisor</i> passes the run with its gradient and flow.</li>
<li><b>View &gt; Theme</b>: light, dark or follow the system. Saved figures stay light unless you tick <i>Save figures in the dark theme too</i>.</li>
<li><b>Display</b> tab: fonts, sizes, colours. <i>Save style</i> writes <code>pda_style.json</code> in your user folder (%APPDATA%\\LCViewer).</li>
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
    def __init__(self, path):
        super().__init__()
        self.setAcceptDrops(True)
        self.setMinimumWidth(900)
        if not theme.restore_geometry(self, 'viewer'):
            self.resize(1400, 920)
        self.setWindowTitle(APP_NAME)
        self.scroll = QtWidgets.QScrollArea()
        self.scroll.setWidgetResizable(True)
        self.scroll.setFrameShape(QtWidgets.QFrame.Shape.NoFrame)
        self.setCentralWidget(self.scroll)
        self._menu()
        core.on_open = self._opened
        core.load_async = self._load_async
        theme.listeners.append(core.refresh_theme)
        self.load_first(path)

    # ------------------------------------------------------------------------------------------ menu
    def _menu(self):
        m = self.menuBar().addMenu('&File')
        a = m.addAction('&Open data file…'); a.setShortcut(QtGui.QKeySequence.StandardKey.Open)
        a.triggered.connect(lambda: core.app.native_open())
        a = m.addAction('Open Agilent .D / Waters .&raw folder…'); a.setShortcut('Ctrl+Shift+O')
        a.triggered.connect(self.open_folder)
        self.recent_menu = m.addMenu('Open &recent')
        self.recent_menu.aboutToShow.connect(self._fill_recent)
        a = m.addAction('&Export CSV'); a.setShortcut('Ctrl+E')
        a.triggered.connect(lambda: core.app.export())
        m.addSeparator()
        a = m.addAction('E&xit'); a.setShortcut(QtGui.QKeySequence.StandardKey.Quit); a.triggered.connect(self.close)
        nm = self.menuBar().addMenu('&Navigate')                # in a text field these keys keep their usual meaning
        for label, key, fn in (('Previous time point', 'Ctrl+Left', lambda: core.app.btn_b1.qw.click()),
                               ('Next time point', 'Ctrl+Right', lambda: core.app.btn_f1.qw.click()),
                               (None, None, None),
                               ('Previous file in the folder', 'Ctrl+PgUp', lambda: core.app.neighbour_file(-1)),
                               ('Next file in the folder', 'Ctrl+PgDown', lambda: core.app.neighbour_file(1))):
            if label is None:
                nm.addSeparator(); continue
            a = nm.addAction(label); a.setShortcut(key); a.triggered.connect(fn)
        vm = self.menuBar().addMenu('&View')
        theme.add_menu(self, vm)
        a = vm.addAction('Save figures in the dark theme too'); a.setCheckable(True)
        a.toggled.connect(lambda on: setattr(core, 'SAVE_LIGHT', not on))
        tl = self.menuBar().addMenu('&Tools')
        a = tl.addAction('Send chromatogram to &method advisor…'); a.triggered.connect(self.to_advisor)
        a = tl.addAction('Open method &advisor (empty)'); a.triggered.connect(lambda: self._advisor())
        h = self.menuBar().addMenu('&Help')
        a = h.addAction('&About / how to use'); a.triggered.connect(
            lambda: QtWidgets.QMessageBox.about(self, APP_NAME, HELP_HTML))

    def _advisor(self, **kw):
        import method_advisor
        return method_advisor.launch(self, **kw)

    def to_advisor(self):
        """Open the method advisor with the first displayed channel (baseline-corrected trace) as a run."""
        a = core.app
        r = a.res[0]
        g = a.ds.grad or {}                                   # flow and %B programme stored in the file's method
        self._advisor(name=f"{a.ds.source.name} {r['label'].replace(' [live]', '')}", t=a.ds.t, y=r['y'],
                      flow=g.get('flow'), gradient=g.get('points'))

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

    def load_first(self, path):
        while True:
            try:
                ds = self._read(path)
                QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
                try:                                      # building the plots of the first file still takes a moment
                    viewer = core.start(ds)
                    self.scroll.setWidget(viewer.ui().qw)
                finally:
                    QtWidgets.QApplication.restoreOverrideCursor()
                self._opened(viewer.ds.source)
                return
            except Exception as ex:                       # unreadable file: let the user pick another one
                core.log.warning('Could not open %s', path, exc_info=True)
                QtWidgets.QMessageBox.critical(self, APP_NAME, f'Could not open\n{path}\n\n{type(ex).__name__}: {ex}')
                path = pick_file(self)
                if not path:
                    sys.exit(1)

    def _opened(self, source):
        self.setWindowTitle(f'{os.path.basename(source.path.rstrip("/" + os.sep))} - {APP_NAME}')
        add_recent(source.path)

    def _fill_recent(self):
        self.recent_menu.clear()
        paths = [p for p in recent_files() if os.path.exists(p)]
        for i, p in enumerate(paths):
            a = self.recent_menu.addAction(f'&{i + 1}  {os.path.basename(p.rstrip("/" + os.sep))}')
            a.setToolTip(p); a.setStatusTip(p)
            a.triggered.connect(lambda _c=False, p=p: core.app.open_file(p, keep=core.app.fb_keep.value))
        if not paths:
            self.recent_menu.addAction('(none yet)').setEnabled(False)
        else:
            self.recent_menu.addSeparator()
            self.recent_menu.addAction('Clear the list').triggered.connect(lambda: theme.settings().remove('recent'))
        self.recent_menu.setToolTipsVisible(True)

    def closeEvent(self, e):
        theme.save_geometry(self, 'viewer')
        super().closeEvent(e)

    def open_folder(self):
        p = QtWidgets.QFileDialog.getExistingDirectory(self, 'Open an Agilent .D or Waters .raw folder', core.app._fb_folder)
        if p:
            if datasources.is_data_path(p):
                core.app.open_file(os.path.abspath(p), keep=core.app.fb_keep.value)
            else:
                QtWidgets.QMessageBox.information(self, APP_NAME, 'That folder is not an Agilent .D or Waters .raw data folder.')

    def dragEnterEvent(self, e):
        if e.mimeData().hasUrls() and any(datasources.is_data_path(u.toLocalFile()) for u in e.mimeData().urls()):
            e.acceptProposedAction()

    def dropEvent(self, e):
        for u in e.mimeData().urls():
            p = u.toLocalFile()
            if datasources.is_data_path(p):
                core.app.open_file(p, keep=core.app.fb_keep.value)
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
    if '--advisor' in argv:                                 # same program, second window: the method advisor
        import method_advisor
        argv.remove('--advisor')
        return method_advisor.main(argv)
    app = make_app(argv)
    path = next((a for a in argv[1:] if datasources.is_data_path(a)), None)
    if path is None:
        last = next(iter(recent_files()), '')
        path = pick_file(start_dir=os.path.dirname(last) if last else '')
        if not path:
            return 0
    win = MainWindow(os.path.abspath(path))
    win.show()
    return app.exec()


if __name__ == '__main__':
    sys.exit(main())
