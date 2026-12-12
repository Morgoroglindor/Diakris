Diakris - desktop version of LC_reader_version_2.ipynb

Run from source:   pip install -r requirements.txt  ;  python diakris.py [file.lcd]
Windows installer: double-click BUILD_INSTALLER.bat (see README_INSTALL.txt); it creates installer_output\Diakris_Setup.exe
Tests:             pip install -r requirements-dev.txt  ;  python -m pytest
                   (tests\test_real_files.py also runs on real data files when LCV_SAMPLES names a folder holding them,
                   e.g. NeoBn_2.lcd; without it those tests are skipped)

Files
  diakris.py     window + entry point (reads files on a worker thread)
  viewer_core.py   the viewer (analysis, plots, export); started from the notebook, now edited directly.
                   Each viewer holds its open file in a Dataset (viewer.ds: source, t, wl, A, grad)
  qtwidgets.py     PyQt6 stand-ins for the ipywidgets classes the viewer uses
  lcd_reader.py, pda_tools.py   .lcd reader, chromatogram extraction + integration
  peak_tools.py    S/N, Rs, USP tailing, plates, PDA peak purity, apex spectra, splitting peaks by curve fits
  formula.py       formulas: monoisotopic m/z of adducts, isotope patterns;  library.py  the compound library (JSON)
  report.py        the PDF report;  batch.py  the batch peak table
  applog.py        log file + crash dialog;  version.py  the version number (About box and installer)
  requirements.txt pinned versions of what the programs need; requirements-dev.txt adds PyInstaller + pytest

Log file: %APPDATA%\Diakris\lcviewer.log (errors with their tracebacks; an unexpected error also shows a dialog).
Version: change __version__ in version.py; BUILD_INSTALLER.bat writes it into the installer.
The viewer starts on a blank start page (Open data file, Open .D / .raw folder, recent files); a file given on the command
line opens directly. Open files with Ctrl+O, the toolbar, or by dragging a file onto the window.
pda_style.json (Display tab > Save style) is read from the folder of the program.

Pythia, the method advisor (method_advisor.py, advisor_core.py)
  python method_advisor.py [chromatogram.csv | file.lcd]   (installed: Start menu > Pythia = Diakris.exe --advisor)
  Also reachable from the viewer: Tools > Send chromatogram to Pythia.
  Enter flow + gradient of each run, the column and system data, and the targets; press
    Advise   (rules of thumb on the run) or Optimise (retention model + search).
  Two or more runs with different gradient times (2-3x) let the model fit S per compound;
  with one run S is estimated from the molar mass. Predictions are approximate: confirm by experiment.
  Since Diakris 1.5:
  - Peaks are matched between runs by what they are (advisor_core.peak_distance): name, apex UV-vis spectrum (PDA) and
    main ions (MS), area x flow where a peak carries none ("automatic" = this when the runs have spectra / ions / names).
  - Per run: temperature and organic modifier. Runs at 2+ temperatures (3+ runs) fit B per compound
    (log kw(T) = log kw(Tref) + B (1/T - 1/Tref)); else B = 783 K (about 2 %/degC). Goals: let the temperature vary.
    Runs in the other modifier get a model of their own; Optimise reports the best method in each.
  - Peak table: "target" (the Rs goal only for pairs holding a target) and "name".
  - Resolution map (smallest Rs over gradient time x start %B, line at the target, hatched where too slow; click =
    take that method), predicted chromatogram with names, Robustness (%B +/-2, dwell +/-0.5 min, T +/-2, flow +/-5%).
  - Dwell volume: fitted from the runs (advisor_core.fit_dwell) or from a 0 -> 100 % B step run (half rise).
  - Detector MS (ESI) + additive: checks for non-volatile buffers, TFA, TEA, > 20 mM and flow > 0.6 mL/min.
  - File: copy / save the method as a LabSolutions time programme (Time, Module, Command, Value), advice report (PDF,
    advisor_report.py).
  - From Diakris: Tools > Send chromatogram (with its integrated, named peaks, PDA and MS data) or Send this run and the
    compared runs (Ctrl+Shift+M).

%B gradient overlay (viewer, tab "Gradient (%B)")
  The pump's %B programme is read from the method stored in the .lcd file (lcd_reader.LCDFile.method_gradient)
  and drawn over the chromatogram on its own right-hand axis; or type the points ("0:10, 40:50, 41:95").
  On/off, also on the MS chromatograms, colour, width, line style, opacity, fill, behind/in front of the traces,
  point markers, axis on/off, axis label, axis range, delay, %B column in the chromatogram CSV.
  %B at the time cursor: a guide line + dot + label from the cursor to the %B axis (like "39.2%"), and the value in
  the control bar next to the buttons; both can be turned off or restyled (colour, width, style, decimals).
  Settings are part of the style (Save style keeps them); saved figures include the overlay.

Files without spectra (a detector trace or the TIC only; viewer_core PDAApp.trace_only)
  No spectrum panel, wavelength slider, λ range, pin / λmax buttons, Spectrum and Reference spectra tabs or
  time x wavelength map; the Channel tab is called Trace. The chromatogram is wider and a side list shows the peaks
  (time, area, name, tube) or the fraction tubes; a click moves the time cursor there.

Fraction collector (viewer, tab "Fractions", shown for runs that collected fractions)
  Read from the .lcd file (lcd_reader.LCDFile.fractions: stream "Fraction Collection Data/Fraction Report", uint16
  count at byte 4, from byte 48 one 40-byte record per tube: int32 index, int32 0, int32 start / end in ms;
  fraction_program: "LC Instrument Parameters/Fraction Collector Program", int32 count + 13-byte lines of int32 ms,
  int32 command 4 = start / 5 = stop, int32, 1 byte).
  Drawn as a strip of numbered tubes along the bottom of the PDA (and MS) chromatograms with faint bands over the plot;
  numbers show where the tube is wide enough (zoom in). Colour, band opacity, strip height, shift (min, e.g. a
  detector-to-collector delay), first tube number. The tab lists every tube (start, end, duration, volume when the flow
  is known, peak apexes inside) and the collector programme; "Copy the fraction table". The peak table gets a
  "fraction" column (tubes that took part of each peak) and the chromatogram CSV a "Fraction (tube)" column.

Code from a newer notebook: viewer_core.py is edited directly now, so it is no longer regenerated. The old importer is kept:
  python tools\notebook_import\make_core.py LC_reader_version_N.ipynb new_core.py
  builds the notebook version with the Qt / %B / MS / formats / speed / reference patches into new_core.py; merge the parts
  you want by hand. It stops (writes nothing) when a patch no longer matches the notebook, and will not overwrite an existing
  file without --force. The generated file uses the old module-level data globals, not Dataset.

Dark mode: View > Theme (light / dark / follow system) in both programs; theme.py holds the colours. Switching while the
  program runs recolours everything (qtwidgets.refresh_theme), and on Windows the title bar follows the chosen theme (Qt 6.8+).
Look: theme.py builds one application stylesheet from the theme colours (buttons, fields, drop-downs, tabs, scroll bars,
  menus, tables; its small arrow / check images are drawn at start-up) and sets Segoe UI; icons.py draws the toolbar icons.
  The viewer page is made of cards (plots, peaks, map) under a header with the file details; the window has a toolbar
  (Open, Browse, previous / next file, Export CSV, Save figures, Pythia, light / dark, help) and a status bar
  (messages, file, cursor time, %B, channel).
%B on the MS chromatograms: on by default (curve, axis and the guide at the MS cursor), like on the PDA chromatogram;
  tab Gradient (%B) > "Also on the MS chromatograms" turns it off.
Window: size / position are remembered per program; File > Open recent (last 8 files); Navigate menu: Ctrl+Left / Ctrl+Right
  move the time cursor, Ctrl+PgUp / Ctrl+PgDn open the previous / next file of the folder. These settings live in the registry
  (HKCU\Software\Diakris); LCV_SETTINGS_FILE=file.ini moves them to a file (the tests do this).
The saved style (pda_style.json) lives in %APPDATA%\Diakris, so installing under Program Files works.

PDA + MS together (viewer, LC-MS files)
  On screen the MS chromatograms and mass spectrum sit right under the chromatogram and UV-vis spectrum, with the two time
  axes lined up (tab MS > "MS plots right under the PDA plots"; untick for the old layout with its own section).
  Save figures > "PDA + MS (one figure)" writes the four plots as one figure (PNG / TIFF / JPG, or vector PDF / SVG): the
  same drawing code as on screen (PDAApp.combined_figure), the cursor marking the time of both spectra.

Interface (since 1.7.2)
  - Look: neutral paper and graphite (theme.py, key 'graphite'); the accent marks only the time cursor, the selection
    and the one main action of a view. Flat panels with hairline rules, 3 px control corners, Bahnschrift for titles,
    Segoe UI Variable for the rest. Peaks are filled in their trace's colour by default (Display > Each peak its own
    colour for the old look); peak labels keep a 3:1 contrast with the plot (viewer_core.readable).
  - Tabs in five groups (Trace, Peaks, Spectra, Overlays, Output) above the tabs themselves (PDAApp.TAB_GROUPS); the
    tab indices are unchanged, so sessions and settings still restore the tab.
  - Ctrl+K (View > Command palette): every menu command and every tab, found by typing (palette.py).
  - Peak table (qtwidgets.DataTable): fixed header, click a column to sort, click a row to go to the peak.
  - Start page: recent runs as a table with their folder and date. Labelled controls carry their label as the
    accessible name; the arrow step buttons are named for screen readers. Error messages say what to do next.

Peak areas and baselines (since 1.7.1; tests/test_area_accuracy.py measures them on traces of known area)
  - Bounds (pda_tools.auto_peaks): a peak runs out on both sides until the trace is back at its baseline (within the
    noise, or 0.1 % of the height), not only to 2 sigma / 1 % (which lost about 2 % of the area). The search window for
    the bases widens for wide peaks.
  - Merged peaks (valley clearly above the baseline): one straight baseline under the whole group and a vertical drop
    line at each valley, so the areas add up to the group's area (a separate baseline from valley to valley under each
    peak lost most of the area: 23 % for two peaks 0.35 min apart). Such peaks carry q['group'].
  - Manual windows replace the automatic peaks whose apex lies inside them (pda_tools.replace_covered), on the UV
    channels and the MS traces, so the area % does not count them twice.
  - asls lambda is per second of data (pda_tools.lam_points: lambda x (points per second)^4): the same setting gives
    the same baseline at 2 or 10 points/s (it used to follow 1-min peaks at 10 points/s and keep 54 % of their area, and
    to leave false peaks beside real ones). Old saved settings keep their numbers, which now mean a stiffer baseline at
    fast sampling. Batch measurement and Pythia use the same scaling.
  - MS "asls by segments": steps are looked for in the lower envelope of the TIC (running 10th percentile), above
    4 x the noise, and a rise and fall back to the same level are a peak, not two steps (the flanks of a large peak
    used to become break points and cut the peak to 6-55 % of its area).
  - Averaged high-resolution spectra (centroids): lines of the scans within 5 ppm are one ion, at the intensity-weighted
    m/z (viewer_core.merge_lines); a fixed 0.0001 grid split one ion into ~8 lines. Background subtraction matches
    within the same 5 ppm. Profile spectra are still averaged on the grid.
  - Bruker .baf: Baf2Sql writes its index next to the .baf it opens, so the run is opened from a folder of Diakris' own
    (bruker_baf.staged: %LOCALAPPDATA%/Diakris/baf_index, hard link to analysis.baf, copies of analysis.baf_idx / _xtr,
    calib.bin and the DataAnalysis recalibration Calibrator.ami); the .d folder is never written. Earlier versions left
    an analysis.sqlite in the .d folders they opened (it can be deleted; DataAnalysis does not need it). Baf2Sql exists
    for Windows and Linux (tools/fetch_baf2sql.py fetches the right one), not macOS: there the converter route is used
    and the error says why. The mass spectrum export says what the spectra are: line spectra, profile maxima (scans
    without a line spectrum) or profile, and that lines within 5 ppm were averaged.

MS baseline and mouse zoom (viewer)
  Tab MS: MS baseline = none / asls / asls by segments (default). By segments the baseline is fitted separately between
  break points, so it follows steps like the TIC jump when the %B is high; breaks are detected automatically
  (pda_tools.find_steps) or typed (tab MS > Break points). Smoothness and asymmetry as in the PDA Baseline tab.
  "Show raw trace and fitted baseline" shows what was subtracted; the CSV export adds raw/baseline columns when
  "Add raw trace + fitted baseline columns" is ticked. Peak detection and integration use the corrected trace.
  Mouse (Spectrum tab > Mouse on the plots), the same on the chromatograms, UV-vis and mass spectrum (each eased in real
  frames): wheel = zoom time / wavelength / m/z, ctrl+wheel or wheel on the
  axis numbers = zoom Y, left drag across a range = zoom into it (a band shows the range), right / middle drag = pan,
  click on a chromatogram = move the cursor, double-click = reset that plot, key F = reset every plot.
  Wavelength of the live channel: the vertical slider left of the PDA chromatogram (linked to the Channel tab).
  Mass spectrum: black by default (light on the dark theme); Display tab > Mass spectrum changes it.
  Mass spectrum background (tab MS > Mass spectrum background): subtract the mean of the scans on both sides of the cursor
  (gap / width in min: put the cursor on a peak) or of a time range ("Just before the cursor" fills it in), x a factor;
  ions at or below zero are removed, then ions under a % of the base peak (default 1 %, 0 = keep all). "Show the
  subtracted background" draws it in grey. Applies to the comparison runs, saved figures and the CSV export too
  (pda_tools.ms_background_scans / subtract_ms_background).

Supported data (datasources.py; the viewer and Pythia open them all)
  Format                         Status
  Shimadzu .lcd                  own reader (PDA, LC-MS 2020, method %B programme) - tested on NeoBn_2.lcd
                                 .lcd without PDA data: the 2D detector channels (Chromatogram Ch1..Ch6, 'RC' 1D streams;
                                 scale / unit / wavelength from Chromatogram Status) - tested on Desktop\Alexandre\Neos (254 nm)
  Shimadzu GCMSsolution .qgd     own reader (shimadzu_qgd.py, OLE 'GCMS Raw Data': scans, TIC, times); the TIC is the
                                 chromatogram, peak detection defaults 0.5 s / 3 points for narrow GC peaks - tested on
                                 Downloads\Alex_R.qgd (QP2010 + GC-2010, 2966 scans, every scan sums to the stored TIC)
  Agilent .D folders, .dx        via the 'rainbow' library: DAD .UV (3D), .CH channels, MSD .MS; pump timetable from acq.txt
                                 when present - tested on rainbow's sample folders
  Waters .raw folders            via 'rainbow': PDA (FUNC UV), MS functions, analog channels; gradient from _INLET.INF
                                 (PDA values assumed to be micro-AU and converted to mAU) - tested on rainbow's samples
  ANDI / netCDF .cdf             own reader (scipy): ANDI-MS and ANDI-Chromatography - tested on real GC-MS .cdf files
  mzML                           own reader: MS scans by level/polarity, PDA spectra, UV/TIC chromatograms - tested on public
                                 sample files plus a synthetic file with PDA spectra
  LabSolutions ASCII export     .txt from LabSolutions (File > Export > ASCII, starts with [Header]): every chromatogram
  (.txt)                        section (LC detector, PDA multi-chromatogram, MS) is a channel on the wavelength axis
                                (PDA at its nm, fluorescence at Ex nm, the note says which is where); a [PDA 3D] section
                                gives real spectra; %B from an exported 'LC Status Trace' of B.Conc. PDA values are written
                                in uAU (labelled mAU) and converted - tested on h2o_2.txt (PDA 254 nm + RF Ex470/Em545)
  CSV / TXT / TSV                time + signal column(s), or a time x wavelength matrix (wavelengths in the header row)
  Bruker .d with analysis.baf    micrOTOF / maXis / impact / amaZon: read directly with Bruker's Baf2Sql library
                                 (vendor/baf2sql/baf2sql_c.dll, signed by Bruker; python tools/fetch_baf2sql.py downloads it,
                                 the installer bundles it). MS only: centroided line spectra, one event per acquisition key
                                 (polarity / MS level); the chromatogram panel shows the TIC. High-resolution m/z: spectra keep
                                 4 decimals, EIC tolerance starts at 0.01. The first opening writes Bruker's index
                                 analysis.sqlite into the .d folder (as DataAnalysis does). Tested on a maXis run.
  Bruker .d with Analysis.yep    amaZon / esquire / HCT ion traps (older storage): read directly, no Bruker library
                                 (bruker_yep.py, format decoded here). MS only, centroided line spectra, one event per
                                 MS level and polarity (e.g. MS1 +, MS2 +, MS1 -, MS2 -); the chromatogram panel shows the
                                 TIC, or the UV channels when the folder has HyStar's .unt file (also for analysis.baf). Scan
                                 times assume a 64 us clock: last scan 30.11 min in 30.12 min runs; not checked against
                                 DataAnalysis. Runs with fewer than 8 scans (infusion) open with a placeholder chromatogram.
                                 Tested on 70 amaZon / esquire / HCT folders, all read.
  Thermo .raw, Bruker .d         vendor formats: converted automatically through ProteoWizard msconvert or ThermoRawFileParser
                                 when installed (msconvert on PATH, or ThermoRawFileParser.exe next to the program); Bruker
                                 timsTOF falls back to the TIC from analysis.tdf. NOT TESTED (no sample files here).
  Files without PDA spectra (single-channel, FID/ELSD, MS-only) open with the TIC / trace in the chromatogram panel and a
  placeholder wavelength axis; a note under the title says so. Needs at least 8 time points.

Speed (viewer)
  Peak fills / baselines are drawn as one collection per channel; the cursor line is blitted at once and the spectra follow
  15 ms later (coalesced while you drag).
  Zoom / pan with the mouse on the chromatograms: the view eases to the new range (~0.15 s) in real frames, at most 30 / s
  and only for plots on screen. A frame is cheap (~7 ms per plot): the parts that do not move are kept as a picture,
  matplotlib redraws the traces, fills, spans and cursor over it at the plot's size on screen, and the tick marks, numbers
  and peak labels (the slow part of a matplotlib redraw) are painted by Qt with matplotlib's positions, number format, font
  and colours. The full drawing (peak labels laid out again) follows once, when the view has rested 0.14 s, at exactly the
  y range the frames went to; the map 0.15 s later. Touchpads zoom in proportion to the scroll.
  (PDAApp._pv_* / _mo_* in viewer_core.py, _ImageView.set_overlay in qtwidgets.py.)
  NeoBn_2, 40 wheel notches in 1.2 s: before 41 full redraws, 4.9 s CPU, 5 s behind the wheel; now 1 full redraw and ~40
  real frames, ~0.85 s CPU, keeps up.
  Theme switch ~0.95 s (was ~2.9 s): the stylesheet sits on the windows (theme.register_window), not on the application,
  and widgets carry no stylesheets of their own (object names / roles instead), so Qt re-styles each widget only once.
  Typical (NeoBn_2, headless): cursor move 160 -> ~8 ms + spectra, full redraw 410 -> ~260 ms.
  The %B guide line / dot / label use the colour of the gradient curve (Gradient tab > "Same colour as the gradient curve").

Peak table extras, names, library, formula, splitting, sessions, report (viewer)
  Table columns S/N (height / noise σ), Rs (to the next peak of the same trace, 1.18 ΔtR / Σw½), tailing (USP, 5 % height),
  N (5.54 (tR / w½)²) and purity (PDA spectra at half height on both slopes vs the apex, background-corrected cosine × 1000;
  flagged under 990 when S/N >= 50, and only for real PDA data, not placeholder wavelength axes).
  Right click a peak on a chromatogram: name / rename / remove the name, add to the compound library. Names replace the label
  text and are always labelled; one name covers every trace within the label tolerance (MS peaks less the MS delay).
  Library: %APPDATA%\Diakris\compound_library.json (LCV_LIBRARY overrides), entries hold RT, the UV-vis spectrum on a 1 nm
  grid (lamp lines bridged, 4 nm smoothing), λmax (bands >= 8 nm wide, >= 10 %), main m/z and 5 strongest ions. Tab "Peak
  names": name peaks from the library (RT tolerance, min. UV similarity, m/z tolerance), optionally whenever a file opens.
  Without PDA spectra the TIC peaks are matched by RT and m/z only.
  MS tab, Formula: m/z of the chosen adduct, measured m/z (ppm on high-resolution data), Add its EIC, isotope pattern (one line
  per nominal mass) as red markers scaled to the measured ion; not drawn when the ion is under 1 % of the spectrum.
  Deconvolution (Manual windows tab, or right-click a peak > "Deconvolve the overlapping peaks here"): the window is fitted
  with Gaussian or EMG curves over a straight baseline on every channel and MS trace; the curves replace the automatic
  peaks inside (src "fit"), area from the fitted curve. "Find the number of curves" (peak_tools.fit_auto) tries n_min..6
  and keeps the fewest that reach R2 0.997 (or twice the noise of a noisy trace); every curve holds >= 2 % of the area
  and none is wider than 1.5 x the tallest peak. Right-click takes the peaks that merge with the clicked one (valley above
  40 % of the smaller peak); right-click a fitted curve to undo it. A fixed number of curves is still available.

Icons: diakris.ico (two peaks split by a dashed cut) and pythia.ico (overlapped peaks -> resolved peaks in gold), written
  by tools\make_icons.py with each size drawn on its own. Pythia has its own taskbar button and shortcut icon
  (AppUserModelID Diakris.Pythia); the toolbar's Pythia glyph is drawn in icons.py.
  File > Save session (.lcvs, JSON): data path, all settings, manual windows, splits, names, pins, view, cursors; Open session
  (also by drag and drop or on the command line) looks next to the session file, then asks, if the data moved.
  File > PDF report (Ctrl+P): chromatograms as Save figures draws them, the peak table, and per peak number the UV-vis spectrum
  at the apex (λmax marked) beside the mass spectrum of the shown event.

Compare runs (viewer, tab "Compare runs")
  Add other data files (or .D / .raw folders): each is drawn over the PDA chromatogram (at the live channel: wavelength,
  band, reference band, baseline) and / or the MS chromatograms (same event, TIC / EIC m/z, MS baseline), in its own colour,
  with line style / width, a time shift and a scale factor per run; their UV-vis and mass spectra at the cursor (less the
  run's time shift, processed like this file's) go on the two spectrum plots. Show on: PDA chromatogram / MS chromatograms /
  UV-vis spectrum / mass spectrum; Display: Overlay, or Stack (each run on its own level above this file, on every plot).
  The y range, the legend, saved figures and the combined PDA + MS figure include them; they stay when another file opens.

Reference spectra (viewer, tab "Reference spectra")
  Load a reference from a CSV/TXT (wavelength, absorbance), keep the cursor spectrum as a reference, or take the spectrum at a
  retention time of another data file / .D or .raw folder. References are drawn over the UV-vis spectrum (colour, line style and
  width per reference; on/off), scaled to the cursor spectrum (or normalised when Normalize is on); the legend shows the cosine
  similarity over a wavelength range you choose (1.000 = same shape). "Find best match" compares every integrated peak with the
  selected reference and jumps to the best one (press again for the next). References are part of the style (Save style keeps
  them, up to 12) and stay when another file is opened.
