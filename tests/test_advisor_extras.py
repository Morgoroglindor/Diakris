"""Method advisor additions: temperature in the model, peaks matched by what they are, target peaks, resolution map,
robustness, dwell volume, LabSolutions export, LC-MS checks, the window's map / robustness / report, and Diakris' runs."""
import numpy as np
import pytest

import advisor_core as A

COL, SYS = A.Column(), A.System()


def _run(logkw, S, tg, T=30.0, B=None, vd=SYS.dwell_volume, flow=1.0, Tref=30.0, specs=None, names=None, areas=None):
    prog = A.Program([(0, 0.05), (tg, 0.95)])
    t0 = A.dead_time(COL, flow, SYS); tD = vd / flow
    lk = np.asarray(logkw) + (np.asarray(B) if B is not None else A.B_DEFAULT) * (1 / A._tk(T) - 1 / A._tk(Tref))
    tr = A.retention(lk, S, prog, t0, tD, tmax=120)['tR']
    pk = []
    for k, x in enumerate(tr):
        p = dict(rt=float(x), start=float(x) - 0.2, end=float(x) + 0.2, height=1.0, area_min=(areas or [1.0] * len(tr))[k],
                 fwhm_s=3.0, use=True)
        if specs is not None: p['spec'] = specs[k]
        if names is not None: p['name'] = names[k]
        pk.append(p)
    return A.Run(f'{tg:g} min {T:g} C', np.zeros(1), np.zeros(1), flow, prog, peaks=pk, temperature=T)


def test_temperature_coefficient_is_fitted_from_a_third_run():
    logkw, S, B = np.array([2.0, 3.0]), np.array([4.0, 5.0]), np.array([600.0, 1400.0])
    runs = [_run(logkw, S, 10, 30, B), _run(logkw, S, 30, 30, B), _run(logkw, S, 20, 50, B)]
    fit = A.fit_lss(runs, COL, SYS)
    assert fit['multi_T'] and fit['B'] == pytest.approx(B, rel=0.1) and fit['S'] == pytest.approx(S, rel=0.05)
    truth = _run(logkw, S, 15, 40, B).peaks
    pr = A.predict(fit, A.Program([(0, 0.05), (15, 0.95)]), 1.0, COL, SYS, 0.7, temperature=40)
    assert pr['tR'] == pytest.approx([p['rt'] for p in truth], abs=0.03)


def test_two_runs_at_two_temperatures_warn_and_use_the_typical_value():
    logkw, S = np.array([2.0, 3.0]), np.array([4.0, 5.0])
    fit = A.fit_lss([_run(logkw, S, 10, 30), _run(logkw, S, 30, 45)], COL, SYS)
    assert not fit['multi_T'] and any('three' in n for n in fit['notes'])


def test_identity_matching_follows_an_order_swap_by_spectrum_or_name():
    logkw, S = np.array([2.5, 3.5]), np.array([4.0, 6.0])     # these swap places between 10 and 30 min gradients
    wl = np.arange(190.0, 801.0); s1 = np.exp(-0.5 * ((wl - 480) / 40) ** 2); s2 = np.exp(-0.5 * ((wl - 300) / 30) ** 2)
    runs = [_run(logkw, S, tg, specs=[s1, s2]) for tg in (10, 30)]
    assert sorted(A.fit_lss(runs, COL, SYS, match='auto')['S']) == pytest.approx(sorted(S), rel=0.05)
    assert not A.fit_lss(runs, COL, SYS, match='order')['S'] == pytest.approx(S, rel=0.05)
    named = [_run(logkw, S, tg, names=['NeoBn', 'betanin']) for tg in (10, 30)]
    assert sorted(A.fit_lss(named, COL, SYS, match='identity')['S']) == pytest.approx(sorted(S), rel=0.05)


def test_targets_ignore_an_overlap_between_minor_peaks():
    fit = dict(logkw=np.array([2.0, 2.001, 3.5]), S=np.array([4.0, 4.0, 4.0]), B=np.full(3, A.B_DEFAULT), Tref=30.0)
    prog = A.Program([(0, 0.05), (20, 0.95)])
    every = A.predict(fit, prog, 1.0, COL, SYS, 0.7)
    tgt = A.predict(fit, prog, 1.0, COL, SYS, 0.7, targets=(2,))
    assert every['rs_min'] < 0.1 and tgt['rs_min'] > 1.5


def test_map_robustness_dwell_export_and_ms_checks():
    logkw, S = np.array([2.0, 2.3, 3.0]), np.array([4.0, 4.6, 5.0])
    runs = [_run(logkw, S, tg, vd=1.2) for tg in (10, 20, 40)]
    fit = A.fit_lss(runs, COL, SYS)
    R, L = A.resolution_map(fit, 0.95, 1.0, COL, SYS, 0.7, np.array([5.0, 10, 20, 40]), np.array([0.05, 0.2, 0.5, 0.96]))
    assert R.shape == (4, 4) and np.isnan(R[-1]).all() and np.nanmax(R[0]) == R[0, -1]     # longer gradient: more Rs
    rows = A.robustness(fit, runs[0].program, 1.0, COL, SYS, 0.7)
    assert rows[0]['label'] == 'nominal' and len(rows) == 9 and rows[0]['d_rs'] == 0
    vd, rms = A.fit_dwell(runs, COL, SYS)                       # the runs were made with 1.2 mL, SYS says 0.8
    assert vd == pytest.approx(1.2, abs=0.15)
    t = np.linspace(0, 10, 2001); y = 100 / (1 + np.exp(-(t - (1.0 + 0.9 / 0.5)) / 0.05))
    assert A.dwell_from_step(t, y, 1.0, 0.5) == pytest.approx(0.9, abs=0.02)
    txt = A.labsolutions_program([(0, 5, 1.0), (20, 95, 1.0), (22, 95, 1.0)], 40)
    lines = txt.split('\n')
    assert lines[0] == 'Time\tModule\tCommand\tValue' and 'Oven Temp.\t40' in lines[1]
    assert '0.01\tPumps\tTotal Flow\t1' in txt and lines[-1].endswith('Controller\tStop')
    ms = lambda add, flow=0.3: A.ms_checks(A.System(detector='MS', additive=add), flow, COL)
    assert ms('0.1% formic acid') == [] and 'not volatile' in ms('20 mM phosphate buffer')[0]
    assert 'TFA' in ms('0.1% TFA')[0] and 'Split' in ms('0.1% formic acid', 1.0)[0]
    assert A.ms_checks(A.System(detector='UV', additive='phosphate'), 1.0, COL) == []


@pytest.fixture
def win(qapp, tmp_path, monkeypatch):
    import method_advisor as M
    monkeypatch.setattr(M, '_window', None)
    t = np.linspace(0, 40, 4001)
    wl = np.arange(200.0, 602.0, 2.0); s1 = np.exp(-0.5 * ((wl - 480) / 40) ** 2); s2 = np.exp(-0.5 * ((wl - 300) / 30) ** 2)
    runs = []
    for tg in (10, 30):
        r = _run([2.5, 3.5], [4.0, 6.0], tg)
        y = sum(np.exp(-0.5 * ((t - p['rt']) / 0.04) ** 2) * h for p, h in zip(r.peaks, (100, 60)))
        Am = (np.outer(np.exp(-0.5 * ((t - r.peaks[0]['rt']) / 0.04) ** 2) * 100, s1)
              + np.outer(np.exp(-0.5 * ((t - r.peaks[1]['rt']) / 0.04) ** 2) * 60, s2))
        runs.append(dict(name=f'{tg} min', t=t, y=y + np.random.default_rng(tg).normal(0, 0.05, len(t)), flow=1.0,
                         gradient=[(0, 5), (tg, 95)], pda=(t, wl, Am)))
    w = M.launch(runs=runs)
    yield w
    w.close()


def test_window_takes_runs_with_spectra_and_builds_map_robustness_and_report(win, tmp_path):
    w = win
    assert len(w.runs) == 2 and all(len(r.peaks) == 2 for r in w.runs)
    assert all(p.get('spec') is not None for r in w.runs for p in r.peaks)       # peaks know their UV-vis spectrum
    w.advise()
    assert sorted(w.fit['S']) == pytest.approx([4.0, 6.0], rel=0.08)           # matched by spectrum across the swap
    w.compute_map()
    assert w._map is not None and np.isfinite(w._map['R']).any()

    class Ev:                                                                    # a click on the map
        inaxes = True; xdata = 25.0; ydata = 10.0
    w._map_click(Ev())
    assert w.opt is not None and len(w._robust) == 9 and w._rows
    assert 'Pump B Conc.' in w._labsolutions_text()
    from PyQt6 import QtWidgets
    w.copy_labsolutions()
    assert QtWidgets.QApplication.clipboard().text().startswith('Time\tModule')
    import advisor_report
    p = tmp_path / 'advice.pdf'
    assert advisor_report.write(w, str(p)) >= 2
    assert p.read_bytes()[:5] == b'%PDF-'


def test_diakris_sends_named_peaks_with_spectra(qapp, tmp_path, monkeypatch):
    import viewer_core as core, diakris, method_advisor as M
    from conftest import gauss, write_matrix_csv
    monkeypatch.setattr(M, '_window', None)
    t = np.linspace(0, 10, 1201); wl = np.arange(200.0, 602.0, 2.0)
    A_ = np.outer(gauss(t, 3.0, 0.05, 100), gauss(wl, 480, 40, 1.0)) + np.random.default_rng(0).normal(0, 0.05, (len(t), len(wl)))
    v = core.start(core.Dataset.load(write_matrix_csv(str(tmp_path / 'r.csv'), t, wl, A_))); v.ui()
    v.wl_s.value = 480
    q = max(v.rows, key=lambda q: q['height']); v.set_name(q['rt'], 'NeoBn')
    win = diakris.MainWindow.__new__(diakris.MainWindow)                         # only the helper, no window
    d = diakris.MainWindow._advisor_run(win, v)
    assert d['pda'] is not None and any(p['name'] == 'NeoBn' for p in d['peaks'])
    w = M.launch(runs=[d])
    try:
        p = max(w.runs[0].peaks, key=lambda p: p['height'])
        assert p['name'] == 'NeoBn' and p.get('spec') is not None
    finally:
        w.close(); v.close()
