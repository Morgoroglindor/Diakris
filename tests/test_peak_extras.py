"""Peak metrics (S/N, Rs, tailing, plates), PDA purity, splitting overlapping peaks, formulas and isotope patterns, peak
names, the compound library, sessions and the PDF report."""
import json
import os

import numpy as np
import pytest

import formula
import library
import peak_tools as P
from conftest import gauss, write_matrix_csv
from pda_tools import integrate_window


# ------------------------------------------------------------------ pure functions
def test_metrics_of_a_gaussian_and_a_tailing_peak():
    from scipy.stats import exponnorm
    t = np.linspace(0, 10, 2001)
    q = integrate_window(t, 100 * np.exp(-0.5 * ((t - 5) / 0.05) ** 2), 4.5, 5.5)
    P.peak_metrics([q], 0.2)
    assert q['sn'] == pytest.approx(500, rel=1e-3)
    assert q['tailing'] == pytest.approx(1.0, abs=0.02)
    assert q['plates'] == pytest.approx(5.54 * (5 / (2.3548 * 0.05)) ** 2, rel=0.02)
    q2 = integrate_window(t, exponnorm.pdf(t, 1.5, loc=5, scale=0.05), 4.5, 6.5)
    P.peak_metrics([q2], 0.01)
    assert q2['tailing'] > 1.3


def test_resolution_between_neighbours():
    t = np.linspace(0, 10, 2001); g = lambda c: 100 * np.exp(-0.5 * ((t - c) / 0.05) ** 2)
    a, b = integrate_window(t, g(5) + g(5.5), 4.7, 5.25), integrate_window(t, g(5) + g(5.5), 5.25, 5.8)
    P.peak_metrics([a, b], 0.1)
    assert a['rs'] == pytest.approx(0.5 / (4 * 0.05), rel=0.05)       # Rs = ΔtR / (4σ) for equal Gaussians
    assert np.isnan(b['rs'])


def test_purity_tells_a_mixture_from_a_pure_peak():
    t = np.linspace(0, 10, 2001); wl = np.arange(200, 600, 2.0); g = lambda c, h: h * np.exp(-0.5 * ((t - c) / 0.05) ** 2)
    s1 = np.exp(-0.5 * ((wl - 480) / 40) ** 2); s2 = np.exp(-0.5 * ((wl - 300) / 30) ** 2)
    pure = np.outer(g(5, 100), s1)
    q = integrate_window(t, pure[:, 140], 4.7, 5.4)
    assert P.peak_purity(t, wl, pure, q)['purity'] > 999
    mixed = pure + np.outer(g(5.06, 40), s2)
    q = integrate_window(t, mixed[:, 140], 4.7, 5.4)
    assert P.peak_purity(t, wl, mixed, q)['purity'] < P.PURITY_FLAG


@pytest.mark.parametrize('shape', ['gauss', 'emg'])
def test_fit_splits_two_overlapping_peaks(shape):
    t = np.linspace(0, 10, 2001); g = lambda c, h: h * np.exp(-0.5 * ((t - c) / 0.05) ** 2)
    y = g(5, 100) + g(5.15, 50) + np.random.default_rng(0).normal(0, 0.2, len(t))
    peaks, r2 = P.fit_window(t, y, 4.6, 5.6, 2, shape)
    assert r2 > 0.999 and len(peaks) == 2
    assert [round(q['rt'], 2) for q in peaks] == [5.0, 5.15]
    area = lambda h: h * 0.05 * np.sqrt(2 * np.pi)
    assert peaks[0]['area_min'] == pytest.approx(area(100), rel=0.02)
    assert peaks[1]['area_min'] == pytest.approx(area(50), rel=0.03)


def test_formula_masses_and_isotopes():
    b = formula.ion('C24H26N2O13', '[M+H]+')                       # betanin
    assert b['formula'] == 'C24H27N2O13' and b['mz'] == pytest.approx(551.1508, abs=1e-4)
    assert b['pattern'][1][1] == pytest.approx(27.5, abs=0.3)
    assert formula.ion('C6H12O6', '[M+Na]+')['mz'] == pytest.approx(203.0526, abs=1e-4)
    assert formula.ion('C6H12O6', '[M-H]-')['mz'] == pytest.approx(179.0561, abs=1e-4)
    cl = formula.ion('CH2Cl2', '[M]+')['pattern']
    assert cl[2][1] == pytest.approx(64.0, abs=0.5)                  # M+2 of two chlorines
    assert formula.parse('C6H5(NO2)2') == {'C': 6, 'H': 5, 'N': 2, 'O': 4}
    with pytest.raises(ValueError):
        formula.parse('C6Xx2')


def test_library_match_needs_rt_spectrum_and_mz():
    wl = np.arange(200, 600, 2.0); s = np.exp(-0.5 * ((wl - 480) / 40) ** 2)
    e = library.make_entry('NeoBn', 21.1, wl, s, 591.1)
    assert e['lmax'] == [480.0]
    good = dict(rt=21.3, wl=wl, spec=2 * s, ions=[591.2, 300.0])
    other_uv = dict(rt=21.3, wl=wl, spec=np.exp(-0.5 * ((wl - 300) / 30) ** 2), ions=[591.2])
    other_mz = dict(rt=21.3, wl=wl, spec=s, ions=[551.1])
    far = dict(rt=30.0, wl=wl, spec=s, ions=[591.1])
    found = library.match([e], [other_uv, other_mz, far, good], rt_tol=1.0)
    assert [(i, x['name']) for i, x, _sc, _hit in found] == [(3, 'NeoBn')]
    assert library.match([e], [far], rt_tol=0)[0][0] == 0           # 0: any retention time


# ------------------------------------------------------------------ in the viewer
@pytest.fixture
def run(qapp, tmp_path, monkeypatch):
    import viewer_core as core
    monkeypatch.setenv('LCV_LIBRARY', str(tmp_path / 'lib.json'))
    t = np.linspace(0, 10, 1201); wl = np.arange(200.0, 602.0, 2.0)
    s1 = gauss(wl, 480, 40, 1.0) + gauss(wl, 270, 25, 0.6); s2 = gauss(wl, 300, 30, 1.0)
    A = (np.outer(gauss(t, 2.0, 0.05, 100), s1) + np.outer(gauss(t, 5.0, 0.05, 60), s2) + np.outer(gauss(t, 5.15, 0.05, 30), s2)
         + np.random.default_rng(1).normal(0, 0.05, (len(t), len(wl))))
    path = write_matrix_csv(str(tmp_path / 'run.csv'), t, wl, A)
    ds = core.Dataset.load(path)
    tm = np.linspace(0, 10, 600)
    tic = gauss(tm, 2.02, 0.06, 1e6) + gauss(tm, 5.02, 0.06, 2e5) + 1e3
    ds.source._set_ms([(tm, [(np.array([150.0, 301.1, 551.15, 552.15]), np.array([1000, 5000, int(y), int(0.275 * y)]))
                             for y in tic])])
    v = core.start(ds); v.ui()
    v.blm.value = 'none'; v.ms_blm.value = 'none'; v.wl_s.value = 300
    yield v
    v.close()


def test_table_has_the_new_columns(run):
    df = run.table()
    for c in ('S/N', 'Rs', 'tailing', 'N', 'purity'):
        assert c in df.columns
    assert df[df.unit == 'mAU'].purity.notna().all() and df[df.unit == 'counts'].purity.isna().all()


def test_split_window_replaces_the_peaks_inside(run):
    v = run
    v.mwin.value = (4.6, 5.6); v.fit_n.value = 2; v.add_fit()
    inside = [q for q in v.rows if 4.6 <= q['rt'] <= 5.6]
    assert [q['src'] for q in inside] == ['fit', 'fit']
    assert [round(q['rt'], 2) for q in inside] == [5.0, 5.15]
    assert 'R²' in v.fit_info.value
    v.btn_fit_undo.qw.click()
    assert all(q['src'] != 'fit' for q in v.rows)


def test_names_label_the_peak_and_go_into_the_library(run):
    v = run
    q = min(v.rows, key=lambda q: abs(q['rt'] - 2.0))
    v.set_name(q['rt'], 'NeoBn')
    assert 'NeoBn' in [a.get_text() for a in v.figC.axes[0].texts]
    assert 'NeoBn' in [a.get_text() for a in v.figMC.axes[0].texts]      # the MS peak at the same time too
    assert list(v.table()['name']).count('NeoBn') == 2
    v.add_to_library(q)
    e = library.load()[0]
    assert e['name'] == 'NeoBn' and abs(e['lmax'][0] - 480) <= 2 and e['mz'] == pytest.approx(551.15, abs=0.1)
    v.names.clear(); v._names_changed()
    assert v.name_from_library() == 1 and v.names[0]['name'] == 'NeoBn' and v.names[0]['src'] == 'library'


def test_formula_info_and_isotope_markers(run):
    v = run
    v.ms_link.value = False; v.ms_t.value = 2.02
    v.fm_txt.value = 'C24H26N2O13'
    assert '551.1508' in v.fm_info.value and 'measured' in v.fm_info.value
    assert any(l.get_label().startswith('C24H27N2O13') for l in v.figMS.axes[0].lines)
    v.fm_eic.qw.click()
    assert v.eic_values() == [pytest.approx(551.1508, abs=1e-4)]
    v.fm_txt.value = 'C6Xx'
    assert 'unknown element' in v.fm_info.value


def test_session_round_trip_and_report(run, tmp_path):
    import viewer_core as core
    v = run
    q = min(v.rows, key=lambda q: abs(q['rt'] - 2.0)); v.set_name(q['rt'], 'NeoBn')
    v.manual.append((7.0, 8.0)); v.mwin.value = (4.6, 5.6); v.fit_auto.value = False; v.add_fit(); v.set_view(1.0, 6.0)
    p = str(tmp_path / 's.lcvs'); v.save_session(p)
    with open(p, encoding='utf-8') as fh:
        s = json.load(fh)
    assert s['format'] == 'diakris-session' and s['names'][0]['name'] == 'NeoBn' and s['fits'][0]['n'] == 2
    ds = core.Dataset.load(s['data'])
    v2, first = core.open_session(ds, s)
    try:
        assert not first and core.app is v2
        assert v2.manual == [(7.0, 8.0)] and len(v2.fits) == 1 and v2.names[0]['name'] == 'NeoBn'
        assert tuple(round(x, 2) for x in v2.view.value) == (1.0, 6.0)
        assert v2.wl_s.value == 300
        pdf = str(tmp_path / 'r.pdf')
        assert v2.report(pdf) >= 3
        with open(pdf, 'rb') as fh:
            assert os.path.getsize(pdf) > 10000 and fh.read(5) == b'%PDF-'
    finally:
        v2.close()
