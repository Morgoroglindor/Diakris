"""Deconvolution: the number of curves found from the data, and the right-click 'Deconvolve the overlapping peaks here'."""
import numpy as np
import pytest

from conftest import gauss, write_matrix_csv
from peak_tools import fit_auto

T = np.linspace(0, 10, 3001)
g = lambda c, s, h: h * np.exp(-0.5 * ((T - c) / s) ** 2)


@pytest.mark.parametrize('parts, noise', [([(5, 0.1, 100)], 0.3), ([(5, 0.1, 100), (5.25, 0.1, 60)], 0.3),
                                          ([(5, 0.1, 100), (5.22, 0.1, 60), (5.5, 0.12, 40)], 0.3),
                                          ([(5, 0.1, 100), (5.25, 0.1, 60)], 5.0)])
def test_the_number_of_curves_comes_from_the_data(parts, noise):
    y = sum(g(*p) for p in parts) + np.random.default_rng(1).normal(0, noise, len(T))
    comps, r2, n = fit_auto(T, y, 4.4, 6.2)
    assert n == len(parts) and r2 > 0.95
    assert [round(q['rt'], 1) for q in comps] == [round(p[0], 1) for p in parts]


def test_right_click_deconvolves_the_group_and_can_undo_it(qapp, tmp_path):
    import viewer_core as core
    t = np.linspace(0, 10, 2401); wl = np.arange(200.0, 402.0, 2.0)
    y = gauss(t, 4.0, 0.06, 100) + gauss(t, 4.12, 0.06, 60) + gauss(t, 7.0, 0.06, 80)
    A = np.outer(y, gauss(wl, 254, 30, 1.0) + 0.2) + np.random.default_rng(0).normal(0, 0.05, (len(t), len(wl)))
    v = core.start(core.Dataset.load(write_matrix_csv(str(tmp_path / 'r.csv'), t, wl, A))); v.ui()
    try:
        v.wl_s.value = 254
        q = min(v.rows, key=lambda q: abs(q['rt'] - 4.0))
        a, b, _n = v._cluster(q)
        assert a < 4.0 < b < 6.0                               # the group, not the lone peak at 7 min
        v.deconvolve_at(q)
        fit = v.rows and [p for p in v.rows if p['src'] == 'fit']
        assert sorted(round(p['rt'], 2) for p in fit) == [4.0, 4.12]
        assert v._fit_of(fit[0]) is v.fits[-1] and '2 (found)' in v._fit_text()
        s = v.session(); v.fits.clear(); v.restore(s)
        assert v.fits and v.fits[0]['n'] == 'auto'
    finally:
        v.close()
