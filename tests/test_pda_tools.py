import numpy as np
import pytest

from conftest import gauss
from pda_tools import (auto_peaks, clean_spectrum, correct_baseline, extract_chromatogram, find_steps, integrate_channels,
                       integrate_window, noise_sigma, segmented_baseline)

T = np.linspace(0, 10, 3001)                                  # 0.2 s per point


def test_integrate_window_gaussian_area_height_fwhm():
    sigma, h = 0.05, 50.0
    y = gauss(T, 4.0, sigma, h)
    q = integrate_window(T, y, 3.5, 4.5, baseline='zero')
    assert q['rt'] == pytest.approx(4.0, abs=0.005)
    assert q['height'] == pytest.approx(h, rel=1e-3)
    assert q['area_min'] == pytest.approx(h * sigma * np.sqrt(2 * np.pi), rel=1e-3)
    assert q['area_s'] == pytest.approx(q['area_min'] * 60)
    assert q['fwhm_s'] == pytest.approx(2.3548 * sigma * 60, rel=0.01)


def test_integrate_window_linear_baseline_removes_offset():
    y = gauss(T, 4.0, 0.05, 50.0) + 10.0 + 0.5 * T            # sloping offset under the peak
    q = integrate_window(T, y, 3.6, 4.4, baseline='linear')
    assert q['height'] == pytest.approx(50.0, rel=0.01)
    assert q['area_min'] == pytest.approx(50 * 0.05 * np.sqrt(2 * np.pi), rel=0.01)


def test_integrate_window_accepts_reversed_bounds():
    y = gauss(T, 4.0, 0.05, 50.0)
    assert integrate_window(T, y, 4.5, 3.5)['area_min'] == pytest.approx(integrate_window(T, y, 3.5, 4.5)['area_min'])


def test_noise_sigma_matches_white_noise():
    y = np.random.default_rng(1).normal(0, 0.3, 20000)
    assert noise_sigma(y) == pytest.approx(0.3, rel=0.05)
    assert noise_sigma(np.zeros(10)) > 0                       # never zero (it divides thresholds)


def test_auto_peaks_finds_both_peaks_and_their_areas():
    rng = np.random.default_rng(2)
    y = gauss(T, 3.0, 0.05, 80) + gauss(T, 6.0, 0.08, 30) + rng.normal(0, 0.05, len(T))
    peaks = auto_peaks(T, y, prominence=8 * noise_sigma(y))
    assert [round(p['rt'], 1) for p in peaks] == [3.0, 6.0]
    for p, (s, h) in zip(peaks, [(0.05, 80), (0.08, 30)]):
        assert p['area_min'] == pytest.approx(h * s * np.sqrt(2 * np.pi), rel=0.03)


def test_auto_peaks_respects_time_range():
    y = gauss(T, 3.0, 0.05, 80) + gauss(T, 6.0, 0.08, 30)
    assert [round(p['rt'], 1) for p in auto_peaks(T, y, 1.0, t_range=(5, 7))] == [6.0]


def test_extract_chromatogram_band_and_reference():
    wl = np.arange(200.0, 301.0, 1.0)
    A = np.outer(np.ones(5), wl)                              # absorbance = wavelength, at every time
    assert extract_chromatogram(wl, A, 250, bw=4) == pytest.approx(np.full(5, 250.0))
    assert extract_chromatogram(wl, A, 250, bw=4, ref=280, ref_bw=10) == pytest.approx(np.full(5, -30.0))
    assert extract_chromatogram(wl, A, 250.3, bw=0.1) == pytest.approx(np.full(5, 250.0))   # band narrower than a pixel


def test_correct_baseline_removes_drift_and_keeps_peak():
    y = gauss(T, 5.0, 0.05, 40) + 5 + 2 * T
    yc, bl = correct_baseline(y, 'asls', lam=1e7, p=1e-3)
    assert yc.max() == pytest.approx(40, rel=0.05)
    assert abs(np.median(yc)) < 0.5
    assert correct_baseline(y, 'none')[0] is not None and not correct_baseline(y, 'none')[1].any()


def test_integrate_channels_negative_polarity():
    wl = np.arange(200.0, 260.0, 2.0)
    y = -gauss(T, 4.0, 0.05, 20)
    A = np.outer(y, np.ones(len(wl)))
    res = integrate_channels(T, wl, A, [dict(center=230, bw=4, polarity='negative')], prom=1.0)
    (r,) = res
    assert len(r['peaks']) == 1
    assert r['peaks'][0]['height'] < 0 and r['peaks'][0]['area_min'] < 0


def test_integrate_channels_manual_window():
    wl = np.arange(200.0, 260.0, 2.0)
    A = np.outer(gauss(T, 4.0, 0.05, 20), np.ones(len(wl)))
    (r,) = integrate_channels(T, wl, A, [dict(center=230, bw=4)], auto=False, manual=[(3.5, 4.5)])
    assert [p['src'] for p in r['peaks']] == ['manual']
    assert r['peaks'][0]['rt'] == pytest.approx(4.0, abs=0.005)


def test_find_steps_and_segmented_baseline():
    y = np.where(T < 6.0, 100.0, 400.0) + gauss(T, 3.0, 0.03, 50)
    steps = find_steps(T, y)
    assert len(steps) == 1 and steps[0] == pytest.approx(6.0, abs=0.05)
    bl = segmented_baseline(T, y, steps)
    assert np.median(bl[T < 5.5]) == pytest.approx(100, abs=2)
    assert np.median(bl[T > 6.5]) == pytest.approx(400, abs=2)


def test_clean_spectrum_masks_lamp_line_and_resamples():
    wl = np.arange(400.0, 700.0, 1.3)
    u = np.ones(len(wl)); u[(wl >= 485) & (wl <= 488)] = 50.0   # spike on the D2 line
    g, v = clean_spectrum(wl, u, smooth_nm=0, grid=1.0)
    assert g[0] == 400 and np.allclose(np.diff(g), 1.0)
    assert v.max() == pytest.approx(1.0)


# ---- mass spectrum background
def test_ms_background_scans_both_sides_and_range():
    from pda_tools import ms_background_scans
    tm = np.arange(0, 5, 0.1)
    assert list(ms_background_scans(tm, 25, 'around', 0.3, 0.3)) == [19, 20, 21, 22, 28, 29, 30, 31]
    assert list(ms_background_scans(tm, 25, 'range', t_range=(1.0, 1.2))) == [10, 11, 12]
    assert len(ms_background_scans(tm, 25, 'none')) == 0


def test_subtract_ms_background_drops_background_and_small_ions():
    from pda_tools import subtract_ms_background
    mz, it = subtract_ms_background([100.0, 150.0, 301.1, 400.0], [500, 40, 10000, 30], [100.0, 150.0, 222.0], [480, 60, 99])
    assert list(mz) == [100.0, 301.1, 400.0] and list(it) == [20, 10000, 30]      # 150 went below zero, 222 not in the scan
    mz, it = subtract_ms_background([100.0, 301.1, 400.0], [520, 10000, 30], [100.0], [500], clean_pct=1.0)
    assert list(mz) == [301.1]                                                        # 20 and 30 < 1 % of 10000
    mz, it = subtract_ms_background([100.0], [500], [100.0], [200], factor=2.0)
    assert list(it) == [100]
