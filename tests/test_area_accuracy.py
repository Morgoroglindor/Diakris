"""Areas measured on synthetic traces of known area (the points raised in the review of 1.7.0): peak bounds, merged
peaks, manual windows, the asls baseline (no invented peaks, the same at any sampling rate), the segmented MS
baseline, averaged high-resolution spectra and the Bruker reader that must not write into the .d folder."""
import os

import numpy as np
import pytest

import pda_tools as P

RNG = np.random.default_rng(0)


def g(t, c, fwhm, h):
    return h * np.exp(-0.5 * ((t - c) / (fwhm / 2.3548)) ** 2)


def true_area(fwhm, h):
    return h * fwhm / 2.3548 * np.sqrt(2 * np.pi)


def axis(minutes, hz):
    return np.arange(0, minutes, 1 / hz / 60)


@pytest.mark.parametrize('hz, noise', [(2, 0.05), (10, 0.05), (10, 0.5)])
def test_an_isolated_peak_is_integrated_back_to_its_baseline(hz, noise):
    t = axis(20, hz); y = g(t, 10, 0.3, 100) + RNG.normal(0, noise, len(t))
    q = max(P.auto_peaks(t, y, 8 * P.noise_sigma(y)), key=lambda q: q['height'])
    assert q['area_min'] == pytest.approx(true_area(0.3, 100), rel=0.012)        # was 97.5-99.4 %


@pytest.mark.parametrize('sep', [0.3, 0.35, 0.45, 0.6])
def test_merged_peaks_add_up_to_the_whole_group(sep):
    t = axis(20, 5); y = g(t, 10, 0.3, 100) + g(t, 10 + sep, 0.3, 60) + RNG.normal(0, 0.05, len(t))
    pk = [q for q in P.auto_peaks(t, y, 8 * P.noise_sigma(y)) if 9 < q['rt'] < 11]
    if sep < 0.32:                                                                # only a shoulder: one peak with both
        assert len(pk) == 1
        assert pk[0]['area_min'] == pytest.approx(true_area(0.3, 100) + true_area(0.3, 60), rel=0.01)
        return
    assert len(pk) == 2 and all('group' in q for q in pk)
    assert sum(q['area_min'] for q in pk) == pytest.approx(true_area(0.3, 100) + true_area(0.3, 60), rel=0.01)
    assert pk[0]['area_min'] > pk[1]['area_min'] and pk[0]['end'] == pk[1]['start']     # a drop line at the valley


def test_a_manual_window_replaces_the_automatic_peaks_it_covers():
    t = axis(12, 5); wl = np.array([253.0, 255.0])
    y = g(t, 5, 0.3, 100) + g(t, 8, 0.3, 50) + RNG.normal(0, 0.05, len(t))
    A = np.column_stack([y, y])
    res = P.integrate_channels(t, wl, A, [dict(center=254, bw=4)], manual=[(4.5, 5.5)])
    pk = res[0]['peaks']
    assert [q['src'] for q in pk] == ['manual', 'auto']                           # the peak at 5 min is counted once


def test_asls_invents_no_peaks():
    t = axis(12, 10); y = g(t, 5, 0.2, 100) + g(t, 7, 0.2, 50) + RNG.normal(0, 0.05, len(t))
    yc, _ = P.correct_baseline(y, 'asls', 1e7, 1e-3, t=t)
    assert [round(q['rt'], 1) for q in P.auto_peaks(t, yc, 8 * P.noise_sigma(yc))] == [5.0, 7.0]   # was 5 peaks


@pytest.mark.parametrize('width', [1.0, 2.0])
def test_asls_keeps_wide_peaks_at_any_sampling_rate(width):
    kept = []
    for hz in (2, 10):
        t = axis(30, hz); y = g(t, 15, width, 100) + RNG.normal(0, 0.05, len(t))
        yc, _ = P.correct_baseline(y, 'asls', 1e7, 1e-3, t=t)
        q = max(P.auto_peaks(t, yc, 8 * P.noise_sigma(yc)), key=lambda q: q['height'])
        kept.append(q['area_min'] / true_area(width, 100))
    assert min(kept) > 0.97 and abs(kept[0] - kept[1]) < 0.01                   # was 54 % / 13 % at 10 points/s


@pytest.mark.parametrize('hz', [1, 2])
def test_ms_segments_do_not_cut_at_the_flanks_of_a_peak(hz):
    t = axis(30, hz); y = 1e5 + g(t, 15, 0.5, 1e6) + RNG.normal(0, 2e3, len(t))
    brk = P.find_steps(t, y)
    assert brk == []                                                              # were the two flanks of the peak
    yc = y - P.segmented_baseline(t, y, brk, 1e5, 1e-3)
    q = max(P.auto_peaks(t, yc, 8 * P.noise_sigma(yc)), key=lambda q: q['height'])
    assert q['area_min'] / true_area(0.5, 1e6) > 0.97                             # was 6-55 %


def test_a_real_step_is_still_found_next_to_a_peak():
    t = axis(30, 1); y = 1e5 + 4e5 * (t > 20) + g(t, 10, 0.5, 1e6) + RNG.normal(0, 2e3, len(t))
    assert P.find_steps(t, y) == [pytest.approx(20.0, abs=0.05)]


def test_lines_of_one_ion_merge_in_an_averaged_high_resolution_spectrum():
    import viewer_core as core
    r = np.random.default_rng(1)
    mz = np.concatenate([[432.28 * (1 + r.normal(0, 1e-6)), 432.2900] for _ in range(11)])
    it = np.tile([1e5, 500.0], 11)
    m, i = core.merge_lines(mz, it, core.MERGE_PPM, 11)
    assert len(m) == 2 and m[0] == pytest.approx(432.28, abs=2e-4) and i[0] == pytest.approx(1e5)   # was 8 lines
    bm, bi = P.subtract_ms_background(m, i, [432.28 + 1e-4], [4e4], ppm=core.MERGE_PPM)
    assert bi[0] == pytest.approx(6e4)                                            # background found within the ppm


def test_bruker_runs_are_opened_from_a_copy_of_their_own(tmp_path, monkeypatch):
    import bruker_baf as B
    monkeypatch.setattr(B, 'index_dir', lambda: str(tmp_path / 'index'))
    d = tmp_path / 'run.d'; d.mkdir()
    (d / 'analysis.baf').write_bytes(b'x' * 1000); (d / 'Calibrator.ami').write_bytes(b'cal')
    before = {p.name: (p.stat().st_size, p.stat().st_mtime_ns) for p in d.iterdir()}
    st = B.staged(str(d))
    assert os.path.dirname(st) == str(tmp_path / 'index')
    assert sorted(os.listdir(st)) == ['Calibrator.ami', 'analysis.baf']        # the recalibration goes along
    (tmp_path / 'index' / os.path.basename(st) / 'analysis.sqlite').write_bytes(b'index')   # what Baf2Sql writes
    assert {p.name: (p.stat().st_size, p.stat().st_mtime_ns) for p in d.iterdir()} == before   # .d untouched
    assert B.kind_text(10, 0).startswith('line spectra') and 'profile' in B.kind_text(0, 4)
