"""Mass spectrum background subtraction in the viewer (MS tab > Mass spectrum background)."""
import numpy as np
import pytest

from conftest import gauss, write_matrix_csv


@pytest.fixture
def v(qapp, tmp_path):
    """A run whose scans all hold a solvent ion at m/z 150 (constant) and random noise ions; the compound (301.1) elutes
    at 4 min."""
    import viewer_core as core
    rng = np.random.default_rng(1)
    t = np.linspace(0, 10, 1201); wl = np.arange(200.0, 402.0, 2.0)
    ds = core.Dataset.load(write_matrix_csv(str(tmp_path / 'ms.csv'), t, wl, np.outer(gauss(t, 4.0, 0.05, 100), np.ones(101))))
    tm = np.linspace(0, 10, 600); scans = []
    for y in gauss(tm, 4.0, 0.06, 1e6):
        noise_mz = np.round(rng.uniform(200, 290, 40) * 20) / 20
        mz = np.concatenate([[150.0, 301.1], noise_mz]); it = np.concatenate([[2e5, int(y) + 10], rng.integers(100, 3000, 40)])
        o = np.argsort(mz); scans.append((mz[o], it[o].astype(np.int64)))
    ds.source._set_ms([(tm, scans)])
    viewer = core.start(ds); viewer.ui()
    viewer.ms_link.value = False; viewer.ms_t.value = 4.0
    yield viewer
    viewer.close()


def test_off_by_default_and_around_removes_solvent_and_noise(v):
    mz, it = v._ms_auto
    assert 150.0 in mz and len(mz) > 30
    v.ms_bgm.value = 'around'
    mz, it = v._ms_auto
    assert 150.0 not in mz and list(np.round(mz, 1)) == [301.1]                 # solvent subtracted, noise < 1 % dropped
    assert 'less background' in v.data_mss()['df'].columns[1]


def test_range_mode_and_settings(v):
    v.ms_bgm.value = 'range'
    assert v.ms_bg_gap.disabled and not v.ms_bg_t0.disabled
    v._ms_bg_before()
    assert v.ms_bg_t1.value == pytest.approx(v.ms_t.value - 0.1, abs=0.02)
    v.ms_bg_clean.value = 0.0
    mz, _ = v._ms_auto
    assert 150.0 not in mz and 301.1 in np.round(mz, 1) and len(mz) > 5        # without clean-up the noise ions stay
    v.ms_bg_f.value = 0.0
    assert 150.0 in v._ms_auto[0]                                               # background x 0 = nothing taken away
    assert 'ms_bgm' in v.settings() and v.settings()['ms_bgm'] == 'range'
