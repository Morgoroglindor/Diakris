"""Compare runs: other data files drawn over the PDA and MS chromatograms, at the same channel / MS settings."""
import numpy as np
import pytest

from conftest import gauss, write_matrix_csv


def _run(tmp_path, name, rt, height, ms_rt=None):
    import viewer_core as core
    t = np.linspace(0, 10, 1201); wl = np.arange(200.0, 402.0, 2.0)
    A = np.outer(gauss(t, rt, 0.05, height), gauss(wl, 254, 30, 1.0) + 0.2)
    ds = core.Dataset.load(write_matrix_csv(str(tmp_path / f'{name}.csv'), t, wl, A))
    if ms_rt is not None:
        tm = np.linspace(0, 10, 600)
        ds.source._set_ms([(tm, [(np.array([150.0, 301.1]), np.array([1000, int(y)]))
                                 for y in gauss(tm, ms_rt, 0.06, 1e6) + 1e4])])
    return ds


@pytest.fixture
def two(qapp, tmp_path):
    import viewer_core as core
    core.COMPARE.clear(); core.CMP_OPTS.update(pda=True, ms=True, spec=True, mss=True, mode='overlay')
    v = core.start(_run(tmp_path, 'main', 3.0, 100, ms_rt=3.02)); v.ui()
    other = _run(tmp_path, 'other', 6.0, 250, ms_rt=6.02)
    yield v, other, tmp_path
    v.close(); core.COMPARE.clear()


def _lines(fig):
    return {ln.get_label(): ln for ax in fig.axes for ln in ax.lines}


def test_run_drawn_on_pda_and_ms_chromatograms(two):
    v, other, _ = two
    v.add_compare(other)
    assert [r['name'] for r in __import__('viewer_core').COMPARE] == ['other']
    pda = _lines(v.figC)['other']
    assert pda.get_xdata()[np.argmax(pda.get_ydata())] == pytest.approx(6.0, abs=0.02)
    assert v._gstate['C']['lim'][1] > 250                     # the y range takes the taller run in
    ms = _lines(v.figMC)['other: TIC']
    assert ms.get_xdata()[np.argmax(ms.get_ydata())] == pytest.approx(6.02, abs=0.05)
    assert 'Compared with' in v.status.value and 'other' in v.status.value


def test_run_follows_the_live_channel_and_baseline(two):
    v, other, _ = two
    v.add_compare(other)
    y254 = _lines(v.figC)['other'].get_ydata().max()
    v.wl_s.value = 330.0                                     # weaker absorption there, for both runs
    y330 = _lines(v.figC)['other'].get_ydata().max()
    assert y330 < 0.6 * y254


def test_shift_scale_hide_and_options(two):
    import viewer_core as core
    v, other, _ = two
    v.add_compare(other)
    v.cm_shift.value = -3.0; v.cm_factor.value = 0.5
    ln = _lines(v.figC)['other']
    assert ln.get_xdata()[np.argmax(ln.get_ydata())] == pytest.approx(3.0, abs=0.02)
    assert ln.get_ydata().max() == pytest.approx(0.5 * 250 * 1.2, rel=0.05)
    v.cm_on.value = False
    assert 'other' not in _lines(v.figC)
    v.cm_on.value = True; v.cm_ms.value = False
    assert 'other' in _lines(v.figC) and 'other: TIC' not in _lines(v.figMC)
    v.cm_ms.value = True; v.cm_pda.value = False
    assert 'other' not in _lines(v.figC) and 'other: TIC' in _lines(v.figMC)
    v.cm_pda.value = True
    v.mode.value = 'normalize'
    assert _lines(v.figC)['other'].get_ydata().max() == pytest.approx(1.0, abs=1e-6)


def test_runs_stay_when_another_file_is_opened(two):
    import viewer_core as core
    v, other, tmp = two
    v.add_compare(other)
    v.open_file(write_matrix_csv(str(tmp / 'third.csv'), np.linspace(0, 10, 900), np.arange(200.0, 402.0, 2.0),
                                 np.outer(gauss(np.linspace(0, 10, 900), 5.0, 0.05, 50), np.ones(101))))
    v2 = core.app
    assert v2 is not v and 'other' in _lines(v2.figC)
    assert [n for n, _i in v2.cm_list.options] == ['other']
    v2.close()


def test_remove_and_clear(two):
    import viewer_core as core
    v, other, tmp = two
    v.add_compare(other); v.add_compare(_run(tmp, 'third', 8.0, 50))
    assert len(core.COMPARE) == 2 and core.COMPARE[1]['color'] != core.COMPARE[0]['color']
    v.cm_list.value = 0; v._cm_remove()
    assert [r['name'] for r in core.COMPARE] == ['third'] and 'other' not in _lines(v.figC)
    v._cm_clear()
    assert not core.COMPARE and v.cm_clear.disabled


def test_unreadable_file_is_reported(two, tmp_path):
    v, _other, _ = two
    bad = tmp_path / 'bad.csv'; bad.write_text('nothing here\n', encoding='utf-8')
    v.add_compare(str(bad))
    assert 'Could not read' in v.cm_info.value


def test_runs_in_the_combined_figure(two):
    v, other, _ = two
    v.add_compare(other)
    fig = v.combined_figure()
    labels = [ln.get_label() for sf in fig.subfigs for ax in sf.axes for ln in ax.lines]
    assert 'other' in labels and 'other: TIC' in labels


# ---- spectra, and overlay / stack
def test_runs_on_the_uv_and_mass_spectra(two):
    v, other, _ = two
    v.add_compare(other)
    v.tsel.value = 6.0; v.draw_spec(); v.draw_ms_spec()
    uv = [ln for ln in v.figS.axes[0].lines if ln.get_label().startswith('other (')]
    assert uv and abs(uv[0].get_xdata()[np.argmax(uv[0].get_ydata())] - 254) < 6     # its spectrum, at the cursor
    ms = [ln for ln in v.figMS.axes[0].lines if ln.get_label().startswith('other (')]
    assert ms and 301.1 in np.round(ms[0].get_xdata(), 1)
    v.cm_spec.value = False; v.cm_mss.value = False
    assert not [ln for ln in v.figS.axes[0].lines if ln.get_label().startswith('other (')]
    assert not [ln for ln in v.figMS.axes[0].lines if ln.get_label().startswith('other (')]


def test_stack_puts_each_run_on_its_own_level(two):
    import viewer_core as core
    v, other, tmp = two
    v.add_compare(other)
    main = [ln for ln in v.figC.axes[0].lines if '[live]' in ln.get_label()][0]
    v.cm_mode.value = 'stack'
    try:
        run = _lines(v.figC)['other']
        assert run.get_ydata().min() > 0.9 * main.get_ydata().max()                  # above this file's trace
        assert v._gstate['C']['lim'][1] > run.get_ydata().max()
        assert _lines(v.figMC)['other: TIC'].get_ydata().min() > 0.9 * max(ln.get_ydata().max() for ln in v.figMC.axes[0].lines if ln.get_label() == 'TIC')
        v.tsel.value = 6.0; v.draw_spec()
        uvl = [ln for ln in v.figS.axes[0].lines if ln.get_label().startswith('other (')][0]
        cur = [ln for ln in v.figS.axes[0].lines if '(cursor)' in ln.get_label()][0]
        assert np.nanmin(uvl.get_ydata()) > 0.9 * np.nanmax(cur.get_ydata())
        assert v._gstate['MS']['lim'][1] > 1.1                                       # room for the stacked run
        v.cm_mode.value = 'overlay'
        assert _lines(v.figC)['other'].get_ydata().min() < 1.0
    finally:
        core.CMP_OPTS['mode'] = 'overlay'
