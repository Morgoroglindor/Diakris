"""Fraction collector: tubes read from the .lcd file, drawn along the chromatogram, in the peak table, list and CSV."""
import os

import numpy as np
import pytest

from conftest import gauss, write_matrix_csv

NEOS = os.environ.get('LCV_NEOS', r'C:\Users\alexa\Desktop\Neos')


@pytest.fixture
def run(qapp, tmp_path):
    import viewer_core as core
    t = np.linspace(0, 10, 1201); wl = np.arange(200.0, 402.0, 2.0)
    A = np.outer(gauss(t, 3.0, 0.05, 100) + gauss(t, 6.0, 0.05, 50), gauss(wl, 254, 30, 1.0) + 0.2)
    ds = core.Dataset.load(write_matrix_csv(str(tmp_path / 'r.csv'), t, wl, A))
    ds.fractions = [dict(tube=1, start=2.8, end=3.1), dict(tube=2, start=3.1, end=3.4), dict(tube=3, start=5.9, end=6.2)]
    core.STYLE['frac'] = dict(core.FRAC_DEFAULT)
    v = core.start(ds); v.ui()
    yield v
    v.close()
    core.STYLE['frac'] = dict(core.FRAC_DEFAULT)


def test_peaks_get_their_tubes_and_the_tab_lists_them(run):
    import viewer_core as core
    v = run
    df = v.table()
    rows = {round(r['RT (min)']): r['fraction'] for r in df.to_dict('records')}
    assert rows[3] == '1–2' and rows[6] == '3'
    txt = v.fraction_text().split('\n')
    assert len(txt) == 4 and txt[1].startswith('1\t2.800\t3.100')
    assert 'Fraction (tube)' in v.data_chrom()['df'].columns
    v.f_first.value = 11                                     # numbering and shift follow the style
    v.f_delay.value = 0.5
    assert core.frac_list(v.ds.fractions)[0] == (11, 3.3, 3.6)
    assert core.STYLE['frac']['first'] == 11


def test_the_strip_is_drawn_and_can_be_hidden(run):
    v = run
    v.draw_main()
    ax = v._axes['C'][0]
    n = len(ax.patches)
    assert n >= 3
    v.f_show.value = False
    v.draw_main()
    assert len(v._axes['C'][0].patches) < n


@pytest.mark.skipif(not os.path.isfile(os.path.join(NEOS, 'NeoBlue_2.lcd')), reason='Neos sample files not here')
def test_real_fraction_report_and_programme():
    from lcd_reader import LCDFile
    with LCDFile(os.path.join(NEOS, 'NeoBlue_2.lcd')) as f:
        fr = f.fractions()
        assert len(fr) == 30 and fr[0] == dict(tube=1, start=22.5, end=22.75)
        assert f.fraction_program() == [(22.5, 'start'), (26.0, 'stop'), (30.0, 'start'), (34.0, 'stop')]
    with LCDFile(os.path.join(NEOS, 'NeoBlue_1.lcd')) as f:
        assert f.fractions() == []


@pytest.mark.skipif(not os.path.isfile(os.path.join(NEOS, 'NeoBn_Neutralizada_5-35-42min3.lcd')), reason='Neos sample files not here')
def test_gradient_from_the_binary_time_programme():
    """These files have no XML method: the %B programme comes from 'LC Time Program' (the name says 5-35 % in 42 min)."""
    from lcd_reader import LCDFile
    with LCDFile(os.path.join(NEOS, 'NeoBn_Neutralizada_5-35-42min3.lcd')) as f:
        g = f.method_gradient()
    assert g['flow'] == 1.0 and (42.0, 35.0) in g['points'] and g['points'][0] == (0.0, 5.0) and (50.0, 95.0) in g['points']


@pytest.mark.skipif(not os.path.isfile(os.path.join(NEOS, 'NeoBn_Neutralizada3.lcd')), reason='Neos sample files not here')
def test_trace_only_layout_lists_peaks_and_fractions(qapp):
    """A detector trace: no spectrum panel or spectrum tabs; a side list of tubes / peaks moves the time cursor."""
    import viewer_core as core
    v = core.start(core.Dataset.load(os.path.join(NEOS, 'NeoBn_Neutralizada3.lcd'))); v.ui()
    try:
        assert v.trace_only and v.speccol is not None and v.img_spec not in v._ui_parts['pda'].children
        names = [v.tabs.get_title(i) for i in range(len(v.tabs.children))] if hasattr(v.tabs, 'get_title') else []
        if names:
            assert 'Spectrum' not in names and 'Reference spectra' not in names and names[0] == 'Trace'
        assert v.sd_mode.value == 'frac' and v.sd_list.options[0][0].startswith('Tube 1')
        v.sd_list.value = v.sd_list.options[2][1]
        n, a, b = core.frac_list(v.ds.fractions)[2]
        assert a <= v.tsel.value <= b + v.dt
        v.sd_mode.value = 'peaks'
        assert v.sd_list.options and 'min' in v.sd_list.options[0][0]
    finally:
        v.close()
