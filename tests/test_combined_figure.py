"""The combined PDA + MS figure (LC-MS files): one figure with the four plots, time axes aligned, the screen untouched;
and the page layout with the MS plots right under the PDA plots."""
import numpy as np
import pytest

from conftest import gauss, write_matrix_csv


@pytest.fixture
def lcms(qapp, tmp_path):
    """A PDA run (CSV) with MS scans attached, as an LC-MS file would give: same peaks in both."""
    import datasources
    import viewer_core as core
    t = np.linspace(0, 10, 1201); wl = np.arange(200.0, 402.0, 2.0)
    A = np.outer(gauss(t, 3.0, 0.05, 100), gauss(wl, 254, 30, 1.0) + 0.2) + np.outer(gauss(t, 6.0, 0.06, 60), gauss(wl, 320, 25, 1) + 0.2)
    ds = core.Dataset.load(write_matrix_csv(str(tmp_path / 'lcms.csv'), t, wl, A))
    tm = np.linspace(0, 10, 600)
    tic = gauss(tm, 3.02, 0.06, 1e6) + gauss(tm, 6.02, 0.07, 5e5) + 1e4
    ds.source._set_ms([(tm, [(np.array([150.0, 301.1, 455.2]), np.array([1e3, int(y), int(y / 3)])) for y in tic])])
    v = core.start(ds); v.ui()
    yield v
    v.close()


def _axes_x_extent(fig_or_sub, ax):
    b = ax.get_window_extent()
    return round(b.x0, 1), round(b.x1, 1)


def test_combined_figure_has_four_panels_with_aligned_time_axes(lcms):
    v = lcms
    import viewer_core as core
    saved = dict(core.STYLE['grad'])
    core.STYLE['grad'].update(show=True, source='manual', manual='0:5, 8:95', axis=True, ms=False)   # %B axis on the PDA plot only
    try:
        v.redraw()
        fig = v.combined_figure()
        fig.canvas.draw()
        assert tuple(fig.get_size_inches()) == pytest.approx(v.combined_size())
        subs = fig.subfigs
        assert len(subs) == 4
        chrom_ax, ms_ax = subs[0].axes[0], subs[2].axes[0]
        assert chrom_ax.get_xlabel() == ms_ax.get_xlabel() == 'Time (min)'
        assert _axes_x_extent(subs[0], chrom_ax) == _axes_x_extent(subs[2], ms_ax)      # same time scale, one above the other
        assert subs[1].axes[0].get_xlabel() == 'Wavelength (nm)' and subs[3].axes[0].get_xlabel() == 'm/z'
        assert len(subs[0].axes) == 2                                                  # chromatogram + its %B axis
    finally:
        core.STYLE['grad'].clear(); core.STYLE['grad'].update(saved)


def test_combined_figure_leaves_the_screen_alone(lcms):
    v = lcms
    before = (dict(v._gstate['C']), dict(v._gstate['MC']), v.cur_c, v.cur_ms, v.img_chrom.value)
    v.combined_figure()
    assert v._compose is None
    assert (dict(v._gstate['C']), dict(v._gstate['MC']), v.cur_c, v.cur_ms, v.img_chrom.value) == before


def test_save_combined_figure(lcms, tmp_path):
    v = lcms
    v.sv_dir.value = str(tmp_path); v.sv_what.value = ('combo',)
    for fmt in ('png', 'pdf', 'svg'):
        v.sv_fmt.value = fmt
        v.save_figures()
    names = sorted(p.name for p in tmp_path.glob('lcms_PDA+MS_*'))
    assert [n.rsplit('.', 1)[1] for n in names] == ['pdf', 'png', 'svg'], v.sv_info.value
    from PIL import Image
    W, H = v.combined_size()
    png = Image.open(next(tmp_path.glob('lcms_PDA+MS_*.png')))
    assert png.size == (round(W * v.sv_dpi.value), round(H * v.sv_dpi.value))


def test_ms_plots_under_pda_plots_on_screen(lcms):
    v = lcms
    P = v._ui_parts
    plots = P['plots'].children
    assert plots.index(P['ms']) == plots.index(P['pda']) + 1                         # default: one picture, one card
    assert P['ms_card'] not in v._root.children
    v.ms_under.value = False
    order = v._root.children
    assert P['ms'] not in P['plots'].children and P['ms'] in P['ms_card'].children
    assert order.index(P['ms_card']) > order.index(P['peaks'])                       # its own card below the peaks
    v.ms_under.value = True
    plots = P['plots'].children
    assert plots.index(P['ms']) == plots.index(P['pda']) + 1 and not P['ms_card'].children
    assert P['ms'].qw.isVisibleTo(v._root.qw) or not v._root.qw.isVisible()


def test_screen_time_axes_line_up_when_together(lcms):
    v = lcms
    import viewer_core as core
    saved = dict(core.STYLE['grad'])
    core.STYLE['grad'].update(show=True, source='manual', manual='0:5, 8:95', axis=True, ms=False)   # %B axis on the PDA plot only
    try:
        right = lambda f: f.axes[0].get_position().x1 * f.get_size_inches()[0]
        v.ms_under.value = True
        assert right(v.figC) == pytest.approx(right(v.figMC))
        v.ms_under.value = False                                                       # apart: each uses its own width
        assert right(v.figC) < right(v.figMC)
    finally:
        core.STYLE['grad'].clear(); core.STYLE['grad'].update(saved)
        v.ms_under.value = True


def test_files_without_ms_have_no_combined_figure(qapp, pda_csv):
    import viewer_core as core
    v = core.start(pda_csv); v.ui()
    try:
        assert 'combo' not in [k for _, k in v.sv_what.options]
        with pytest.raises(ValueError):
            v.combined_figure()
    finally:
        v.close()
