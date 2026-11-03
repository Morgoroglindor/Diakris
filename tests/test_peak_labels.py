"""Peak label options: height cut-off, at most N, UV / MS only, shared peak numbers, MS peaks matched to UV peaks,
lifted labels, and the separate MS peak threshold."""
import numpy as np
import pytest

from conftest import gauss, write_matrix_csv


@pytest.fixture
def run(qapp, tmp_path):
    import viewer_core as core
    t = np.linspace(0, 10, 1201); wl = np.arange(200.0, 402.0, 2.0)
    uv = gauss(t, 2.0, 0.05, 100) + gauss(t, 5.0, 0.05, 40) + gauss(t, 5.4, 0.05, 30)
    A = np.outer(uv, gauss(wl, 254, 30, 1.0) + 0.2) + np.random.default_rng(1).normal(0, 0.05, (len(t), len(wl)))
    ds = core.Dataset.load(write_matrix_csv(str(tmp_path / 'lab.csv'), t, wl, A))
    tm = np.linspace(0, 10, 600)
    tic = gauss(tm, 2.02, 0.06, 1e6) + gauss(tm, 5.02, 0.06, 2e5) + gauss(tm, 8.0, 0.06, 3e4) + 1e3
    ds.source._set_ms([(tm, [(np.array([150.0, 301.1]), np.array([1000, int(y)])) for y in tic])])
    v = core.start(ds); v.ui()
    v.blm.value = 'none'; v.ms_blm.value = 'none'                 # clean synthetic traces: no baseline to fit
    yield v
    v.close()


def texts(fig):
    return sorted(a.get_text() for a in fig.axes[0].texts)


def test_shared_numbers_and_matching(run):
    v = run
    assert len(v.rows) == 3 and len(v.ms_rows) == 3
    nums, matched = v._peak_numbers()
    uv = sorted(v.rows, key=lambda q: q['rt']); ms = sorted(v.ms_rows, key=lambda q: q['rt'])
    assert [nums[id(q)] for q in uv] == [1, 2, 3]
    assert [nums[id(q)] for q in ms] == [1, 2, 4]                  # 8 min has no UV peak: a number of its own
    assert {id(ms[0]), id(ms[1])} == matched
    v.lab_text.value = 'num'
    assert texts(v.figMC) == ['1', '2', '4'] and texts(v.figC) == ['1', '2', '3']
    assert list(v.table()['peak no.']) == [1, 2, 3, 1, 2, 4]
    v.lab_match.value = True
    assert texts(v.figMC) == ['1', '2']
    v.lab_text.value = 'both'
    assert '1 (2.02)' in texts(v.figMC)
    v.lab_text.value = 'rt'
    assert 'peak no.' not in v.table().columns


def test_cut_off_at_most_and_panels(run):
    v = run
    v.lab_min.value = 10                                          # MS: 2e5 and 3e4 of 1e6 -> the 8 min peak goes
    assert [x[:3] for x in texts(v.figMC)] == ['2.0', '5.0']
    v.lab_min.value = 0; v.lab_max.value = 1
    assert texts(v.figMC) == ['2.02'] and texts(v.figC) == ['2.00']
    v.lab_max.value = 0; v.lab_where.value = 'uv'
    assert texts(v.figMC) == [] and len(texts(v.figC)) == 3
    v.lab_where.value = 'ms'
    assert texts(v.figC) == [] and len(texts(v.figMC)) == 3
    assert len(v.ms_rows) == 3                                    # labels only: every peak stays


def test_ms_threshold(run):
    v = run
    v.ms_floor.value = 10
    assert len(v.ms_rows) == 2 and len(v.rows) == 3               # the UV peaks are not touched
    v.ms_floor.value = 2
    assert len(v.ms_rows) == 3


def test_lifted_labels_get_a_leader_line(qapp):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import viewer_core as core
    fig, ax = plt.subplots(); ax.set_xlim(0, 10); ax.set_ylim(0, 10)
    marks = [(5, 5.0, 5, 'k', False), (4, 5.05, 5, 'k', False)]  # two labels on top of each other
    core.label_peaks(ax, marks, 0, 10, 0, 10, 5, 3)
    assert len(ax.texts) == 1
    ax.texts.clear() if hasattr(ax.texts, 'clear') else [a.remove() for a in list(ax.texts)]
    core.label_peaks(ax, marks, 0, 10, 0, 10, 5, 3, lift=True)
    assert len(ax.texts) == 2 and ax.texts[1].arrow_patch is not None
    plt.close(fig)
