import numpy as np
import pytest

import advisor_core as A


COL, SYS = A.Column(), A.System()


def test_program_interpolates_and_holds_ends():
    p = A.Program([(10, 0.9), (0, 0.1)])                       # unsorted on purpose
    assert p.phi0 == 0.1 and p.phif == 0.9 and p.tend == 10
    assert p(5) == pytest.approx(0.5)
    assert p(-1) == pytest.approx(0.1) and p(20) == pytest.approx(0.9)
    assert p.slope(5) == pytest.approx(0.08)


def test_load_table_semicolon_decimal_comma_with_text_header(tmp_path):
    p = tmp_path / 'export.txt'
    p.write_text('[Header]\nSample;X\nR.Time;Intensity\n0,00;1,5\n0,01;2,5\n0,02;3,5\n', encoding='utf-8')
    df = A.load_table(str(p))
    assert list(df.columns) == ['R.Time', 'Intensity']
    assert df.iloc[:, 1].tolist() == [1.5, 2.5, 3.5]


def test_retention_stronger_compound_elutes_later():
    prog = A.Program([(0, 0.05), (20, 0.95)])
    r = A.retention([2.0, 3.0, 4.0], [4.0, 4.0, 4.0], prog, t0=1.0, tD=0.8, tmax=40)
    assert r['eluted'].all()
    assert np.all(np.diff(r['tR']) > 0)


def _runs(logkw, S, areas=(1.0, 1.0)):
    runs = []
    for tg in (10.0, 30.0):                                    # 3x different gradient times
        prog = A.Program([(0, 0.05), (tg, 0.95)])
        t0 = A.dead_time(COL, 1.0, SYS); tD = SYS.dwell_volume / 1.0
        tr = A.retention(logkw, S, prog, t0, tD, tmax=80)['tR']
        runs.append(A.Run(name=f'{tg}', t=np.zeros(1), y=np.zeros(1), flow=1.0, program=prog,
                          peaks=[dict(rt=float(x), area_min=a, fwhm_s=3.0, use=True) for x, a in zip(tr, areas)]))
    return runs


def test_fit_lss_recovers_s_from_two_gradient_times():
    logkw, S = np.array([2.0, 4.0]), np.array([4.0, 5.0])     # same elution order in both runs
    fit = A.fit_lss(_runs(logkw, S), COL, SYS)
    assert fit['multi']
    assert fit['S'] == pytest.approx(S, rel=0.05)
    assert fit['logkw'] == pytest.approx(logkw, abs=0.1)
    assert fit['residual'].max() < 0.02


def test_fit_lss_area_matching_follows_an_elution_order_swap():
    logkw, S = np.array([2.5, 3.5]), np.array([4.0, 6.0])     # these two swap places between 10 and 30 min gradients
    runs = _runs(logkw, S, areas=(1.0, 5.0))
    by_order = A.fit_lss(runs, COL, SYS, match='order')
    assert not by_order['S'] == pytest.approx(S, rel=0.05)    # matching by order pairs the wrong peaks
    by_area = A.fit_lss(runs, COL, SYS, match='area')
    assert sorted(by_area['S']) == pytest.approx(sorted(S), rel=0.05)


def test_fit_lss_mismatched_peak_counts():
    prog = A.Program([(0, 0.05), (10, 0.95)])
    mk = lambda n: A.Run('r', np.zeros(1), np.zeros(1), 1.0, prog, [dict(rt=1.0 + i, area_min=1, fwhm_s=3) for i in range(n)])
    with pytest.raises(ValueError):
        A.fit_lss([mk(2), mk(3)], COL, SYS)


def test_resolutions():
    rs, order = A.resolutions([5.0, 4.0], [6.0, 6.0])          # 1 min apart, 0.1 min half widths
    assert list(order) == [1, 0]
    assert rs[0] == pytest.approx(1.18 * 1.0 / 0.2)


def test_pressure_scales_with_flow():
    prog = A.Program([(0, 0.05), (10, 0.95)])
    assert A.pressure(COL, 2.0, prog, SYS) == pytest.approx(2 * A.pressure(COL, 1.0, prog, SYS))
