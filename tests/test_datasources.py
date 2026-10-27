import base64
import os
import zlib

import numpy as np
import pytest

import datasources as ds
from conftest import gauss


# ------------------------------------------------------------------------------------------------- recognising paths
def test_kind_of_files_and_folders(tmp_path):
    for name, kind in [('a.lcd', 'lcd'), ('a.CDF', 'andi'), ('a.mzML', 'mzml'), ('a.csv', 'ascii'), ('a.txt', 'ascii'),
                       ('a.raw', 'thermo'), ('a.dx', 'dx'), ('a.xyz', None)]:
        p = tmp_path / name; p.write_bytes(b'x')
        assert ds.kind_of(str(p)) == kind, name
    (tmp_path / 'run.D').mkdir()
    assert ds.kind_of(str(tmp_path / 'run.D')) == 'agilent'
    (tmp_path / 'tims.d').mkdir(); (tmp_path / 'tims.d' / 'analysis.tdf').write_bytes(b'')
    assert ds.kind_of(str(tmp_path / 'tims.d')) == 'bruker'
    (tmp_path / 'w.raw').mkdir()
    assert ds.kind_of(str(tmp_path / 'w.raw')) is None          # a .raw folder without _FUNC files is not Waters
    (tmp_path / 'w.raw' / '_FUNC001.DAT').write_bytes(b'')
    assert ds.kind_of(str(tmp_path / 'w.raw')) == 'waters'
    assert ds.kind_of(str(tmp_path / 'missing.lcd')) is None


def test_open_data_rejects_unknown(tmp_path):
    p = tmp_path / 'a.xyz'; p.write_bytes(b'x')
    with pytest.raises(ValueError):
        ds.open_data(str(p))


# ------------------------------------------------------------------------------------------------------------- ASCII
def test_ascii_matrix(pda_csv):
    src = ds.open_data(pda_csv)
    t, wl, A = src.pda()
    assert A.shape == (len(t), len(wl)) == (1201, 101)
    assert wl[0] == 200 and wl[-1] == 400
    assert t[np.argmax(A[:, np.argmin(abs(wl - 254))])] == pytest.approx(3.0, abs=0.01)


def test_ascii_single_channel_seconds_and_decimal_comma(tmp_path):
    t_s = np.arange(0, 600, 0.5)                               # seconds: more than 240 -> read as seconds
    y = gauss(t_s, 180, 3, 10)
    p = tmp_path / 'trace.txt'
    p.write_text('Time (s);Signal 254nm\n' + '\n'.join(f'{a:.1f};{b:.4f}'.replace('.', ',') for a, b in zip(t_s, y)),
                 encoding='utf-8')
    src = ds.open_data(str(p))
    t, wl, A = src.pda()
    assert t[-1] == pytest.approx(599.5 / 60)
    assert t[np.argmax(A[:, 0])] == pytest.approx(3.0, abs=0.01)
    assert 'seconds' in src.note
    assert len(wl) == 2 and wl[0] < 254 < wl[1]                 # single channel: a 2-pixel placeholder axis


# -------------------------------------------------------------------------------------------------------------- mzML
def _bda(values, kind, f64=True, compress=True):
    raw = np.asarray(values, '<f8' if f64 else '<f4').tobytes()
    data = zlib.compress(raw) if compress else raw
    acc = {'mz': 'MS:1000514', 'inten': 'MS:1000515', 'time': 'MS:1000595', 'wave': 'MS:1000617'}[kind]
    cvs = [f'<cvParam accession="{"MS:1000523" if f64 else "MS:1000521"}"/>',
           f'<cvParam accession="{"MS:1000574" if compress else "MS:1000576"}"/>', f'<cvParam accession="{acc}"/>']
    if kind == 'time':
        cvs[-1] = f'<cvParam accession="{acc}" unitName="{_bda.unit}"/>'
    return f'<binaryDataArray>{"".join(cvs)}<binary>{base64.b64encode(data).decode()}</binary></binaryDataArray>'


def _mzml(path, spectra=(), chroms=(), time_unit='second'):
    _bda.unit = time_unit
    sp = []
    for i, (tm, mz, it, pol) in enumerate(spectra):
        sp.append(f'<spectrum id="s{i}"><cvParam accession="MS:1000511" value="1"/>'
                  f'<cvParam accession="{"MS:1000130" if pol == "+" else "MS:1000129"}"/>'
                  f'<scanList><scan><cvParam accession="MS:1000016" value="{tm}" unitName="minute"/></scan></scanList>'
                  f'<binaryDataArrayList>{_bda(mz, "mz")}{_bda(it, "inten", f64=False)}</binaryDataArrayList></spectrum>')
    ch = [f'<chromatogram id="{cid}"><binaryDataArrayList>{_bda(tt, "time")}{_bda(yy, "inten")}</binaryDataArrayList>'
          f'</chromatogram>' for cid, tt, yy in chroms]
    path.write_text('<?xml version="1.0"?><mzML xmlns="http://psi.hupo.org/ms/mzml"><run>'
                    f'<spectrumList>{"".join(sp)}</spectrumList><chromatogramList>{"".join(ch)}</chromatogramList>'
                    '</run></mzML>', encoding='utf-8')
    return str(path)


def test_mzml_ms_scans_by_polarity(tmp_path):
    spectra = [(0.1 * i, [100.0, 200.0], [10.0 * i + 1, 5.0], '+' if i % 2 else '-') for i in range(20)]
    src = ds.open_data(_mzml(tmp_path / 'ms.mzML', spectra))
    assert src.has_ms and len(src.events) == 2
    assert len(src.scans) == 20                                # grouped by event: '-' scans (even i) first
    assert sorted(src.tic) == sorted(10 * i + 1 + 5 for i in range(20))
    assert all(src.scan_event[src.events[1]] == 1) and len(src.events[1]) == 10
    t, wl, A = src.pda()                                       # MS only: the TIC stands in for the chromatogram
    assert src.unit_label == 'TIC (counts)'


def test_mzml_uv_chromatogram_in_seconds_is_converted_to_minutes(tmp_path):
    t_s = np.arange(0, 600.0, 1.0)
    p = _mzml(tmp_path / 'uv.mzML', chroms=[('UV 254nm', t_s, gauss(t_s, 240, 4, 50))], time_unit='second')
    t, wl, A = ds.open_data(p).pda()
    assert t[-1] == pytest.approx(599 / 60)
    assert t[np.argmax(A[:, 0])] == pytest.approx(4.0, abs=0.02)
    assert 254 in wl or (wl[0] < 254 < wl[-1])


def test_mzml_chromatogram_in_minutes_is_kept(tmp_path):
    t_m = np.linspace(0, 10, 600)
    p = _mzml(tmp_path / 'uvm.mzML', chroms=[('UV 280nm', t_m, gauss(t_m, 4, 0.1, 50))], time_unit='minute')
    t, wl, A = ds.open_data(p).pda()
    assert t[-1] == pytest.approx(10.0)


def test_mzml_without_data_is_rejected(tmp_path):
    with pytest.raises(ValueError):
        ds.open_data(_mzml(tmp_path / 'empty.mzML'))


# -------------------------------------------------------------------------------------------------------- ANDI .cdf
def test_andi_chromatography(tmp_path):
    from scipy.io import netcdf_file
    p = str(tmp_path / 'run.cdf')
    y = gauss(np.arange(3000) * 0.2 / 60, 5.0, 0.05, 30)
    with netcdf_file(p, 'w') as nc:
        nc.createDimension('point_number', len(y))
        v = nc.createVariable('ordinate_values', 'f', ('point_number',)); v[:] = y
        s = nc.createVariable('actual_sampling_interval', 'f', ()); s.data[...] = 0.2   # a scalar, as in real files
    src = ds.open_data(p)
    t, wl, A = src.pda()
    assert t[np.argmax(A[:, 0])] == pytest.approx(5.0, abs=0.01)
    assert src.unit_label == 'Signal (a.u.)'


# -------------------------------------------------------------------------------------------- vendor-format converter
def test_failed_conversion_leaves_no_temp_folder(tmp_path, monkeypatch):
    made = []
    real = ds.tempfile.mkdtemp
    monkeypatch.setattr(ds.tempfile, 'mkdtemp', lambda **k: made.append(real(dir=str(tmp_path), **k)) or made[-1])
    monkeypatch.setattr(ds, '_find_tool', lambda *a, **k: None)   # no converter installed
    with pytest.raises(ValueError):
        ds.convert_to_mzml(str(tmp_path / 'x.raw'), 'thermo')
    assert made and not os.path.exists(made[0])


def test_converted_mzml_is_removed_after_reading(tmp_path, monkeypatch):
    out = tmp_path / 'conv'; out.mkdir()
    t_m = np.linspace(0, 10, 600)
    mz = _mzml(out / 'x.mzML', chroms=[('UV 254nm', t_m, gauss(t_m, 4, 0.1, 50))], time_unit='minute')
    monkeypatch.setattr(ds, 'convert_to_mzml', lambda path, kind: mz)
    src = ds.ConvertedSource(str(tmp_path / 'x.raw'), 'thermo')
    assert not out.exists()                                    # the temporary mzML went once it was read
    assert src.pda()[0][-1] == pytest.approx(10.0)
    assert src.name == 'x' and 'converted' in src.format


# ------------------------------------------------------------------------------------- LabSolutions ASCII export
def _ls_export(path, sections, extra=''):
    """A LabSolutions 'ASCII output' file (Windows-1252, like the real one: accented folder names in the header)."""
    head = ('[Header]\nApplication Name\tLabSolutions\nVersion\t5.96\nData File Name\tC:\\LabSolutions\\Data\\L' + chr(237) + 'via\\h2o_2.lcd\n\n'
            '[Sample Information]\nSample Name\th2o_2\n\n[Peak Table(PDA-Ch1)]\n# of Peaks\t1\nPeak#\tR.Time\tArea\n1\t3.000\t1000\n\n')
    body = ''
    for name, params, t, cols in sections:
        body += f'[{name}]\n' + ''.join(f'{k}\t{v}\n' for k, v in params) + cols[0] + '\n'
        body += ''.join('\t'.join([f'{a:.5f}'] + [f'{v:.0f}' for v in row]) + '\n' for a, row in zip(t, cols[1])) + '\n'
    with open(path, 'w', encoding='cp1252', newline='\r\n') as fh:
        fh.write(head + body + extra)
    return str(path)


def test_labsolutions_ascii_pda_and_fluorescence_channels(tmp_path):
    t1 = np.arange(0, 10, 1 / 120); t2 = np.arange(0, 10, 0.64 / 60)
    rf = 13500 + gauss(t1, 6.0, 0.05, 30000)                  # mV x 0.001
    pda = gauss(t2, 3.0, 0.05, 220000)                        # written in uAU, labelled mAU
    pB = np.interp(t2, [0, 5, 6, 10], [10, 50, 95, 95])
    p = _ls_export(tmp_path / 'h2o_2.txt', [
        ('LC Chromatogram(Detector A-Ch1)', [('Intensity Units', 'mV'), ('Intensity Multiplier', '0.001'),
                                             ('Ex. Wavelength(nm)', '470'), ('Em. Wavelength(nm)', '545')],
         t1, ('R.Time (min)\tIntensity', rf[:, None])),
        ('PDA Multi Chromatogram(Ch1)', [('Intensity Units', 'mAU'), ('Intensity Multiplier', '1'), ('Wavelength(nm)', '254'),
                                         ('Bandwidth(nm)', '4')], t2, ('R.Time (min)\tIntensity', pda[:, None])),
        ('LC Status Trace(Pump B.Conc)', [], t2, ('R.Time (min)\tValue', (pB * 1000)[:, None] / 1000))])
    assert ds.kind_of(p) == 'labsolutions'
    with ds.open_data(p) as src:
        t, wl, A = src.pda()
        assert list(wl) == [254.0, 470.0] and src.name == 'h2o_2' and src.sample == 'h2o_2'
        assert A[:, 0].max() == pytest.approx(220.0, rel=0.01)              # uAU -> mAU
        assert A[:, 1].max() == pytest.approx(43.5, rel=0.01)               # x 0.001 -> mV
        assert t[np.argmax(A[:, 0])] == pytest.approx(3.0, abs=0.02) and t[np.argmax(A[:, 1])] == pytest.approx(6.0, abs=0.02)
        assert 'PDA Ch1 254 nm (mAU)' in src.note and 'Ex 470 / Em 545 nm (mV)' in src.note and src.unit_label == 'Signal'
        pts = src.method_gradient()['points']
        assert len(pts) < 12                                                  # a few corners, not every sample
        tp, bp = np.array(pts).T
        assert np.abs(np.interp(t2, tp, bp) - pB).max() < 1.5


def test_labsolutions_ascii_pda_3d(tmp_path):
    t = np.arange(0, 5, 0.64 / 60); wl = np.arange(200.0, 302.0, 2.0)
    A = np.outer(gauss(t, 2.0, 0.05, 100000), gauss(wl, 254, 20, 1.0))
    p = _ls_export(tmp_path / 'run3d.txt', [
        ('PDA 3D', [('Intensity Units', 'mAU'), ('Intensity Multiplier', '1')], t,
         ('R.Time (min)\t' + '\t'.join(f'{w:g}' for w in wl), A))])
    with ds.open_data(p) as src:
        t2, wl2, A2 = src.pda()
        assert A2.shape == A.shape and np.allclose(wl2, wl) and A2.max() == pytest.approx(100.0, rel=0.01)


def test_labsolutions_ascii_without_chromatograms_is_rejected(tmp_path):
    p = _ls_export(tmp_path / 'empty.txt', [])
    with pytest.raises(ValueError, match='No chromatogram'):
        ds.open_data(p)


def test_plain_text_table_is_not_read_as_utf16(tmp_path):
    p = tmp_path / 'cp1252.txt'                                # even length, Windows-1252 accent: once misread as UTF-16
    p.write_bytes(('Tempo (min)\tSinal ' + chr(193) + 'vila\n0.0\t1\n0.5\t2\n1.0\t3\n1.5\t4\n2.0\t5\n2.5\t4\n3.0\t3\n3.5\t2\n4.0\t1\n').encode('cp1252'))
    from advisor_core import load_table
    assert load_table(str(p)).shape == (9, 2)
