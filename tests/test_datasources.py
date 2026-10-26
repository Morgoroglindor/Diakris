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
