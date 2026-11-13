"""Shimadzu GCMSsolution .qgd: the scan layout of 'MS Raw Data', and a real file when one is at hand (LCV_QGD)."""
import os
import struct

import numpy as np
import pytest

import shimadzu_qgd


def scan(k, t_ms, mz, it, width):
    head = struct.pack('<II12xHH8x', k, t_ms, width, len(mz))
    body = b''.join(struct.pack('<H', int(round(m * 20))) + int(i).to_bytes(width, 'little') for m, i in zip(mz, it))
    return head + body


def test_decode_scans_of_2_and_3_byte_intensities():
    a = scan(0, 270000, [50.0, 51.0, 141.2], [512, 483, 30000], 2)
    b = scan(1, 270300, [50.0, 141.2], [7, 3_500_000], 3)
    scans, times = shimadzu_qgd.decode_scans(a + b, np.array([0, len(a)]))
    assert times == [270000, 270300]
    assert np.allclose(scans[0][0], [50.0, 51.0, 141.2]) and list(scans[0][1]) == [512, 483, 30000]
    assert list(scans[1][1]) == [7, 3_500_000]


def test_the_dispatcher_knows_qgd(tmp_path):
    import datasources
    p = tmp_path / 'x.qgd'; p.write_bytes(b'')
    assert datasources.kind_of(str(p)) == 'qgd' and '*.qgd' in datasources.DATA_FILTER


REAL = os.environ.get('LCV_QGD', r'C:\Users\alexa\Downloads\Alex_R.qgd')


@pytest.mark.skipif(not os.path.isfile(REAL), reason='no real .qgd file (set LCV_QGD)')
def test_real_file_scans_add_up_to_the_stored_tic():
    import datasources
    assert shimadzu_qgd.is_qgd(REAL)
    src = datasources.open_data(REAL)
    assert src.has_ms and len(src.scans) > 100 and src.format.startswith('Shimadzu GCMSsolution')
    assert all(int(i.sum()) == T for (_m, i), T in zip(src.scans, src.tic))
    assert np.all(np.diff(src.t_min) > 0)
    t, wl, A = src.pda()
    assert len(t) == len(src.scans)
