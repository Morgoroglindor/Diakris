""".lcd files without PDA data: the 2D detector channels ('LC Raw Data/Chromatogram ChN', 'RC'-compressed) are read and
shown instead. Real files: LCV_LCD2D (a folder of such .lcd files), default Desktop\\Alexandre\\Neos."""
import glob
import os
import struct

import numpy as np
import pytest

from lcd_reader import decode_rc_1d


def _code(v):
    """The variable-length code of one value (as the PDA blocks): top 3 bits = number of extra bytes."""
    for extra in range(4):
        bits = 5 + 8 * extra
        if -(1 << (bits - 1)) <= v < (1 << (bits - 1)):
            u = v & ((1 << bits) - 1)
            out = [(extra << 5) | (u >> (8 * extra))] + [(u >> (8 * k)) & 0xFF for k in range(extra - 1, -1, -1)]
            return bytes(out)
    raise ValueError(v)


def encode(values, interval=500, prefix=b''):
    body = b''
    for s in range(0, len(values), 256):
        seg = values[s:s + 256]
        toks = b''.join(prefix + _code(int(d)) for d in np.r_[seg[0], np.diff(seg)])
        mark = struct.pack('<H', len(toks))
        body += mark + toks + mark
    return b'RC\0\0' + struct.pack('<III', interval, len(values), 24 + len(body)) + b'\0' * 8 + body


@pytest.mark.parametrize('prefix', [b'', b'\x82'])
def test_decode_rc_1d_round_trip(prefix):
    rng = np.random.default_rng(0)
    y = np.cumsum(rng.integers(-3000, 3000, 600)) + 574019
    y[300] += 58_000_000                                          # a tall peak: 4-byte differences
    interval, got = decode_rc_1d(encode(y, 500, prefix))
    assert interval == 500 and np.array_equal(got, y)


ROOT = os.environ.get('LCV_LCD2D', r'C:\Users\alexa\Desktop\Alexandre\Neos')
FILES = sorted(glob.glob(os.path.join(ROOT, '*.lcd')))


@pytest.mark.skipif(not FILES, reason='no .lcd files with 2D channels (set LCV_LCD2D)')
def test_real_files_without_pda_open_with_their_channel():
    import viewer_core as core
    for p in FILES:
        ds = core.Dataset.load(p)
        try:
            chans = ds.source.chromatograms()
            assert chans, p
            assert ds.source.unit_label.startswith('Signal') and 'placeholder' in ds.source.note
            assert len(ds.t) == len(chans[0]['t']) and np.isfinite(ds.A).all()
        finally:
            ds.close()
