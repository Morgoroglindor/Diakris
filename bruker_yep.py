"""Bruker ion-trap .d folders (amaZon, esquire, HCT) whose data are in Analysis.yep, read without Bruker's libraries.

Analysis.yep ("Yellop" object store) is a sequence of records, each a 40-byte header followed by one zlib stream:
    u32 ?, u32 record type, u32 record id, u32 3, u32 flags (0x1f), 8-byte owner id, u32 scan number, u32 kind, u32 11
Per scan there are four records: type 316 = scan header, type 315 = data, each with kind 2000 (line = centroided
spectrum) and 2010 (profile). Only the kind-2000 pair is read (the mass spectrum panel draws lines):
    scan header (u32/f32 words): [0] time in 64 us ticks, [1] TIC, [2] scan number, [3] [4] m/z range, [11] byte length
        of the precursor list, then the precursor m/z values (f32; one per MSn stage), then 20 and five f32, the third of
        which is the polarity (0 positive, 1 negative)
    line data: 80-byte header ([0] record length, [2] header length 80, [8] length of a parameter block that follows,
        [14] number of peaks), the parameter block, then (m/z, intensity) f32 pairs
The time unit is not stored anywhere obvious: 64 us ticks put the last scan of a 30.12 min run at 30.11 min.
"""
import os
import re
import struct
import zlib
from xml.etree import ElementTree

import numpy as np

TICK_MIN = 64e-6 / 60.0
_REC = re.compile(rb'[\x3b\x3c]\x01\x00\x00.{4}\x03\x00\x00\x00\x1f\x00\x00\x00.{8}(.{4})\xd0\x07\x00\x00\x0b\x00\x00\x00'
                  rb'(?=\x78[\x01\x5e\x9c\xda])', re.S)


def is_yep(folder):
    f = os.path.join(folder, 'Analysis.yep')
    if not os.path.isfile(f):
        return False
    with open(f, 'rb') as fh:
        return fh.read(7) == b'Yellop1'


def _inflate(b, pos):
    n = 1 << 16
    while True:
        d = zlib.decompressobj(); out = d.decompress(b[pos:pos + n])
        if d.eof or pos + n >= len(b):
            return out
        n *= 4


def read_yep(folder):
    """The run in a Bruker ion-trap .d folder: same dict as bruker_baf.read_baf (events, labels, props)."""
    with open(os.path.join(folder, 'Analysis.yep'), 'rb') as fh:
        b = fh.read()
    if not b.startswith(b'Yellop1'):
        raise ValueError('Analysis.yep: not a Bruker YEP file.')
    heads, lines = {}, {}
    for m in _REC.finditer(b):
        scan = struct.unpack('<I', m.group(1))[0]
        rtype = b[m.start()]
        try:
            o = _inflate(b, m.end())
        except zlib.error:
            continue
        I = np.frombuffer(o[:len(o) // 4 * 4], '<i4')
        if rtype == 0x3c and len(I) >= 19 and I[2] == scan:
            heads[scan] = o
        elif rtype == 0x3b and len(I) >= 20 and I[0] == len(o) and I[2] == 80 and 80 + I[8] + 8 * I[14] == len(o):
            lines[scan] = o
    per, order = {}, []
    for scan in sorted(heads):
        o = heads[scan]
        I = np.frombuffer(o[:len(o) // 4 * 4], '<i4'); F = I.view('<f4')
        npre = int(I[11]) // 4; k = 12 + npre
        if k + 6 > len(I) or I[k] != 20:
            continue
        key = (npre + 1, int(F[k + 3]))                  # (MS level, polarity 0 + / 1 -)
        if key not in per:
            per[key] = ([], []); order.append(key)
        lo = lines.get(scan)
        if lo is None:
            mz = it = np.zeros(0, np.float32)
        else:
            L = np.frombuffer(lo[:80], '<i4'); n = int(L[14])
            a = np.frombuffer(lo, '<f4', 2 * n, 80 + int(L[8]))
            mz, it = a[0::2].copy(), a[1::2].copy()
        per[key][0].append(int(I[0]) * TICK_MIN); per[key][1].append((mz, it))
    events, labels = [], []
    for key in order:
        events.append((np.array(per[key][0]), per[key][1]))
        labels.append(f"MS{key[0]} {'+' if key[1] == 0 else '-'}")
    props = {}
    try:
        r = ElementTree.parse(os.path.join(folder, 'SampleInfo.xml')).getroot()
        s = r.find('Sample')
        props['SampleName'] = (s.get('SampleID') if s is not None else '') or ''
    except (OSError, ElementTree.ParseError):
        pass
    return dict(events=events, labels=labels, props=props)
