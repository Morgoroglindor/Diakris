"""Bruker ion-trap .d folders (amaZon, esquire, HCT) whose data are in Analysis.yep, read without Bruker's libraries.

Analysis.yep ("Yellop" object store) is a sequence of records, each a 40-byte header followed by one zlib stream:
    u32 ?, u32 record type, u32 record id, u32 3, u32 flags (0x1f), 8-byte owner id, u32 scan number, u32 kind, u32 11
Per scan there are four records: type 316 = scan header, type 315 = data, each with kind 2000 (line = centroided
spectrum) and 2010 (profile):
    scan header (u32/f32 words): [0] time in 64 us ticks, [1] TIC, [2] scan number, [3] [4] m/z range, [11] byte length
        of the precursor list, then the precursor m/z values (f32; one per MSn stage), then 20 and five f32, the third of
        which is the polarity (0 positive, 1 negative)
    line data: 80-byte header ([0] record length, [2] header length 80, [8] length of a parameter block that follows,
        [14] number of peaks), the parameter block, then (m/z, intensity) f32 pairs
    profile data: 96-byte header ([12] length of the same parameter block, [18] points per m/z, [20] first point), the
        block, then i32 words: a negative word -p jumps to point p, any other word is the intensity at the current point
        (then the next); m/z = point / points per m/z. Profile centroids agree with the lines to within about 0.1 m/z.
The time unit is not stored anywhere obvious: 64 us ticks put the last scan of each 30.12 min LC run at 30.11 min. Runs
without LC (direct infusion) hold a running instrument clock instead, so their times are taken from their first scan.
"""
import os
import re
import struct
import zlib
from xml.etree import ElementTree

import numpy as np

TICK_MIN = 64e-6 / 60.0
_REC = re.compile(rb'[\x3b\x3c]\x01\x00\x00.{4}\x03\x00\x00\x00\x1f\x00\x00\x00.{8}(.{4})(\xd0|\xda)\x07\x00\x00\x0b\x00\x00\x00'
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


def decode_profile(o):
    """(m/z, intensity) of a profile record: only the points that were stored (a run of points, a jump, a run ...)."""
    H = np.frombuffer(o[:96], '<i4')
    a = np.frombuffer(o, '<i4', (len(o) - 96 - int(H[12])) // 4, 96 + int(H[12]))
    jump = a < 0
    runs = np.cumsum(jump)                                  # which jump each word follows (0: before the first one)
    starts = np.r_[int(H[20]), -a[jump].astype(np.int64)]
    before = np.cumsum(~jump) - (~jump)                     # intensity words before each word
    base = np.r_[0, before[jump]]
    point = starts[runs] + before - base[runs]
    return (point[~jump] / float(H[18])).astype(np.float64), a[~jump].astype(np.float32)


def read_profile(folder, offset):
    """The profile spectrum whose zlib stream starts at `offset` in Analysis.yep."""
    with open(os.path.join(folder, 'Analysis.yep'), 'rb') as fh:
        fh.seek(offset)
        d = zlib.decompressobj(); out = b''
        while not d.eof:
            b = fh.read(1 << 18)
            if not b:
                break
            out += d.decompress(b)
    return decode_profile(out)


def read_yep(folder):
    """The run in a Bruker ion-trap .d folder: as bruker_baf.read_baf (events, labels, props), plus per event
    `precursors` (the last isolated m/z of each scan, NaN for MS1) and `profiles` (stream offset of each scan's profile)."""
    with open(os.path.join(folder, 'Analysis.yep'), 'rb') as fh:
        b = fh.read()
    if not b.startswith(b'Yellop1'):
        raise ValueError('Analysis.yep: not a Bruker YEP file.')
    heads, lines, profs = {}, {}, {}
    for m in _REC.finditer(b):
        scan = struct.unpack('<I', m.group(1))[0]
        rtype = b[m.start()]
        if m.group(2) == b'\xda':
            if rtype == 0x3b:
                profs[scan] = m.end()
            continue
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
    t0 = None
    for scan in sorted(heads):
        o = heads[scan]
        I = np.frombuffer(o[:len(o) // 4 * 4], '<i4'); F = I.view('<f4')
        npre = int(I[11]) // 4; k = 12 + npre
        if k + 6 > len(I) or I[k] != 20:
            continue
        ticks = int(I[0]) & 0xFFFFFFFF
        if t0 is None:                                      # LC runs start at once; anything later is the instrument clock
            t0 = ticks if ticks * TICK_MIN > 5 else 0
        key = (npre + 1, int(F[k + 3]))                  # (MS level, polarity 0 + / 1 -)
        if key not in per:
            per[key] = dict(t=[], sc=[], pre=[], prof=[]); order.append(key)
        lo = lines.get(scan)
        if lo is None:
            mz = it = np.zeros(0, np.float32)
        else:
            L = np.frombuffer(lo[:80], '<i4'); n = int(L[14])
            a = np.frombuffer(lo, '<f4', 2 * n, 80 + int(L[8]))
            mz, it = a[0::2].copy(), a[1::2].copy()
        e = per[key]
        e['t'].append(((ticks - t0) & 0xFFFFFFFF) * TICK_MIN); e['sc'].append((mz, it))
        e['pre'].append(float(F[k - 1]) if npre else float('nan')); e['prof'].append(profs.get(scan, -1))
    events, labels, pres, prof = [], [], [], []
    for key in order:
        e = per[key]
        events.append((np.array(e['t']), e['sc'])); pres.append(e['pre']); prof.append(e['prof'])
        labels.append(f"MS{key[0]} {'+' if key[1] == 0 else '-'}")
    props = {}
    try:
        r = ElementTree.parse(os.path.join(folder, 'SampleInfo.xml')).getroot()
        s = r.find('Sample')
        props['SampleName'] = (s.get('SampleID') if s is not None else '') or ''
    except (OSError, ElementTree.ParseError):
        pass
    return dict(events=events, labels=labels, props=props, precursors=pres, profiles=prof)
