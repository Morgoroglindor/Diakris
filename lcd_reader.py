"""
lcd_reader.py - read Shimadzu LabSolutions .lcd files directly (LC-MS 2020 + PDA).

Reverse engineered from NeoBn_2.lcd; NOT an official format description. What is decoded:
  * MS raw data   (Mass Raw Data/*)       -> centroid spectra per scan, TIC, retention times, event id
  * PDA 3D data   (PDA 3D Raw Data/*)     -> time x wavelength matrix
NOT decoded: the 'RC'-compressed 1D streams (e.g. 'Chromatogram Ch1' of the RF detector, 'Max Plot').

Assumptions (check them against LabSolutions once):
  * m/z = raw uint16 / 20 (confirmed by ions falling on near-integer masses)
  * PDA unit: raw value * 1e-3 = mAU (`pda_scale`); checked against LabSolutions on a PDA-only file
    (500 nm / 4 nm band: height and area/height within ~1%, retention times within 0.01 min)
  * PDA sampling interval is read from the 'Max Plot' header (640 ms in NeoBn_2.lcd); PDA time starts at 0
  * PDA values are delta-coded along wavelength inside each 256-pixel segment (first value absolute); the reader
    accumulates them. (Versions before this fix returned the raw differences, which look like derivative spectra.)

Requires: numpy, olefile  (pip install numpy olefile pandas)

Usage
-----
    from lcd_reader import LCDFile
    lcd = LCDFile('NeoBn_2.lcd')
    lcd.events                              # {0: 'scan indices...', 1: ...}
    t, mz, M = lcd.ms_matrix(0)             # time (min) x integer m/z matrix of event 0
    t, wl, A = lcd.pda()                    # PDA matrix in mAU
    lcd.export('out_folder')                # CSVs like the ones used by the viewer notebooks

Command line:
    python lcd_reader.py NeoBn_2.lcd out_folder
"""
import os
import re
import struct
import sys

import numpy as np
import olefile


def _sx(v, bits):
    return v - (1 << bits) if v >> (bits - 1) else v


class LCDFile:
    def __init__(self, path, pda_scale=1e-3):
        self.path = path
        self.pda_scale = pda_scale
        self.ole = olefile.OleFileIO(path)
        self._pda = None
        self.name = os.path.splitext(os.path.basename(path))[0]
        self.has_ms = self.ole.exists('Mass Raw Data/MS Raw Data')
        self.scans, self.events = [], {}
        self.t_min, self.tic, self.scan_event = np.zeros(0), np.zeros(0, dtype=np.int64), np.zeros(0, dtype=int)
        if self.has_ms:                      # PDA-only files have no 'Mass Raw Data' storage
            self._load_ms()

    def close(self):
        self.ole.close()

    def __enter__(self):
        return self

    def __exit__(self, *a):
        self.close()

    # ------------------------------------------------------------------ helpers
    def _read(self, p):
        return self.ole.openstream(p).read()

    def streams(self):
        """List all streams with their sizes (handy to explore other data)."""
        return {'/'.join(e): self.ole.get_size('/'.join(e)) for e in self.ole.listdir(streams=True, storages=False)}

    # ----------------------------------------------------------------------- LC method
    def method_gradient(self):
        """%B (pump B concentration) time programme stored in the LC method of the file.
        Returns dict(points=[(min, %B), ...], flow=mL/min or None, temperature=degC or None) or None when the
        file has no programme. Stored as UTF-16 XML (GUMM_Information/ShimadzuLC.1/GUC.1.METHOD); numbers are
        little-endian float32 hex strings; programme lines with code 5 set the B concentration, linear between lines."""
        path = 'GUMM_Information/ShimadzuLC.1/GUC.1.METHOD'
        if not self.ole.exists(path):
            return None
        txt = self._read(path).decode('utf-16le', 'ignore')
        f32 = lambda h: struct.unpack('<f', bytes.fromhex(h))[0]

        def param(name):
            m = re.search(r'ID="%s"><Val>([0-9A-Fa-f]{8})</Val>' % re.escape(name), txt)
            return round(f32(m.group(1)), 4) if m else None
        pts = []
        for tp in re.finditer(r'<TP Name="LC"[^>]*PgN="SCL\$TIMEPROG">(.*?)</TP>', txt, re.S):
            for e in re.finditer(r'<TPLD Time="([0-9A-Fa-f]{8})"[^>]*>(.*?)</TPLD>', tp.group(1), re.S):
                code = re.search(r'ID="TMPGcode"><Val>(\d+)</Val>', e.group(2))
                data = re.search(r'ID="TMPGdata"><Val>([0-9A-Fa-f]{8})</Val>', e.group(2))
                if code and data and int(code.group(1)) == 5:
                    pts.append((round(f32(e.group(1)), 4), round(f32(data.group(1)), 3)))
        if not pts:
            return None
        pts.sort(key=lambda p: p[0])
        if pts[0][0] > 0:
            pts.insert(0, (0.0, pts[0][1]))                     # the pump holds the first value from the start
        return dict(points=pts, flow=param('LPGE$tflow'), temperature=param('OVEN$ovent'))

    # ----------------------------------------------------------------------- MS
    def _load_ms(self):
        ms = self._read('Mass Raw Data/MS Raw Data')
        idx = np.frombuffer(self._read('Mass Raw Data/Spectrum Index'), '<u4').astype(np.int64).tolist() + [len(ms)]
        self.t_min = np.frombuffer(self._read('Mass Raw Data/Retention Time'), '<i4') / 60000.0
        self.tic = np.frombuffer(self._read('Mass Raw Data/TIC Data'), '<i8')
        n_scans = min(len(idx) - 1, len(self.t_min))
        self.scan_event = np.zeros(n_scans, dtype=int)
        self.scans = []                      # list of (mz array, intensity array)
        for i in range(n_scans):
            r = ms[idx[i]:idx[i + 1]]
            n = struct.unpack_from('<H', r, 54)[0]
            self.scan_event[i] = struct.unpack_from('<H', r, 8)[0]
            if n == 0:
                self.scans.append((np.zeros(0), np.zeros(0, dtype=np.int64)))
                continue
            w = (len(r) - 64) // n           # 4, 5 or 6 bytes per point: uint16 m/z + 2-3 byte intensity (+1 flag byte)
            body = np.frombuffer(r, 'u1', count=n * w, offset=64).reshape(n, w).astype(np.int64)
            mz = (body[:, 0] | (body[:, 1] << 8)) / 20.0
            inten = np.zeros(n, dtype=np.int64)
            for k in range(2, min(w, 5)):      # intensity = bytes 2..4; a 6th byte (0 or 0x80) is a flag, not intensity
                inten |= body[:, k] << (8 * (k - 2))
            self.scans.append((mz, inten))
        self.t_min = self.t_min[:n_scans]
        self.tic = self.tic[:n_scans]
        self.events = {int(e): np.where(self.scan_event == e)[0] for e in np.unique(self.scan_event)}

    def ms_matrix(self, event=0, bin_width=1.0, mz_range=None):
        """Time x m/z matrix (max intensity inside each m/z bin). Returns (t_min, mz_bins, M)."""
        sel = self.events[event]
        if mz_range is None:                 # auto: round the scan range to multiples of 50
            lo = min(self.scans[i][0].min() for i in sel if len(self.scans[i][0]))
            hi = max(self.scans[i][0].max() for i in sel if len(self.scans[i][0]))
            mz_range = (np.floor(lo / 50) * 50, np.ceil(hi / 50) * 50)
        lo, hi = mz_range
        bins = np.arange(lo, hi + bin_width / 2, bin_width)
        M = np.zeros((len(sel), len(bins)))
        for r, i in enumerate(sel):
            mz, inten = self.scans[i]
            b = np.round((mz - lo) / bin_width).astype(int)
            ok = (b >= 0) & (b < len(bins))
            np.maximum.at(M[r], b[ok], inten[ok])
        return self.t_min[sel], bins, M

    def eic(self, event, mz, tol=0.5):
        """Extracted ion chromatogram: summed intensity of ions within mz +/- tol. Returns (t_min, y)."""
        sel = self.events[event]
        y = np.zeros(len(sel))
        for r, i in enumerate(sel):
            m, it = self.scans[i]
            if len(m):
                y[r] = it[np.abs(m - mz) <= tol].sum()
        return self.t_min[sel], y

    # ---------------------------------------------------------------------- PDA
    def pda(self):
        """PDA matrix. Returns (t_min, wavelength_nm, A) with A in mAU (scaled by pda_scale)."""
        if self._pda is None:
            self._pda = self._load_pda()
        return self._pda

    @staticmethod
    def _decode_block(blk, nwl):
        """One PDA spectrum. The 500 wavelengths are stored in segments of 256 values; inside a segment the first
        value is absolute and the following ones are DIFFERENCES to the previous pixel (variable-length codes),
        so the absorbance spectrum is the cumulative sum of each segment."""
        p = blk[24:]
        if not any(p):                                    # empty (all-zero) block
            return np.zeros(nwl)
        sizes = [256] * (nwl // 256) + ([nwl % 256] if nwl % 256 else [])
        out, i = [], 0
        for cnt in sizes:
            m = p[i:i + 2]; i += 2                        # 2-byte segment marker, repeated at the end
            seg = []
            for _ in range(cnt):
                b = p[i]; c = b >> 5
                if c >= 4:
                    raise ValueError('unexpected token class')
                n = c + 1; v = b & 0x1F
                for k in range(1, n):
                    v = (v << 8) | p[i + k]
                seg.append(_sx(v, 5 + 8 * (n - 1))); i += n
            if p[i:i + 2] != m:
                raise ValueError('segment marker mismatch')
            i += 2
            out.append(np.cumsum(seg))
        if i != len(p):
            raise ValueError('trailing bytes in block')
        return np.concatenate(out).astype(float)

    def _load_pda(self):
        wt = np.frombuffer(self._read('PDA 3D Raw Data/Wavelength Table'), '<u4')
        nwl = int(wt[0]); wl = wt[1:1 + nwl] / 100.0
        raw = self._read('PDA 3D Raw Data/3D Raw Data')
        head = b'RC\x00\x00\x01\x00\x00\x00' + struct.pack('<I', nwl)
        pos = [m.start() for m in re.finditer(re.escape(head), raw)]
        try:
            interval_ms = struct.unpack_from('<I', self._read('PDA 3D Raw Data/Max Plot'), 4)[0]
            if not 50 <= interval_ms <= 5000:
                interval_ms = 640
        except (OSError, struct.error):                     # no / short 'Max Plot' stream: the usual 640 ms
            interval_ms = 640
        A = np.empty((len(pos), nwl))
        for k, (s, e) in enumerate(zip(pos, pos[1:] + [len(raw)])):
            try:
                A[k] = self._decode_block(raw[s:e], nwl)
            except Exception as ex:
                raise ValueError(f'PDA block {k}: {ex}')
        t = np.arange(len(pos)) * interval_ms / 60000.0
        return t, wl, (A * self.pda_scale).astype(np.float32)

    # ------------------------------------------------------------------- export
    def export(self, folder='.', prefix=None):
        """Write the CSVs used by the viewer notebooks (MS matrices, PDA csv.gz, TIC)."""
        import pandas as pd
        os.makedirs(folder, exist_ok=True)
        prefix = prefix or os.path.splitext(os.path.basename(self.path))[0]
        written = []
        for e in sorted(self.events):
            t, mz, M = self.ms_matrix(e)
            df = pd.DataFrame(M, columns=[str(int(m)) for m in mz])
            df.insert(0, 'time_min', np.round(t, 4))
            fn = os.path.join(folder, f'{prefix}_MS_event{e + 1}_matrix_{int(mz[0])}-{int(mz[-1])}.csv')
            df.to_csv(fn, index=False); written.append(fn)
        pt, wl, A = self.pda()
        fn = os.path.join(folder, f'{prefix}_PDA_3D_mAU.csv.gz')
        pd.DataFrame(A, index=np.round(pt, 4), columns=wl).to_csv(fn, index_label='tempo_min', compression='gzip')
        written.append(fn)
        fn = os.path.join(folder, f'{prefix}_TIC.csv')
        pd.DataFrame({'time_min': self.t_min, 'event': self.scan_event + 1, 'TIC': self.tic}).to_csv(fn, index=False)
        written.append(fn)
        return written


if __name__ == '__main__':
    if len(sys.argv) < 2:
        print(__doc__); sys.exit(1)
    lcd = LCDFile(sys.argv[1])
    for f in lcd.export(sys.argv[2] if len(sys.argv) > 2 else '.'):
        print('wrote', f)
