"""
advisor_core.py - calculations behind Pythia (no GUI).

Model: Linear Solvent Strength (LSS) theory, the standard description of reversed-phase gradient elution.
    log10 k(phi) = log10 kw - S * phi            phi = volume fraction of organic (0-1)
A solute migrates at 1/(1+k) of the mobile-phase speed; in a gradient k falls with time, so it elutes when
    integral_0^te  dt / (t0 * k(phi_in(t)))  =  1 ,      phi_in(t) = programme(t - tD),   tR = te + t0
(tD = dwell time = dwell volume / flow, t0 = column dead time). Everything here is an approximation meant for
method development, not a substitute for the confirmation run.

Temperature: log kw also depends on the column temperature, log kw(T) = log kw(Tref) + B (1/T - 1/Tref) (van 't Hoff, T in
K); B is fitted per compound from runs at two or more temperatures, else a typical value (B_DEFAULT) is used.

Units: time in min, flow in mL/min, lengths in mm, particle size in um, pressure in bar, phi as a fraction.
"""
import io
import math
import re
from dataclasses import dataclass, field, replace

import numpy as np

try:
    from scipy.optimize import brentq, least_squares, differential_evolution
except Exception:                                          # pragma: no cover
    brentq = least_squares = differential_evolution = None

try:
    from pda_tools import auto_peaks, noise_sigma, correct_baseline
except Exception:                                          # pragma: no cover
    auto_peaks = noise_sigma = correct_baseline = None


# ============================================================================================ reading chromatograms
def load_table(path):
    """Read a CSV / TXT chromatogram into a DataFrame of its numeric columns. Handles ';' ',' tab or space
    separators, decimal commas, and text headers above the data (e.g. LabSolutions ASCII exports)."""
    import pandas as pd
    with open(path, 'rb') as fh:
        raw = fh.read()
    if raw[:2] in (b'\xff\xfe', b'\xfe\xff') or b'\x00' in raw[:400]:    # UTF-16 only with a BOM / NUL bytes: any
        text = raw.decode('utf-16', 'replace')                            # even-length file 'decodes' as UTF-16
    else:
        try:
            text = raw.decode('utf-8-sig')
        except UnicodeDecodeError:
            text = raw.decode('cp1252', 'replace')
    lines = [l for l in text.splitlines() if l.strip()]
    num = re.compile(r'^\s*[-+]?\d')
    first = next((i for i, l in enumerate(lines) if num.match(l)), None)
    if first is None:
        raise ValueError('No numeric data found in the file.')
    body = lines[first:]
    sample = body[:50]
    counts = {s: sum(l.count(s) for l in sample) for s in (';', '\t', ',')}
    # ';' and tab are unambiguous; a ',' may be a decimal comma, so it is the separator only when nothing else is
    sep = next((s for s in (';', '\t', ',') if counts[s] > 0), r'\s+')
    dec = '.'
    if sep == ';' or sep == '\t' or sep == r'\s+':
        if sum(len(re.findall(r'\d,\d', l)) for l in sample) > sum(len(re.findall(r'\d\.\d', l)) for l in sample):
            dec = ','
    header = None
    if first > 0:                                          # last non-numeric line above the data may name the columns
        cand = re.split(sep if sep != r'\s+' else r'\s+', lines[first - 1].strip())
        header = [c.strip() for c in cand]
    df = pd.read_csv(io.StringIO('\n'.join(body)), sep=sep, decimal=dec, header=None, engine='python')
    df = df.dropna(axis=1, how='all').apply(pd.to_numeric, errors='coerce').dropna(axis=1, how='all')
    df = df.dropna(axis=0, how='any')
    if header and len(header) == df.shape[1]:
        df.columns = header
    else:
        df.columns = ['time'] + [f'signal {i}' for i in range(1, df.shape[1])]
    # the viewer's combined export has several datasets side by side: keep columns that look like a time axis first
    return df.reset_index(drop=True)


# ================================================================================================= peak detection
def detect_peaks(t, y, k=8.0, min_frac=0.01, min_width_s=3.0, smooth_n=5, t_range=None, baseline=False):
    """Peaks of one chromatogram: list of dicts (rt, start, end, height, area_min, fwhm_s). `k` x noise sigma and
    `min_frac` x tallest peak set the prominence threshold."""
    t = np.asarray(t, float); y = np.asarray(y, float)
    if baseline and correct_baseline is not None:
        y, _ = correct_baseline(y, 'asls', 1e7, 1e-3, 'positive', t=t)
    sig = noise_sigma(y)
    thr = max(k * sig, min_frac * float(np.max(np.abs(y))))
    pk = auto_peaks(t, y, thr, min_width_s=min_width_s, smooth_n=smooth_n, t_range=t_range, baseline='linear')
    out = [dict(rt=p['rt'], start=p['start'], end=p['end'], height=p['height'], area_min=p['area_min'],
                fwhm_s=p['fwhm_s'], use=True) for p in pk if p['height'] > 0]
    return out, sig


def resolutions(rts, fwhm_s):
    """Rs of neighbouring peaks (Rs = 1.18 dt / (w1 + w2), half-height widths in min)."""
    rts = np.asarray(rts, float); w = np.asarray(fwhm_s, float) / 60.0
    o = np.argsort(rts); rts, w = rts[o], w[o]
    if len(rts) < 2:
        return np.zeros(0), o
    return 1.18 * np.diff(rts) / (w[:-1] + w[1:]), o


# ===================================================================================== column / system / programme
@dataclass
class Column:
    length: float = 150.0          # mm
    id: float = 4.6                # mm
    dp: float = 5.0                # um
    eps_t: float = 0.65            # total porosity (V0 / geometric volume): ~0.65 fully porous, ~0.5 core-shell
    name: str = ''

    @property
    def volume_geom(self):         # mL
        return math.pi * (self.id / 20.0) ** 2 * (self.length / 10.0)

    @property
    def v0(self):                  # mL, dead volume
        return self.eps_t * self.volume_geom


@dataclass
class System:
    dwell_volume: float = 0.8      # mL (pump mixer + tubing before the column)
    temperature: float = 30.0      # degC
    organic: str = 'ACN'           # 'ACN' or 'MeOH'
    d_m: float = 1.0e-9            # m2/s, analyte diffusion coefficient in the mobile phase
    max_pressure: float = 400.0    # bar (instrument / column limit)
    mw: float = 300.0              # typical analyte molar mass, g/mol (to estimate S when only one run is available)
    t0_measured: float = 0.0       # min, 0 = calculate from the column (measured at flow_ref)
    flow_ref: float = 0.0          # mL/min at which t0_measured was determined (the first run's flow)
    detector: str = 'UV'           # 'UV' or 'MS' (ESI): MS adds checks on flow and mobile-phase additives
    additive: str = '0.1% formic acid'


B_DEFAULT = 783.0                  # K: -dH ~ 15 kJ/mol, about 2 % less retention per degC (typical small molecules)


def _tk(c):
    return c + 273.15


class Program:
    """Piecewise-linear gradient: points [(t_min, phi_fraction), ...]; constant before the first / after the last."""
    def __init__(self, points):
        pts = sorted((float(a), float(b)) for a, b in points)
        self.t = np.array([p[0] for p in pts]); self.phi = np.array([p[1] for p in pts])

    def __call__(self, t):
        return np.interp(t, self.t, self.phi)

    @property
    def phi0(self): return float(self.phi[0])

    @property
    def phif(self): return float(self.phi[-1])

    @property
    def tend(self): return float(self.t[-1])

    @property
    def _span(self):
        """(start, end, %B at the end) of the analytical gradient: from the end of an initial hold up to the highest %B,
        leaving out a much steeper ramp to a wash at the end (and the wash, return and re-equilibration after it)."""
        t, ph = self.t, self.phi
        i = int(np.argmax(ph))
        k = max(j for j in range(i + 1) if ph[j] == ph[0])
        rises = [j for j in range(k, i) if ph[j + 1] > ph[j]]
        top = i
        if rises:
            dur = lambda j: t[j + 1] - t[j]
            slope = lambda j: (ph[j + 1] - ph[j]) / max(dur(j), 1e-9)
            main = max(rises, key=dur)
            top = max(j for j in rises if slope(j) <= 4 * slope(main)) + 1
        return float(t[k]), float(t[top]), float(ph[top])

    @property
    def t_start(self): return self._span[0]

    @property
    def phi_top(self): return self._span[2]

    @property
    def tg(self):
        """Gradient time: from the end of the initial hold to the highest %B."""
        a, b, _ = self._span
        return b - a

    def slope(self, t, h=0.02):
        return (self(t + h) - self(t - h)) / (2 * h)

    def as_table(self):
        return [(float(a), float(b)) for a, b in zip(self.t, self.phi)]


_VISC = {'ACN': ([0, .1, .2, .3, .4, .5, .6, .8, 1.0], [0.89, 0.97, 0.96, 0.92, 0.82, 0.70, 0.58, 0.45, 0.37]),
         'MeOH': ([0, .1, .2, .3, .4, .5, .6, .7, .8, .9, 1.0], [0.89, 1.15, 1.40, 1.58, 1.62, 1.55, 1.40, 1.15, 0.90, 0.68, 0.54])}


def viscosity(phi, organic='ACN', temp=30.0):
    """Mixture viscosity in cP (25 degC tables, scaled to `temp`)."""
    x, y = _VISC.get(organic, _VISC['ACN'])
    return np.interp(phi, x, y) * np.exp(-0.019 * (temp - 25.0))


def pressure(col, flow, program, system):
    """Kozeny-Carman estimate (bar) at the most viscous composition the programme passes through."""
    phis = np.linspace(program.phi.min(), program.phi.max(), 40)
    eta = float(np.max(viscosity(phis, system.organic, system.temperature))) * 1e-2          # poise
    eps_e = 0.4
    area = math.pi * (col.id / 20.0) ** 2                                                      # cm2
    u_s = flow / 60.0 / area                                                                   # cm/s
    dp_cm = col.dp * 1e-4
    K = dp_cm ** 2 * eps_e ** 3 / (180.0 * (1 - eps_e) ** 2)
    return u_s * eta * (col.length / 10.0) / K / 1e6


def reduced_velocity(col, flow, system):
    area = math.pi * (col.id / 2.0) ** 2                                                       # mm2
    u_e = flow * 1000.0 / 60.0 / (area * 0.4)                                                  # mm/s interstitial
    return u_e * 1e-3 * (col.dp * 1e-6) / system.d_m


def plate_height_reduced(nu):
    return nu ** (1 / 3.0) + 2.0 / nu + 0.05 * nu


def plates_theory(col, flow, system):
    return col.length * 1e3 / (plate_height_reduced(reduced_velocity(col, flow, system)) * col.dp)


def flow_range(col, system):
    """(efficiency optimum, practical upper flow) in mL/min from the reduced velocity (nu ~ 3.7 optimum, ~10 practical)."""
    area = math.pi * (col.id / 2.0) ** 2
    per_nu = area * 0.4 * (system.d_m / (col.dp * 1e-6)) * 1e3 * 60.0 / 1000.0                  # mL/min per unit nu
    return 3.7 * per_nu, 10.0 * per_nu


def s_estimate(mw):
    """Snyder's rule of thumb S ~ 0.25 sqrt(M) for small molecules (about 4-6 for 200-500 g/mol)."""
    return 0.25 * math.sqrt(max(mw, 50.0))


def dead_time(col, flow, system):
    if system.t0_measured > 0:                             # a measured t0 scales with 1/flow
        return system.t0_measured * (system.flow_ref or flow) / flow
    return col.v0 / flow


# =============================================================================================== LSS retention engine
def retention(logkw, S, prog, t0, tD, tmax, dt=0.02):
    """Retention times of compounds (arrays logkw, S) in a gradient. Returns dict(tR, ke, phie, eluted).
    The grid step dt is refined by linear interpolation inside the crossing step."""
    logkw = np.atleast_1d(np.asarray(logkw, float)); S = np.atleast_1d(np.asarray(S, float))
    grid = np.arange(0.0, tmax + dt, dt)
    phi_in = prog(grid - tD)
    expo = logkw[:, None] - S[:, None] * phi_in[None, :]
    rate = 1.0 / (t0 * np.power(10.0, np.clip(expo, -6, 12)))                   # 1/(t0 k)
    cum = np.concatenate([np.zeros((rate.shape[0], 1)),
                          np.cumsum(0.5 * (rate[:, 1:] + rate[:, :-1]) * dt, axis=1)], axis=1)
    hit = cum >= 1.0
    eluted = hit.any(axis=1)
    idx = np.where(eluted, hit.argmax(axis=1), len(grid) - 1)
    i0 = np.maximum(idx - 1, 0)
    rows = np.arange(len(idx))
    c0, c1 = cum[rows, i0], cum[rows, idx]
    frac = np.where(c1 > c0, (1.0 - c0) / np.maximum(c1 - c0, 1e-12), 1.0)
    te = np.where(eluted, grid[i0] + np.clip(frac, 0, 1) * dt, grid[-1])
    phie = prog(te - tD)
    ke = np.power(10.0, logkw - S * phie)
    return dict(tR=te + t0, ke=ke, phie=phie, eluted=eluted)


def _solve_logkw(S, tr_obs, prog, t0, tD, tmax):
    f = lambda lk: retention([lk], [S], prog, t0, tD, tmax)['tR'][0] - tr_obs
    lo, hi = -3.0, 12.0
    if f(lo) > 0:
        return lo
    if f(hi) < 0:
        return hi
    return brentq(f, lo, hi, xtol=1e-4)


@dataclass
class Run:
    name: str
    t: np.ndarray
    y: np.ndarray
    flow: float = 1.0
    program: Program = None
    peaks: list = field(default_factory=list)
    noise: float = 0.0
    temperature: float = None      # degC of this run (None: the system's)
    organic: str = None            # 'ACN' / 'MeOH' of this run (None: the system's)
    pda: tuple = None              # (t, wl, A) when the run has PDA spectra: peaks get their UV-vis spectrum
    ms: tuple = None               # (t_min, [(mz, intensity), ...]) of the MS scans: peaks get their main ions

    def used(self):
        return sorted([p for p in self.peaks if p.get('use', True)], key=lambda p: p['rt'])


def run_temp(r, system):
    return r.temperature if r.temperature is not None else system.temperature


def run_organic(r, system):
    return r.organic or system.organic


def logkw_at(fit, T):
    """log kw of the fitted compounds at T degC."""
    return np.asarray(fit['logkw']) + np.asarray(fit.get('B', B_DEFAULT)) * (1 / _tk(T) - 1 / _tk(fit.get('Tref', T)))


# ------------------------------------------------------------------ what a peak is: UV-vis spectrum, main ions, name
def peak_features(run, n_ions=8):
    """Give the run's peaks their apex UV-vis spectrum ('spec', on library.GRID, scaled to 1) and the m/z of their
    strongest ions ('ions'), from the run's PDA and MS data when it has them."""
    if run.pda is not None and len(run.pda[1]) >= 5:
        from peak_tools import clean_apex
        import library
        t, wl, Am = run.pda
        for p in run.peaks:
            try:
                w2, sp = clean_apex(np.asarray(t), np.asarray(wl), Am, p)
                p['spec'] = library.to_grid(w2, sp)
            except (ValueError, IndexError, KeyError):
                pass
    if run.ms is not None and len(run.ms[0]):
        tm, scans = run.ms
        for p in run.peaks:
            j = int(np.argmin(np.abs(np.asarray(tm) - p['rt'])))
            rows = scans[max(0, j - 1):j + 2]
            mz = np.concatenate([np.asarray(m, float) for m, _i in rows]) if rows else np.zeros(0)
            it = np.concatenate([np.asarray(i, float) for _m, i in rows]) if rows else np.zeros(0)
            if len(mz):
                g = np.round(mz, 1); u, inv = np.unique(g, return_inverse=True); tot = np.bincount(inv, weights=it)
                p['ions'] = [float(x) for x in u[np.argsort(tot)[::-1][:n_ions]]]


def has_identity(runs):
    return any(p.get('name') or p.get('spec') is not None or p.get('ions') for r in runs for p in r.peaks)


def peak_distance(a, b, mz_tol=0.5):
    """How unlike two peaks are (0 = the same compound) from their names, UV-vis spectra and ions; None when they
    carry nothing to compare. A spectrum similarity of 950 / 1000 adds 1; no shared main ion adds 2."""
    na, nb = (a.get('name') or '').strip().lower(), (b.get('name') or '').strip().lower()
    if na and nb:
        return 0.0 if na == nb else 5.0
    d, n = 0.0, 0
    sa, sb = a.get('spec'), b.get('spec')
    if sa is not None and sb is not None:
        from peak_tools import similarity
        ok = np.isfinite(sa) & np.isfinite(sb) & ((sa > 0.05) | (sb > 0.05))
        if ok.sum() >= 5:
            sim = similarity(sa, sb, ok)
            d += max(0.0, (1000.0 - sim) / 50.0); n += 1
    ia, ib = a.get('ions') or [], b.get('ions') or []
    if ia and ib:
        top = ia[:3]
        shared = sum(any(abs(x - y) <= mz_tol for y in ib) for x in top) / len(top)
        d += 2.0 * (1.0 - shared); n += 1
    return d if n else None


def matched_sets(runs, mode='order', notes=None):
    """Ticked peaks of every run, aligned to the compounds of the first run. mode 'order': i-th peak = i-th compound.
    mode 'area': match by peak area x flow (the same injection gives the same amount of compound in every run,
    so this survives changes of elution order). mode 'identity': match by name, UV-vis spectrum and main ions (what
    the peak is), area where a peak carries none of them. mode 'auto': identity when the peaks carry any, else order.
    Needs the same number of ticked peaks in every run. Doubtful pairs are reported in `notes`."""
    sets = [r.used() for r in runs]
    n = len(sets[0])
    if any(len(x) != n for x in sets):
        raise ValueError('The runs have different numbers of ticked peaks: ' + ', '.join(
            f'{r.name}: {len(x)}' for r, x in zip(runs, sets)) + '. Tick the same compounds in every run.')
    if mode == 'auto':
        mode = 'identity' if len(runs) > 1 and has_identity(runs) else 'order'
    if mode == 'identity' and len(runs) > 1:
        from scipy.optimize import linear_sum_assignment
        new = [sets[0]]
        for r, x in zip(runs[1:], sets[1:]):
            C = np.zeros((n, n))
            for i, a in enumerate(sets[0]):
                for j, b in enumerate(x):
                    d = peak_distance(a, b)
                    if d is None:                              # nothing to compare: amount (area x flow)
                        d = abs(math.log(max(a['area_min'], 1e-12) * runs[0].flow / (max(b['area_min'], 1e-12) * r.flow)))
                    C[i, j] = d + 0.01 * abs(i - j)          # ties: keep the elution order
            ii, jj = linear_sum_assignment(C)
            new.append([x[jj[k]] for k in np.argsort(ii)])
            if notes is not None:
                for k in range(n):
                    if C[k, jj[list(ii).index(k)]] > 1.5:
                        notes.append(f'Compound {k + 1} (run 1, {sets[0][k]["rt"]:.2f} min) was paired with the peak at '
                                     f'{x[jj[list(ii).index(k)]]["rt"]:.2f} min in "{r.name}", but their spectra / ions differ: check it.')
        return new
    if mode == 'area' and len(runs) > 1:
        from scipy.optimize import linear_sum_assignment
        a0 = np.log([max(p['area_min'], 1e-12) * runs[0].flow for p in sets[0]])
        new = [sets[0]]
        for r, x in zip(runs[1:], sets[1:]):
            a = np.log([max(p['area_min'], 1e-12) * r.flow for p in x])
            i, j = linear_sum_assignment(np.abs(a0[:, None] - a[None, :]))
            new.append([x[j[k]] for k in np.argsort(i)])
        sets = new
    return sets


def fit_lss(runs, col, system, s_fixed=None, match='order'):
    """Fit logkw and S for each matched peak. With one run S is estimated from the molar mass; with two or more runs
    of different gradient time S is fitted; with runs at two or more temperatures (three runs or more) the
    temperature coefficient B is fitted too. log kw refers to the temperature of run 1 (Tref).
    Returns dict(logkw, S, B, Tref, residual, notes, multi, multi_T, obs, sets)."""
    notes = []
    sets = matched_sets(runs, match, notes)
    n = len(sets[0])
    if n == 0:
        raise ValueError('No peaks ticked.')
    ctx = []
    for r in runs:
        t0 = dead_time(col, r.flow, system); tD = system.dwell_volume / r.flow
        ctx.append((r.program, t0, tD))
    temps = [run_temp(r, system) for r in runs]; Tref = temps[0]
    dT = [1 / _tk(T) - 1 / _tk(Tref) for T in temps]
    obs = np.array([[p['rt'] for p in s] for s in sets])       # runs x compounds
    S0 = s_fixed if s_fixed is not None else s_estimate(system.mw)
    logkw = np.zeros(n); S = np.full(n, S0); B = np.full(n, B_DEFAULT); res = np.zeros(n)
    multi = len(runs) >= 2
    n_temps = len({round(T, 1) for T in temps})
    multi_T = n_temps >= 2 and len(runs) >= 3
    if n_temps >= 2 and not multi_T:
        notes.append('Runs at two temperatures but only two runs: the temperature effect needs at least three (e.g. two '
                     'gradient times at one temperature and one run at another); a typical value was used.')
    if multi:
        same_T = [r.program.tg for r, T in zip(runs, temps) if round(T, 1) == round(Tref, 1)]
        tg = same_T if len(same_T) >= 2 else [r.program.tg for r in runs]
        if max(tg) / max(min(tg), 1e-9) < 1.3:
            notes.append('The gradient times of the runs are very similar (ratio < 1.3): S cannot be separated from '
                         'logkw reliably. Use runs with at least a 2x different gradient time.')
    for i in range(n):
        tm = [1.6 * obs[r, i] + 5 for r in range(len(runs))]
        lk0 = _solve_logkw(S0, obs[0, i], *ctx[0], tm[0])
        if not multi:
            logkw[i] = lk0
            res[i] = abs(retention([lk0], [S0], *ctx[0], tm[0])['tR'][0] - obs[0, i])
            continue
        free = [True, True, multi_T]

        def full(q):
            q = list(q); return [q.pop(0), q.pop(0), q.pop(0) if multi_T else B_DEFAULT]

        def resid(q):
            lk, s_, b_ = full(q)
            return np.array([retention([lk + b_ * dT[r]], [s_], *ctx[r], tm[r])['tR'][0] - obs[r, i] for r in range(len(runs))])
        x0 = [lk0, S0] + ([B_DEFAULT] if multi_T else [])
        lo = [-3, 0.3] + ([-3000] if multi_T else []); hi = [12, 30] + ([6000] if multi_T else [])
        sol = least_squares(resid, x0, bounds=(lo, hi), xtol=1e-8, ftol=1e-8)
        logkw[i], S[i], B[i] = full(sol.x)
        res[i] = float(np.max(np.abs(sol.fun)))
    if multi:
        bad = [i + 1 for i in range(n) if not 1.0 <= S[i] <= 15.0]
        if bad:
            notes.append(f'Compounds {bad}: fitted S outside 1-15 (check that the peaks are matched correctly across runs).')
        if np.max(res) > 0.05:
            notes.append(f'Largest retention-time misfit {np.max(res):.3f} min: the LSS model fits poorly for some compound '
                         '(peaks mismatched, ionisable compound, or gradient not as entered).')
    else:
        notes.append(f'Only one run: S fixed at {S0:.1f} (from a molar mass of {system.mw:g} g/mol) for every compound. '
                     'Predictions are indicative; a second run with a different gradient time makes them much better.')
    return dict(logkw=logkw, S=S, B=B, Tref=Tref, residual=res, notes=notes, multi=multi, multi_T=multi_T, obs=obs,
                sets=sets, temps=temps)


# ================================================================================================ peak widths / Rs
def efficiency_factor(runs, fit, col, system):
    """Ratio of the plate number seen in the runs to the theoretical plate number of the column at that flow
    (extra-column and kinetic losses). Calibrated from the half-height widths of the ticked peaks."""
    ratios = []
    for r, ps in zip(runs, fit['sets']):
        t0 = dead_time(col, r.flow, system); tD = system.dwell_volume / r.flow
        m = retention(logkw_at(fit, run_temp(r, system)), fit['S'], r.program, t0, tD, 1.6 * max(p['rt'] for p in ps) + 5)
        sig_obs = np.array([p['fwhm_s'] / 60.0 / 2.355 for p in ps])
        sig_mod = sigma_model(m, fit['S'], r.program, t0, 1.0, tD)
        ok = np.isfinite(sig_obs) & (sig_obs > 0) & (sig_mod > 0)
        if ok.any():
            n_obs = (sig_mod[ok] / sig_obs[ok]) ** 2          # sigma_model(N=1) = sigma at N=1 -> N = (s1/s_obs)^2
            ratios.append(np.median(n_obs) / plates_theory(col, r.flow, system))
    return float(np.median(ratios)) if ratios else 0.7


def sigma_model(m, S, prog, t0, n_plates, tD):
    """Peak standard deviation (min) = G t0 (1+ke)/sqrt(N); G is the gradient compression factor."""
    ke = m['ke']; te = m['tR'] - t0
    b = S * np.abs(prog.slope(te - tD)) * t0
    p = 1.15 * b * ke / (1 + ke)
    G = np.sqrt(1 + p + p * p / 3.0) / (1 + p)
    return G * t0 * (1 + ke) / math.sqrt(n_plates)


def predict(fit, prog, flow, col, system, eff, tmax=None, temperature=None, targets=None):
    """Predicted retention times, widths and neighbour resolutions for a programme, flow and temperature (default:
    run 1's). targets: compound indices that matter - rs_min is then the smallest Rs of a pair holding one of them."""
    T = fit.get('Tref', system.temperature) if temperature is None else temperature
    t0 = dead_time(col, flow, system)
    tD = system.dwell_volume / flow
    tm = tmax if tmax is not None else prog.tend + tD + t0 + 15.0
    m = retention(logkw_at(fit, T), fit['S'], prog, t0, tD, tm)
    N = max(eff * plates_theory(col, flow, replace(system, temperature=T)), 50.0)
    sig = sigma_model(m, fit['S'], prog, t0, N, tD)
    order = np.argsort(m['tR'])
    tr, sg = m['tR'][order], sig[order]
    rs = 0.5 * np.diff(tr) / (sg[:-1] + sg[1:]) if len(tr) > 1 else np.zeros(0)
    keep = (np.array([order[k] in targets or order[k + 1] in targets for k in range(len(rs))], bool)
            if targets else np.ones(len(rs), bool))
    rs_t = rs[keep] if keep.any() else rs
    return dict(tR=m['tR'], sigma=sig, ke=m['ke'], phie=m['phie'], eluted=m['eluted'], rs=rs, order=order,
                rs_min=float(rs_t.min()) if len(rs_t) else float('inf'), t0=t0, tD=tD, N=N, temperature=T)


# ==================================================================================================== optimisation
@dataclass
class Goals:
    rs_target: float = 1.8
    max_runtime: float = 30.0      # min, last peak must elute before this
    flow_min: float = 0.2
    flow_max: float = 1.5
    phi_min: float = 0.05
    phi_max: float = 0.95
    segmented: bool = False
    reequil_cv: float = 8.0        # column volumes (V0-based) for re-equilibration
    fix_flow: bool = False         # keep the current flow (only change the gradient)
    targets: tuple = ()            # compound indices that must be resolved (empty: all of them)
    temp_vary: bool = False        # let the temperature change too (needs B fitted: runs at 2+ temperatures)
    temp_min: float = 25.0
    temp_max: float = 60.0


def program_from_params(x, goals):
    phi0, dphi, tG, flow = x[0], x[1], x[2], x[3]
    phif = min(phi0 + dphi, goals.phi_max)
    if goals.segmented:
        tm, rho = x[4], x[5]
        phim = phi0 + rho * (phif - phi0)
        return Program([(0, phi0), (tm * tG, phim), (tG, phif)]), flow
    return Program([(0, phi0), (tG, phif)]), flow


def optimise(fit, base_run, col, system, goals, eff, seed=1, maxiter=45):
    """Search gradient start/end %B, gradient time, flow (and an optional two-slope shape) for the shortest run that
    reaches the target Rs, within the pressure limit. Returns dict(program, flow, pred, score, x)."""
    flow0 = base_run.flow
    lo = [goals.phi_min, 0.05, 2.0, goals.flow_min]
    hi = [goals.phi_max - 0.05, goals.phi_max - goals.phi_min, max(goals.max_runtime * 1.5, 5.0), goals.flow_max]
    if goals.fix_flow:
        lo[3], hi[3] = flow0 * 0.999, flow0 * 1.001
    if goals.segmented:
        lo += [0.15, 0.1]; hi += [0.85, 0.9]
    vary_T = goals.temp_vary and fit.get('multi_T', False)
    if vary_T:
        lo.append(goals.temp_min); hi.append(goals.temp_max)
    tlim = goals.max_runtime
    tgt = tuple(goals.targets) or None
    T_of = lambda x: float(x[-1]) if vary_T else fit.get('Tref', system.temperature)

    def cost(x):
        prog, F = program_from_params(x, goals)
        T = T_of(x)
        pr = predict(fit, prog, F, col, system, eff, tmax=tlim * 1.6 + 10, temperature=T, targets=tgt)
        last = float(np.max(pr['tR']))
        P = pressure(col, F, prog, replace(system, temperature=T))
        unel = int(np.sum(~pr['eluted']))
        rs = pr['rs_min'] if np.isfinite(pr['rs_min']) else goals.rs_target
        c = last / tlim + 25.0 * max(0.0, goals.rs_target - rs) + 50.0 * max(0.0, P / system.max_pressure - 1.0) \
            + 50.0 * max(0.0, (last - tlim) / tlim) + 100.0 * unel
        return c
    sol = differential_evolution(cost, list(zip(lo, hi)), seed=seed, maxiter=maxiter, popsize=14, tol=1e-4,
                                 polish=False, updating='immediate')
    prog, F = program_from_params(sol.x, goals)
    T = T_of(sol.x)
    pr = predict(fit, prog, F, col, system, eff, tmax=tlim * 1.6 + 10, temperature=T, targets=tgt)
    return dict(program=prog, flow=F, pred=pr, x=sol.x, pressure=pressure(col, F, prog, replace(system, temperature=T)),
                cost=float(sol.fun), temperature=T)


def method_table(prog, flow, col, goals, wash_min=2.0):
    """Full method rows (time, %B, flow): gradient, wash at the end composition, return and re-equilibration."""
    v0 = col.v0
    t_eq = max(goals.reequil_cv * v0 / flow, 1.0)
    rows = [(round(t, 2), round(100 * p, 1), round(flow, 3)) for t, p in prog.as_table()]
    t_end = rows[-1][0]
    rows.append((round(t_end + wash_min, 2), round(100 * min(prog.phif + 0.05, 1.0), 1), round(flow, 3)))
    rows.append((round(t_end + wash_min + 0.1, 2), round(100 * prog.phi0, 1), round(flow, 3)))
    rows.append((round(t_end + wash_min + 0.1 + t_eq, 2), round(100 * prog.phi0, 1), round(flow, 3)))
    return rows


# ================================================================================================= rule-of-thumb advice
def advise(runs, fit, col, system, goals, eff):
    """Plain-language suggestions from the run(s): gradient window, steepness, resolution, flow, pressure, equilibration."""
    base = runs[0]; ps = base.used(); out = []
    flow = base.flow; prog = base.program
    t0 = dead_time(col, flow, system); tD = system.dwell_volume / flow
    tg = prog.tg; ts = prog.t_start; ptop = prog.phi_top
    pr = predict(fit, prog, flow, col, system, eff, tmax=max(p['rt'] for p in ps) * 1.6 + 5)
    ke = pr['ke']; phie = pr['phie']
    kmed = float(np.median(ke))
    N_obs = eff * plates_theory(col, flow, system)
    out.append(f"Column: dead volume V0 = {col.v0:.2f} mL, t0 = {t0:.2f} min at {flow:g} mL/min; dwell time {tD:.2f} min "
               f"({100 * tD / max(tg, 1e-9):.0f}% of the gradient time). Estimated pressure {pressure(col, flow, prog, system):.0f} bar.")
    out.append(f"Peaks ticked: {len(ps)}. Median retention factor at elution k* = {kmed:.1f} (a good gradient has k* of about 2-10). "
               f"Compounds elute between {100 * phie.min():.0f}% and {100 * phie.max():.0f}% B.")
    # window
    lo_b = max(goals.phi_min, phie.min() - 0.06); hi_b = min(goals.phi_max, phie.max() + 0.06)
    if (prog.phi0 < lo_b - 0.08) or (ptop > hi_b + 0.12):
        out.append(f"Gradient window: the programme runs {100 * prog.phi0:.0f} -> {100 * ptop:.0f}% B but everything elutes between "
                   f"{100 * phie.min():.0f} and {100 * phie.max():.0f}% B. Try {100 * lo_b:.0f} -> {100 * hi_b:.0f}% B: the same gradient time "
                   f"then gives a shallower slope over the useful range (better resolution) or the same slope in less time "
                   f"(about {tg * (hi_b - lo_b) / max(ptop - prog.phi0, 1e-9):.1f} min instead of {tg:.1f} min).")
    first = ps[0]['rt']
    if first - t0 - tD < 0.5 * t0 or ke.min() < 1.0:
        out.append(f"The first peak elutes early (k* = {ke.min():.1f}): it has little retention at the start. Lower the initial %B by 5-10 points "
                   "or add a short isocratic hold at the start.")
    if kmed < 2.0:
        out.append(f"k* is low ({kmed:.1f}): the gradient is steep for this column. Lengthening it by about x{min(2.5 / max(kmed, 0.3), 4):.1f} "
                   "improves resolution; or use a longer / smaller-particle column.")
    elif kmed > 10.0:
        out.append(f"k* is high ({kmed:.1f}): the gradient is shallower than needed, and the run could be shortened (roughly x{max(6.0 / kmed, 0.3):.1f} "
                   "in gradient time) with little loss of resolution.")
    # resolution
    rs, order = resolutions([p['rt'] for p in ps], [p['fwhm_s'] for p in ps])
    if np.isfinite(rs).any():                            # a pair without a measurable width has no Rs
        j = int(np.nanargmin(rs)); srt = [ps[o] for o in order]
        out.append(f"Critical pair (observed): peaks at {srt[j]['rt']:.2f} and {srt[j + 1]['rt']:.2f} min, Rs = {rs[j]:.2f} "
                   f"(target {goals.rs_target:g}); {int(np.sum(rs < 1.5))} of {int(np.isfinite(rs).sum())} neighbouring pairs have Rs < 1.5.")
        if rs[j] < goals.rs_target:
            best = None
            for f in (1.25, 1.5, 2, 3, 4):
                p2 = Program([(ts, prog.phi0), (ts + tg * f, ptop)])
                q = predict(fit, p2, flow, col, system, eff, tmax=tg * f * 1.6 + 30)
                if q['rs_min'] >= goals.rs_target:
                    best = (f, q); break
            if best:
                out.append(f"Model estimate: a gradient time of about {tg * best[0]:.1f} min (x{best[0]:g}) is predicted to reach Rs {goals.rs_target:g} "
                           f"for the critical pair, if its selectivity allows it.")
            elif not fit['multi']:
                out.append("With a single run the model gives every compound the same S, so it cannot say whether this pair can be pulled apart by a "
                           "different gradient time. Run the sample at a second gradient time (2-3x different) and add it in tab 1: the model then fits "
                           "S per compound and can tell.")
            else:
                q = predict(fit, Program([(ts, prog.phi0), (ts + tg * 4, ptop)]), flow, col, system, eff, tmax=tg * 6 + 30)
                out.append(f"Even a 4x longer gradient is predicted to give Rs = {q['rs_min']:.2f} only: the pair is limited by selectivity, "
                           "not by gradient steepness. Change the organic modifier (ACN <-> MeOH), temperature (+/- 10 degC), pH or the column chemistry.")
    # efficiency
    nth = plates_theory(col, flow, system)
    if eff < 0.5:
        out.append(f"Observed efficiency is only {100 * eff:.0f}% of the theoretical plate number ({nth:.0f}): look for extra-column volume (long or wide "
                   "tubing, large detector cell), injection volume or sample solvent stronger than the starting mobile phase, or a column losing efficiency.")
    flo, fhi = flow_range(col, system)
    P = pressure(col, flow, prog, system)
    out.append(f"Flow: efficiency optimum for this column is near {flo:.2f} mL/min; for gradients 1.5-2.5x the optimum costs little efficiency "
               f"(about {min(fhi, 2.5 * flo):.2f} mL/min). You run at {flow:g} mL/min ({P:.0f} bar of {system.max_pressure:.0f} bar allowed). "
               + ("Pressure is above the limit: lower the flow or the temperature-viscosity combination."
                  if P > system.max_pressure else
                  ("Pressure leaves room to go faster (more flow, then shorter gradient time to keep the same k*)."
                   if P < 0.5 * system.max_pressure and flow < fhi else "")))
    if tD > 0.1 * tg:
        out.append(f"The dwell volume ({system.dwell_volume:.2f} mL) delays the gradient by {tD:.2f} min, which is large against the gradient time; "
                   "expect a shifted/steeper start and poor transfer between instruments. A short initial hold or a smaller mixer helps.")
    teq = goals.reequil_cv * col.v0 / flow
    out.append(f"Re-equilibrate with about {goals.reequil_cv:g} column volumes = {teq:.1f} min at {flow:g} mL/min; cycle time = gradient + wash + equilibration.")
    if fit.get('multi_T'):
        Bm = np.asarray(fit['B']); Tr = fit['Tref']
        per_deg = 100 * (1 - 10 ** (-float(np.median(Bm)) * (1 / _tk(Tr) - 1 / _tk(Tr + 1))))
        out.append(f"Temperature (fitted from runs at {', '.join(f'{T:g}' for T in sorted(set(fit['temps'])))} degC): retention falls by "
                   f"{per_deg:.1f}% per degC on median; "
                   f"B differs between compounds by up to {float(Bm.max() - Bm.min()):.0f} K, so temperature "
                   + ("changes the selectivity: let the optimiser vary it (tab 3)." if Bm.max() - Bm.min() > 150 else
                      "changes retention more than selectivity here."))
    out += ms_checks(system, flow, col)
    return out


def transfer(col_old, flow_old, prog_old, system, col_new, flow_new=None):
    """Move a method to another column keeping the gradient steepness b (same number of column volumes of gradient)."""
    f_new = flow_new if flow_new else flow_old * (col_new.id / col_old.id) ** 2          # same linear velocity
    scale = (col_new.v0 / col_old.v0) * (flow_old / f_new)                                  # time scale of the gradient
    pts = [(t * scale, p) for t, p in prog_old.as_table()]
    return Program(pts), f_new


# ===================================================================================== maps, robustness, dwell, export
def resolution_map(fit, phif, flow, col, system, eff, tgs, phi0s, targets=None, temperature=None):
    """Predicted smallest Rs (and last retention time) over a grid of gradient times (columns) and start %B (rows),
    for linear gradients from phi0 to phif at this flow and temperature. Returns (Rs, last), NaN where phi0 >= phif."""
    R = np.full((len(phi0s), len(tgs)), np.nan); L = np.full_like(R, np.nan)
    tmax_of = lambda tg: tg * 1.6 + dead_time(col, flow, system) + system.dwell_volume / flow + 20
    for i, p0 in enumerate(phi0s):
        for j, tg in enumerate(tgs):
            if p0 >= phif - 0.01:
                continue
            pr = predict(fit, Program([(0, p0), (tg, phif)]), flow, col, system, eff, tmax=tmax_of(tg),
                         temperature=temperature, targets=targets)
            R[i, j] = pr['rs_min'] if np.isfinite(pr['rs_min']) else np.nan
            L[i, j] = float(np.max(pr['tR'])) if pr['eluted'].all() else np.inf
    return R, L


def robustness(fit, prog, flow, col, system, eff, targets=None, temperature=None, dphi=0.02, dtd=0.5, dT=2.0, dflow=0.05):
    """How the predicted smallest Rs and the last retention time move when the method drifts: %B +/- dphi (mixing),
    dwell time +/- dtd min (another instrument), temperature +/- dT, flow +/- dflow (fraction).
    Returns [dict(label, rs_min, last, d_rs)], the nominal method first."""
    T = fit.get('Tref', system.temperature) if temperature is None else temperature
    tm = prog.tend * 1.6 + 30

    def one(label, p=prog, F=flow, sy=system, TT=T):
        pr = predict(fit, p, F, col, sy, eff, tmax=tm, temperature=TT, targets=targets)
        return dict(label=label, rs_min=pr['rs_min'], last=float(np.max(pr['tR'])))
    shift = lambda d: Program([(t, min(max(ph + d, 0.0), 1.0)) for t, ph in prog.as_table()])
    rows = [one('nominal')]
    rows += [one(f'%B {sgn}{100 * dphi:g} points', p=shift(d)) for sgn, d in (('+', dphi), ('-', -dphi))]
    rows += [one(f'dwell time {sgn}{dtd:g} min', sy=replace(system, dwell_volume=max(system.dwell_volume + d * flow, 0.0)))
             for sgn, d in (('+', dtd), ('-', -dtd))]
    rows += [one(f'temperature {sgn}{dT:g} degC', TT=T + d) for sgn, d in (('+', dT), ('-', -dT))]
    rows += [one(f'flow {sgn}{100 * dflow:g}%', F=flow * (1 + d)) for sgn, d in (('+', dflow), ('-', -dflow))]
    for r in rows:
        r['d_rs'] = r['rs_min'] - rows[0]['rs_min']
    return rows


def dwell_from_step(t, y, t_step, flow, v0=0.0):
    """Dwell volume (mL) from a 0 -> 100 % B step with a UV-absorbing B (e.g. 0.1 % acetone): the time the trace reaches
    half of its rise, less the step time, times the flow, less the column dead volume v0 when a column was in place."""
    t = np.asarray(t, float); y = np.asarray(y, float)
    from pda_tools import smooth
    ys = smooth(y, 9)
    after = t >= t_step
    if after.sum() < 10:
        raise ValueError('The step time is after the end of the trace.')
    lo = float(np.median(ys[after][:max(5, after.sum() // 20)])); hi = float(np.median(ys[-max(5, len(ys) // 10):]))
    if hi - lo <= 0:
        raise ValueError('The trace does not rise after the step: is this a step run with a UV-absorbing B?')
    k = np.where(after & (ys >= lo + 0.5 * (hi - lo)))[0]
    if not len(k):
        raise ValueError('The trace never reaches half of its rise.')
    i = int(k[0]); t50 = t[i - 1] + (lo + 0.5 * (hi - lo) - ys[i - 1]) / max(ys[i] - ys[i - 1], 1e-12) * (t[i] - t[i - 1])
    return max((t50 - t_step) * flow - v0, 0.0)


def fit_dwell(runs, col, system, match='auto', vmax=5.0):
    """The dwell volume that makes the retention model fit all runs best (needs runs with different gradients, best
    three or more). Returns (dwell volume, rms misfit in min)."""
    def misfit(vd):
        try:
            f = fit_lss(runs, col, replace(system, dwell_volume=float(vd)), match=match)
            return float(np.sqrt(np.mean(np.asarray(f['residual']) ** 2)))
        except Exception:
            return 1e3
    grid = np.arange(0.0, vmax + 1e-9, 0.25)
    vals = [misfit(v) for v in grid]
    k = int(np.argmin(vals))
    fine = np.linspace(max(grid[k] - 0.25, 0.0), min(grid[k] + 0.25, vmax), 11)
    vals2 = [misfit(v) for v in fine]
    j = int(np.argmin(vals2))
    return float(fine[j]), float(vals2[j])


def labsolutions_program(rows, temperature=None):
    """The method rows (time, %B, flow) as a LabSolutions-style pump time programme (tab-separated: Time, Module,
    Command, Value), ending with the controller's Stop."""
    out = ['Time\tModule\tCommand\tValue']
    if temperature is not None:
        out.append(f'0.01\tOven\tOven Temp.\t{temperature:.0f}')
    flow = None
    for t, b, f in rows:
        tt = max(float(t), 0.01)
        if f != flow:
            out.append(f'{tt:.2f}\tPumps\tTotal Flow\t{f:g}'); flow = f
        out.append(f'{tt:.2f}\tPumps\tPump B Conc.\t{b:g}')
    out.append(f'{max(float(rows[-1][0]), 0.01) + 0.01:.2f}\tController\tStop')
    return '\n'.join(out)


NONVOLATILE = ('phosphate', 'sulfate', 'sulphate', 'borate', 'citrate', 'tris', 'hepes', 'mops', 'sds', 'perchlorate',
               'edta', 'nacl', 'kcl', 'sodium', 'potassium', 'ion pair', 'heptanesulfon', 'octanesulfon')


def ms_checks(system, flow, col):
    """Plain-language checks for LC-MS (ESI): mobile-phase additives and the flow into the source."""
    if system.detector != 'MS':
        return []
    out = []
    add = (system.additive or '').lower()
    if any(w in add for w in NONVOLATILE):
        out.append(f'LC-MS: "{system.additive}" is not volatile: it deposits in the ion source and suppresses ionisation. '
                   'Use formic or acetic acid, ammonium formate or ammonium acetate (5-10 mM) instead.')
    if 'tfa' in add or 'trifluoro' in add:
        out.append('LC-MS: TFA suppresses ESI signals strongly (ion pairing). 0.1% formic acid, or difluoroacetic acid '
                   'when peak shape needs it, keeps most of the signal.')
    if 'triethylamine' in add or re.search(r'\btea\b', add):
        out.append('LC-MS: triethylamine stays in the source and suppresses positive-mode ions for a long time after use.')
    m = re.search(r'(\d+(?:[.,]\d+)?)\s*mm\b', add)
    if m and float(m.group(1).replace(',', '.')) > 20:
        out.append(f'LC-MS: {m.group(1)} mM of buffer is a lot for ESI; 5-10 mM is usually enough and keeps the source cleaner.')
    if flow > 0.6:
        f21 = flow * (2.1 / col.id) ** 2
        out.append(f'LC-MS: {flow:g} mL/min is more than an ESI source desolvates well (about 0.2-0.5 mL/min is best). Split the '
                   f'flow after the column (e.g. 1:{max(2, round(flow / 0.4))}), or transfer the method to a 2.1 mm column '
                   f'(about {f21:.2f} mL/min, tab Transfer) for more signal.')
    return out
