"""
advisor_core.py - calculations behind the method advisor (no GUI).

Model: Linear Solvent Strength (LSS) theory, the standard description of reversed-phase gradient elution.
    log10 k(phi) = log10 kw - S * phi            phi = volume fraction of organic (0-1)
A solute migrates at 1/(1+k) of the mobile-phase speed; in a gradient k falls with time, so it elutes when
    integral_0^te  dt / (t0 * k(phi_in(t)))  =  1 ,      phi_in(t) = programme(t - tD),   tR = te + t0
(tD = dwell time = dwell volume / flow, t0 = column dead time). Everything here is an approximation meant for
method development, not a substitute for the confirmation run.

Units: time in min, flow in mL/min, lengths in mm, particle size in um, pressure in bar, phi as a fraction.
"""
import io
import math
import re
from dataclasses import dataclass, field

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
        y, _ = correct_baseline(y, 'asls', 1e7, 1e-3, 'positive')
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

    def used(self):
        return sorted([p for p in self.peaks if p.get('use', True)], key=lambda p: p['rt'])


def matched_sets(runs, mode='order'):
    """Ticked peaks of every run, aligned to the compounds of the first run. mode 'order': i-th peak = i-th compound.
    mode 'area': match by peak area x flow (the same injection gives the same amount of compound in every run,
    so this survives changes of elution order); needs the same number of ticked peaks in every run."""
    sets = [r.used() for r in runs]
    n = len(sets[0])
    if any(len(x) != n for x in sets):
        raise ValueError('The runs have different numbers of ticked peaks: ' + ', '.join(
            f'{r.name}: {len(x)}' for r, x in zip(runs, sets)) + '. Tick the same compounds in every run.')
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
    """Fit logkw and S for each matched peak (matched by elution order). With one run S is estimated
    from the molar mass; with two or more runs of different gradient time S is fitted.
    Returns dict(logkw, S, residual, notes, mode)."""
    notes = []
    sets = matched_sets(runs, match)
    n = len(sets[0])
    if n == 0:
        raise ValueError('No peaks ticked.')
    ctx = []
    for r in runs:
        t0 = dead_time(col, r.flow, system); tD = system.dwell_volume / r.flow
        ctx.append((r.program, t0, tD))
    obs = np.array([[p['rt'] for p in s] for s in sets])       # runs x compounds
    S0 = s_fixed if s_fixed is not None else s_estimate(system.mw)
    logkw = np.zeros(n); S = np.full(n, S0); res = np.zeros(n)
    multi = len(runs) >= 2
    if multi:
        tg = [r.program.tend - r.program.t[0] for r in runs]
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

        def resid(p):
            return np.array([retention([p[0]], [p[1]], *ctx[r], tm[r])['tR'][0] - obs[r, i] for r in range(len(runs))])
        sol = least_squares(resid, [lk0, S0], bounds=([-3, 0.3], [12, 30]), xtol=1e-8, ftol=1e-8)
        logkw[i], S[i] = sol.x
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
    return dict(logkw=logkw, S=S, residual=res, notes=notes, multi=multi, obs=obs, sets=sets)


# ================================================================================================ peak widths / Rs
def efficiency_factor(runs, fit, col, system):
    """Ratio of the plate number seen in the runs to the theoretical plate number of the column at that flow
    (extra-column and kinetic losses). Calibrated from the half-height widths of the ticked peaks."""
    ratios = []
    for r, ps in zip(runs, fit['sets']):
        t0 = dead_time(col, r.flow, system); tD = system.dwell_volume / r.flow
        m = retention(fit['logkw'], fit['S'], r.program, t0, tD, 1.6 * max(p['rt'] for p in ps) + 5)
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


def predict(fit, prog, flow, col, system, eff, tmax=None):
    """Predicted retention times, widths and neighbour resolutions for a programme and flow."""
    t0 = dead_time(col, flow, system)
    tD = system.dwell_volume / flow
    tm = tmax if tmax is not None else prog.tend + tD + t0 + 15.0
    m = retention(fit['logkw'], fit['S'], prog, t0, tD, tm)
    N = max(eff * plates_theory(col, flow, system), 50.0)
    sig = sigma_model(m, fit['S'], prog, t0, N, tD)
    order = np.argsort(m['tR'])
    tr, sg = m['tR'][order], sig[order]
    rs = 0.5 * np.diff(tr) / (sg[:-1] + sg[1:]) if len(tr) > 1 else np.zeros(0)
    return dict(tR=m['tR'], sigma=sig, ke=m['ke'], phie=m['phie'], eluted=m['eluted'], rs=rs, order=order,
                rs_min=float(rs.min()) if len(rs) else float('inf'), t0=t0, tD=tD, N=N)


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
    tlim = goals.max_runtime

    def cost(x):
        prog, F = program_from_params(x, goals)
        pr = predict(fit, prog, F, col, system, eff, tmax=tlim * 1.6 + 10)
        last = float(np.max(pr['tR']))
        P = pressure(col, F, prog, system)
        unel = int(np.sum(~pr['eluted']))
        rs = pr['rs_min'] if np.isfinite(pr['rs_min']) else goals.rs_target
        c = last / tlim + 25.0 * max(0.0, goals.rs_target - rs) + 50.0 * max(0.0, P / system.max_pressure - 1.0) \
            + 50.0 * max(0.0, (last - tlim) / tlim) + 100.0 * unel
        return c
    sol = differential_evolution(cost, list(zip(lo, hi)), seed=seed, maxiter=maxiter, popsize=14, tol=1e-4,
                                 polish=False, updating='immediate')
    prog, F = program_from_params(sol.x, goals)
    pr = predict(fit, prog, F, col, system, eff, tmax=tlim * 1.6 + 10)
    return dict(program=prog, flow=F, pred=pr, x=sol.x, pressure=pressure(col, F, prog, system), cost=float(sol.fun))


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
    tg = prog.tend - prog.t[0]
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
    if (prog.phi0 < lo_b - 0.08) or (prog.phif > hi_b + 0.12):
        out.append(f"Gradient window: the programme runs {100 * prog.phi0:.0f} -> {100 * prog.phif:.0f}% B but everything elutes between "
                   f"{100 * phie.min():.0f} and {100 * phie.max():.0f}% B. Try {100 * lo_b:.0f} -> {100 * hi_b:.0f}% B: the same gradient time "
                   f"then gives a shallower slope over the useful range (better resolution) or the same slope in less time "
                   f"(about {tg * (hi_b - lo_b) / max(prog.phif - prog.phi0, 1e-9):.1f} min instead of {tg:.1f} min).")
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
    if len(rs):
        j = int(np.argmin(rs)); srt = [ps[o] for o in order]
        out.append(f"Critical pair (observed): peaks at {srt[j]['rt']:.2f} and {srt[j + 1]['rt']:.2f} min, Rs = {rs[j]:.2f} "
                   f"(target {goals.rs_target:g}); {int(np.sum(rs < 1.5))} of {len(rs)} neighbouring pairs have Rs < 1.5.")
        if rs[j] < goals.rs_target:
            best = None
            for f in (1.25, 1.5, 2, 3, 4):
                p2 = Program([(prog.t[0], prog.phi0), (prog.t[0] + tg * f, prog.phif)]) if len(prog.t) == 2 else None
                if p2 is None:
                    break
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
            elif len(prog.t) == 2:
                q = predict(fit, Program([(prog.t[0], prog.phi0), (prog.t[0] + tg * 4, prog.phif)]), flow, col, system, eff, tmax=tg * 6 + 30)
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
    return out


def transfer(col_old, flow_old, prog_old, system, col_new, flow_new=None):
    """Move a method to another column keeping the gradient steepness b (same number of column volumes of gradient)."""
    f_new = flow_new if flow_new else flow_old * (col_new.id / col_old.id) ** 2          # same linear velocity
    scale = (col_new.v0 / col_old.v0) * (flow_old / f_new)                                  # time scale of the gradient
    pts = [(t * scale, p) for t, p in prog_old.as_table()]
    return Program(pts), f_new
