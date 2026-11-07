"""
formula.py - molecular formulas: monoisotopic mass, the m/z of common adducts, and the isotope pattern.

    ion('C24H26N2O13', '[M+H]+')  ->  dict(formula='C24H27N2O13', mz=551.1508..., z=1, pattern=[(mz, %), ...])
"""
import re

PROTON = 1.007276466812
ELECTRON = 0.00054857990946

# (mass, abundance) of the stable isotopes (IUPAC / NIST)
ISOTOPES = {
    'H': [(1.00782503207, 0.999885), (2.0141017778, 0.000115)],
    'C': [(12.0, 0.9893), (13.0033548378, 0.0107)],
    'N': [(14.0030740048, 0.99636), (15.0001088982, 0.00364)],
    'O': [(15.99491461956, 0.99757), (16.99913170, 0.00038), (17.9991610, 0.00205)],
    'S': [(31.97207100, 0.9499), (32.97145876, 0.0075), (33.96786690, 0.0425), (35.96708076, 0.0001)],
    'P': [(30.97376163, 1.0)],
    'F': [(18.99840322, 1.0)],
    'Cl': [(34.96885268, 0.7576), (36.96590259, 0.2424)],
    'Br': [(78.9183371, 0.5069), (80.9162906, 0.4931)],
    'I': [(126.904473, 1.0)],
    'Na': [(22.9897692809, 1.0)],
    'K': [(38.96370668, 0.932581), (39.96399848, 0.000117), (40.96182576, 0.067302)],
    'Si': [(27.9769265325, 0.92223), (28.976494700, 0.04685), (29.97377017, 0.03092)],
    'B': [(10.0129370, 0.199), (11.0093054, 0.801)],
    'Se': [(73.9224764, 0.0089), (75.9192136, 0.0937), (76.9199140, 0.0763), (77.9173091, 0.2377),
           (79.9165213, 0.4961), (81.9166994, 0.0873)],
}

# name: (atoms added, atoms removed, charge, molecules M)
ADDUCTS = {
    '[M+H]+': ('H', '', 1, 1), '[M+Na]+': ('Na', '', 1, 1), '[M+K]+': ('K', '', 1, 1), '[M+NH4]+': ('NH4', '', 1, 1),
    '[M]+': ('', '', 1, 1), '[M+2H]2+': ('H2', '', 2, 1), '[2M+H]+': ('H', '', 1, 2), '[M+H-H2O]+': ('H', 'H2O', 1, 1),
    '[M-H]-': ('', 'H', -1, 1), '[M+Cl]-': ('Cl', '', -1, 1), '[M+HCOO]-': ('HCOO', '', -1, 1), '[M]-': ('', '', -1, 1),
    '[M-2H]2-': ('', 'H2', -2, 1), '[2M-H]-': ('', 'H', -1, 2),
}
POSITIVE = [a for a, v in ADDUCTS.items() if v[2] > 0]
NEGATIVE = [a for a, v in ADDUCTS.items() if v[2] < 0]

_TOKEN = re.compile(r'([A-Z][a-z]?|\(|\)|\[|\])(\d*)')


def parse(text):
    """'C24H26N2O13', 'C6H5(NO2)2', 'CH3COO' -> {element: count}. Raises ValueError on anything else."""
    s = re.sub(r'\s+', '', text or '')
    if not s:
        raise ValueError('no formula')
    stack = [{}]; pos = 0
    for m in _TOKEN.finditer(s):
        if m.start() != pos:
            break
        pos = m.end(); tok, n = m.group(1), int(m.group(2) or 1)
        if tok in '([':
            stack.append({})
        elif tok in ')]':
            if len(stack) < 2:
                raise ValueError('unbalanced brackets')
            inner = stack.pop()
            for el, c in inner.items():
                stack[-1][el] = stack[-1].get(el, 0) + c * n
        else:
            if tok not in ISOTOPES:
                raise ValueError(f'unknown element {tok}')
            stack[-1][tok] = stack[-1].get(tok, 0) + n
    if pos != len(s) or len(stack) != 1:
        raise ValueError(f'cannot read "{text}"')
    return stack[0]


def text(counts):
    """{element: count} -> Hill order text (C, H, then alphabetical)."""
    order = (['C', 'H'] if 'C' in counts else []) + sorted(k for k in counts if not ('C' in counts and k in ('C', 'H')))
    return ''.join(f"{el}{counts[el] if counts[el] != 1 else ''}" for el in order if counts.get(el, 0) > 0)


def mono_mass(counts):
    return sum(ISOTOPES[el][0][0] * n for el, n in counts.items())


def ion(formula, adduct='[M+H]+'):
    """The ion of `formula` as `adduct`: dict(formula, mz, z, mass (neutral M), pattern)."""
    add, rem, z, nm = ADDUCTS[adduct]
    m = parse(formula)
    c = {el: n * nm for el, n in m.items()}
    for el, n in (parse(add).items() if add else ()):
        c[el] = c.get(el, 0) + n
    for el, n in (parse(rem).items() if rem else ()):
        c[el] = c.get(el, 0) - n
        if c[el] < 0:
            raise ValueError(f'{adduct}: the formula has no {el} to lose')
    mz = (mono_mass(c) - z * ELECTRON) / abs(z)
    return dict(formula=text(c), mz=mz, z=z, mass=mono_mass(m), pattern=pattern(c, z))


def _combine(a, b, prune=1e-10):
    out = {}
    for ma, pa in a.items():
        for mb, pb in b.items():
            p = pa * pb
            if p < prune:
                continue
            key = round(ma + mb, 4)
            out[key] = out.get(key, 0.0) + p
    return out


def pattern(counts, z=1, min_pct=0.05):
    """Isotope pattern as [(m/z, % of the tallest)], one line per nominal mass (M, M+1, M+2, ...: what an ion trap or a
    quadrupole resolves), each at its abundance-weighted m/z."""
    dist = {0.0: 1.0}
    for el, n in counts.items():
        if n <= 0:
            continue
        one = {round(m, 4): p for m, p in ISOTOPES[el]}; power = {0.0: 1.0}
        while n:                                          # el^n by squaring
            if n & 1:
                power = _combine(power, one)
            one = _combine(one, one); n >>= 1
        dist = _combine(dist, power)
    mono = mono_mass(counts)
    groups = {}
    for m, p in dist.items():
        k = int(round(m - mono))
        g = groups.setdefault(k, [0.0, 0.0]); g[0] += p; g[1] += p * m
    top = max(g[0] for g in groups.values())
    za = abs(z) or 1
    return [((g[1] / g[0] - z * ELECTRON) / za, 100.0 * g[0] / top) for k, g in sorted(groups.items())
            if 100.0 * g[0] / top >= min_pct]
