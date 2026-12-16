"""Elastic scattering of neutrons from ENDF-6 files: Legendre coefficients of the angular distribution in the
centre of mass (MF=4, MT=2) and cross section (MF=3, MT=2), interpolated at one neutron energy.

  f(mu) = sum_l (2l+1)/2 a_l P_l(mu),  a_0 = 1      (ENDF convention; mu = cosine of the scattering angle, centre of mass)

usage: python3 03_endf_angular_distributions.py E_MeV OUT.json H=FILE He=FILE C=FILE O=FILE [--compare OLD.json]

  FILE: the ENDF/B-VIII.0 neutron evaluations n-001_H_001.endf, n-002_He_004.endf, n-006_C_012.endf and
  n-008_O_016.endf, from https://www.nndc.bnl.gov/endf-b8.0/zips/ENDF-B-VIII.0_neutrons.zip (not included here).
  OUT.json: {species: {"sig": elastic cross section in barn, "a": [1, a_1, a_2, ...]}}.
  --compare prints the differences from an existing file of the same layout.

inputs/endf_250MeV.json, read by 05_simulate_recoils.py, was made with
  python3 03_endf_angular_distributions.py 2.5 inputs/endf_250MeV.json H=n-001_H_001.endf He=n-002_He_004.endf C=n-006_C_012.endf O=n-008_O_016.endf
"""
import re
import sys
import json
import numpy as np
from numpy.polynomial import legendre as LEG


def num(s):
    """an ENDF number: the exponent may be written without 'e', as in 1.234567+6"""
    s = s.strip()
    if not s:
        return 0.0
    if 'e' not in s.lower():
        s = re.sub(r'(?<=[\d.])([+-]\d+)$', r'e\1', s)
    return float(s)


def section(fn, mf, mt):
    """lines (lists of six numbers) of one section, and its MAT"""
    out, mat = [], None
    with open(fn, encoding='latin1') as f:
        for line in f:
            if len(line) < 75 or not line[70:72].strip().isdigit():
                continue
            if int(line[70:72]) == mf and int(line[72:75]) == mt:
                out.append([num(line[i:i + 11]) for i in range(0, 66, 11)]); mat = int(line[66:70])
    assert out, f'MF={mf} MT={mt} not found in {fn}'
    return out, mat


class Reader:
    """walks through the records of one section: CONT (one line), TAB1 (a function y(x)), TAB2 (header of a list of records)"""
    def __init__(self, lines):
        self.l, self.i = lines, 0
    def cont(self):
        self.i += 1; return self.l[self.i - 1]
    def values(self, n):
        v = []
        while len(v) < n:
            v += self.cont()
        return v[:n]
    def tab2(self):
        c = self.cont(); nr, nz = int(c[4]), int(c[5]); it = self.values(2 * nr)
        return c, [(int(it[2 * k]), int(it[2 * k + 1])) for k in range(nr)], nz
    def tab1(self):
        c = self.cont(); nr, npt = int(c[4]), int(c[5]); it = self.values(2 * nr); xy = np.array(self.values(2 * npt)).reshape(-1, 2)
        return c, [(int(it[2 * k]), int(it[2 * k + 1])) for k in range(nr)], xy[:, 0], xy[:, 1]


def interp(x, xs, ys, ranges):
    """ENDF interpolation of ys(xs) at x; ranges = [(NBT, INT), ...]"""
    j = int(np.searchsorted(xs, x, side='right')) - 1; j = min(max(j, 0), len(xs) - 2)
    law = next(i for nbt, i in ranges if j + 1 < nbt)
    x0, x1, y0, y1 = xs[j], xs[j + 1], np.asarray(ys[j], float), np.asarray(ys[j + 1], float)
    if law == 1:
        return y0, law
    t = (np.log(x / x0) / np.log(x1 / x0)) if law in (3, 5) else (x - x0) / (x1 - x0)
    return (np.exp(np.log(y0) + t * (np.log(y1) - np.log(y0))) if law in (4, 5) else y0 + t * (y1 - y0)), law


def cross_section(fn, E):
    """elastic cross section (barn) at energy E (eV)"""
    r = Reader(section(fn, 3, 2)[0]); r.cont(); c, ranges, x, y = r.tab1()
    return float(interp(E, x, y, ranges)[0])


def legendre(fn, E):
    """-> coefficients [1, a_1, ...] at energy E (eV), and a description of what was read"""
    lines, mat = section(fn, 4, 2); r = Reader(lines)
    h = r.cont(); ltt = int(h[3]); c = r.cont(); li, lct = int(c[2]), int(c[3])
    assert lct == 2, 'angular distribution not in the centre of mass'
    if li == 1:
        return [1.0], f'MAT {mat}: isotropic'
    if ltt in (1, 3):                                         # Legendre coefficients
        c, ranges, ne = r.tab2(); Es, co = [], []
        for _ in range(ne):
            c = r.cont(); nl = int(c[4]); Es.append(c[1]); co.append(r.values(nl))
        if E <= Es[-1]:
            nl = max(len(v) for v in co); A = np.array([v + [0.0] * (nl - len(v)) for v in co])
            a, law = interp(E, np.array(Es), A, ranges); j = int(np.searchsorted(Es, E, side='right')) - 1
            return [1.0] + [float(v) for v in a], (f'MAT {mat}: LTT={ltt}, Legendre coefficients at {ne} energies up to {Es[-1] / 1e6:g} MeV; '
                                                    f'{E / 1e6:g} MeV is between {Es[j] / 1e6:.6g} and {Es[min(j + 1, ne - 1)] / 1e6:.6g} MeV, interpolation law {law}')
    assert ltt in (2, 3)                                      # tabulated f(mu): take its Legendre moments
    c, ranges, ne = r.tab2(); Es, tabs = [], []
    for _ in range(ne):
        c, rr, mu, f = r.tab1(); Es.append(c[1]); tabs.append((mu, f))
    g = np.linspace(-1, 1, 20001); F = np.array([np.interp(g, mu, f) for mu, f in tabs]); fE, law = interp(E, np.array(Es), F, ranges)
    fE = fE / np.trapz(fE, g)
    return [1.0] + [float(np.trapz(fE * LEG.legval(g, [0] * l + [1]), g)) for l in range(1, 13)], f'MAT {mat}: LTT={ltt}, tabulated distribution, Legendre moments up to l = 12'


if __name__ == '__main__':
    E = float(sys.argv[1]) * 1e6; out = sys.argv[2]; args = sys.argv[3:]
    old = json.load(open(args[args.index('--compare') + 1])) if '--compare' in args else None
    res = {}
    for a in args:
        if '=' not in a:
            continue
        sp, fn = a.split('=', 1); co, what = legendre(fn, E); sig = cross_section(fn, E)
        while len(co) > 1 and abs(co[-1]) < 5e-7:               # drop trailing zeros
            co.pop()
        res[sp] = {'sig': sig, 'a': co}
        f = lambda mu: float(LEG.legval(mu, np.array(co) * (2 * np.arange(len(co)) + 1) / 2))
        print(f'{sp:2s} {what}')
        print(f'     elastic cross section {sig:.6f} b;  a_1.. = {[round(v, 5) for v in co[1:]]};  f(-1)/f(+1) = {f(-1.0) / f(1.0):.4f}')
        if old and sp in old:
            n = max(len(co), len(old[sp]['a'])); p = lambda v: np.array(list(v) + [0.0] * (n - len(v)))
            print(f"     against the other file: cross section {sig / old[sp]['sig'] - 1:+.2e} (relative);  largest difference of a coefficient {np.abs(p(co) - p(old[sp]['a'])).max():.2e}")
    json.dump({'E_MeV': E / 1e6, 'library': 'ENDF/B-VIII.0', **res}, open(out, 'w'), indent=1)
    print('written', out)
