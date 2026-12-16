"""Shared constants and helpers: detector and gas parameters, readers of the SRIM/TRIM output files,
the SRIM range tables, and the loader of the TRIM trajectories.

Units used everywhere in this code: lengths in mm, energies in keV (visible energies in keVee).

Coordinates of a TRIM trajectory: TRIM starts every ion at the origin, moving along +x.
Coordinates of the detector (used once a trajectory has been placed in the gas):
  x, y  in the readout plane, with the centre of the chip at x = y = 0
  z     height above the readout plane = drift distance of the ionization electrons (0 to 14 mm)
"""
import re
import pickle
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
INPUTS = HERE / 'inputs'            # small input files shipped with the code
TRIM_RUNS = HERE / 'trim_runs'      # one folder per TRIM job (written by 02_make_trim_jobs.py, filled by TRIM)
CACHE = HERE / 'cache'              # parsed trajectories (written by 04_build_track_cache.py)
OUTPUT = HERE / 'output'            # simulated events, figure, logs

SPECIES = ('H', 'He', 'C', 'O')

# ---------------------------------------------------------------- gas
R_GAS, T_GAS = 8.314462618, 296.15                      # J/(mol K); 23 C
# He:DME 40:60 at 0.8 atm and 23 C, ideal gas: 0.963 mg/cm3. Stored in g/cm3.
RHO_MIX = 0.8 * 101325 * (0.4 * 4.0026 + 0.6 * 46.069) / (R_GAS * T_GAS) * 1e-6
MASS = {'H': 1.008, 'He': 4.003, 'C': 12.0, 'O': 15.995}      # ion masses given to TRIM (u)

# ---------------------------------------------------------------- recoils
# Largest recoil energy for a 2.5 MeV neutron, E_max = 4 m_n M / (m_n + M)^2 x 2.5 MeV (01_endpoint_energies.py).
# All TRIM ions are started at this energy.
E_MAX = {'H': 2500.0, 'He': 1607.9, 'C': 715.4, 'O': 558.2}

# ---------------------------------------------------------------- detector and image
W_EV = 30.0                 # W: mean energy spent per ionization electron in the gas mixture (eV)
PIX = 0.083                 # pixel pitch (mm)
NPIX = 72                   # the chip is 72 x 72 pixels, 5.976 mm wide
HALF = 0.5 * NPIX * PIX     # half side of the chip (mm)
R_CYL = 13.75               # inner radius of the gas cylinder (mm)
DRIFT = 14.0                # height of the drift volume (mm)
SIGMA_MAX = 0.14            # transverse diffusion after the full drift (mm); sigma(z) = SIGMA_MAX sqrt(z / DRIFT)
RES_E = 0.27                # energy resolution: sigma_E = RES_E sqrt(E / keVee) keVee
E_THR = 35.0                # selection on the visible energy (keVee)

A2MM = 1e-7                 # Angstrom -> mm


# ================================================================ readers of the TRIM output files
def read_range3d(fn):
    """RANGE_3D.txt -> array (n_ions, 3): the point where each ion stopped (mm)."""
    rows = [l.split() for l in open(fn, encoding='latin1') if re.match(r'^\d{5,}', l)]
    return np.array([[float(v) for v in r[1:4]] for r in rows if len(r) == 4]) * A2MM


def read_exyz(fn):
    """EXYZ.txt -> list with one array per ion; columns:
         0  kinetic energy of the ion (keV)
         1-3  position x, y, z (mm)
         4  electronic stopping power at that point (eV/Angstrom)
         5  energy lost to the last recoil (eV)
    TRIM writes one row each time the ion has lost the requested energy step, at the first collision after
    that, and a last row with energy 0 where the ion stops."""
    rows = [l.split() for l in open(fn, encoding='latin1') if re.match(r'^\d{5,}', l)]

    def num(r):
        try:
            return [float(v) for v in r]
        except ValueError:          # TRIM very rarely writes a garbled row (about 1 in 700,000): drop it
            return None
    d = np.array([v for v in (num(r) for r in rows if len(r) == 7) if v is not None])
    d[:, 2:5] *= A2MM
    idx = d[:, 0].astype(int)                       # ion number
    cut = np.flatnonzero(np.diff(idx)) + 1          # rows where a new ion begins
    return [a[:, 1:] for a in np.split(d, cut)]


def read_coll(fn):
    """COLLISON.txt (TRIM 'quick damage' mode) -> dict: ion number -> list of collisions
         (energy of the ion before the collision keV, x, y, z mm, struck atom, energy given to it keV)"""
    out = {}
    for l in open(fn, encoding='latin1'):
        if not l.startswith('\xb3'):                # data rows start with a box-drawing character
            continue
        f = l.split('\xb3')
        try:
            ion = int(f[1]); E = float(f[2]); x, y, z = (float(f[i]) * A2MM for i in (3, 4, 5))
            atom = f[7].strip(); T = float(f[8]) * 1e-3
        except (ValueError, IndexError):
            continue
        out.setdefault(ion, []).append((E, x, y, z, atom, T))
    return out


# ================================================================ SRIM stopping and range tables
def read_sr(fn):
    """Table written by the SRIM 'SR Module' -> dict of arrays: energy (keV), electronic and nuclear stopping
    (MeV cm2/mg), projected range, longitudinal and lateral straggling (mm)."""
    u = {'eV': 1e-3, 'keV': 1.0, 'MeV': 1e3}; lu = {'A': 1e-7, 'um': 1e-3, 'mm': 1.0, 'cm': 10., 'm': 1e3}
    rows = []
    pat = re.compile(r'\s*([\d.]+)\s+(eV|keV|MeV)\s+([\d.E+-]+)\s+([\d.E+-]+)\s+([\d.]+)\s+(\w+)\s+([\d.]+)\s+(\w+)\s+([\d.]+)\s+(\w+)')
    for line in open(fn, encoding='latin1'):
        m = pat.match(line)
        if m:
            rows.append((float(m.group(1)) * u[m.group(2)], float(m.group(3)), float(m.group(4)),
                         float(m.group(5)) * lu[m.group(6)], float(m.group(7)) * lu[m.group(8)], float(m.group(9)) * lu[m.group(10)]))
    a = np.array(rows)
    return dict(E=a[:, 0], Se=a[:, 1], Sn=a[:, 2], Rp=a[:, 3], sL=a[:, 4], sT=a[:, 5])


class Table:
    """SRIM table of one ion in the gas mixture (inputs/sr_tables/<ion>_MIX.txt), 1 keV to 3 MeV.
    Used only for two small things: the last recorded step of a trajectory, and secondary recoils that start
    between two recorded points (see 05_simulate_recoils.py).

      at('Rp', E)    mean projected range (mm)
      at('csda', E)  path length, integral of dE / (Se + Sn) (mm)
      at('qf', E)    fraction of the energy E that an ion stopping in the gas gives to electrons
    """

    def __init__(self, sp):
        t = read_sr(INPUTS / 'sr_tables' / f'{sp}_MIX.txt'); k = RHO_MIX * 1e3 * 1e3 / 10.0     # MeV cm2/mg -> keV/mm
        self.E, self.Se, self.Sn, self.Rp = t['E'], t['Se'] * k, t['Sn'] * k, t['Rp']
        lE = np.log(self.E)
        f = lambda y: np.concatenate([[0], np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(lE))])    # integral in log E
        # below the first tabulated energy (1 keV) the stopping power is taken proportional to sqrt(E)
        self.csda = 2 * self.E[0] / (self.Se[0] + self.Sn[0]) + f(self.E / (self.Se + self.Sn))
        self.qf = (self.E[0] * self.Se[0] / (self.Se[0] + self.Sn[0]) + f(self.E * self.Se / (self.Se + self.Sn))) / self.E

    def at(self, name, E):
        y = np.interp(np.log(np.maximum(E, self.E[0])), np.log(self.E), getattr(self, name))
        return y * (np.minimum(E, self.E[0]) / self.E[0] if name in ('Rp', 'csda') else 1)


# ================================================================ TRIM trajectories
def job_list():
    """inputs/trim_jobs.txt -> list of (folder, ion, energy keV, ions, seed, collision file 0/1, EXYZ step eV)"""
    out = []
    for l in open(INPUTS / 'trim_jobs.txt'):
        if l.strip() and not l.startswith('#'):
            name, ion, E, n, seed, coll, exyz = l.split()
            out.append((name, ion, float(E), int(n), int(seed), int(coll), int(exyz)))
    return out


def parse_tracks(sp):
    """Read the TRIM output of all jobs of one species ->
         ends   array (n, 3): stopping point of each ion (mm)
         exyz   list of n trajectories (arrays as returned by read_exyz)
         coll   dict: ion number (1-based, over all jobs) -> collisions that gave more than 1 keV to an atom
                (C and O only; H and He were run without the collision file)
    An ion is dropped if TRIM gives it no stopping point (it left the target through the entry surface after a
    backward collision) or if its rows are garbled: 2 ions of the 400,000 simulated."""
    ends, ex, coll, off = [], [], {}, 0
    for name, ion, *_ in job_list():
        if ion != sp:
            continue
        d = TRIM_RUNS / name
        e = read_range3d(d / 'RANGE_3D.txt'); x = read_exyz(d / 'EXYZ.txt')
        if len(e) != len(x):                    # keep only the ions listed in RANGE_3D
            ids = [int(l.split()[0]) for l in open(d / 'RANGE_3D.txt', encoding='latin1') if l[:5].isdigit() and len(l.split()) == 4]
            if len(x) == max(ids):
                x = [x[i - 1] for i in ids]
        assert len(e) == len(x), f'{d}: {len(e)} stopping points but {len(x)} trajectories'
        if sp in ('C', 'O'):
            c = read_coll(d / 'COLLISON.txt')
            coll.update({i + off: [t for t in v if t[5] >= 1.0] for i, v in c.items()})
        ends.append(e); ex += x; off += len(e)
    return np.vstack(ends), ex, coll


def load_tracks(sp):
    """The parsed trajectories of one species, from cache/tracks_<ion>.pkl (made by 04_build_track_cache.py)."""
    fn = CACHE / f'tracks_{sp}.pkl'
    if not fn.exists():
        raise SystemExit(f'{fn} not found: run 04_build_track_cache.py first')
    return pickle.load(open(fn, 'rb'))


def rand_perp(d, rng):
    """a random unit vector perpendicular to the unit vector d"""
    v = rng.normal(size=3); v -= v.dot(d) * d
    return v / np.linalg.norm(v)
