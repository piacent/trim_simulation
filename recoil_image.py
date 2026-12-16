"""From a TRIM trajectory to the image of a recoil on the pixel chip.

Two steps, used by 05_simulate_recoils.py and 06_endpoint_images.py:

  deposits()  takes the part of an endpoint-energy trajectory below the wanted recoil energy, places it in
              the gas with the wanted starting point and direction, adds the secondary recoils, and returns
              the points where energy went into ionization.
  image()     turns those deposits into electrons, lets them diffuse, bins them in pixels, and measures the
              observed length and the visible energy.

Why the end of a longer trajectory can be used as a recoil of lower energy: in a homogeneous medium the fate
of an ion depends only on its present energy, not on how it got there. The part of an endpoint-energy
trajectory that follows the point where the ion has slowed down to E is therefore distributed as a
trajectory started at E. (An ion can also jump over E in one hard collision; the part kept then starts
slightly below E. The effect on the ranges is below 0.01 mm.)

The random generator RNG must be set by the calling script before any function is used.
"""
import numpy as np
from scipy import ndimage

import common as C

RNG = None                      # numpy Generator, set by the caller
EIGHT = np.ones((3, 3), int)    # pixels touching by a side or a corner belong to the same cluster
STEP = 0.03                     # largest distance between two deposit points along a trajectory (mm)

# Secondary recoils: a C or O primary can give at most 203 keV to a hydrogen atom and 537 keV to a helium
# atom, so only that part of the H and He trajectories is kept in memory.
SEC_ECAP = {'H': 230.0, 'He': 600.0}
POOL = {}                                   # trajectories available for the secondaries, by species
STAT = {'sec': 0, 'fallback': 0}            # secondaries placed; of those, placed as a straight segment
LAST = {'eprim': 0.0, 'esec': 0.0}          # ionization (keV) of the last call of deposits(): primary, secondaries


def frame(d):
    """Orthonormal basis (as columns) whose first vector is d; the other two have a random orientation
    around d. Two such bases give a rotation that maps one direction onto another with a random roll."""
    n1 = C.rand_perp(d, RNG)
    return np.column_stack([d, n1, np.cross(d, n1)])


def tail_below(tr, E0):
    """The part of trajectory `tr` (rows [E, x, y, z, Se, ...], E decreasing) below energy E0.
    The first row is interpolated linearly, in energy, between the two recorded points around E0."""
    j = int(np.searchsorted(-tr[:, 0], -E0, side='right')) - 1          # tr[j, 0] >= E0 > tr[j + 1, 0]
    j = min(max(j, 0), len(tr) - 2)
    f = (tr[j, 0] - E0) / max(tr[j, 0] - tr[j + 1, 0], 1e-12)
    first = tr[j] + f * (tr[j + 1] - tr[j]); first[0] = E0
    return np.vstack([first, tr[j + 1:]])


def pool(atom):
    """Trajectories [E, x, y, z, Se] of species `atom`, from which secondary recoils are drawn."""
    if atom not in POOL:
        ex = C.load_tracks(atom)[1]; cap = SEC_ECAP.get(atom)
        POOL[atom] = [t[:, :5] for t in ex] if cap is None else \
            [t[max(int(np.searchsorted(-t[:, 0], -cap)) - 1, 0):, :5].copy() for t in ex]
    return POOL[atom]


def sec_tail(atom, T, tabs):
    """A secondary recoil of species `atom` and energy T: the part below T of a randomly chosen trajectory of
    that species. Returns rows [E, x, y, z, Se], or None if T is above the energy the trajectories start from.

    TRIM records a point only every few keV (H 42, He 21, C and O 5 keV), and secondaries are often below the
    last recorded point. Inside a recorded step the starting point is therefore placed with the SRIM
    range-energy relation instead of a linear interpolation in energy: with the path length for an ordinary
    step, and with the projected range for the last step, which is a straight chord that ends at rest."""
    ex = pool(atom); t = ex[int(RNG.integers(len(ex)))]; E = t[:, 0]
    if T >= E[0]:
        return None
    j = int(np.searchsorted(-E, -T, side='right')) - 1
    j = min(max(j, 0), len(t) - 2)
    q = 'Rp' if E[j + 1] == 0 else 'csda'
    R = tabs[atom]; r0, r1, rT = float(R.at(q, E[j])), float(R.at(q, E[j + 1])), float(R.at(q, T))
    f = min(max((r0 - rT) / max(r0 - r1, 1e-12), 0.0), 1.0)          # fraction of the step already travelled at energy T
    first = t[j] + f * (t[j + 1] - t[j]); first[0] = T
    return np.vstack([first, t[j + 1:]])


def in_gas(X):
    """which points (n, 3) are inside the drift volume: between readout plane and cathode, inside the cylinder"""
    return (X[:, 2] >= 0) & (X[:, 2] <= C.DRIFT) & (X[:, 0] ** 2 + X[:, 1] ** 2 <= C.R_CYL ** 2)


def ionization(t, ds, table):
    """Energy given to electrons (keV) along each step of trajectory t: mean of the electronic stopping power
    at the two ends times the step length ds. The last recorded step ends at rest (energy 0), where TRIM
    gives no stopping power: there the ionization is the remaining energy times the SRIM electronic fraction."""
    Se = t[:, 4] * 1e-3 / C.A2MM                    # eV/Angstrom -> keV/mm
    dE = 0.5 * (Se[:-1] + Se[1:]) * ds
    if t[-1, 0] == 0:
        dE[-1] = t[-2, 0] * float(table.at('qf', t[-2, 0]))
    return dE


def subdivide(nseg, ds):
    """Split each step in pieces no longer than STEP. Returns, for every piece, the index of its step and the
    position of its centre along the step (0 to 1), and the number of pieces of each step."""
    nsub = np.maximum(1, np.ceil(ds / STEP).astype(int))
    tt = np.concatenate([(np.arange(n) + 0.5) / n for n in nsub])
    return np.repeat(nseg, nsub), tt, nsub


def deposits(tr, colls, sp, E0, d, v0, tabs, margin=0.8, tmin=2.0):
    """Ionization deposits of one recoil.

      tr     endpoint-energy trajectory of species sp (TRIM coordinates)
      colls  its collisions (energy before, x, y, z, struck atom, transferred energy T), for C and O
      E0     recoil energy (keV): the part of tr below E0 is used
      d, v0  initial direction (unit vector) and starting point in detector coordinates
      tabs   SRIM tables of the four species
      margin deposits farther than this from the chip (mm) are not returned: their electrons cannot reach it
      tmin   secondaries below this energy (keV) are neglected

    Returns None if nothing is deposited near the chip, otherwise
      points (n, 3), ionization of each point (keV),
      end of the primary along d (mm), farthest end of a secondary along d as (distance, atom, T) or None,
      True if the primary stopped inside the gas.
    """
    t = tail_below(tr, E0)
    P0 = t[0, 1:4].copy(); P = t[:, 1:4] - P0; Ek = t[:, 0]          # the recoil starts at the origin
    seg = np.diff(P, axis=0); ds = np.linalg.norm(seg, axis=1)
    nz = np.flatnonzero(ds > 1e-9)
    if len(nz) == 0:
        return None
    # rotation that turns the first step onto d, with a random roll around it
    Rm = frame(d) @ frame(seg[nz[0]] / ds[nz[0]]).T
    X = P @ Rm.T + v0; segX = np.diff(X, axis=0)
    # the ion is followed until it leaves the gas: steps 0 .. b-1 are (at least partly) inside
    out = np.flatnonzero(~in_gas(X)); b = out[0] if len(out) else len(X)
    if b < 1:
        return None
    # keep only the steps that pass near the chip
    lim = C.HALF + margin
    lo = np.minimum(X[:b], X[1:b + 1]) if b < len(X) else np.minimum(X[:-1], X[1:])
    hi = np.maximum(X[:b], X[1:b + 1]) if b < len(X) else np.maximum(X[:-1], X[1:])
    near = (hi[:, 0] > -lim) & (lo[:, 0] < lim) & (hi[:, 1] > -lim) & (lo[:, 1] < lim)
    kk = np.flatnonzero(near)
    if len(kk) == 0:
        return None
    dE = ionization(t, ds, tabs[sp])
    idx, tt, nsub = subdivide(kk, ds[kk])
    pts = X[idx] + tt[:, None] * segX[idx]; en = dE[idx] / np.repeat(nsub, nsub)
    Eexit = Ek[b] if b < len(X) else 0.0            # energy of the primary when it left the gas (0: it stopped)
    kn_beyond = None; npri = len(en)

    # ---- secondary recoils: atoms of the gas struck by the primary (recorded by TRIM for C and O)
    for (E, x, y, z, atom, T) in colls:
        if T < tmin or E > E0 or E < Eexit:         # too soft, or before the start / after the exit of this recoil
            continue
        # two-body kinematics: angle between the struck atom and the primary, cos(phi) = sqrt(T / T_max)
        M2 = C.MASS[atom]; Tm = 4 * C.MASS[sp] * M2 / (C.MASS[sp] + M2) ** 2 * (E + T); cphi = np.sqrt(min(T / Tm, 1.0))
        js = max(min(int(np.searchsorted(-Ek, -E)), len(seg) - 1) - 1, 0); dv = seg[js] / max(ds[js], 1e-12)
        dr = cphi * dv + np.sqrt(1 - cphi ** 2) * C.rand_perp(dv, RNG)       # direction of the struck atom, random azimuth
        start = np.array([x, y, z]) - P0
        ts = sec_tail(atom, T, tabs)
        STAT['sec'] += 1; STAT['fallback'] += int(ts is None)
        if ts is None:
            # T above the highest simulated energy of that species (possible only for O struck by C above
            # 558 keV; it never happened): straight segment with the mean SRIM range
            Rk = float(tabs[atom].at('Rp', T))
            n = max(2, int(Rk / STEP)); tk = (np.arange(n) + 0.5) / n
            pk = (start[None, :] + tk[:, None] * (Rk * dr)[None, :]) @ Rm.T + v0
            ek = np.full(n, T * float(tabs[atom].at('qf', T)) / n)
            endk = (start + Rk * dr) @ Rm.T + v0
        else:
            # the secondary is transported like a primary: the end of a TRIM trajectory of its species,
            # its first step along dr with a random roll, cut where it leaves the gas
            Pk = ts[:, 1:4] - ts[0, 1:4]; sk = np.diff(Pk, axis=0); dk = np.linalg.norm(sk, axis=1)
            nzk = np.flatnonzero(dk > 1e-9)
            if len(nzk) == 0:
                continue
            Rs = frame(dr) @ frame(sk[nzk[0]] / dk[nzk[0]]).T
            Xk = (start[None, :] + Pk @ Rs.T) @ Rm.T + v0; sXk = np.diff(Xk, axis=0)
            outk = np.flatnonzero(~in_gas(Xk)); bk = outk[0] if len(outk) else len(Xk)
            if bk < 1:
                continue
            dEk = ionization(ts, dk, tabs[atom])
            ns = min(bk, len(dk))
            ik, tk, nsk = subdivide(np.arange(ns), dk[:ns])
            pk = Xk[ik] + tk[:, None] * sXk[ik]; ek = dEk[ik] / np.repeat(nsk, nsk)
            endk = Xk[min(bk, len(Xk) - 1)]
        pts = np.vstack([pts, pk]); en = np.concatenate([en, ek])
        if kn_beyond is None or (endk - v0) @ d > kn_beyond[0]:
            kn_beyond = ((endk - v0) @ d, atom, T)

    keep = in_gas(pts) & (np.abs(pts[:, 0]) < lim) & (np.abs(pts[:, 1]) < lim)
    if not keep.any():
        return None
    LAST['eprim'] = float(en[:npri][keep[:npri]].sum()); LAST['esec'] = float(en[npri:][keep[npri:]].sum())
    return pts[keep], en[keep], (X[-1] - v0) @ d, kn_beyond, b == len(X)


def image(X, e, sigma):
    """Image of a set of deposits on the chip.

      X      deposit points (n, 3), detector coordinates
      e      ionization of each point (keV)
      sigma  function of the height z giving the diffusion width (mm)

    Each deposit gives a Poisson number of electrons with mean e / W. Each electron reaches the readout plane
    displaced by a Gaussian of width sigma(z) in x and in y, and is counted in its pixel; electrons that fall
    outside the chip are lost. A pixel is lit if it holds at least one electron. Of the lit pixels only the
    largest connected cluster is kept.

    Returns None if fewer than 3 electrons or 3 pixels, otherwise
      observed length (mm): extent of the cluster along its principal axis, one pixel included
      collected energy (keVee): electrons of the cluster times W
      True if the cluster touches the border of the chip (the length is then a lower limit)
    """
    ne = RNG.poisson(e * 1e3 / C.W_EV); n = int(ne.sum())
    if n < 3:
        return None
    sg = np.repeat(sigma(X[:, 2]), ne)
    p = np.repeat(X[:, :2], ne, 0) + RNG.normal(size=(n, 2)) * sg[:, None]
    ix = np.floor((p + C.HALF) / C.PIX).astype(int); ok = ((ix >= 0) & (ix < C.NPIX)).all(1)
    if ok.sum() < 3:
        return None
    img = np.bincount(ix[ok, 0] * C.NPIX + ix[ok, 1], minlength=C.NPIX * C.NPIX).reshape(C.NPIX, C.NPIX)
    lab, nl = ndimage.label(img >= 1, structure=EIGHT)
    idx = np.arange(1, nl + 1)
    size = ndimage.sum(img >= 1, lab, idx); q = ndimage.sum(img, lab, idx)
    best = np.lexsort((q, size))[-1]                # most pixels; among equals, most charge
    pix = np.argwhere(lab == best + 1).astype(float)
    if len(pix) < 3:
        return None
    c = pix.mean(0); a = np.linalg.svd(pix - c)[2][0]; pr = (pix - c) @ a       # projection on the principal axis
    edge = bool(((pix == 0) | (pix == C.NPIX - 1)).any())
    return (pr.max() - pr.min() + 1) * C.PIX, q[best] * C.W_EV * 1e-3, edge
