"""Simulated nuclear recoils of one species in the (observed length, visible energy) plane.

usage: python3 05_simulate_recoils.py SPECIES        SPECIES = H, He, C or O
  needs cache/tracks_<ion>.pkl of all four species (04_build_track_cache.py)
  writes output/sim_<ion>.npz and prints a summary
  environment (optional): NUSE = times each trajectory is used (default: H 80, He 50, C 20, O 20)
                          LIMIT = use only the first LIMIT trajectories (for a quick test)

What is generated, for each recoil:
  1. recoil energy E_R: elastic scattering of a 2.5 MeV neutron, with the angular distribution of
     ENDF/B-VIII.0 in the centre of mass (inputs/endf_250MeV.json). E_R = E_max (1 - mu) / 2, with mu the
     cosine of the scattering angle, so the density of E_R is proportional to f(mu). Only E_R > 30 keV is
     generated: below that the visible energy cannot reach the 35 keVee selection.
  2. direction: angle theta from the neutron direction with cos^2(theta) = E_R / E_max (two-body kinematics),
     uniform azimuth. The neutrons travel along -x, parallel to the readout plane.
  3. interaction point: uniform in a square around the chip and in height, inside the gas cylinder.
     Only the events whose interaction point is above the chip are used for the figure (flag over_chip),
     so the size of the square only has to be larger than the chip.
  4. trajectory: the part below E_R of an endpoint-energy TRIM trajectory, with its secondary recoils
     (recoil_image.deposits), cut where the ion leaves the gas.
  5. image: electrons, diffusion growing with the drift distance, pixels, largest cluster
     (recoil_image.image); the visible energy is smeared with the energy resolution.

Each TRIM trajectory is used NUSE times, each time with a new energy, direction, roll and interaction
point. Most of the generated recoils leave no image on the chip and are dropped.

Run the four species as four processes. Set OMP_NUM_THREADS=1 (and OPENBLAS_NUM_THREADS=1,
VECLIB_MAXIMUM_THREADS=1) when you do: otherwise the linear-algebra threads compete and the run is far slower.
Time on a laptop, with 100,000 trajectories per species: 35 to 80 minutes per species.
"""
import os
import sys
import json
import numpy as np
from numpy.polynomial import legendre as LEG

import common as C
import recoil_image as R

SP = sys.argv[1]
NUSE = {'H': 80, 'He': 50, 'C': 20, 'O': 20}                  # times each TRIM trajectory is used
HW = {'H': 13.75, 'He': 11.0, 'C': 5.5, 'O': 5.5}             # half side (mm) of the square where interaction points are generated
E_MIN = 30.0                                                  # lowest recoil energy generated (keV)
ENDF = json.load(open(C.INPUTS / 'endf_250MeV.json'))         # Legendre coefficients of the elastic angular distributions
SEED = 20261216 + 'COHeH'.index(SP)                           # one fixed random sequence per species


def elastic_sampler(sp):
    """Function drawing n recoil energies (keV) between E_MIN and the endpoint.
    f(mu) = sum_l (2l + 1) / 2 a_l P_l(mu) is the ENDF angular distribution in the centre of mass."""
    E = np.linspace(E_MIN, C.E_MAX[sp], 4000); mu = 1 - 2 * E / C.E_MAX[sp]
    a = np.array(ENDF[sp]['a']); f = LEG.legval(mu, a * (2 * np.arange(len(a)) + 1) / 2)
    assert f.min() > 0
    cdf = np.concatenate([[0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(E))]); cdf /= cdf[-1]
    return lambda n: np.interp(R.RNG.random(n), cdf, E)


def main(sp):
    end, exyz, coll = C.load_tracks(sp)
    N = min(len(exyz), int(os.environ.get('LIMIT', 10 ** 9)))
    tabs = {s: C.Table(s) for s in C.SPECIES}
    R.POOL[sp] = exyz                              # secondaries of the same species are drawn from these trajectories
    draw = elastic_sampler(sp); rows = []; ngen = 0
    sigma = lambda z: C.SIGMA_MAX * np.sqrt(np.clip(z, 0, C.DRIFT) / C.DRIFT)       # diffusion width at height z
    for u in range(int(os.environ.get('NUSE', NUSE[sp]))):
        Es = draw(N)
        for i in range(N):
            # interaction point: uniform in the square and in height, inside the cylinder
            while True:
                v0 = np.array([R.RNG.uniform(-HW[sp], HW[sp]), R.RNG.uniform(-HW[sp], HW[sp]), R.RNG.uniform(0, C.DRIFT)])
                if v0[0] ** 2 + v0[1] ** 2 <= C.R_CYL ** 2:
                    break
            ngen += 1
            E0 = min(Es[i], exyz[i][0, 0] * 0.99999)            # just below the first recorded energy of the trajectory
            ct = np.sqrt(min(E0 / C.E_MAX[sp], 1.0)); st = np.sqrt(1 - ct * ct); ph = 2 * np.pi * R.RNG.random()
            d = np.array([-ct, st * np.cos(ph), st * np.sin(ph)])
            r = R.deposits(exyz[i], coll.get(i + 1, ()), sp, E0, d, v0, tabs)
            if r is None:                                       # nothing deposited near the chip
                continue
            im = R.image(r[0], r[1], sigma)
            if im is None:                                      # no image
                continue
            L, Ev, edge = im
            Eobs = Ev + R.RNG.normal() * C.RES_E * np.sqrt(Ev)  # energy resolution
            rows.append((L, Eobs, Ev, E0, edge, max(abs(v0[0]), abs(v0[1])) < C.HALF, v0[2], r[4], R.LAST['esec'], R.LAST['eprim']))
    a = np.array(rows, float)
    C.OUTPUT.mkdir(exist_ok=True)
    np.savez_compressed(C.OUTPUT / f'sim_{sp}.npz',
                        L=a[:, 0],            # observed length (mm)
                        E=a[:, 1],            # visible energy, with the energy resolution (keVee)
                        Etrue=a[:, 2],        # collected energy before the smearing (keVee)
                        ER=a[:, 3],           # recoil energy (keV)
                        edge=a[:, 4],         # 1 if the image touches the border of the chip
                        over_chip=a[:, 5],    # 1 if the interaction point is above the chip
                        z=a[:, 6],            # height of the interaction point above the readout plane (mm)
                        stops=a[:, 7],        # 1 if the primary stopped inside the gas
                        Esec=a[:, 8],         # ionization of the secondary recoils near the chip (keV)
                        Eprim=a[:, 9],        # ionization of the primary near the chip (keV)
                        ngen=ngen)            # number of recoils generated
    sel = (a[:, 1] >= C.E_THR) & (a[:, 5] > 0)
    print(f'{sp}: {N} trajectories, {ngen} recoils generated, {len(a)} with an image; interaction point over the chip and '
          f'E_vis >= {C.E_THR:.0f} keVee: {sel.sum()}; of those, image touching the border {100 * a[sel, 4].mean():.1f}%; '
          f'L median {np.median(a[sel, 0]):.2f}, 97.5% {np.percentile(a[sel, 0], 97.5):.2f}, longest {a[sel, 0].max():.2f} mm; '
          f'E_vis median {np.median(a[sel, 1]):.0f} keVee', flush=True)
    print(f'   secondary recoils placed: {R.STAT["sec"]} (as a straight segment: {R.STAT["fallback"]}); their share of the '
          f'ionization in the selected events: {100 * a[sel, 8].sum() / max(a[sel, 8].sum() + a[sel, 9].sum(), 1e-9):.2f}%', flush=True)


if __name__ == '__main__':
    R.RNG = np.random.default_rng(SEED)
    main(SP)
