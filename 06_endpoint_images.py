"""The longest images that carbon and oxygen recoils can give.

usage: python3 06_endpoint_images.py SPECIES        SPECIES = C or O
  needs cache/tracks_<ion>.pkl of all four species; writes output/endpoint_<ion>.npz and prints a summary

Most favourable case for a long image: a recoil at the endpoint energy, parallel to the readout plane, with
the largest diffusion (that of the full drift, 0.14 mm, for every electron). Every endpoint-energy TRIM
trajectory is imaged once in this configuration, with its secondary recoils above 1 keV.

For each trajectory the script also records the secondary recoil that stops farthest along the initial
direction: an image can be appreciably longer than the others only if the primary gives a large energy to a
helium atom, which then travels beyond the point where the primary stops.
"""
import os
import sys
import numpy as np

import common as C
import recoil_image as R

SP = sys.argv[1]
SEED = 20261216 + 'COHeH'.index(SP) + 100


def main(sp):
    end, exyz, coll = C.load_tracks(sp)
    N = min(len(exyz), int(os.environ.get('LIMIT', 10 ** 9)))
    tabs = {s: C.Table(s) for s in C.SPECIES}
    R.POOL[sp] = exyz
    d = np.array([1.0, 0.0, 0.0])                                         # along a pixel row
    v0 = np.array([-C.HALF + 12.5 * C.PIX, 0.5 * C.PIX, 7.0])             # start: centre of pixel 12 of the row
    sigma = lambda z: np.full(len(z), C.SIGMA_MAX)                        # full-drift diffusion for every electron
    L = np.full(N, np.nan); gain = np.full(N, -9.0); who = np.zeros(N, 'U2'); Tk = np.zeros(N)
    for i in range(N):
        E0 = exyz[i][0, 0] * 0.99999                                      # the whole trajectory
        r = R.deposits(exyz[i], coll.get(i + 1, ()), sp, E0, d, v0, tabs, margin=3.0, tmin=1.0)
        L[i] = R.image(r[0], r[1], sigma)[0]
        if r[3] is not None:                                              # farthest secondary
            gain[i] = r[3][0] - r[2]; who[i] = r[3][1]; Tk[i] = r[3][2]
    C.OUTPUT.mkdir(exist_ok=True)
    np.savez_compressed(C.OUTPUT / f'endpoint_{sp}.npz',
                        L=L,          # observed length (mm)
                        gain=gain,    # how far beyond the end of the primary the farthest secondary stops (mm; -9: no secondary)
                        who=who,      # species of that secondary
                        T=Tk)         # its energy (keV)
    top = np.argsort(-L)[:3]
    print(f'{sp} at {C.E_MAX[sp]:.1f} keV, {N} trajectories: observed length median {np.median(L):.3f}, 99% below {np.percentile(L, 99):.3f}, '
          f'longest {L.max():.3f} mm')
    print('   three longest (farthest secondary, its energy, its stop beyond the end of the primary): '
          + '; '.join(f'{L[i]:.2f} mm ({who[i] or "-"} {Tk[i]:.0f} keV, {gain[i]:+.2f} mm)' for i in top))


if __name__ == '__main__':
    R.RNG = np.random.default_rng(SEED)
    main(SP)
