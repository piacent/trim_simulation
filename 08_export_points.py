"""Write the compact copy of the simulated events that is shipped with the code.

usage: python3 08_export_points.py        output/sim_<ion>.npz -> data/points_<ion>.npz

Kept: the events with the interaction point above the chip (the only ones used for the figure), with
  L          observed length (mm)
  E          visible energy, with the energy resolution (keVee)
  ER         recoil energy (keV)
  edge       1 if the image touches the border of the chip (the length is then a lower limit)
  over_chip  1 for all of them (kept so that the plotting script reads both kinds of file)
  ngen       number of recoils generated to obtain them
No selection on the visible energy is applied here.
"""
import numpy as np

import common as C

(C.HERE / 'data').mkdir(exist_ok=True)
for sp in C.SPECIES:
    d = np.load(C.OUTPUT / f'sim_{sp}.npz'); m = np.isfinite(d['L']) & (d['over_chip'] > 0)
    np.savez_compressed(C.HERE / 'data' / f'points_{sp}.npz', L=d['L'][m], E=d['E'][m], ER=d['ER'][m].astype(np.float32),
                        edge=d['edge'][m].astype(np.uint8), over_chip=np.ones(m.sum(), np.uint8), ngen=d['ngen'])
    sel = d['E'][m] >= C.E_THR
    print(f'{sp}: {m.sum()} events with the interaction point above the chip, {sel.sum()} of them with E_vis >= {C.E_THR:.0f} keVee; '
          f'image touching the border {100 * d["edge"][m][sel].mean():.1f}%; longest {d["L"][m][sel].max():.2f} mm')
