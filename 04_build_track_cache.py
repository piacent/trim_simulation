"""Parse the TRIM output files once and store the trajectories of one species in a single file.

usage: python3 04_build_track_cache.py SPECIES        SPECIES = H, He, C or O
  reads  trim_runs/<job>/RANGE_3D.txt, EXYZ.txt and (C, O) COLLISON.txt of all the jobs of that species
  writes cache/tracks_<ion>.pkl (300 to 670 MB for 100,000 ions) and prints the table of ranges

The text files of TRIM take minutes to read; the simulation scripts read this cache instead.
Content of the file: (stopping points, list of trajectories, collisions), see common.parse_tracks.
"""
import sys
import pickle
import numpy as np

import common as C

sp = sys.argv[1]
ends, exyz, coll = C.parse_tracks(sp)
C.CACHE.mkdir(exist_ok=True)
pickle.dump((ends, exyz, coll), open(C.CACHE / f'tracks_{sp}.pkl', 'wb'), protocol=4)
R = np.linalg.norm(ends, axis=1)        # distance between the starting point and the stopping point
print(f'{sp} at {C.E_MAX[sp]:.1f} keV: {len(R)} ions; distance from start to stop: mean {R.mean():.4f}, '
      f'standard deviation {R.std():.4f}, largest {R.max():.4f} mm; recorded points per trajectory: median {int(np.median([len(t) for t in exyz]))}')
