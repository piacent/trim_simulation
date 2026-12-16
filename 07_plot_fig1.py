"""The figure: regions holding 95% of the simulated recoils of each species in the plane of observed length
against visible energy, with the six observed events.

usage: python3 07_plot_fig1.py [OUT.pdf]        default output/fig_L_Evis.pdf (a .png copy is written next to it)
  reads output/sim_<ion>.npz (05_simulate_recoils.py) or, if absent, the copy shipped in data/points_<ion>.npz

Selection: interaction point above the chip, visible energy of at least 35 keVee.
Region of a species: two-dimensional histogram in bins of 0.1 mm x 10 keVee, smoothed with a Gaussian of one
bin; the region is the set of bins above the density level that contains 95% of the events (highest-density
region). The six events are drawn at the centre of their length range, with the range as horizontal bar and
the uncertainty of the visible energy as vertical bar.

The script also prints
  1) the number of selected events per species;
  2) for each event and species, the smallest highest-density region that contains the event (percent; up
     to 95 means that the event is inside the 95% region);
  3) the effect of rescaling all simulated visible energies by a common factor kappa: the values of kappa
     for which the length range of each event touches the 95% region of each species.
"""
import sys
import shutil
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba
from matplotlib.patches import Patch
from scipy.ndimage import gaussian_filter

import common as C

OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else C.OUTPUT / 'fig_L_Evis.pdf'
COL = {'H': '#257de0', 'He': '#f47230', 'C': '#00b894', 'O': '#b8860b'}
INK = '#333333'
# the six events: length range (mm), visible energy (keVee), side of the label
EV = {'a': (4.70, 4.91, 273.0, 'r'), 'b': (2.53, 2.76, 256.3, 'r'), 'c': (3.11, 3.27, 261.1, 'r'),
      'd': (4.06, 4.29, 215.9, 'r'), 'e': (4.32, 4.48, 78.7, 'l'), 'f': (4.43, 4.63, 83.3, 'r')}
DE = {'a': 4.4, 'b': 4.3, 'c': 4.3, 'd': 3.9, 'e': 2.4, 'f': 2.4}          # uncertainty of the visible energy (keVee)
XB = np.arange(0, 9.05, 0.1); YB = np.arange(0, 2700.1, 10.0)               # bin edges: 0.1 mm, 10 keVee
XC, YC = 0.5 * (XB[1:] + XB[:-1]), 0.5 * (YB[1:] + YB[:-1])
XLIM, YLIM = (0.0, 5.5), (0.0, 800.0)


def load(sp):
    """observed length and visible energy of the events with the interaction point above the chip"""
    fn = C.OUTPUT / f'sim_{sp}.npz'
    if not fn.exists():
        fn = C.HERE / 'data' / f'points_{sp}.npz'
    d = np.load(fn); m = np.isfinite(d['L']) & (d['over_chip'] > 0)
    return d['L'][m], d['E'][m]


def hdr(L, E, smooth=1.0):
    """smoothed histogram H; the density level of its 95% highest-density region; the bin contents sorted from
    the highest, and their cumulative sum (used to find the region that contains a given point)"""
    H, _, _ = np.histogram2d(L, E, bins=[XB, YB]); H = gaussian_filter(H, smooth)
    v = np.sort(H.ravel())[::-1]; c = np.cumsum(v)
    return H, v[np.searchsorted(c, 0.95 * c[-1])], v, c


def inside(H, lev, l0, l1, en):
    """does the event (length range l0 to l1, energy en) touch the region H >= lev?"""
    i0, i1 = np.searchsorted(XB, l0, side='right') - 1, np.searchsorted(XB, l1, side='right') - 1
    j = np.searchsorted(YB, en, side='right') - 1
    return bool((H[i0:i1 + 1, j] >= lev).any())


plt.rcParams.update({'font.size': 9.5, 'axes.linewidth': 0.8, 'xtick.major.width': 0.8, 'ytick.major.width': 0.8,
                     'xtick.major.size': 3.5, 'ytick.major.size': 3.5, 'xtick.direction': 'out', 'ytick.direction': 'out',
                     'font.family': 'serif', 'mathtext.fontset': 'cm', 'savefig.dpi': 300})
TEX = bool(shutil.which('latex'))           # with LaTeX installed the labels are typeset by it
if TEX:
    plt.rcParams.update({'text.usetex': True, 'text.latex.preamble': r'\usepackage{amsmath}'})

data = {sp: load(sp) for sp in C.SPECIES}
fig, ax = plt.subplots(figsize=(3.404, 2.995))
report = []
for z, sp in enumerate(C.SPECIES):
    L, E = data[sp]; m = E >= C.E_THR
    H, lev, v, c = hdr(L[m], E[m])
    ax.contourf(XC, YC, H.T, levels=[lev, 1.01 * H.max()], colors=[COL[sp]], alpha=0.25, zorder=2 + z)
    ax.contour(XC, YC, H.T, levels=[lev], colors=[COL[sp]], linewidths=1.0, zorder=7 + z)
    # smallest highest-density region containing each event: fraction of the events in bins denser than its bin
    cover = {k: 100 * v[v > H[np.searchsorted(XB, 0.5 * (l0 + l1)) - 1, np.searchsorted(YB, en) - 1]].sum() / c[-1]
             for k, (l0, l1, en, _) in EV.items()}
    report.append((sp, int(m.sum()), cover, {k: inside(H, lev, l0, l1, en) for k, (l0, l1, en, _) in EV.items()}))
for k, (l0, l1, en, side) in EV.items():
    xc = 0.5 * (l0 + l1)
    ax.errorbar([xc], [en], xerr=[[xc - l0], [l1 - xc]], yerr=[DE[k]], fmt='o', color=INK, ms=2.6, elinewidth=0.9,
                capsize=2.0, capthick=0.9, zorder=20)
    ax.annotate(rf'\textbf{{{k}}}' if TEX else k, (l1 if side == 'r' else l0, en), xytext=(3.4 if side == 'r' else -3.4, 0),
                textcoords='offset points', ha='left' if side == 'r' else 'right', va='center', fontsize=9.5, color=INK,
                fontweight='bold', zorder=21)
ax.set_xlim(*XLIM); ax.set_ylim(*YLIM)
ax.set_xticks([0, 1, 2, 3, 4, 5]); ax.set_yticks([0, 200, 400, 600, 800])
ax.set_xlabel(r'observed length $L_{\rm obs}$ [mm]'); ax.set_ylabel(r'visible energy $E_{\rm vis}$ [keV$_{\rm ee}$]')
fig.legend([Patch(facecolor=to_rgba(COL[s], 0.4), edgecolor='none') for s in C.SPECIES], list(C.SPECIES),
           title=r'95\% of simulated recoils above 35 keV$_{\rm ee}$' if TEX else r'95% of simulated recoils above 35 keV$_{\rm ee}$',
           loc='upper center', ncol=4, frameon=False, fontsize=9, title_fontsize=9, handlelength=2.4, handleheight=0.7,
           columnspacing=1.4, handletextpad=0.6, borderaxespad=0.0, borderpad=0.25, labelspacing=0.3, bbox_to_anchor=(0.573, 1.0))
fig.subplots_adjust(left=0.1506, right=0.9959, bottom=0.1429, top=0.8407)
OUT.parent.mkdir(exist_ok=True); fig.savefig(OUT); fig.savefig(OUT.with_suffix('.png'), dpi=220)
print('written', OUT.name, 'and', OUT.with_suffix('.png').name)

print(f'\n1) selected events: interaction point above the chip, visible energy of at least {C.E_THR:.0f} keVee')
for sp, n, cover, ins in report:
    print(f'  {sp:2s} {n:7d}')

print('\n2) smallest highest-density region containing each event, at the centre of its length range (percent; up to 95 = inside the 95% region)')
for sp, n, cover, ins in report:
    print(f'  {sp:2s}  ' + '  '.join(f'{k}: {x:5.1f}' for k, x in cover.items())
          + '   | length range touches the 95% region: ' + ' '.join(k for k, t in ins.items() if t))

print('\n3) rescaling of the simulated visible energies, E_vis -> kappa * E_vis (selection kappa * E_vis >= 35 keVee, same bins):')
print('   values of kappa for which the length range of the event touches the 95% region of the species')
KAP = np.round(np.arange(0.05, 2.0001, 0.01), 2); NMIN = 2000
print(f'   (kappa from {KAP[0]} to {KAP[-1]} in steps of 0.01; a value is skipped if fewer than {NMIN} events pass the selection)')
for sp in C.SPECIES:
    L, E = data[sp]; ok = {k: [] for k in EV}
    for kap in KAP:
        m = kap * E >= C.E_THR
        if m.sum() < NMIN:                       # too few events left to define a region
            for k in EV:
                ok[k].append(False)
            continue
        H, lev, v, c = hdr(L[m], kap * E[m])
        for k, (l0, l1, en, _) in EV.items():
            ok[k].append(inside(H, lev, l0, l1, en))
    s = f'  {sp:2s} '
    for k in EV:
        a = np.array(ok[k]); runs = []
        if a.any():                              # turn the list of accepted values into ranges
            edges = np.flatnonzero(np.diff(np.concatenate([[0], a.astype(int), [0]])))
            runs = [f'{KAP[i]:.2f}-{KAP[j - 1]:.2f}' for i, j in zip(edges[::2], edges[1::2])]
        s += f' {k}: {", ".join(runs) if runs else "never":<12s}'
    print(s)
