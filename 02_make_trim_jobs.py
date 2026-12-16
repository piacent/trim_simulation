"""Write the TRIM input file (TRIM.IN, SRIM-2013 batch format) of every job listed in inputs/trim_jobs.txt.

usage: python3 02_make_trim_jobs.py        -> trim_runs/<job>/TRIM.IN, and trim_runs/queue.txt for the runner

Settings common to all jobs
  target   one layer of gas with H : He : C : O = 3.6 : 0.4 : 1.2 : 0.6 atoms (40% helium, 60% dimethyl ether
           C2H6O by volume), density 0.963 mg/cm3 (0.8 atm, 23 C, ideal gas), compound correction 1
  ion      started at the surface along the normal, at the endpoint recoil energy of its species
  damage   mode 1, 'ion distribution and quick calculation of damage': the ion is followed collision by
           collision; the atoms it strikes are not transported by TRIM (the simulation transports them, see
           recoil_image.py)
  output   RANGE_3D.txt  stopping point of each ion
           EXYZ.txt      position, energy and electronic stopping power of each ion, one row per energy step
                         (5 keV for C and O, 10 keV for He, 20 keV for H; TRIM writes the row at the first
                         collision after the step, so the rows are farther apart for the light ions)
           COLLISON.txt  every collision of the ion: its energy, position, struck atom and transferred energy
                         (C and O only: their secondary recoils matter)
"""
import common as C

IONS = {'H': (1, 1.008), 'He': (2, 4.003), 'C': (6, 12.000), 'O': (8, 15.995)}          # Z, mass (u)
# target atoms: symbol, Z, mass, atoms per average molecule = 0.6 x (6 H, 2 C, 1 O) + 0.4 x He
ELEMENTS = [('H', 1, 1.008, 3.6), ('He', 2, 4.0026, 0.4), ('C', 6, 12.011, 1.2), ('O', 8, 15.999, 0.6)]
LABEL = 'He:DME 40:60 0.8 atm 23C'
WIDTH = {'H': 3.0e9, 'He': 4.0e8, 'C': 1.0e8, 'O': 1.0e8}      # target thickness (Angstrom), well beyond the range
# displacement, lattice and surface binding energies (eV): SRIM defaults, irrelevant for ranges in a gas
EDISP = {'H': 10, 'He': 5, 'C': 28, 'O': 28}
ELATT = {'H': 3, 'He': 1, 'C': 3, 'O': 3}
ESURF = {'H': 2, 'He': 2, 'C': 7.41, 'O': 2}


def trim_in(ion, E, N, seed, coll, exyz):
    """text of TRIM.IN for N ions of energy E (keV)"""
    Z1, M1 = IONS[ion]; tot = sum(e[3] for e in ELEMENTS)
    L = ['==> SRIM-2013.00 This file controls TRIM Calculations.',
         'Ion: Z1 ,  M1,  Energy (keV), Angle,Number,Bragg Corr,AutoSave Number.',
         f'     {Z1}   {M1:.3f}   {E:.2f}   0   {N}   1   100000',
         'Cascades(1=No;2=Full;3=Sputt;4-5=Ions;6-7=Neutrons), Random Number Seed, Reminders',
         f'                      1                                   {seed}       0',
         'Diskfiles (0=no,1=yes): Ranges, Backscatt, Transmit, Sputtered, Collisions(1=Ion;2=Ion+Recoils), Special EXYZ.txt file',
         f'                          1       0           0       0               {coll}                               {exyz}',
         'Target material : Number of Elements & Layers',
         f'"{ion} ({E:.0f} keV) into {LABEL}"       {len(ELEMENTS)}               1',
         'PlotType (0-5); Plot Depths: Xmin, Xmax(Ang.) [=0 0 for Viewing Full Target]',
         '       5                         0            0',
         'Target Elements:    Z   Mass(amu)']
    L += [f'Atom {i + 1} = {s} =       {Z}  {m}' for i, (s, Z, m, st) in enumerate(ELEMENTS)]
    L += ['Layer   Layer Name /               Width Density    ' + '  '.join(f'{s}({Z})' for s, Z, m, st in ELEMENTS),
          'Numb.   Description                (Ang) (g/cm3)    ' + '  '.join('Stoich' for _ in ELEMENTS),
          f' 1      "MIX"           {WIDTH[ion]:.4g}  {C.RHO_MIX:.7f}    ' + '  '.join(f'{st / tot:.6f}' for s, Z, m, st in ELEMENTS),
          '0  Target layer phases (0=Solid, 1=Gas)', '1',
          'Target Compound Corrections (Bragg)', ' 1',
          'Individual target atom displacement energies (eV)', '  '.join(f'{EDISP[s]:7}' for s, *_ in ELEMENTS),
          'Individual target atom lattice binding energies (eV)', '  '.join(f'{ELATT[s]:7}' for s, *_ in ELEMENTS),
          'Individual target atom surface binding energies (eV)', '  '.join(f'{ESURF[s]:7}' for s, *_ in ELEMENTS),
          'Stopping Power Version (1=2011, 0=2011)', ' 0']
    return '\r\n'.join(L) + '\r\n'              # TRIM is a Windows program: CR LF line ends


if __name__ == '__main__':
    C.TRIM_RUNS.mkdir(exist_ok=True); names = []
    for name, ion, E, N, seed, coll, exyz in C.job_list():
        d = C.TRIM_RUNS / name; d.mkdir(exist_ok=True)
        with open(d / 'TRIM.IN', 'w', newline='') as f:
            f.write(trim_in(ion, E, N, seed, coll, exyz))
        names.append(name)
    # heavy jobs first in the queue (C and O take about five times longer per ion than H)
    order = sorted(names, key=lambda n: 'OCHeH'.index(n.split('_')[0]))
    open(C.TRIM_RUNS / 'queue.txt', 'w').write('\n'.join(order) + '\n')
    print(f'{len(names)} jobs written in {C.TRIM_RUNS}; density {C.RHO_MIX * 1e3:.4f} mg/cm3')
