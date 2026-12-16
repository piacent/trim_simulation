"""Write the input files (SR.IN format) of the SRIM 'SR Module' for the four range tables of
inputs/sr_tables/: each ion in the gas mixture, 1 keV to 3 MeV, stopping in MeV cm2/mg.

usage: python3 make_sr_inputs.py        -> SR_<ion>_MIX.txt.IN in the current folder
Each file is then copied as SR.IN into the 'SR Module' folder of SRIM and SRModule.exe is run there.
"""
R, T = 8.314462618, 296.15
RHO = 0.8 * 101325 * (0.4 * 4.0026 + 0.6 * 46.069) / (R * T) * 1e-6             # g/cm3
IONS = {'H': (1, 1.008), 'He': (2, 4.003), 'C': (6, 12.000), 'O': (8, 15.995)}
TARGET = [(1, 'Hydrogen', 3.6, 1.008), (2, 'Helium', 0.4, 4.0026), (6, 'Carbon', 1.2, 12.011), (8, 'Oxygen', 0.6, 15.999)]
for ion, (Z1, M1) in IONS.items():
    out = f'{ion}_MIX.txt'
    L = ['---Stopping/Range Input Data (Number-format: Period = Decimal Point)', '---Output File Name', f'"{out}"',
         '---Ion(Z), Ion Mass(u)', f'{Z1}   {M1}', '---Target Data: (Solid=0,Gas=1), Density(g/cm3), Compound Corr.',
         f'1    {RHO:.7f}    1', '---Number of Target Elements', f' {len(TARGET)} ',
         '---Target Elements: (Z), Target name, Stoich, Target Mass(u)']
    L += [f'{Z}   "{name}"               {st}             {m}' for Z, name, st, m in TARGET]
    L += ['---Output Stopping Units (1-8)', ' 5', '---Ion Energy : E-Min(keV), E-Max(keV)', ' 1    3000']
    open(f'SR_{out}.IN', 'w', newline='').write('\r\n'.join(L) + '\r\n')
