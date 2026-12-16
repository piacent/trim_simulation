# Simulation of nuclear recoils in the MARVEL detector with SRIM/TRIM

This folder holds the code that produced the simulated recoils and the figure of observed length
against visible energy (Fig. 1 of the paper), together with the simulated events themselves.

The simulation answers one question: for a hydrogen, helium, carbon or oxygen nucleus struck by a
2.5 MeV neutron in the gas of the MARVEL detector (Yi et al., Nature 649, 580, 2026), what length
and what visible energy does its image on the pixel chip have? The figure shows, for each species,
the region that holds 95% of the simulated recoils, and the six observed events on top.

## Quick start: remake the figure

The simulated events are shipped in `data/`, so the figure needs no simulation:

```bash
pip install -r requirements.txt
```

```bash
python3 07_plot_fig1.py
```

This writes `output/fig_L_Evis.pdf` (and `.png`) and prints the numbers that go with it (kept in
`output/log_fig1.txt`). With LaTeX installed the labels are typeset by it; without it matplotlib's
own fonts are used.

## How the simulation works

| Step | What happens | Script |
|---|---|---|
| 1 | Largest recoil energy of each species for a 2.5 MeV neutron: H 2500, He 1607.9, C 715.4, O 558.2 keV | `01_endpoint_energies.py` |
| 2 | TRIM transports 100,000 ions per species, all started at that energy, in the gas | `02_make_trim_jobs.py`, `trim_docker/` |
| 3 | Angular distributions of elastic neutron scattering at 2.5 MeV, from ENDF/B-VIII.0 | `03_endf_angular_distributions.py` |
| 4 | The TRIM output is parsed once and stored | `04_build_track_cache.py` |
| 5 | Recoils are generated and imaged | `05_simulate_recoils.py`, `recoil_image.py` |
| 6 | Longest possible carbon and oxygen images | `06_endpoint_images.py` |
| 7 | 95% regions and figure | `07_plot_fig1.py` |

Step 5 in more detail, for each recoil:

1. **Energy.** The recoil energy is drawn from the elastic angular distribution: it is
   E_max (1 − μ) / 2, with μ the cosine of the scattering angle in the centre of mass. Only
   energies above 30 keV are generated.
2. **Trajectory.** TRIM was run only at the largest energy. A recoil of lower energy E uses the
   part of one of those trajectories that follows the point where the ion has slowed down to E.
   This is allowed because, in a homogeneous gas, what happens to an ion depends only on its
   present energy.
3. **Direction and position.** The trajectory is turned so that it starts at the angle θ from the
   neutron direction given by kinematics, cos²θ = E / E_max, with a random azimuth and a random
   roll. Its starting point is uniform in the gas around the chip. It is cut where the ion leaves
   the gas.
4. **Secondary recoils.** A carbon or oxygen ion can give a sizeable energy to an atom of the gas.
   TRIM records these collisions. Each struck atom above 2 keV is itself transported: it gets the
   end of a TRIM trajectory of its own species, attached at the collision point in the direction
   given by two-body kinematics.
5. **Ionization.** The energy given to electrons along each step comes from the electronic
   stopping power that TRIM records, and becomes a number of electrons (30 eV each, Poisson).
6. **Image.** Each electron drifts to the readout plane and diffuses sideways by a Gaussian whose
   width grows with the drift distance z: σ(z) = 0.14 mm × √(z / 14 mm). Electrons are counted in
   83 µm pixels on a 72 × 72 chip. A pixel is lit with one electron. Only the largest connected
   group of lit pixels is kept.
7. **Observables.** The observed length is the extent of that group along its principal axis. The
   visible energy is its number of electrons times 30 eV, smeared with a resolution of
   0.27 √E (keVee).

Each TRIM trajectory is used many times (H 80, He 50, C 20, O 20), each time with a new energy,
direction, roll and starting point. Most recoils leave no image on the chip. The figure uses the
events whose starting point is above the chip and whose visible energy is at least 35 keVee.

## Parameters

| Quantity | Value | Where |
|---|---|---|
| Gas | He : DME = 40 : 60, 0.8 atm, 23 °C, 0.963 mg/cm³ (atoms H : He : C : O = 3.6 : 0.4 : 1.2 : 0.6) | `common.py`, `02_make_trim_jobs.py` |
| Neutron energy | 2.5 MeV | `common.py` (`E_MAX`), `inputs/endf_250MeV.json` |
| Drift volume | cylinder of 27.5 mm diameter, 14 mm high | `common.py` |
| Chip | 72 × 72 pixels of 83 µm, centred under the cylinder | `common.py` |
| Energy per electron | 30 eV | `common.py` (`W_EV`) |
| Diffusion after the full drift | 0.14 mm | `common.py` (`SIGMA_MAX`) |
| Energy resolution | 0.27 √E keVee | `common.py` (`RES_E`) |
| Selection | visible energy ≥ 35 keVee | `common.py` (`E_THR`) |
| Six observed events | length range, visible energy and its uncertainty | `07_plot_fig1.py` (`EV`, `DE`) |
| Region | histogram in bins of 0.1 mm × 10 keVee, Gaussian smoothing of one bin, 95% highest-density region | `07_plot_fig1.py` |

## Files

| Path | Content |
|---|---|
| `common.py` | constants, readers of the TRIM and SRIM files, SRIM tables, trajectory loader |
| `recoil_image.py` | from a trajectory to ionization deposits (`deposits`) and from deposits to an image (`image`) |
| `01_` to `08_` scripts | the steps above; each begins with a description and its usage |
| `trim_docker/` | recipe to run SRIM-2013 in batch mode inside a Linux container |
| `inputs/trim_jobs.txt` | the 90 TRIM jobs: ion, energy, number of ions, random seed, output options |
| `inputs/sr_tables/` | SRIM range tables of the four ions in the gas (written by the SRIM "SR Module" from the inputs of `trim_docker/make_sr_inputs.py`) |
| `inputs/endf_250MeV.json` | Legendre coefficients of the elastic angular distributions at 2.5 MeV |
| `data/points_<ion>.npz` | the simulated events with the starting point above the chip |
| `output/` | figure and log; simulation outputs are written here |

Arrays in `data/points_<ion>.npz` (read with `numpy.load`):

| Name | Meaning |
|---|---|
| `L` | observed length (mm) |
| `E` | visible energy, with the energy resolution (keVee) |
| `ER` | recoil energy (keV) |
| `edge` | 1 if the image touches the border of the chip, so that the length is a lower limit |
| `ngen` | number of recoils generated to obtain these events |

No cut on the visible energy is applied in these files.

| Species | Events in the file | With visible energy ≥ 35 keVee | Of those, image touching the border |
|---|---|---|---|
| H | 480,117 | 342,262 | 83.9% |
| He | 378,517 | 360,054 | 59.2% |
| C | 589,652 | 550,752 | 41.5% |
| O | 588,874 | 544,629 | 35.9% |

## Running everything from the start

What is not in this folder, and why:

- **SRIM-2013.** It is distributed by its authors at <http://www.srim.org> and must be downloaded
  from there.
- **The raw TRIM output** (7.4 GB of text files). It is reproduced by steps 2 and 4.
- **The ENDF/B-VIII.0 files.** They are public at
  <https://www.nndc.bnl.gov/endf-b8.0/zips/ENDF-B-VIII.0_neutrons.zip>; the coefficients read
  from them are already in `inputs/endf_250MeV.json`.

SRIM is a 32-bit Windows program. We ran it under Wine in a Docker container:

```bash
docker build --platform linux/386 -t srim-wine:1 trim_docker
```

```bash
docker run -d --name srim_setup --platform linux/386 -v /folder/with/SRIM-2013-Std.zip:/dl:ro -v "$PWD/trim_docker/install_srim.sh":/install_srim.sh:ro srim-wine:1 sleep infinity
```

```bash
docker exec srim_setup bash /install_srim.sh
```

```bash
docker commit srim_setup srim-ready:1
```

Then the jobs, the cache and the simulation:

```bash
python3 02_make_trim_jobs.py
```

```bash
trim_docker/run_queue.sh 8
```

```bash
for sp in H He C O; do python3 04_build_track_cache.py $sp; done
```

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
```

```bash
for sp in H He C O; do python3 05_simulate_recoils.py $sp; done
```

```bash
for sp in C O; do python3 06_endpoint_images.py $sp; done
```

```bash
python3 07_plot_fig1.py
```

When `output/sim_<ion>.npz` exists, `07_plot_fig1.py` reads it instead of `data/`.
`08_export_points.py` writes the compact files of `data/` from it.

Time and memory on an 8-core ARM laptop with 16 GB:

- TRIM, under emulation: about 5 hours for 30,000 ions of each species, so about 16 hours in all.
  Carbon and oxygen take about five times longer per ion than protons.
- Cache: 2 minutes. The four files take 1.9 GB.
- Simulation: 35 to 80 minutes per species. The carbon and oxygen runs load the trajectories of
  all four species and need several GB of memory each, so run them one or two at a time on a
  16 GB machine.

All random numbers have fixed seeds: those of TRIM are in `inputs/trim_jobs.txt`, those of the
simulation in the scripts. With the same TRIM output the scripts give the same events.

Two of the 400,000 ions are not used: one proton whose rows TRIM wrote incompletely, and one
helium that was scattered backwards out of the target, for which TRIM gives no stopping point.

## Software

Python 3.12 with numpy 1.26, scipy 1.16 and matplotlib 3.10; SRIM-2013 (J. F. Ziegler,
M. D. Ziegler and J. P. Biersack, Nucl. Instrum. Meth. B 268, 1818, 2010); ENDF/B-VIII.0
(D. A. Brown et al., Nucl. Data Sheets 148, 1, 2018).
