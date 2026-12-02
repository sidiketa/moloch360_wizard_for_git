# moloch360 – installation

Other languages: [français](INSTALL_fr.md) · [italiano](INSTALL_it.md)

This page takes you from the package as downloaded to a first forecast. After the prerequisites there are
**two paths that do the same things**: choose one.

| | Path | For whom |
|---|---|---|
| **0** | [Prerequisites](#0-prerequisites) | everybody |
| **1** | [With the wizard](#1-path-with-the-wizard), in the browser | those who prefer a page with the checks in view |
| **2** | [From the terminal](#2-path-from-the-terminal-bash-or-python), with bash or Python | those who work without a browser, or want an automatic installation |

The two paths write the same files (`config/moloch360.conf`, `build/`, `domain/`): you can start with one
and go on with the other. The guide with every step done by hand is
[doc/INSTALLATION.md](doc/INSTALLATION.md); the guide of the wizard is [doc/WIZARD.md](doc/WIZARD.md).

---

## 0. Prerequisites

**Already on the machine:**

| What | Notes |
|---|---|
| Fortran compiler with MPI | tested: ifort 19.0.3 with OpenMPI 4.0.3; gfortran 10 or later has its options ready but is not tested |
| GNU make, bash 4, awk, zlib | normally already in the system |
| Python 3.6 or later | wizard, Zarr stores, `install.py`; not needed by `install.sh` |
| `js` (SpiderMonkey shell) | needed to create a domain; on CentOS 7 it is the package `js` |
| `curl` and `wgrib2` | download and crop of the GFS data |
| Slurm | model, postprocessing and Zarr run as jobs |

**To get**, because they are not in the package. They can be anywhere: you give the directories during the
installation.

| What | Size | Notes |
|---|---|---|
| ecCodes with the Fortran interface | – | built with the same Fortran compiler; tested: 2.31.0. How to build it: [doc/INSTALLATION.md](doc/INSTALLATION.md), step 2 |
| Global static data for premoloch | about 46 GB | orography, soil, vegetation; one directory |
| ecRad climatologies | about 1.1 GB | two files, from https://www.isac.cnr.it/dinamica/geo_dataset/ |
| A directory for the initial data | empty | you must be able to write in it; the GFS files are downloaded there |

**The package:**

```
git clone <address> moloch360
cd moloch360
```

---

## 1. Path with the wizard

```
./wizard.sh
```

The script prints the address to open in the browser, which ends with `?key=...`, and the ssh command to use
when the browser is on another computer. It needs only Python 3. The key changes at every start: without it
the pages can be read but nothing can be saved or launched.

Follow the tabs in order:

| Tab | What to do | Time |
|---|---|---|
| **1. Dirs & Tools** | complete the values: compiler and environment are proposed, the data directories are yours to write. Press “Check and save” until every row is OK, then “Build ecRad and the programs” | about 4 minutes |
| **2. Domain** | keep the test domain `sahel_4km` or change it; choose nodes, cores and partition of your cluster; check the physical options. Press “Create the domain” under the map, then “Build” in the card “Build the model” | about 1 minute |
| **3. Run** | choose the domain, date and hour of the GFS analysis, length and output formats (GRIB2, Zarr); press “Launch the run”. The page shows the state of the three jobs | depends on the domain |
| **4. Viewer** | look at the result | – |

Stop the server with Ctrl-C; it can be started again at any time, what is done stays.

---

## 2. Path from the terminal (bash or Python)

```
./install.sh              # or: python3 install.py
```

The two scripts do the same thing: `install.sh` needs only bash 4, `install.py` needs Python 3. They ask
their questions in English, French or Italian (`--lang en|fr|it`; by default the language of the system), in
four steps, skipping those already done:

| Step | What happens | Time |
|---|---|---|
| 1. Configuration | it looks for compilers, MPI, ecCodes and the other programs and proposes what it finds; it asks you the data directories; it writes `config/moloch360.conf` | a few minutes |
| 2. ecRad | `make ecrad` | about 2 minutes |
| 3. Programs | `make tools`: premoloch, postmoloch, convert_shf_to_grib2, read_grib2_write_metrogram | about 1.5 minutes |
| 4. Test domain | it proposes `sahel_4km` (646 × 458 × 60 points, 4 km over Niger and Burkina Faso) with the nodes and cores of the Slurm partition it finds; you create it as it is, change the values, or skip it. The model is built here too | about 1 minute |

How to answer: Enter accepts the proposal shown in `[brackets]`; type another value to change it; type `-`
to leave a value empty. If a build fails, the script shows the last lines of the log and the most likely
cause: correct `config/moloch360.conf` (or run `./configure.sh`) and start `./install.sh` again.

Then the first forecast, 6 hours long:

```
domain/sahel_4km/scripts/main.sh YYYYMMDDHH 6
```

with the date and hour of a GFS analysis of the last days, for example `2026120100`. The script downloads the
GFS data, runs premoloch and queues three Slurm jobs (model, postprocessing, Zarr), to be followed with
`squeue -u $USER`.

Without questions, for an automatic installation: `./install.sh --yes` after writing `config/moloch360.conf`
by hand (copy `config/moloch360.conf.example`).

---

## What you have at the end (on both paths)

| Where | What |
|---|---|
| `config/moloch360.conf` | your configuration; the only file with the directories |
| `build/bin/` | the programs and the model |
| `domain/sahel_4km/` | the domain: `config/` (input files), `bin/` (executables), `scripts/` (launch), `log/` (logs) |
| `run/sahel_4km_YYYYMMDDHH/` | the run |
| `zarr_viewer/www/data/` | the Zarr stores shown by the viewer |

`build/`, `domain/`, `run/` and `config/moloch360.conf` are not in git.

Before a real forecast, check the physical options of the domain (tab “Domain”, or the group `&model` of
`domain/sahel_4km/config/moloch360.inp`): time step, convection scheme.

## Optional: Python environment of the viewer

It is needed to convert GRIB2 files by hand and for the detailed geographic layers (roads, internal
administrative borders). Without it the viewer works all the same, with the world map of the wizard.

```
cd zarr_viewer
python3 -m venv venv
venv/bin/pip install -r requirements.txt
./get_geo.sh
```

## When something goes wrong

| Message or symptom | Cause and remedy |
|---|---|
| `config/moloch360.conf non trovato` | the configuration is missing: tab 1 of the wizard, or `./install.sh` |
| `ifort: command not found`, `mpif90: command not found` | `ENV_SETUP` in the configuration does not load compiler and MPI |
| errors on `eccodes.mod` or `-leccodes` | `ECCODES` is wrong, or ecCodes was built with another compiler |
| `js: command not found` when creating a domain | the SpiderMonkey shell is missing; another name can be given with `JS_SHELL=name` |
| the wizard cannot save or launch | the address has no key: open the one printed by `wizard.sh` |
| a domain cannot be chosen in the tab “Run” | it is not built yet: tab “Domain”, card “Build the model” |
| the model job stops at once | the job asks a number of processes different from that of the executable: create the domain again |

The complete list is at the end of [doc/INSTALLATION.md](doc/INSTALLATION.md).
