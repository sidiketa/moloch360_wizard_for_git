# moloch360 – installation guide

Other languages: [italiano](INSTALLATION_it.md) · [français](INSTALLATION_fr.md)

This guide goes from a clone of the package to the first forecast. There are eight steps; the first five
are done once, the last three for each domain or run.

The steps 3, 4 and 6 are done in one go by the guided installation, from the directory of the package:

```
./install.sh          # or: python3 install.py
```

It asks the configuration, builds ecRad and the programs, and proposes a test domain that can be created as
it is, changed or skipped. The steps below describe the same things done by hand.

| Step | What | How long |
|---|---|---|
| 1 | Check the prerequisites | – |
| 2 | Get ecCodes and the data | depends on the download (about 47 GB) |
| 3 | Clone the package and write `moloch360.conf` | a few minutes |
| 4 | Build ecRad and the tools | about 4 minutes |
| 5 | Set up the viewer (optional) | a few minutes, plus a 100 MB download |
| 6 | Create a domain | about 1 minute |
| 7 | Launch a forecast | depends on the domain |
| 8 | Look at the results | – |

Below, `M360` is the directory of the package.

## 1. Prerequisites

These must already be on the machine:

| What | What for | Notes |
|---|---|---|
| Fortran compiler with MPI | building and running the model | tested: ifort 19.0.3 with OpenMPI 4.0.3 |
| GNU make, bash, awk | build and scripts | |
| zlib (`libz`) | Zarr chunks written by postmoloch | normally already in the system |
| Python 3.6 or later | assembling the Zarr stores, web server | |
| `js` (SpiderMonkey shell) | grid calculations in `make_domain.sh` | on CentOS 7: package `js` |
| `curl` and `wgrib2` | download and cropping of the GFS data | `wgrib2` is required for dates older than 8 days |
| Slurm | model, postprocessing and Zarr as jobs | the launch scripts always use it |

For gfortran the package has the options ready (`config/make.inc.gfortran`, gfortran 10 or later) but it
has not been tested.

## 2. ecCodes and data

These are not in the package. They can be anywhere: the paths are written in step 3.

**ecCodes** (tested: 2.31.0), built with the same Fortran compiler used for MOLOCH. It needs cmake 3.12 or
later and the C and C++ compilers. The options used for the test installation, with the Intel compilers:

```
mkdir eccodes-build && cd eccodes-build
CC=icc CXX=icpc FC=ifort cmake ../eccodes-2.31.0-Source \
  -DCMAKE_INSTALL_PREFIX=/path/to/eccodes -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_LIBDIR=lib \
  -DCMAKE_C_FLAGS="-O2 -fPIC" -DCMAKE_CXX_FLAGS="-O2 -fPIC" -DCMAKE_Fortran_FLAGS="-O2 -fPIC" \
  -DENABLE_FORTRAN=ON -DBUILD_SHARED_LIBS=OFF -DENABLE_MEMFS=OFF -DENABLE_NETCDF=OFF \
  -DENABLE_JPG=OFF -DENABLE_PNG=OFF -DENABLE_AEC=OFF -DENABLE_PYTHON=OFF -DENABLE_EXAMPLES=OFF
make -j 8 && make install
```

After the installation the ecCodes directory must not be moved: the library remembers where its
definitions and its sample files are. The option `-DCMAKE_INSTALL_LIBDIR=lib` is needed because the
moloch360 Makefile looks for the libraries in `ECCODES/lib` (on some systems ecCodes would put them in
`lib64`).

**Global static data** for premoloch, about 46 GB, all in the same directory (link to be defined):

```
orogr_global_latlon_1km.bin            soil_fao_global_latlon_8km.bin     worldexp.dat
veget_global_latlon_1km.bin            vegtype_GLC2000_global_latlon_1km.bin
ecmwf_glob_0_25_lsm.bin                ecmwf_ifs_1979_2014_t2_clim.bin
lai_global_latlon_1km_day*.bin         fveg_global_latlon_1km_day*.bin
```

**Climatologies for ecRad**, about 1.1 GB, from https://www.isac.cnr.it/dinamica/geo_dataset/ :

```
ecrad_aerosol_cams_3d_climatology_47r1.txt
ecrad_greenhouse_gas_climatology_46r1.txt
```

The other ecRad files are already in the package.

**Initial data**: an empty directory you can write in is enough. The GFS files are downloaded in step 7.

## 3. Package and configuration

```
git clone <address> moloch360
cd moloch360
./configure.sh        # or: python3 configure.py
```

The launcher asks the values one by one and proposes those it finds on the system (compiler, loaded
modules, ecCodes); the data directories are yours to give. Enter accepts the proposal, `-` leaves a value
empty. It warns when something does not fit (ecCodes built with another compiler, a directory that does not
exist, a missing file) but lets you go on, so that the configuration can be completed later. At the end it
writes `config/moloch360.conf`, the only file where the directories are given: the Makefile and all the
scripts read it. To change a value, run the launcher again or edit the file.

| Key | What to write |
|---|---|
| `COMPILER` | `ifort` or `gfortran` |
| `ENV_SETUP` | commands that set up compiler and MPI, for example `"module load ..."`; empty if they are already in the PATH |
| `ECCODES` | ecCodes directory (the one with `bin`, `include`, `lib`, `share`) |
| `STATIC_DATA` | directory of the static data |
| `ECRAD_CLIM` | directory of the two ecRad climatologies; empty if they are with the static data |
| `INIT_DATA` | directory of the initial data; the GFS files will go in `INIT_DATA/GFS/YYYYMMDDHH` |
| `DOMAIN_DIR`, `RUN_DIR`, `ZARR_WWW`, `BUILD_DIR` | domains, runs, viewer directory, builds; left empty they are inside the package (`domain/`, `run/`, `zarr_viewer/www`, `build/`) |

Writing rules: `KEY=value` with no spaces around `=`, no comment on the same line, double quotes if the
value contains spaces, paths without spaces.

Runs take a lot of space until the model files are deleted: it is better to put `RUN_DIR` on a large disk.
On clusters, `M360`, `DOMAIN_DIR`, `RUN_DIR` and `ZARR_WWW` must also be visible from the compute nodes.

Check:

```
source script/m360_env.sh
which $COMPILER mpif90 grib_ls       # all three must answer
```

## 4. Build

```
make ecrad          # radiation library, in build/ecrad                 (about 2 minutes)
make tools          # premoloch, postmoloch, convert_shf_to_grib2, read_grib2_write_metrogram
ls build/bin        # the four executables
```

`make` loads the environment of the compiler by itself (`ENV_SETUP` of the configuration): there is no need to
load it in the shell first. `source script/m360_env.sh` is only for working by hand, for example to call
`ifort` or the ecCodes commands directly.

These programs do not depend on the grid and need not be built again. The model does: its grid and its
number of MPI tasks are fixed at compile time, and step 6 builds it for each domain.

Everything that is built stays in `build/`; the sources in `src/` are not touched. `make clean` deletes the
MOLOCH objects and executables, not ecRad.

## 5. Viewer (optional)

It is used to look at the forecasts in the browser and to use the domain wizard from the web page.

```
cd zarr_viewer
python3 -m venv venv
venv/bin/pip install -r requirements.txt
./get_geo.sh                  # borders, rivers, cities: about 100 MB, once
./serve.sh                    # port 8765, on the machine itself only
```

`requirements.txt` has the versions for Python 3.6; a more recent Python needs numpy, xarray, zarr
version 2, numcodecs, netCDF4.

From another computer the server is reached through an ssh tunnel, to be left open:

```
ssh -L 8765:localhost:8765 USER@MACHINE
```

and then in the browser `http://localhost:8765/` (viewer) or `http://localhost:8765/wizard/` (wizard).
More details in `zarr_viewer/README.md`.

Forecasts can be made without this step: the Zarr store is assembled with the system Python. Only
`layers.json`, the file of the geographic layers drawn by the viewer, is missing.

## 6. Creating a domain

From the command line:

```
script/make_domain.sh NAME key=value ...
```

Example, a domain of 646 x 458 points at 4 km centred on the Sahel, 168 tasks on 6 nodes of 28 cores:

```
script/make_domain.sh sahel_4km clon=4.9 clat=16.1 dlat=0.036 nlon=646 nlat=458 nlev=60 \
    nodes=6 cpn=28 tasks=168 partition=PARTITION_NAME
```

Main keys: `clon`, `clat` (centre), `dlat` (grid step in degrees), `nlon`, `nlat`, `nlev` (points and
levels), `rotated` (0 or 1), `nodes`, `cpn` (cores per node), `tasks` (MPI tasks), `partition` (Slurm
partition). The full list is at the top of `make_domain.sh`. The requested points are adjusted so that the
grid divides exactly among the tasks.

Or from the wizard page (step 5), which shows the domain on the map and has a button that launches the
same script.

Result in `DOMAIN_DIR/NAME`:

| Directory | Content |
|---|---|
| `config/` | `moloch360.inp` (grid, tasks, premoloch and model parameters) and `postmoloch.inp` |
| `bin/` | the model built for this domain, premoloch, postmoloch, convert_shf_to_grib2 |
| `scripts/` | `main.sh`, `campaign.sh`, `get_gfs.sh` and the Slurm jobs |
| `log/` | logs of the build and of the runs |

Before launching, check in `config/`:

- in `moloch360.inp`, group `&model`: time step, convection scheme, output frequency. Grid and tasks are
  not changed by hand: the domain is created again, which keeps the `&model` group;
- in `postmoloch.inp`: the fields to produce and the two output formats, `OUTPUT_FORMAT_GRIB2` and
  `OUTPUT_FORMAT_ZARR`.

## 7. Launching a forecast

```
DOMAIN_DIR/NAME/scripts/main.sh YYYYMMDDHH HOURS
```

Example: `main.sh 2026112500 48` makes a 48-hour forecast from the GFS analysis of 25 November 2026 at
00 UTC. The script:

1. downloads the GFS files and crops them on the domain, in `INIT_DATA/GFS/YYYYMMDDHH`;
2. runs premoloch on the machine it is launched from;
3. submits three chained Slurm jobs: model, postprocessing, Zarr store.

Then it exits. The run is in `RUN_DIR/NAME_YYYYMMDDHH`, the logs in `DOMAIN_DIR/NAME/log/NAME_YYYYMMDDHH/`.
The queue is shown by `squeue -u $USER`.

Useful variants (variables written in front of the command):

| Variable | Effect |
|---|---|
| `STEPS="post zarr"` | does only the given steps again (among `gfs pre model post zarr`) |
| `GFS_DIR=directory` | uses GFS files already there, without downloading |
| `ZARR_OUT=directory` | writes the Zarr store in another viewer directory |

For a series of runs, one per day over a period: `scripts/campaign.sh START END "name:nconvtype"`; the
instructions are at the top of the script.

## 8. Results

| What | Where |
|---|---|
| GRIB2 files, one per forecast time | `RUN_DIR/NAME_YYYYMMDDHH/post/grib2/` |
| Zarr store | `ZARR_WWW/data/moloch_YYYYMMDDHH_NAME.zarr` |
| List of the runs of the viewer | `ZARR_WWW/stores.json` |

In the viewer the run appears in the menu after reloading the page.

## Updating the package

```
git pull
source script/m360_env.sh
make tools
```

If the model sources have changed, create the domains again with
`FORCE=1 script/make_domain.sh NAME ...` (it rebuilds even if the executable is already there).
`moloch360.conf`, `build/`, `domain/` and `run/` are not in git and are not touched.

## Common problems

| Message or symptom | Cause and remedy |
|---|---|
| `config/moloch360.conf non trovato` | step 3 is missing: run `./configure.sh` or `python3 configure.py` |
| `ecRad non compilato in ...` | run `make ecrad` |
| errors about `eccodes.mod` or `-leccodes` during the build | wrong `ECCODES`, or ecCodes built with another compiler |
| `(NLON-2) non e multiplo di NPROCSX` | grid and tasks written by hand in `moloch360.inp`: create the domain again with `make_domain.sh` |
| `check values of nprocsx and nprocsy` in the model log | the job asks for a number of tasks different from that of the executable: create the domain again with the right `tasks` |
| `... not found in ... (ECRAD_CLIM in moloch360.conf)` | the two ecRad climatologies are missing |
| `Not found the sample of GRIB file` | the ecCodes directory was moved after the installation: install it again, or give the samples with the variable `ECCODES_SAMPLES_PATH` |
| premoloch waits on `Input file grib_001 not available` | the GFS files of the run are missing in `INIT_DATA/GFS/YYYYMMDDHH` |
| `griglia non gestita (rotated_ll)` when the Zarr store is assembled | the Zarr store needs a non-rotated grid; the GRIB2 files are written anyway |
| empty viewer page | the ssh tunnel is closed, or the server is not running |

The messages of the scripts are in Italian: they are quoted here as they appear.

## What has been tested

With ifort 19.0.3, OpenMPI 4.0.3 and ecCodes 2.31.0 on CentOS 7: build of ecRad, of the tools and of the
model; creation of a domain; `main.sh` up to the preprocessing; model, postprocessing and assembly of the
Zarr store launched by hand, with results equal to those of the previous installation. Not yet tested
inside this package: the three chained Slurm jobs, the campaign, the wizard button and the build with
gfortran.
