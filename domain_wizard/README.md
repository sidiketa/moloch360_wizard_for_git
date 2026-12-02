# MOLOCH domain wizard

> This page describes the domain wizard as it was before the four-tab wizard. What changed: the page is now tab 2 of the wizard (`www/domain.html`), started with `./wizard.sh`; the card “Directories”, `wizard_dirs.json` and `wizard_admin.key` are gone (the directories are those of tab 1); in their place there is the card of the physical options, and “Load a premoloch.inp” became “Existing domain”. See [doc/WIZARD.md](../doc/WIZARD.md).

Other languages: [italiano](README_it.md) · [français](README_fr.md)

Version 1.9, as included in the moloch360 package.

A web page to design the domain of a MOLOCH run (CNR-ISAC) on a map, in the style of the WRF Domain Wizard,
and a script that creates the domain: input files, model built for that grid, launch scripts. Besides the
domain the wizard takes the number of nodes and cores, and adjusts the number of grid points to the MOLOCH
rule.

## The MOLOCH rule

In MOLOCH the grid and the MPI decomposition are fixed at compile time (`gnlon`, `gnlat`, `nprocsx`,
`nprocsy` of `dimensions.inc`, which moloch360 generates from `moloch360.inp`). Each process works on a
subdomain of `(gnlon − 2) / nprocsx + 2` by `(gnlat − 2) / nprocsy + 2` points, so in each direction
`(N − 2)` must be a multiple of the number of processes, and the quotient `(N − 2) / nprocs` must be even.
The wizard takes the number of points you ask for and moves it to the nearest value that respects the rule
(or the next one upwards or downwards).

## Using it

It is served by the viewer server: `http://localhost:8765/wizard/` (`zarr_viewer/www/wizard` is a link to
`www/`). The page does not need the network; the build button needs the viewer server.

The page always starts from the `slapis_4km` domain (646 × 458 × 60 points, 4 km, 6 nodes × 28 cores,
decomposition 14 × 12).

- **Domain**: grid type, centre, width and height. On the map: drag the domain to move it, drag a corner to
  resize it around its centre, drag the map to pan, wheel to zoom, double click to frame the domain.
- **Grid**: the resolution is given either as `DLAT` in degrees or in km, chosen with "Resolution given as".
  With `DLAT`, the km field and `DLON` cannot be edited; with km, `DLAT` and `DLON` cannot be edited. The
  other values are computed (`DLON` from `DLAT` and the latitude of the centre). Then wanted points, levels.
- **Processors**: nodes, cores per node, MPI processes ("all the cores" sets nodes × cores per node),
  decomposition `nprocsx × nprocsy` (automatic, or any pair whose product is the number of processes),
  direction of the adjustment. A box shows the proposal, e.g. `6 nodes × 28 cores = 168`, decomposition
  `14 × 12`, with the two quotients.
- **Load a premoloch.inp**: paste the `&PARAM_PREMOLOCH` block of an existing file (also from a
  `moloch360.inp`) to show that domain.
- **Result**: adjusted points, decomposition, points per subdomain, processes per node, extent, corners,
  name of the executable, and a preview of the values as three files with the names of the ISAC
  distribution (`premoloch.inp`, `dimensions.inc`, `moloch_job.sh`). In moloch360 the first two are one
  file, `moloch360.inp`, written by `make_domain.sh` (see below): the preview shows the same values.
  `SOIL_LEV0` holds the first `NLEVG` soil depths of the reference configuration (at most 13), because
  premoloch counts them to get the number of soil levels.

## Directories

The directories come from `config/moloch360.conf` of the package:

| Directory | Key of `moloch360.conf` | Variable for `make_domain.sh` |
|---|---|---|
| Directory of the domains (where `NAME/` is created) | `DOMAIN_DIR` | `MOLOCH_DOMAIN_DIR` |
| Static data read by premoloch | `STATIC_DATA` | `MOLOCH_GEO_DIR` |
| GFS data, one subdirectory `YYYYMMDDHH` per run | `INIT_DATA` (subdirectory `GFS`) | `MOLOCH_GFS_DIR` |
| Directory of the runs (default of `main.sh`) | `RUN_DIR` | `MOLOCH_RUNS_DIR` |
| Viewer directory where the Zarr stores are written | `ZARR_WWW` | `VIEWER_WWW` |

The scripts of a domain read `moloch360.conf` every time they start: when a directory changes there, they
need not be created again. The variables of the third column give `make_domain.sh` another directory for
one domain; that one is then written as it is in the scripts of the domain. The model sources are always
those of the package.

The card "Directories" of the page, above the build card, offers the directories of `moloch360.conf`. To
offer others, create `wizard_dirs.json` in this directory (one list per role, first entry = default; it is
read again at every request), or use the button "Edit the list of directories" on the page: one directory
per line for each role, saved only with the administration key written in `wizard_admin.key` (a file
readable only by the owner of the installation; if it is missing or shorter than 8 characters, editing from
the page is disabled). On the page the directories are chosen from lists, not typed, and the server checks
that each one exists. The reason is that the page has no password: anyone who can reach the server port can
start a build as the user who runs the server.

## Building the model for the domain

The card "Build the model for this domain" takes a domain name (default `slapis_4km`) and creates `NAME` in
the directory of the domains, creating it if needed:

- `bin/`: the model executable built for that grid and decomposition, `premoloch`, `postmoloch`,
  `convert_shf_to_grib2`. They are built in `BUILD_DIR` by the Makefile of the package and copied here;
- `config/`: only the input files. `moloch360.inp` holds the MPI decomposition (`&PARAM_DIMENSIONS`), the
  grid (`&PARAM_PREMOLOCH`) and the run parameters (`&MODEL`). The first two groups are written by the
  wizard; the `&MODEL` group is kept from an existing file, or copied from the example of the package with
  the indicative `dtstep` (to be checked). When the grid or the decomposition changes, the old file is kept
  in `log/` as `moloch360.inp.before_DATE`. `postmoloch.inp` is copied from the example of the package if it
  is not there yet (to be checked; an existing one is not touched). The first run on the domain also leaves
  here `land_par.bin` and `model_param_constant.bin` (see below);
- `scripts/`: everything needed to launch: `main.sh` and `campaign.sh` (see below), the Slurm jobs
  `moloch_job.sh`, `postmoloch_job.sh` (parallel postprocessing, same partition, nodes and tasks as the
  model) and `zarr_job.sh` (Zarr store for the viewer, on one node), `get_gfs.sh` (GFS data for the area of
  the domain) and copies of `run_premoloch.sh`, `run_moloch.sh`, `post_instant.sh` from `script/` of the
  package;
- `log/`: `build.log`, `build_tools.log`, `wizard.log`, `build.status`, and the logs of the runs: one
  directory per run (`main.log`, `premoloch.log`, `slurm_model_ID.out`, `slurm_post_ID.out`,
  `slurm_zarr_ID.out`) and `campaign_DATE_TIME.log`;
- `domain.txt`: the parameters and directories used.

Two ways, same result:

- the **button** on the page: the viewer server (`zarr_viewer/serve.py`) passes requests under
  `/wizard/api/` to `wizard_api.py`, which starts `make_domain.sh` and reports its progress. It runs no
  arbitrary command: only a checked domain name and numeric parameters, one build at a time;
- the **command line**: `make_domain.sh NAME key=value ...` (the page shows the exact command for the
  current domain). `gen_files.js` computes the values with the same code as the page, run with the `js`
  shell.

An executable that is already there is not rebuilt (`FORCE=1 make_domain.sh ...` to rebuild).

Grid and decomposition are not changed by hand in `moloch360.inp`: the domain is created again with
`make_domain.sh`, so that the input file, the executable and the Slurm job use the same values.

### main.sh: the whole chain

`domain/NAME/scripts/main.sh YYYYMMDDHH [HOURS] [RUN_DIR] [LABEL]` runs a forecast from start to end: GFS
data and `premoloch` on the front-end, then three chained Slurm jobs (model, postprocessing, Zarr), each one
starting only if the previous one ended well. The run directory (default: `RUN_DIR/NAME_YYYYMMDDHH`) gets
its own copy of the input files in `config/`; the jobs are the ones in `scripts/` of the domain. The logs go
to `domain/NAME/log/<name of the run directory>/`; a user who cannot write in the domain directory finds
them in the run directory, in `log/`. `STEPS="post zarr"` repeats only some steps, `ZARR_OUT=dir` writes the
Zarr store in another viewer directory.

**GFS data** are in the GFS directory, one subdirectory per run:
`INIT_DATA/GFS/YYYYMMDDHH/GFS_YYYYMMDDHH+FFF.grib2`. `scripts/get_gfs.sh YYYYMMDDHH HOURS` fills it: runs
of the last 8 days come from the NOMADS filter (only the area of the domain), older ones from the public
NOAA archive on AWS (global file cropped with `wgrib2` and deleted at once). The directory is shared by all
the domains: a file already there is used only if its area covers the domain (checked with `wgrib2`);
otherwise it is downloaded again on the area that contains both. `GFS_BASE=dir` uses another base
directory (needed by users who cannot write in the shared one), `GFS_DIR=dir` a directory that already
holds the files of the run.

**Constant fields.** `land_par.bin` and `model_param_constant.bin` depend only on the grid. premoloch
computes them from the global datasets in the first run on a domain, and `main.sh` then copies them into
`config/` of the domain; in the following runs they are linked from there and premoloch reads them instead
of computing them (the check is: both files present in `config/`). `make_domain.sh` deletes them when the
grid of the domain changes. The input files written with linked fields differ from those of the first run
only in the last digit of single precision (pressure by 0.05 Pa at most in the test).

### campaign.sh: one run per day over a period

`domain/NAME/scripts/campaign.sh [START] [END] [EXPERIMENTS]` (defaults `20260601 20260930 "td:2 td-kf:3"`,
experiments as `name:nconvtype`) runs `main.sh` for every day and every experiment, one experiment after
the other. GFS files are fetched with `scripts/get_gfs.sh` and kept in the GFS directory, where both
experiments find them. When the Zarr store of a run is written, `model/`, `premodel/` and `post/` are
deleted: only the Zarr store is archived. Runs are in `RUN_DIR/NAME_<experiment>_YYYYMMDDHH` (file `DONE` or
`FAILED`); the log of the campaign is `log/campaign_DATE_TIME.log`. It can be stopped and started again:
finished days are skipped. Options (`HH`, `HRUN`, `NPAR`, `MAXQ`, `NIGHT`, `KEEP_MODEL`, `STEPS`) are
described at the top of the script.

## How the values are computed

Taken from the MOLOCH sources (`common_routines.F90`, `premoloch.F90`, `moloch_module.F90`):

- T points are at `ALON0 + (i−1)·DLON`, `ALAT0 + DLAT/2 + (j−1)·DLAT`; `(ALON0, ALAT0)` is the SW corner
  (V point), in rotated coordinates;
- the grid is rotated when `|X0| > 0.01` or `|Y0| > 0.01`; `(X0, Y0)` is the centre of rotation;
- **non-rotated grid**: `X0 = Y0 = 0`, `ALON0 = centre − (NLON−1)/2·DLON`, `ALAT0 = centre − NLAT/2·DLAT`,
  and `DLON = DLAT / cos(latitude of the centre)` so that the cells are square there;
- **rotated grid**: `X0, Y0` = centre of the domain, `DLON = DLAT`, `ALON0 = −(NLON−1)/2·DLON`,
  `ALAT0 = −NLAT/2·DLAT`;
- `DLAT = resolution in km / 111.195`, rounded to 4 decimals;
- automatic decomposition: the pair `nprocsx × nprocsy` that gives the subdomains closest to a square.

With the starting values the page gives exactly the `slapis_4km` configuration (646 × 458 points,
`DLON=0.0375`, `DLAT=0.036`, `ALON0=-7.2007`, `ALAT0=7.82`, 14 × 12 processes on 6 nodes).

The time step and the run time shown are only indications, scaled from the Niamey reference run
(342 × 338 × 60, 4 km, `dtstep` 45 s, 80 processes: 48 h of forecast in 1056 s): the time step scales with
the mesh size, the run time with points × steps / processes.

## Files

| File | Purpose |
|---|---|
| `www/index.html` | the page |
| `www/core.js` | grid, rotation and decomposition calculations |
| `www/app.js` | interface and map |
| `www/world.json` | world map (built by `make_world.py`) |
| `make_world.py` | builds `world.json` from Natural Earth 1:50m files in `geo/` |
| `../script/make_domain.sh` | creates the directory of a domain: input files, executables, scripts |
| `../script/main_template.sh`, `../script/campaign_template.sh`, `../script/gfs_template.sh` | templates of `scripts/main.sh`, `scripts/campaign.sh` and `scripts/get_gfs.sh` of each domain |
| `../script/gen_files.js` | computes the values from the command line (used by `make_domain.sh`) |
| `wizard_api.py` | server side of the build button (loaded by `zarr_viewer/serve.py`) |
| `wizard_dirs.json` | optional: directories offered in the "Directories" card instead of those of `moloch360.conf` |
| `wizard_admin.key` | optional: key asked by the page to change `wizard_dirs.json` (not served by the web server) |
| `test_core.js`, `test_app.js` | tests, run with the SpiderMonkey shell: `js test_core.js`, `js test_app.js` |

The JavaScript is written in ES5 so that it can be run on the server with the old `js` shell: `test_core.js`
checks the calculations against the reference configuration, `test_app.js` runs the interface with a fake
document (start, fields, mouse on the map, loading a namelist).

## Limits

- the map is a plain latitude–longitude projection; near the poles and across the date line it is not usable;
- a rotated grid is always centred on its centre of rotation; a loaded namelist with another choice is
  recentred, and the page says so;
- the vertical levels, the soil levels and the other namelist parameters are not handled;
- the tests run without a browser: the drawing on the screen was not checked automatically.

Map data: Natural Earth, public domain (naturalearthdata.com).
