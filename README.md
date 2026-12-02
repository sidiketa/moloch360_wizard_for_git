# moloch360

Other languages: [italiano](README_it.md) · [français](README_fr.md)

A package to build and use the MOLOCH weather model (CNR-ISAC), taken from the `globo-bolam-moloch`
distribution, version 26.2 (April 2026). It holds only what MOLOCH needs: the sources of BOLAM, of GLOBO
and of the `plgribfa` graphics are not here.

Status: draft. Build, creation of a domain, preprocessing, model, postprocessing and Zarr store have been
tested with ifort 19, launched by hand; the chained Slurm jobs, the campaign and the wizard page have not
yet been tested inside the package.

To install: [doc/INSTALLATION.md](doc/INSTALLATION.md).

## Contents

```
INSTALL.md               quick installation guide (also INSTALL_fr.md, INSTALL_it.md)
wizard.sh                web wizard with four tabs: installation, domains, runs, viewer (doc/WIZARD.md)
install.sh, install.py   guided installation, the first thing to run: configuration, build of ecRad
                         and of the programs, creation of a test domain
configure.sh, configure.py  guided configuration only: they write config/moloch360.conf
Makefile                 build of ecRad, of the tools and of the model
src/moloch/              model, premoloch, postmoloch (ISAC sources with the changes listed below)
src/common/              common routines used by MOLOCH (soil, GRIB2 reading and writing, meteograms)
src/ecrad_1p6p1_isac/    ecRad 1.6.1, ISAC version, with the files of the radiation parameters
script/                  all the scripts: m360_env.sh (common environment), make_domain.sh (creates a
                         domain) with the templates of the scripts of a domain, gen_dimensions.sh,
                         launch scripts of premoloch, model and postprocessing
config/                  examples of moloch360.inp and postmoloch.inp; compiler options (make.inc.*);
                         moloch360.conf.example; texts of the guided configuration
domain_wizard/           domain wizard: web page and its server side (the button calls script/make_domain.sh)
zarr_viewer/             Zarr viewer: web pages, server, GRIB2 and TAMSAT converters
doc/                     installation guide (Italian, French, English);
                         modifiche_sorgenti_isac.diff: differences from the ISAC 26.2 sources
------------------------ not in git:
config/moloch360.conf    the configuration of the user (written by configure.sh or configure.py)
build/                   everything that is built: ecrad/ (library), bin/ (executables), objects
domain/NAME/             a domain: config/ (input files), bin/ (executables copied from build/bin),
                         scripts/ (launch), log/
run/                     runs
```

Not in the package, to be obtained separately:

| What | Where |
|---|---|
| MPI (tested: OpenMPI 4.0.3) | link to be defined |
| ecCodes (tested: 2.31.0), built with the same Fortran compiler | link to be defined |
| zlib (`libz`), normally already in the system | system package |
| Global static data for premoloch (orography, soil, vegetation; about 46 GB) | link to be defined |
| Aerosol and greenhouse gas climatologies for ecRad (about 1.1 GB) | https://www.isac.cnr.it/dinamica/geo_dataset/ (see `src/ecrad_1p6p1_isac/README.txt`) |
| Python environment of the viewer (`zarr_viewer/venv`) and its geographic data | see `zarr_viewer/README.md` |

## Web wizard

```
./wizard.sh
```

The same steps can be done in the browser: a page with four tabs for the configuration and the builds, the
domains, the runs and the viewer. See [doc/WIZARD.md](doc/WIZARD.md).

## Guided installation

```
./install.sh          # or: python3 install.py
```

It is the quickest way from the package as downloaded to a model ready to run. It goes through four steps
and skips those already done: the guided configuration below, `make ecrad`, `make tools`, and the creation
of a test domain (4 km over the Sahel), which also builds the model. For the domain it shows the Slurm
partitions it finds and proposes nodes and cores; the domain can be created as proposed, changed value by
value, or skipped. After an error, correct and run it again. Options: `--lang en|fr|it`, `--yes` (no
questions), `--no-domain`. The sections below describe the same steps done by hand.

## General configuration

```
./configure.sh        # or: python3 configure.py
```

The guided configuration is the first thing to run. It looks for the compilers, MPI, ecCodes and the other
programs on the system and proposes what it finds; the data directories are asked without a proposal.
At the end it writes `config/moloch360.conf`. The two launchers do the same thing: `configure.sh` needs
only bash 4, `configure.py` needs Python 3. Options: `--lang en|fr|it`, `--yes` (no questions),
`--set KEY=VALUE`. It can be run again at any time: the present values are proposed and the old file is
kept as `config/moloch360.conf.old`. Without the launcher: copy `config/moloch360.conf.example` to
`config/moloch360.conf` and edit it.

`config/moloch360.conf` is the only place where the directories are written: ecCodes, static data, ecRad
climatologies, initial data, domains, runs, viewer directory, builds. It is read by the Makefile and,
through `script/m360_env.sh`, by all the scripts, including those generated for each domain: these read it
again at every launch, so when a directory changes they need not be generated again. It also holds the
compiler (`COMPILER`) and the commands that set up its environment (`ENV_SETUP`, for example
`module load ...`).

To work by hand in the shell: `source script/m360_env.sh`.

## Build

```
source script/m360_env.sh
make ecrad        # once: library in build/ecrad (about 2 minutes)
make tools        # once: premoloch, postmoloch, convert_shf_to_grib2, read_grib2_write_metrogram
```

These programs do not depend on the grid: premoloch reads it from `moloch360.inp` when it starts,
postmoloch from the model files. Only the model has its grid and its number of MPI tasks fixed at compile
time (`dimensions.inc`), and must be built for each domain: `make_domain.sh` does it.

## Creating a domain

```
script/make_domain.sh NAME key=value ...      # or the button of the wizard
```

It writes `domain/NAME/config/moloch360.inp` and `postmoloch.inp`, generates `dimensions.inc`, builds the
model in `build/` (`make model INP=...`), copies the model and the tools into `domain/NAME/bin`, and writes
the launch scripts (`main.sh`, `campaign.sh`, the Slurm jobs) in `domain/NAME/scripts`. It must be repeated
when the grid or the number of tasks changes.

## Input files

Compared with the ISAC distribution there are two files instead of five.

**`moloch360.inp`** replaces `premoloch.inp`, `moloch.inp` and `dimensions.inc`. It holds three groups:

| Group | Read by | Content |
|---|---|---|
| `&PARAM_DIMENSIONS` | `script/gen_dimensions.sh` | NPROCSX, NPROCSY: MPI tasks in the two directions |
| `&PARAM_PREMOLOCH` | premoloch | grid, soil levels, input data (as `premoloch.inp`) |
| `&MODEL` | moloch | run parameters (as `moloch.inp`) |

`dimensions.inc` is no longer written by hand: `make model` generates it from `moloch360.inp`. The grid is
therefore written once only. The script checks that (NLON-2) is a multiple of NPROCSX and (NLAT-2) of
NPROCSY.

**`postmoloch.inp`** stays separate, and postmoloch and convert_shf_to_grib2 read it in the working
directory; premoloch and moloch look for `moloch360.inp` there. Compared with the ISAC distribution:

- `grib_sample.inp` is no longer needed. The GRIB2 sample file is the one of the ecCodes installation,
  which postmoloch asks for by name (`regular_ll_sfc_grib2`): ecCodes knows where its samples are, so there
  is no path to write. To use another directory of samples there is the ecCodes environment variable
  `ECCODES_SAMPLES_PATH`.
- `OUTPUT_FORMAT_ZARR = .T.` makes postmoloch write the fields also for a Zarr store (see below).

## Direct Zarr output

With `OUTPUT_FORMAT_ZARR = .T.` in `&POSTP`, postmoloch writes every field on the horizontal grid also as
an already compressed Zarr chunk, in the directory `zarr_parts/` of the postprocessing: one subdirectory
per forecast time, with the chunks and an index. Names, units and levels are those that ecCodes gives to
the GRIB2 message of the same field, so the variables have the same names as in the stores made by
`grib2zarr.py`.

Each forecast time is postprocessed by a different process, so the store is completed at the end:
`zarr_viewer/parts2zarr.py PARTS_DIR [WWW_DIR] [LABEL]` links the chunks, writes the metadata (dimensions,
value ranges, `.zmetadata`), computes the accumulated rain and updates `stores.json`. It takes a few
seconds and only Python 3: neither ecCodes nor the Python environment of the viewer. `zarr_job.sh` uses it
by itself when it finds `zarr_parts/`; otherwise it converts the GRIB2 files as before.

`OUTPUT_FORMAT_GRIB2` and `OUTPUT_FORMAT_ZARR` are independent: one or both can be kept. The values in the
direct Zarr store are the 32-bit ones of the postprocessing, without the 16-bit rounding of the GRIB2
files; for this reason the chunks take about one and a half times the space of the GRIB2 files. Vertical
cross-sections and static fields stay in GRIB2 only. As for `grib2zarr.py`, a non-rotated grid is needed.

## Wizard and viewer

`zarr_viewer/serve.sh` starts the server; `zarr_viewer/www/wizard` is a link to `domain_wizard/www`, so the
same server also serves the wizard. The directories the wizard offers are those of `moloch360.conf`. The
wizard page still shows the preview of the files with the names of the ISAC distribution (`premoloch.inp`,
`dimensions.inc`): what counts is what `make_domain.sh` writes. The details are in
`domain_wizard/README.md` and `zarr_viewer/README.md`.

## Changes to the ISAC sources

A few points, all marked in the code with the comment `moloch360`; the details are in
`doc/modifiche_sorgenti_isac.diff`.

| File | Change |
|---|---|
| `src/moloch/premoloch.F90` | reads `&PARAM_PREMOLOCH` from `moloch360.inp` |
| `src/moloch/moloch.F90` | reads `&MODEL` from `moloch360.inp` |
| `src/moloch/postmoloch.F90` | new option `OUTPUT_FORMAT_ZARR` in `&POSTP` |
| `src/common/write_grib2_data.F90` | GRIB2 sample asked to ecCodes by name, without `grib_sample.inp`; writing of the Zarr parts |
| `src/common/convert_shf_to_grib2.F90` | no longer reads `grib_sample.inp` |
| `src/common/write_zarr_part.F90` | new file: Zarr chunks compressed with zlib and index of each forecast time |

Files of the ISAC distribution left out: `moloch_shf_w.F90` (a variant that no Makefile builds),
`radiat_param.F90` (needed only without ecRad; here the model is always built with ecRad),
`def_soil_old_antarctic.F90`, the GRIB2 filter programs and everything about BOLAM and GLOBO.

## Licences

The MOLOCH sources are distributed by CNR-ISAC under the GNU AGPL licence, version 3 (file `LICENSE`);
this package, which contains and modifies them, is distributed under the same licence. ecRad has its own
licences, in `src/ecrad_1p6p1_isac/` (`LICENSE`, `NOTICE`, `COPYING`).
