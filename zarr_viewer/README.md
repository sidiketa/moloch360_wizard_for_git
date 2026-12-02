# MOLOCH Zarr viewer

Other languages: [italiano](README_it.md) · [français](README_fr.md)

Version 1.0, as included in the moloch360 package.

A small web viewer for the forecasts of the MOLOCH model (CNR-ISAC). The output of `postmoloch` is put once
into a [Zarr](https://zarr.dev) store; the browser then reads the Zarr chunks directly over HTTP and draws
the maps. There is no map server and no JavaScript library: one HTML page, one static file server.

It was written at LaMMA for the SLAPIS training (Florence, November–December 2026) to look at runs over the
Sahel and to compare experiments with each other and with the TAMSAT satellite rainfall estimate.

## What it does

- maps of every field of the run: surface fields, pressure levels, soil levels;
- rain: hourly, over a moving window of 3, 6, 12 or 24 h, accumulated since the start of the run;
- wind: speed as colours, direction as arrows or WMO barbs, in m/s, km/h or kt;
- palettes: the class palettes of the LaMMA maps (rain, wind, temperature, pressure, cloud cover, humidity)
  and continuous palettes, with the legend above the map;
- zoom (wheel or buttons) and pan (drag with the left button), value under the cursor, time series at a
  clicked point, animation;
- static layers: coastlines, national borders, provinces, rivers, lakes, main roads, cities, graticule;
- `compare.html`: two maps side by side, synchronised (variable, time, zoom, palette, options, cursor);
- interface in French, Italian and English.

## Contents

| File | Purpose |
|---|---|
| `parts2zarr.py` | Zarr parts written by `postmoloch` → Zarr store, and update of the list of runs |
| `grib2zarr.py` | GRIB2 files of one run → Zarr store, and update of the list of runs |
| `zarr_job.sh` | Slurm job that runs one of the two on one node |
| `tamsat2zarr.py` | TAMSAT daily rainfall → Zarr store on the model domain |
| `make_layers.py` | static layers for the area covered by the stores (called by the two converters) |
| `get_geo.sh` | downloads the Natural Earth files needed by `make_layers.py` |
| `serve.sh`, `serve.py` | HTTP server for the `www` directory |
| `www/index.html` | the viewer |
| `www/compare.html` | two viewers side by side |
| `www/wizard` | link to the page of the domain wizard (`../domain_wizard/www`) |
| `requirements.txt` | Python packages |

Created when the tools run, and not part of the repository: `venv/`, `geo/`, `tamsat/`, `www/data/`,
`www/stores.json`, `www/layers.json`.

## Requirements

- Python 3.6 or later. `parts2zarr.py` needs nothing else. `grib2zarr.py`, `tamsat2zarr.py` and
  `make_layers.py` need the packages of `requirements.txt` (numpy, xarray, zarr version 2, numcodecs,
  netCDF4; netCDF4 is needed only by `tamsat2zarr.py`);
- for `grib2zarr.py` only: the ecCodes command line tools `grib_ls` and `grib_set` in the `PATH`
  (`source ../script/m360_env.sh` puts them there). No Python GRIB library is needed;
- a recent browser (Firefox, Chrome, Edge, Safari): the page uses `DecompressionStream`.

## Installation

In the directory `zarr_viewer` of the package:

```
python3 -m venv venv
venv/bin/pip install -r requirements.txt
./get_geo.sh                      # Natural Earth layers, about 100 MB, once
```

The directory served by the viewer, where the stores are written, is `ZARR_WWW` of `moloch360.conf`
(`zarr_viewer/www` when left empty).

## Putting a run in the viewer

There are two ways; both give a store with the same layout and the same variable names.

### Directly from postmoloch

With `OUTPUT_FORMAT_ZARR = .T.` in `postmoloch.inp`, `postmoloch` writes every field also as a compressed
Zarr chunk, in the directory `zarr_parts` of the postprocessing: one subdirectory per forecast time, with
the chunks and an index. When all the forecast times are done:

```
python3 parts2zarr.py PARTS_DIR [WWW_DIR] [LABEL]
```

- `PARTS_DIR`: the directory `post/zarr_parts` of the run;
- `WWW_DIR`: directory served by the viewer, `./www` by default;
- `LABEL`: short name of the experiment (letters, digits, `-`, `_`). It is needed to keep several runs with
  the same start date, and it is shown in the menu of the viewer.

The chunks are not read again: they are linked into the store (hard links; copied if the two directories
are on different disks) and the metadata are written. It takes a few seconds. The values are the 32-bit
ones of the postprocessing, without the 16-bit rounding of the GRIB2 files.

### From the GRIB2 files

```
source ../script/m360_env.sh      # puts grib_ls and grib_set in the PATH
venv/bin/python grib2zarr.py [-j N] GRIB2_DIR [WWW_DIR] [LABEL]
```

- `GRIB2_DIR`: directory with the files `moloch_YYYYMMDDHH_*.grib2`, one per forecast time
  (`post/grib2` for all the fields, `post/grib2_shf` for the surface fields only);
- `-j N`: read N GRIB2 files at the same time.

In both cases the result is `WWW_DIR/data/moloch_YYYYMMDDHH[_LABEL].zarr`. The run is added to
`WWW_DIR/stores.json` and `WWW_DIR/layers.json` is rebuilt for the area covered by all the stores
(`parts2zarr.py` rebuilds it only if the Python packages of `requirements.txt` are available). Doing again a
run with the same date and label replaces it.

To remove a run from the viewer, delete its `.zarr` directory and its entry in `stores.json`.

### On the cluster, with Slurm

`zarr_job.sh` does the same work on one compute node:

```
sbatch zarr_job.sh GRIB2_DIR [LABEL] [WWW_DIR]
```

If the directory `zarr_parts` is next to `GRIB2_DIR` it runs `parts2zarr.py`; otherwise it runs
`grib2zarr.py`, reading the GRIB2 files in parallel (one file per core). `WWW_DIR` is `ZARR_WWW` of
`moloch360.conf` by default.

Slurm runs a copy of the script, which cannot find the package by itself. `make_domain.sh` writes the path
of the package in the copy it makes for each domain (`domain/NAME/scripts/zarr_job.sh`), and that is the
one normally used:

```
sbatch /path/to/domain/NAME/scripts/zarr_job.sh $PWD/post/grib2 tiedtke
```

To submit the file of this directory directly, give the environment script:

```
sbatch --export=ALL,M360_ENV=/path/to/moloch360/script/m360_env.sh zarr_job.sh GRIB2_DIR [LABEL]
```

The output of the job is in `slurm_zarr_<jobid>.out`, in the directory where `sbatch` was typed; it ends with
`grib2zarr exit code: 0` and the elapsed time. The job uses one node only because the converters are Python
programs and not MPI ones. `WWW_DIR` must be writable by the user who submits the job, and visible from the
compute nodes. For another cluster, edit the `#SBATCH` lines (partition, cores) at the top of the script.

Measured with `grib2zarr.py` on the Niamey domain (342 × 338), with 146 fields per forecast time
(`post/grib2`): 7 forecast times in 49 s (store of 0.3 GB), 49 forecast times in 273 s (store of 1.7 GB).

## TAMSAT rainfall

```
venv/bin/python tamsat2zarr.py YYYYMMDDHH NDAYS [WWW_DIR]
```

Downloads the TAMSAT v3.1 daily rainfall estimates (University of Reading, 0.0375°) that overlap a run that
starts at `YYYYMMDDHH` and lasts `NDAYS` days, cuts them on the area of the MOLOCH stores with the same start
date (at least one must already be there) and writes `WWW_DIR/data/tamsat_YYYYMMDDHH.zarr`. The original
NetCDF files stay in `tamsat/`.

A TAMSAT day D is the rain from 06 UTC of D to 06 UTC of D+1. In the store the time is the end of the day, in
hours since the start of the run, so the day that ends at +30 h is compared with the model "rain in 24 h" at
+30 h. Variables: `rfe` (the 24 h) and `rfe_acc` (sum of the days that begin after the start of the run).

## Starting the viewer

```
./serve.sh [PORT]                 # port 8765 by default, on 127.0.0.1 only
BIND=0.0.0.0 ./serve.sh           # on all the network interfaces
```

Then open `http://localhost:8765/` (one map), `http://localhost:8765/compare.html` (two maps) or
`http://localhost:8765/wizard/` (domain wizard). `BIND` must be on the same line as the command.

If the port of the server cannot be reached from your computer, open an ssh tunnel and leave it open:

```
ssh -L 8765:127.0.0.1:8765 USER@SERVER
```

and use `http://localhost:8765/`. An empty page or a timeout almost always means that the tunnel is closed.

`serve.py` is the standard Python file server with one thread per connection (the server of Python 3.6
handles one connection at a time and is blocked by an idle connection of the browser) and without caching of
the page and of the lists. It also passes the requests of the wizard page to `domain_wizard/wizard_api.py`.
For the viewer alone, any web server that serves static files can be used instead: publish the `www`
directory.

## Using the viewer

- **Forecast**: the runs of `stores.json`, with start date, label and length.
- **Variable**: rain, wind, surface, pressure levels, soil. A level menu appears when needed.
- **Time**: slider or ▶ for the animation; the label gives the forecast hour and the validity time (UTC).
- **Palette**: "automatic" uses the LaMMA class palette of the variable when there is one; the other entries
  are continuous palettes. Options: fixed scale over the whole run, reversed palette, smoothing.
- **Wind on the map**: none, arrows or barbs, drawn over any variable.
- **Layers**: static layers on or off.
- **Mouse**: wheel or +/− to zoom, drag with the left button to move, double click or ⟲ for the whole
  domain, click for the time series at the point. The value under the cursor follows the pointer.
- **compare.html**: each map has its own controls; with "Synchronise" ticked, what is done on one map is
  repeated on the other. The time is synchronised by validity time: a store that does not have that time
  stays where it is. Between a model run and TAMSAT, "rain in 24 h" is paired with `rfe` and the total
  accumulation with `rfe_acc`.

## How it works

`postmoloch` (file `src/common/write_zarr_part.F90` of the package) writes each field as a chunk of 32-bit
little-endian floats compressed with zlib, and one index line with the name, units and level that ecCodes
gives to the GRIB2 message coded from the same field. `parts2zarr.py` reads the indexes of all the forecast
times and writes the metadata of the store around the chunks.

`grib2zarr.py` takes the metadata of every GRIB message from `grib_ls -j`, and the values by rewriting the
file with `grib_set -r -s packingType=grid_ieee`: section 7 of every message is then a plain sequence of
32-bit big-endian floats, read with numpy. The fields are collected in an xarray Dataset and written with
`to_zarr`.

Layout of a store (Zarr version 2, consolidated metadata in `.zmetadata`, zlib level 5, 32-bit floats,
latitudes from south to north):

| Fields | Dimensions | Chunks |
|---|---|---|
| single level | `(time, lat, lon)` | one per forecast time |
| pressure levels | `(time, plev, lat, lon)` | one per forecast time and level |
| soil levels | `(time, depth, lat, lon)` | one per forecast time and level |

`time` is in hours since the start of the run (global attribute `init`). Every variable has `long_name`,
`units` and, per level, `range_min` and `range_max` over the whole run (used for the fixed colour scale).
`tp` is the rain of the last hour and `tp_acc`, added by the converters, its sum since the start.
The stores also open with `xarray.open_zarr(path, consolidated=True)`.

One chunk is one whole map, so the page downloads exactly the map it shows: it fetches
`store/variable/t.0.0` (or `t.l.0.0`), inflates it with `DecompressionStream("deflate")` and paints it on a
canvas. Wind speed, rain over moving windows and the pairing with TAMSAT are computed in the browser. In
`compare.html` the page is loaded twice in two frames, which exchange the user actions with `postMessage`.

## Limits

- only regular latitude–longitude grids scanned from south to north; `grib2zarr.py` does not handle
  missing-value bitmaps;
- GRIB parameters that ecCodes cannot name get a name in the table `UNKNOWN` of the two converters
  (`tp`, `evap`, `snow`: names chosen here from the WMO parameter tables) or `pD_C_N`;
- the field that postmoloch codes as "virtual temperature" (`vtmp`) has values between 0 and 15: it is
  probably another quantity; it is shown as it is;
- the time series at a point reads one whole map per forecast time;
- the pages were developed on a server without a browser and checked by use, not by automatic tests.

## Data sources and credits

- MOLOCH model: CNR-ISAC, Bologna.
- Class palettes: taken from the legends of the LaMMA model maps (www.lamma.toscana.it).
- Static layers: Natural Earth, public domain (naturalearthdata.com).
- Rainfall estimates: TAMSAT Research Group, University of Reading (www.tamsat.org.uk).

The viewer is distributed with the moloch360 package: see the file `LICENSE` at its root.
