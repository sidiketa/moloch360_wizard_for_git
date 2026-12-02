# Changelog

## 1.0 — 2026-11-24

First version, written during the SLAPIS training in Florence (LaMMA, 23 November – 4 December 2026).

- `grib2zarr.py`: GRIB2 files of a MOLOCH run (postmoloch output) to a Zarr v2 store, one chunk per map;
  parallel reading of the GRIB2 files (`-j N`); experiment label to keep several runs with the same start date.
- `zarr_job.sh`: Slurm job that runs the conversion on one node of the cluster.
- `tamsat2zarr.py`: TAMSAT v3.1 daily rainfall estimate, cut on the model domain, as an observation store.
- `make_layers.py`: static layers (coastlines, borders, provinces, rivers, lakes, roads, cities) from Natural Earth.
- `www/index.html`: viewer in the browser, without external libraries: zoom and pan, LaMMA class palettes and
  continuous palettes, wind speed with arrows or barbs, hourly rain, rain over moving windows of 3, 6, 12 and
  24 h and accumulated since the start, value under the cursor, time series at a point, French/Italian/English.
- `www/compare.html`: two maps side by side, synchronised (variable, time, zoom, palette, cursor).
- `serve.py`, `serve.sh`: threaded HTTP server for the `www` directory.
