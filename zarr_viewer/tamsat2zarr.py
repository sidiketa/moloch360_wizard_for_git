#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Scarica la pioggia giornaliera TAMSAT (stima da satellite, v3.1) e la mette nel visualizzatore.

uso:  venv/bin/python tamsat2zarr.py YYYYMMDDHH NGIORNI [CARTELLA_WWW]

  YYYYMMDDHH  data di inizio della corsa MOLOCH con cui confrontare (es. 2026080100)
  NGIORNI     durata della corsa in giorni (es. 2)

TAMSAT (Universita' di Reading, www.tamsat.org.uk) da' un campo al giorno, a 0,0375 gradi, su
tutta l'Africa: il giorno D e' la pioggia dalle 06 UTC di D alle 06 UTC di D+1. Si scaricano i
giorni da quello prima dell'inizio della corsa all'ultimo che la tocca, ritagliati sull'area
degli archivi MOLOCH con la stessa data. I file NetCDF originali restano in tamsat/.

Scrive CARTELLA_WWW/data/tamsat_YYYYMMDDHH.zarr con
  rfe      (time, lat, lon)  pioggia delle 24 ore che finiscono all'istante 'time' (06 UTC)
  rfe_acc  (time, lat, lon)  somma dei giorni dal primo che comincia dopo l'inizio della corsa
'time' e' in ore dall'inizio della corsa, come negli archivi MOLOCH: il giorno che finisce a
+30 h si confronta con la "pioggia in 24 h" del modello alla scadenza +30 h.
"""
import datetime
import json
import os
import sys
import urllib.request

import netCDF4
import numpy as np
import xarray as xr
import zarr
from numcodecs import Zlib

HERE = os.path.dirname(os.path.abspath(__file__))
URL = "https://gws-access.jasmin.ac.uk/public/tamsat/rfe/data/v3.1/daily/%Y/%m/rfe%Y_%m_%d.v3.1.nc"


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    init, ndays = sys.argv[1], int(sys.argv[2])
    www = sys.argv[3] if len(sys.argv) > 3 else os.path.join(HERE, "www")
    t0 = datetime.datetime.strptime(init, "%Y%m%d%H")
    lst = os.path.join(www, "stores.json")
    stores = json.load(open(lst)) if os.path.exists(lst) else []
    box = None                                  # area degli archivi MOLOCH con la stessa data
    for s in stores:
        if s["init"] == init and not s.get("obs"):
            z = zarr.open(os.path.join(www, s["path"]), mode="r")
            lo, la = z["lon"][:], z["lat"][:]
            b = (lo.min(), lo.max(), la.min(), la.max())
            box = b if box is None else (min(box[0], b[0]), max(box[1], b[1]), min(box[2], b[2]), max(box[3], b[3]))
    if box is None:
        sys.exit("nessun archivio MOLOCH con inizio %s in stores.json: non so quale area ritagliare" % init)

    # giorni TAMSAT (06-06 UTC) che toccano la corsa
    first = (t0 - datetime.timedelta(hours=6)).date()
    last = (t0 + datetime.timedelta(days=ndays) - datetime.timedelta(hours=6, seconds=1)).date()
    days = [first + datetime.timedelta(days=k) for k in range((last - first).days + 1)]
    os.makedirs(os.path.join(HERE, "tamsat"), exist_ok=True)
    maps, hours = [], []
    for d in days:
        url = d.strftime(URL)
        nc = os.path.join(HERE, "tamsat", os.path.basename(url))
        if not os.path.exists(nc):
            print("scarico", url)
            urllib.request.urlretrieve(url, nc + ".part")
            os.rename(nc + ".part", nc)
        with netCDF4.Dataset(nc) as f:
            lon, lat = f["lon"][:].filled(), f["lat"][:].filled()
            i = np.where((lon >= box[0] - 0.02) & (lon <= box[1] + 0.02))[0]
            j = np.where((lat >= box[2] - 0.02) & (lat <= box[3] + 0.02))[0]
            a = f["rfe"][0, j.min():j.max() + 1, i.min():i.max() + 1].astype("f4").filled(np.nan)
            lon, lat = lon[i.min():i.max() + 1], lat[j.min():j.max() + 1]
        if lat[0] > lat[-1]:                    # latitudini da sud a nord, come negli archivi MOLOCH
            lat, a = lat[::-1], a[::-1]
        maps.append(a)
        end = datetime.datetime(d.year, d.month, d.day, 6) + datetime.timedelta(days=1)
        hours.append(int((end - t0).total_seconds() // 3600))
    rfe = np.stack(maps)
    inside = np.array([h - 24 >= 0 for h in hours])           # giorni che cominciano dopo l'inizio della corsa
    acc = np.cumsum(np.where(inside[:, None, None], np.nan_to_num(rfe), 0), axis=0).astype("f4")

    ds = xr.Dataset(coords={"time": ("time", np.array(hours, dtype="i4")), "lat": ("lat", lat.round(5)), "lon": ("lon", lon.round(5))})
    ds["time"].attrs = {"units": t0.strftime("hours since %Y-%m-%d %H:00:00"), "long_name": "end of the 24 h accumulation"}
    ds["lat"].attrs = {"units": "degrees_north"}
    ds["lon"].attrs = {"units": "degrees_east"}
    ds["rfe"] = (("time", "lat", "lon"), rfe, {"long_name": "TAMSAT daily rainfall estimate (24 h ending at 06 UTC)", "units": "mm",
                                              "range_min": [float(np.nanmin(rfe))], "range_max": [float(np.nanmax(rfe))]})
    ds["rfe_acc"] = (("time", "lat", "lon"), acc, {"long_name": "TAMSAT rainfall accumulated over the days after the start of the run",
                                                  "units": "mm", "range_min": [float(acc.min())], "range_max": [float(acc.max())]})
    ds.attrs = {"title": "TAMSAT rainfall estimate v3.1", "init": init, "label": "TAMSAT",
                "source": "TAMSAT Research Group, University of Reading (www.tamsat.org.uk), daily RFE v3.1",
                "days": ", ".join(str(d) for d in days), "Conventions": "CF-1.8"}
    chunks = (1, len(lat), len(lon))
    enc = {v: {"dtype": "f4", "chunks": chunks, "compressor": Zlib(level=5), "_FillValue": np.nan} for v in ("rfe", "rfe_acc")}
    for c in ds.coords:
        enc[c] = {"compressor": None}
    name = "tamsat_%s.zarr" % init
    ds.to_zarr(os.path.join(www, "data", name), mode="w", encoding=enc, consolidated=True)

    stores = [s for s in stores if s["path"] != "data/" + name]
    stores.append({"path": "data/" + name, "init": init, "label": "TAMSAT", "obs": True,
                   "note": "obs, %d j 06-06 UTC" % len(days), "nx": len(lon), "ny": len(lat), "nt": len(days)})
    stores.sort(key=lambda s: s.get("label", ""))
    stores.sort(key=lambda s: s["init"], reverse=True)
    json.dump(stores, open(lst, "w"), indent=1)
    print("scritto", name, "- giorni", ds.attrs["days"], "- %d x %d punti" % (len(lon), len(lat)))
    for k, d in enumerate(days):
        print("  giorno %s (fine a %+d h): max %.1f mm, media %.2f mm" % (d, hours[k], np.nanmax(rfe[k]), np.nanmean(rfe[k])))


if __name__ == "__main__":
    main()
