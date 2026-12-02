#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Converte i file GRIB2 di una corsa MOLOCH (uscita di postmoloch) in un archivio Zarr.

uso:  venv/bin/python grib2zarr.py [-j N] CARTELLA_GRIB2 [CARTELLA_WWW] [ETICHETTA]

  CARTELLA_GRIB2  cartella con i file moloch_YYYYMMDDHH_*.grib2 (uno per scadenza)
  CARTELLA_WWW    cartella servita dal visualizzatore (predefinita: ./www)
  -j N            legge N file GRIB2 insieme, su N core (predefinito: 1); vedi zarr_job.sh
  ETICHETTA       nome breve dell'esperimento (lettere, cifre, - e _), per distinguere corse
                  con la stessa data di inizio; compare nel menu del visualizzatore

Scrive  CARTELLA_WWW/data/moloch_YYYYMMDDHH[_ETICHETTA].zarr  e aggiorna  CARTELLA_WWW/stores.json
(elenco delle corse che il visualizzatore propone) e CARTELLA_WWW/layers.json (livelli statici:
confini, province, fiumi, laghi, strade, citta'; vedi make_layers.py).

Come funziona
  1. grib_ls (ecCodes) fornisce i metadati di ogni messaggio, in formato JSON;
  2. grib_set riscrive i dati in virgola mobile semplice (packingType=grid_ieee), cosi'
     la sezione 7 di ogni messaggio e' una semplice sequenza di numeri a 32 bit che si
     legge con numpy, senza librerie GRIB per Python;
  3. i campi sono raccolti in un Dataset xarray e scritti con to_zarr.

Struttura dell'archivio (Zarr versione 2, metadati consolidati in .zmetadata)
  campi a un livello      (time, lat, lon)          un blocco per scadenza
  livelli di pressione    (time, plev, lat, lon)    un blocco per scadenza e livello
  livelli di suolo        (time, depth, lat, lon)   un blocco per scadenza e livello
  Ogni blocco e' una mappa intera: il visualizzatore scarica solo la mappa che mostra.
  Compressione zlib, numeri a 32 bit. Latitudini da sud a nord.

Servono i comandi ecCodes nel PATH (source .../etc/moloch_env.sh) e l'ambiente venv
di questa cartella (numpy, xarray, zarr).
"""
import glob
import json
import multiprocessing
import os
import struct
import subprocess
import sys
import tempfile

import numpy as np
import xarray as xr
from numcodecs import Zlib

HERE = os.path.dirname(os.path.abspath(__file__))

KEYS = ("shortName,discipline,parameterCategory,parameterNumber,typeOfLevel,level,"
        "scaledValueOfFirstFixedSurface,scaleFactorOfFirstFixedSurface,stepRange,units,name,"
        "dataDate,dataTime,Ni,Nj,latitudeOfFirstGridPointInDegrees,longitudeOfFirstGridPointInDegrees,"
        "iDirectionIncrementInDegrees,jDirectionIncrementInDegrees,jScansPositively,gridType")

# Campi che ecCodes non sa nominare: (disciplina, categoria, numero) -> (nome, descrizione, unita')
UNKNOWN = {(0, 1, 8): ("tp", "Total precipitation in the last hour", "kg m-2"),
           (0, 1, 6): ("evap", "Evaporation in the last hour", "kg m-2"),
           (0, 1, 29): ("snow", "Snowfall in the last hour", "kg m-2")}


def metadata(path):
    """Metadati di tutti i messaggi di un file, nell'ordine del file."""
    out = subprocess.check_output(["grib_ls", "-j", "-p", KEYS, path]).decode()
    return json.loads(out)["messages"]


def values(path, tmpdir):
    """Valori di tutti i messaggi di un file: lista di vettori float32."""
    ieee = os.path.join(tmpdir, "ieee.grib2")
    subprocess.check_call(["grib_set", "-r", "-s", "packingType=grid_ieee", path, ieee])
    buf = open(ieee, "rb").read()
    os.remove(ieee)
    fields, pos = [], 0
    while pos < len(buf):
        if buf[pos:pos + 4] != b"GRIB":
            raise ValueError("messaggio GRIB non trovato alla posizione %d di %s" % (pos, path))
        total = struct.unpack(">Q", buf[pos + 8:pos + 16])[0]
        p, end = pos + 16, pos + total - 4          # dopo la sezione 0, prima di '7777'
        while p < end:
            length, number = struct.unpack(">IB", buf[p:p + 5])
            if number == 6 and buf[p + 5] != 255:
                raise ValueError("campo con maschera di dati mancanti: non gestito")
            if number == 7:
                fields.append(np.frombuffer(buf, dtype=">f4", count=(length - 5) // 4, offset=p + 5).astype("<f4"))
            p += length
        pos += total
    return fields


def read_file(path):
    """Metadati e valori di un file (una scadenza); usata anche in parallelo, un file per processo."""
    with tempfile.TemporaryDirectory() as tmp:
        return metadata(path), values(path, tmp)


def varname(m):
    """Nome della variabile e tipo di asse verticale ('', 'plev', 'depth')."""
    name = m["shortName"]
    if name == "unknown":
        key = (m["discipline"], m["parameterCategory"], m["parameterNumber"])
        name = UNKNOWN.get(key, ("p%d_%d_%d" % key,))[0]
    tl = m["typeOfLevel"]
    if tl == "isobaricInhPa":
        return name, "plev"
    if tl == "depthBelowLand":
        return name, "depth"
    if tl == "heightAboveGround" and name in ("u", "v"):     # vento a 50, 80, 500 m
        return "%s%dm" % (name, m["level"]), ""
    return name, ""


def main():
    args, jobs = sys.argv[1:], 1
    if len(args) >= 2 and args[0] == "-j":
        jobs, args = max(1, int(args[1])), args[2:]
    if not args:
        sys.exit(__doc__)
    gribdir = args[0]
    www = args[1] if len(args) > 1 else os.path.join(HERE, "www")
    label = "".join(c for c in (args[2] if len(args) > 2 else "") if c.isalnum() or c in "-_")
    files = sorted(glob.glob(os.path.join(gribdir, "moloch_*.grib2")))
    if not files:
        sys.exit("nessun file moloch_*.grib2 in " + gribdir)

    data, attrs, plev, depth, hours = {}, {}, set(), set(), []
    grid = None
    jobs = min(jobs, len(files))
    pool = multiprocessing.Pool(jobs) if jobs > 1 else None
    if pool:
        print("lettura di %d file con %d processi" % (len(files), jobs))
    if True:
        for it, (f, (meta, vals)) in enumerate(zip(files, pool.imap(read_file, files) if pool else map(read_file, files))):
            if len(meta) != len(vals):
                sys.exit("%s: %d messaggi ma %d campi letti" % (f, len(meta), len(vals)))
            m0 = meta[0]
            g = (m0["Ni"], m0["Nj"], m0["latitudeOfFirstGridPointInDegrees"], m0["longitudeOfFirstGridPointInDegrees"],
                 m0["iDirectionIncrementInDegrees"], m0["jDirectionIncrementInDegrees"])
            if m0["gridType"] != "regular_ll" or m0["jScansPositively"] != 1:
                sys.exit("griglia non gestita: serve regular_ll con latitudini da sud a nord")
            if grid is None:
                grid, init = g, "%08d%02d" % (m0["dataDate"], m0["dataTime"] // 100)
            elif g != grid:
                sys.exit("griglia diversa nel file " + f)
            hours.append(int(str(m0["stepRange"]).split("-")[-1]))
            for m, v in zip(meta, vals):
                name, axis = varname(m)
                if axis == "plev":
                    lev = float(m["level"]); plev.add(lev)
                elif axis == "depth":                      # profondita' in metri
                    lev = m["scaledValueOfFirstFixedSurface"] / 10.0 ** m["scaleFactorOfFirstFixedSurface"]
                    depth.add(lev)
                else:
                    lev = None
                data.setdefault(name, {})[(it, lev)] = v.reshape(g[1], g[0])
                if name not in attrs:
                    unk = UNKNOWN.get((m["discipline"], m["parameterCategory"], m["parameterNumber"]))
                    attrs[name] = {"long_name": unk[1] if m["shortName"] == "unknown" and unk else m["name"],
                                   "units": unk[2] if m["shortName"] == "unknown" and unk else m["units"],
                                   "axis": axis, "grib_shortName": m["shortName"], "grib_typeOfLevel": m["typeOfLevel"],
                                   "grib_param": "%d.%d.%d" % (m["discipline"], m["parameterCategory"], m["parameterNumber"])}
                    if not axis and m["typeOfLevel"] == "heightAboveGround":
                        attrs[name]["height_m"] = m["level"]
            print("letto", os.path.basename(f), len(meta), "campi")
    if pool:
        pool.close()

    ni, nj, lat0, lon0, dlon, dlat = grid
    if lon0 > 180:
        lon0 -= 360.0
    lon = (lon0 + dlon * np.arange(ni)).round(5)
    lat = (lat0 + dlat * np.arange(nj)).round(5)
    plev = sorted(plev, reverse=True)
    depth = sorted(depth)
    nt = len(files)

    ds = xr.Dataset(coords={"time": ("time", np.array(hours, dtype="i4")), "lat": ("lat", lat), "lon": ("lon", lon)})
    ds["time"].attrs = {"units": "hours since %s-%s-%s %s:00:00" % (init[:4], init[4:6], init[6:8], init[8:]),
                        "long_name": "validity time"}
    ds["lat"].attrs = {"units": "degrees_north"}
    ds["lon"].attrs = {"units": "degrees_east"}
    if plev:
        ds = ds.assign_coords(plev=("plev", np.array(plev, dtype="f4")))
        ds["plev"].attrs = {"units": "hPa", "positive": "down"}
    if depth:
        ds = ds.assign_coords(depth=("depth", np.array(depth, dtype="f4")))
        ds["depth"].attrs = {"units": "m", "positive": "down", "long_name": "depth below land surface"}

    enc = {}
    for name in sorted(data):
        a = attrs[name]
        axis = a.pop("axis")
        levs = plev if axis == "plev" else depth if axis == "depth" else [None]
        arr = np.full((nt, len(levs), nj, ni), np.nan, dtype="f4")
        for (it, lev), v in data[name].items():
            arr[it, levs.index(lev)] = v
        # intervallo dei valori, per la scala di colore fissa del visualizzatore
        with np.errstate(all="ignore"):
            lo, hi = np.nanmin(arr, axis=(0, 2, 3)), np.nanmax(arr, axis=(0, 2, 3))
        a["range_min"] = [float(x) for x in lo]
        a["range_max"] = [float(x) for x in hi]
        if axis:
            ds[name] = (("time", axis, "lat", "lon"), arr, a)
            chunks = (1, 1, nj, ni)
        else:
            ds[name] = (("time", "lat", "lon"), arr[:, 0], a)
            chunks = (1, nj, ni)
        enc[name] = {"dtype": "f4", "chunks": chunks, "compressor": Zlib(level=5), "_FillValue": np.nan}

    # pioggia cumulata dall'inizio della corsa, derivata dalla pioggia oraria
    if "tp" in ds:
        acc = ds["tp"].fillna(0).cumsum("time").astype("f4")
        acc.attrs = {"long_name": "Total precipitation since the start of the run", "units": "kg m-2",
                     "derived_from": "tp", "range_min": [float(acc.min())], "range_max": [float(acc.max())]}
        ds["tp_acc"] = acc
        enc["tp_acc"] = dict(enc["tp"])

    ds.attrs = {"title": "MOLOCH forecast", "model": "MOLOCH (CNR-ISAC)", "init": init, "label": label,
                "source": "postmoloch GRIB2 files in " + os.path.abspath(gribdir),
                "Conventions": "CF-1.8"}
    for c in ds.coords:
        enc[c] = {"compressor": None}

    os.makedirs(os.path.join(www, "data"), exist_ok=True)
    name = "moloch_%s%s.zarr" % (init, "_" + label if label else "")
    out = os.path.join(www, "data", name)
    ds.to_zarr(out, mode="w", encoding=enc, consolidated=True)

    # elenco delle corse per il visualizzatore
    lst = os.path.join(www, "stores.json")
    stores = json.load(open(lst)) if os.path.exists(lst) else []
    stores = [s for s in stores if s["path"] != "data/" + name and os.path.isdir(os.path.join(www, s["path"]))]
    stores.append({"path": "data/" + name, "init": init, "label": label, "nx": int(ni), "ny": int(nj), "nt": nt})
    stores.sort(key=lambda s: s.get("label", ""))
    stores.sort(key=lambda s: s["init"], reverse=True)
    json.dump(stores, open(lst, "w"), indent=1)
    import make_layers                       # livelli statici (confini, fiumi, citta') sull'area degli archivi
    make_layers.build(www)
    print("scritto", out, "-", len(ds.data_vars), "variabili,", nt, "scadenze,", "%d x %d punti" % (ni, nj))


if __name__ == "__main__":
    main()
