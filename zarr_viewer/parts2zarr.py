#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Assembla in un archivio Zarr le parti scritte da postmoloch (OUTPUT_FORMAT_ZARR = .T. in postmoloch.inp).

uso:  python3 parts2zarr.py CARTELLA_PARTI [CARTELLA_WWW] [ETICHETTA]

  CARTELLA_PARTI  cartella zarr_parts del postprocessing: una sottocartella per scadenza, con index.txt
                  e un file NNNN.bin per campo (vedi src/common/write_zarr_part.F90)
  CARTELLA_WWW    cartella servita dal visualizzatore (predefinita: ./www)
  ETICHETTA       nome breve dell'esperimento (lettere, cifre, - e _)

Scrive  CARTELLA_WWW/data/moloch_YYYYMMDDHH[_ETICHETTA].zarr  e aggiorna  CARTELLA_WWW/stores.json, come
grib2zarr.py; l'archivio ha la stessa struttura (Zarr versione 2, un blocco per scadenza e livello, zlib,
numeri a 32 bit, metadati consolidati in .zmetadata) e gli stessi nomi di variabile.

I blocchi sono gia' compressi da postmoloch: qui non si rileggono i dati, si collegano i file (collegamento
fisico; copia se le due cartelle sono su dischi diversi) e si scrivono i metadati. Fa eccezione la pioggia
cumulata tp_acc, calcolata dai blocchi di tp. Serve solo Python 3 senza moduli aggiuntivi: ne' ecCodes, ne'
numpy, ne' la libreria zarr (numpy, se c'e', rende piu' veloce il calcolo di tp_acc).
"""
import array
import glob
import json
import os
import shutil
import struct
import sys
import zlib

HERE = os.path.dirname(os.path.abspath(__file__))
LEVEL = 5                                    # compressione zlib, come in postmoloch
COMP = {"id": "zlib", "level": LEVEL}

# Campi che ecCodes non sa nominare: (disciplina, categoria, numero) -> (nome, descrizione, unita')
UNKNOWN = {(0, 1, 8): ("tp", "Total precipitation in the last hour", "kg m-2"),
           (0, 1, 6): ("evap", "Evaporation in the last hour", "kg m-2"),
           (0, 1, 29): ("snow", "Snowfall in the last hour", "kg m-2")}
FIELDS = ("file", "shortName", "discipline", "category", "number", "typeOfLevel", "level", "scaled", "scale",
          "stepRange", "dataDate", "dataTime", "Ni", "Nj", "lat0", "lon0", "di", "dj", "jscan", "gridType",
          "min", "max", "units", "name")
INTS = ("discipline", "category", "number", "level", "scaled", "scale", "dataDate", "dataTime", "Ni", "Nj", "jscan")
FLOATS = ("lat0", "lon0", "di", "dj", "min", "max")


def read_index(path):
    """Campi di una scadenza, nell'ordine in cui postmoloch li ha scritti."""
    out = []
    with open(path) as f:
        for line in f:
            v = line.rstrip("\n").split("\t")
            if len(v) != len(FIELDS):
                sys.exit("%s: riga con %d colonne invece di %d" % (path, len(v), len(FIELDS)))
            m = dict(zip(FIELDS, (x.strip() for x in v)))
            for k in INTS:
                m[k] = int(m[k])
            for k in FLOATS:
                m[k] = float(m[k])
            m["path"] = os.path.join(os.path.dirname(path), m["file"])
            out.append(m)
    return out


def varname(m):
    """Nome della variabile e tipo di asse verticale ('', 'plev', 'depth'): stessa regola di grib2zarr.py."""
    name = m["shortName"]
    if name == "unknown":
        key = (m["discipline"], m["category"], m["number"])
        name = UNKNOWN.get(key, ("p%d_%d_%d" % key,))[0]
    tl = m["typeOfLevel"]
    if tl == "isobaricInhPa":
        return name, "plev"
    if tl == "depthBelowLand":
        return name, "depth"
    if tl == "heightAboveGround" and name in ("u", "v"):     # vento a 50, 80, 500 m
        return "%s%dm" % (name, m["level"]), ""
    return name, ""


def link(src, dst):
    try:
        os.link(src, dst)
    except OSError:
        shutil.copyfile(src, dst)


def jdump(obj):
    return json.dumps(obj, indent=4, sort_keys=True, allow_nan=False)


def accumulate(paths, n):
    """Somma progressiva dei blocchi (i dati mancanti valgono 0): restituisce i blocchi compressi, minimo e massimo."""
    try:
        import numpy as np
    except ImportError:
        np = None
    out, lo, hi = [], None, None
    acc = np.zeros(n, dtype="<f4") if np else array.array("f", bytes(4 * n))
    for p in paths:
        if p is not None:
            raw = zlib.decompress(open(p, "rb").read())
            if np:
                a = np.frombuffer(raw, dtype="<f4")
                acc = (acc + np.where(np.isnan(a), np.float32(0), a)).astype("<f4")
            else:
                a = array.array("f", raw)
                if sys.byteorder != "little":
                    a.byteswap()
                acc = array.array("f", [x + (y if y == y else 0.0) for x, y in zip(acc, a)])
        b = acc
        if not np and sys.byteorder != "little":
            b = array.array("f", acc)
            b.byteswap()
        out.append(zlib.compress(b.tobytes(), LEVEL))
        mn, mx = (float(acc.min()), float(acc.max())) if np else (min(acc), max(acc))
        lo = mn if lo is None else min(lo, mn)
        hi = mx if hi is None else max(hi, mx)
    return out, lo, hi


def main():
    args = sys.argv[1:]
    if not args:
        sys.exit(__doc__)
    parts = args[0]
    www = args[1] if len(args) > 1 else os.path.join(HERE, "www")
    label = "".join(c for c in (args[2] if len(args) > 2 else "") if c.isalnum() or c in "-_")
    files = sorted(glob.glob(os.path.join(parts, "*", "index.txt")))
    if not files:
        sys.exit("nessuna parte completa (*/index.txt) in " + parts)
    half = glob.glob(os.path.join(parts, "*", "index.tmp"))
    if half:
        sys.exit("parti non complete (postmoloch interrotto o ancora in corso): " + ", ".join(sorted(half)))

    # 1. indici di tutte le scadenze
    inst, grid, init = [], None, None
    for f in files:
        meta = read_index(f)
        if not meta:
            sys.exit("indice vuoto: " + f)
        m0 = meta[0]
        if m0["gridType"] != "regular_ll" or m0["jscan"] != 1:
            sys.exit("griglia non gestita (%s): serve regular_ll con latitudini da sud a nord" % m0["gridType"])
        g = (m0["Ni"], m0["Nj"], m0["lat0"], m0["lon0"], m0["di"], m0["dj"])
        if grid is None:
            grid, init = g, "%08d%02d" % (m0["dataDate"], m0["dataTime"] // 100)
        elif g != grid:
            sys.exit("griglia diversa in " + f)
        inst.append((int(m0["stepRange"].split("-")[-1]), f, meta))
    inst.sort(key=lambda x: x[0])
    hours = [h for h, _, _ in inst]
    if len(set(hours)) != len(hours):
        sys.exit("due parti con la stessa scadenza: " + ", ".join(os.path.dirname(f) for _, f, _ in inst))
    nt = len(inst)

    # 2. variabili: blocco (scadenza, livello) -> file, attributi, intervallo dei valori per livello
    data, attrs, rng, plev, depth = {}, {}, {}, set(), set()
    for it, (_, f, meta) in enumerate(inst):
        for m in meta:
            name, axis = varname(m)
            if axis == "plev":
                lev = float(m["level"]); plev.add(lev)
            elif axis == "depth":                          # profondita' in metri
                lev = m["scaled"] / 10.0 ** m["scale"]; depth.add(lev)
            else:
                lev = None
            if (it, lev) in data.setdefault(name, {}):
                sys.exit("%s: campo %s ripetuto (livello %s)" % (f, name, lev))
            data[name][(it, lev)] = m["path"]
            lo, hi = rng.setdefault(name, {}).get(lev, (m["min"], m["max"]))
            rng[name][lev] = (min(lo, m["min"]), max(hi, m["max"]))
            if name not in attrs:
                unk = UNKNOWN.get((m["discipline"], m["category"], m["number"])) if m["shortName"] == "unknown" else None
                attrs[name] = {"long_name": unk[1] if unk else m["name"], "units": unk[2] if unk else m["units"],
                               "axis": axis, "grib_shortName": m["shortName"], "grib_typeOfLevel": m["typeOfLevel"],
                               "grib_param": "%d.%d.%d" % (m["discipline"], m["category"], m["number"])}
                if not axis and m["typeOfLevel"] == "heightAboveGround":
                    attrs[name]["height_m"] = m["level"]

    ni, nj, lat0, lon0, dlon, dlat = grid
    if lon0 > 180:
        lon0 -= 360.0
    lon = [round(lon0 + dlon * i, 5) for i in range(ni)]
    lat = [round(lat0 + dlat * j, 5) for j in range(nj)]
    plev = sorted(plev, reverse=True)
    depth = sorted(depth)

    os.makedirs(os.path.join(www, "data"), exist_ok=True)
    name = "moloch_%s%s.zarr" % (init, "_" + label if label else "")
    out = os.path.join(www, "data", name)
    tmp = out + ".tmp%d" % os.getpid()
    if os.path.exists(tmp):
        shutil.rmtree(tmp)
    os.makedirs(tmp)
    zmeta = {}

    def put(rel, obj):                       # file di metadati, registrato anche per .zmetadata
        zmeta[rel] = obj
        with open(os.path.join(tmp, rel), "w") as f:
            f.write(jdump(obj))

    def coord(cname, values, fmt, dtype, fill, cattrs):
        os.makedirs(os.path.join(tmp, cname))
        put(cname + "/.zarray", {"chunks": [len(values)], "compressor": None, "dtype": dtype, "fill_value": fill, "filters": None,
                                 "order": "C", "shape": [len(values)], "zarr_format": 2})
        put(cname + "/.zattrs", dict(cattrs, _ARRAY_DIMENSIONS=[cname]))
        with open(os.path.join(tmp, cname, "0"), "wb") as f:
            f.write(struct.pack("<%d%s" % (len(values), fmt), *values))

    put(".zgroup", {"zarr_format": 2})
    put(".zattrs", {"title": "MOLOCH forecast", "model": "MOLOCH (CNR-ISAC)", "init": init, "label": label,
                    "source": "postmoloch Zarr parts in " + os.path.abspath(parts), "Conventions": "CF-1.8"})
    coord("time", hours, "i", "<i4", None, {"units": "hours since %s-%s-%s %s:00:00" % (init[:4], init[4:6], init[6:8], init[8:]),
                                            "long_name": "validity time"})
    coord("lat", lat, "d", "<f8", "NaN", {"units": "degrees_north"})
    coord("lon", lon, "d", "<f8", "NaN", {"units": "degrees_east"})
    if plev:
        coord("plev", plev, "f", "<f4", "NaN", {"units": "hPa", "positive": "down"})
    if depth:
        coord("depth", depth, "f", "<f4", "NaN", {"units": "m", "positive": "down", "long_name": "depth below land surface"})

    def array_meta(vname, axis, nlev, a):
        dims = ["time", axis, "lat", "lon"] if axis else ["time", "lat", "lon"]
        shape = [nt, nlev, nj, ni] if axis else [nt, nj, ni]
        os.makedirs(os.path.join(tmp, vname))
        put(vname + "/.zarray", {"chunks": [1] * (len(shape) - 2) + [nj, ni], "compressor": COMP, "dtype": "<f4", "fill_value": "NaN",
                                 "filters": None, "order": "C", "shape": shape, "zarr_format": 2})
        put(vname + "/.zattrs", dict(a, _ARRAY_DIMENSIONS=dims))

    # 3. variabili: metadati e blocchi (un blocco assente vale come dati mancanti)
    for vname in sorted(data):
        a = dict(attrs[vname])
        axis = a.pop("axis")
        levs = plev if axis == "plev" else depth if axis == "depth" else [None]
        a["range_min"] = [rng[vname][l][0] if l in rng[vname] else None for l in levs]
        a["range_max"] = [rng[vname][l][1] if l in rng[vname] else None for l in levs]
        array_meta(vname, axis, len(levs), a)
        for (it, lev), src in data[vname].items():
            key = "%d.%d.0.0" % (it, levs.index(lev)) if axis else "%d.0.0" % it
            link(src, os.path.join(tmp, vname, key))

    # pioggia cumulata dall'inizio della corsa, derivata dalla pioggia oraria
    if "tp" in data and attrs["tp"]["axis"] == "":
        chunks, lo, hi = accumulate([data["tp"].get((it, None)) for it in range(nt)], ni * nj)
        array_meta("tp_acc", "", 1, {"long_name": "Total precipitation since the start of the run", "units": "kg m-2",
                                     "derived_from": "tp", "range_min": [lo], "range_max": [hi]})
        for it, c in enumerate(chunks):
            with open(os.path.join(tmp, "tp_acc", "%d.0.0" % it), "wb") as f:
                f.write(c)
        nvar = len(data) + 1
    else:
        nvar = len(data)

    with open(os.path.join(tmp, ".zmetadata"), "w") as f:
        f.write(jdump({"metadata": zmeta, "zarr_consolidated_format": 1}))
    if os.path.exists(out):                  # una corsa rifatta sostituisce l'archivio precedente
        shutil.rmtree(out)
    os.rename(tmp, out)

    # elenco delle corse per il visualizzatore
    lst = os.path.join(www, "stores.json")
    stores = json.load(open(lst)) if os.path.exists(lst) else []
    stores = [s for s in stores if s["path"] != "data/" + name and os.path.isdir(os.path.join(www, s["path"]))]
    stores.append({"path": "data/" + name, "init": init, "label": label, "nx": int(ni), "ny": int(nj), "nt": nt})
    stores.sort(key=lambda s: s.get("label", ""))
    stores.sort(key=lambda s: s["init"], reverse=True)
    json.dump(stores, open(lst, "w"), indent=1)
    try:                                     # livelli statici (confini, fiumi, citta'): servono numpy e i dati geo/
        sys.path.insert(0, HERE)
        import make_layers
        make_layers.build(www)
    except Exception as e:                   # non riguarda l'archivio appena scritto
        print("layers.json non aggiornato (%s: %s)" % (type(e).__name__, e))
    print("scritto", out, "-", nvar, "variabili,", nt, "scadenze,", "%d x %d punti" % (ni, nj))


if __name__ == "__main__":
    main()
