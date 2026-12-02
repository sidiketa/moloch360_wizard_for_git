#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Input data for premoloch from sources other than GFS, cropped to an area and written as GRIB2 files in the
form premoloch expects for ECMWF data (centre 98, pressure levels, soil layers).

usage:  python get_data.py SOURCE YYYYMMDDHH HOURS STEP WEST EAST SOUTH NORTH OUTDIR

  SOURCE  era5   ERA5 reanalysis, 0.25 deg, hourly, 37 pressure levels, from the public ARCO-ERA5 archive on
                 Google Cloud (no account needed). Final data lag real time by about 3 months, ERA5T by 5 days.
          ifs    ECMWF IFS "open data" forecast, 0.25 deg, 14 pressure levels, every 3 hours up to 144 h for the
                 00 and 12 UTC runs (90 h for 06 and 18 UTC), from the public mirror on AWS (no account needed)
  STEP    hours between two files (era5: any; ifs: a multiple of 3)
Result: OUTDIR/ERA5_YYYYMMDDHH+FFF.grib2 or OUTDIR/IFS_YYYYMMDDHH+FFF.grib2; files already there are kept.

What is "adapted":
  both   one common encoding, written by raw2grib2: geopotential, temperature, wind and specific humidity on
         pressure levels; surface geopotential, land-sea mask, surface pressure, skin temperature, snow (kg m-2),
         soil type, mean sea level pressure; temperature and volumetric water of the 4 IFS soil layers
  era5   fields are decoded from the Zarr archive (Blosc); cloud water and ice are passed too
  ifs    fields are decoded and cropped by grib2raw (the files are CCSDS-packed: ecCodes must be built with
         libaec); geopotential height is turned into geopotential; the soil type is not in the open data and
         is taken from the ERA5 archive (same 0.25 deg grid; kept in OUTDIR/../soil_type_0p25.f4)
Needs numpy and numcodecs (the Python environment of zarr_viewer) and the programs raw2grib2 and grib2raw
(make tools) in BUILD_DIR/bin, or in the directory given by M360_BIN.
"""
import datetime
import json
import os
import subprocess
import sys
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor

try:
    import numcodecs
    import numpy as np
except ImportError:
    sys.exit("get_data.py: numpy and numcodecs are needed: use the Python environment of zarr_viewer "
             "(zarr_viewer/venv, see zarr_viewer/README.md)")

ARCO = "https://storage.googleapis.com/gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3"
IFS_MIRRORS = ["https://ecmwf-forecasts.s3.eu-central-1.amazonaws.com", "https://storage.googleapis.com/ecmwf-open-data"]
T0 = datetime.datetime(1900, 1, 1)                 # first instant of the time axis of the ERA5 archive (one chunk per hour)
G0 = 9.80665
ERA5_LEVELS = [1, 2, 3, 5, 7, 10, 20, 30, 50, 70, 100, 125, 150, 175, 200, 225, 250, 300, 350, 400, 450, 500, 550, 600, 650,
               700, 750, 775, 800, 825, 850, 875, 900, 925, 950, 975, 1000]
LAYERS = [(0, 7), (7, 28), (28, 100), (100, 289)]   # IFS soil layers, cm
# GRIB2 codes (discipline, category, number) read by premoloch
C_Z, C_T, C_U, C_V, C_Q, C_CLW, C_CIW = (0, 3, 4), (0, 0, 0), (0, 2, 2), (0, 2, 3), (0, 1, 0), (0, 1, 83), (0, 1, 84)
C_LSM, C_SP, C_SKT, C_SD, C_SLT, C_CI, C_MSL = (2, 0, 0), (0, 3, 0), (0, 0, 17), (0, 1, 60), (2, 3, 0), (10, 2, 0), (0, 3, 1)
C_ST, C_SW = (2, 0, 2), (2, 0, 9)
BLOSC = numcodecs.Blosc()


def get(url, start=None, length=None, tries=4):
    err = None
    for attempt in range(tries):
        if attempt:
            time.sleep(3 * attempt)                      # the public servers answer 503 when asked too fast
        try:
            req = urllib.request.Request(url)
            if start is not None:
                req.add_header("Range", "bytes=%d-%d" % (start, start + length - 1))
            with urllib.request.urlopen(req, timeout=600) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code in (403, 404):
                raise
            err = e
        except Exception as e:                           # network: try again
            err = e
    raise RuntimeError("download failed: %s (%s)" % (url, err))


def era5_chunk(name, index, ndim):
    raw = get("%s/%s/%d.%s" % (ARCO, name, index, ".".join(["0"] * (ndim - 1))))
    return np.frombuffer(BLOSC.decode(raw), "<f4").reshape((37, 721, 1440) if ndim == 4 else (721, 1440))


def write_grib(name, msgs, fields, nx, ny, w, e, s, n, ini, h, tools):
    """msgs: (disc, cat, num, type1, scale1, value1, type2, scale2, value2); fields: 2-D arrays, south to north."""
    bad = [m[:3] for m, f in zip(msgs, fields) if not np.isfinite(f).all()]
    if bad:
        sys.exit("get_data.py: undefined values in the fields %s" % bad[:3])
    ctl, dat = name + ".ctl", name + ".dat"
    with open(ctl, "w") as f:
        f.write("%d %d\n%.4f %.4f %.4f %.4f 0.25 0.25\n%s %s00 %d\n%d\n" % (nx, ny, w % 360, s, e % 360, n, ini[:8], ini[8:], h, len(msgs)))
        f.write("".join("%d %d %d %d %d %d %d %d %d\n" % m for m in msgs))
    np.stack(fields).astype("<f4").tofile(dat)
    rc = subprocess.call([os.path.join(tools, "raw2grib2"), ctl, dat, name + ".tmp"], stdout=subprocess.DEVNULL)
    os.remove(ctl)
    os.remove(dat)
    if rc != 0:
        sys.exit("get_data.py: raw2grib2 failed for " + name)
    os.rename(name + ".tmp", name)


def pl(code, hpa):
    return code + (100, 0, hpa * 100, 255, 0, 0)


def sfc(code, ltype=1):
    return code + (ltype, 0, 0, 255, 0, 0)


def soil(code, k):
    return code + (106, 2, LAYERS[k][0], 106, 2, LAYERS[k][1])


def era5(ini, h, ix, iy):
    idx = int((datetime.datetime.strptime(ini, "%Y%m%d%H") + datetime.timedelta(hours=h) - T0).total_seconds() // 3600)
    v3 = ["geopotential", "temperature", "u_component_of_wind", "v_component_of_wind", "specific_humidity",
          "specific_cloud_liquid_water_content", "specific_cloud_ice_water_content"]
    v2 = ["geopotential_at_surface", "land_sea_mask", "surface_pressure", "skin_temperature", "snow_depth", "soil_type", "sea_ice_cover",
          "mean_sea_level_pressure"] + ["soil_temperature_level_%d" % k for k in (1, 2, 3, 4)] + ["volumetric_soil_water_layer_%d" % k for k in (1, 2, 3, 4)]
    jobs = [(v, 4) for v in v3] + [(v, 3) for v in v2]
    with ThreadPoolExecutor(6) as ex:
        d = dict(zip([j[0] for j in jobs], ex.map(lambda j: era5_chunk(j[0], idx, j[1]), jobs)))
    if not np.isfinite(d["temperature"][-1]).any():
        sys.exit("get_data.py: ERA5 has no data for %s +%d h (the archive lags real time)" % (ini, h))
    cut = lambda a: a[np.ix_(iy, ix)]
    msgs, fields = [], []
    for v, code in zip(v3, (C_Z, C_T, C_U, C_V, C_Q, C_CLW, C_CIW)):
        for k, p in enumerate(ERA5_LEVELS):
            msgs.append(pl(code, p)); fields.append(cut(d[v][k]))
    for v, m, fac in (("geopotential_at_surface", sfc(C_Z), 1.0), ("land_sea_mask", sfc(C_LSM), 1.0), ("surface_pressure", sfc(C_SP), 1.0),
                      ("skin_temperature", sfc(C_SKT), 1.0), ("snow_depth", sfc(C_SD), 1000.0), ("soil_type", sfc(C_SLT), 1.0),
                      ("sea_ice_cover", sfc(C_CI), 1.0), ("mean_sea_level_pressure", sfc(C_MSL, 101), 1.0)):
        a = cut(d[v]) * fac                                  # snow: m of water -> kg m-2
        msgs.append(m); fields.append(np.nan_to_num(a) if v == "sea_ice_cover" else a)      # no sea ice over land
    for k in range(4):
        msgs.append(soil(C_ST, k)); fields.append(cut(d["soil_temperature_level_%d" % (k + 1)]))
    for k in range(4):
        msgs.append(soil(C_SW, k)); fields.append(cut(d["volumetric_soil_water_layer_%d" % (k + 1)]))
    return msgs, fields


def soil_type(out, ix, iy):
    """IFS soil type on the 0.25 deg grid: static field of the ERA5 archive, kept on disk after the first time."""
    path = os.path.join(os.path.dirname(os.path.abspath(out)), "soil_type_0p25.f4")
    if not os.path.exists(path) or os.path.getsize(path) != 721 * 1440 * 4:
        era5_chunk("soil_type", int((datetime.datetime(2020, 1, 1) - T0).total_seconds() // 3600), 3).astype("<f4").tofile(path)
    return np.fromfile(path, "<f4").reshape(721, 1440)[np.ix_(iy, ix)]


def ifs(ini, h, w, e, s, n, out, tools, ix, iy):
    stream = "oper" if ini[8:] in ("00", "12") else "scda"
    rel = "%s/%sz/ifs/0p25/%s/%s0000-%dh-%s-fc" % (ini[:8], ini[8:], stream, ini, h, stream)
    index = None
    for base in IFS_MIRRORS:
        try:
            index = [json.loads(x) for x in get("%s/%s.index" % (base, rel)).decode().splitlines() if x.strip()]
            break
        except urllib.error.HTTPError:
            continue
    if index is None:
        sys.exit("get_data.py: IFS open data not found for run %s, step %d h (runs: 00 and 12 UTC to 144 h, 06 and 18 UTC to 90 h, every 3 h)" % (ini, h))
    want = [m for m in index if (m["levtype"] == "pl" and m["param"] in ("gh", "t", "u", "v", "q"))
            or (m["levtype"] == "sfc" and m["param"] in ("z", "lsm", "sp", "skt", "sd", "msl"))
            or (m["levtype"] == "sol" and m["param"] in ("sot", "vsw"))]
    tmp = os.path.join(out, ".ifs_%s_%03d" % (ini, h))
    # the wanted messages are scattered in a file of about 100 MB: neighbouring ones are fetched together,
    # a few requests one after the other (many small parallel requests are refused by the server)
    spans = []
    for m in sorted(want, key=lambda m: m["_offset"]):
        if spans and m["_offset"] - (spans[-1][0] + spans[-1][1]) < 3000000:
            spans[-1][1] = m["_offset"] + m["_length"] - spans[-1][0]
        else:
            spans.append([m["_offset"], m["_length"]])
    parts = [get("%s/%s.grib2" % (base, rel), a, b) for a, b in spans]
    with open(tmp + ".grib2", "wb") as f:
        f.write(b"".join(parts))
    rc = subprocess.call([os.path.join(tools, "grib2raw"), tmp + ".grib2", str(w), str(e), str(s), str(n), tmp + ".list", tmp + ".dat"], stdout=subprocess.DEVNULL)
    if rc != 0:
        for x in (".grib2", ".list", ".dat"):
            if os.path.exists(tmp + x):
                os.remove(tmp + x)
        sys.exit("get_data.py: grib2raw could not decode the IFS file: the open data are CCSDS-packed, ecCodes must be built with libaec (ENABLE_AEC)")
    lines = open(tmp + ".list").read().split("\n")
    nx, ny = [int(x) for x in lines[0].split()[:2]]
    data = np.fromfile(tmp + ".dat", "<f4").reshape(-1, ny, nx)
    for x in (".grib2", ".list", ".dat"):
        os.remove(tmp + x)
    got = {}
    for line, a in zip([x for x in lines[1:] if x.strip()], data):
        p = line.split()
        got[(p[0], int(p[1]), int(p[2]))] = a                  # shortName, type of level, level
    levels = sorted(set(k[2] for k in got if k[0] == "t" and k[1] == 100))
    msgs, fields = [], []
    for name, code, fac in (("gh", C_Z, G0), ("t", C_T, 1.0), ("u", C_U, 1.0), ("v", C_V, 1.0), ("q", C_Q, 1.0)):
        for p in levels:
            if (name, 100, p) not in got:
                sys.exit("get_data.py: field %s at %d hPa is missing in the IFS open data" % (name, p))
            msgs.append(pl(code, p)); fields.append(got[(name, 100, p)] * fac)       # geopotential height -> geopotential
    one = lambda name: next((a for k, a in got.items() if k[0] == name and k[1] != 100), None)
    for name, m, fac in (("z", sfc(C_Z), 1.0), ("lsm", sfc(C_LSM), 1.0), ("sp", sfc(C_SP), 1.0), ("skt", sfc(C_SKT), 1.0),
                         ("sd", sfc(C_SD), 1000.0), ("msl", sfc(C_MSL, 101), 1.0)):
        a = one(name)
        if a is None:
            # orography and land-sea mask are only in the file of step 0: premoloch keeps them from the first instant
            if name == "skt" or (h == 0 and name in ("z", "lsm")):
                sys.exit("get_data.py: field %s is missing in the IFS open data" % name)
            continue
        msgs.append(m); fields.append(a * fac)
    msgs.append(sfc(C_SLT)); fields.append(soil_type(out, ix, iy))
    for name, code in (("sot", C_ST), ("vsw", C_SW)):
        for k in range(4):
            a = next((a for kk, a in got.items() if kk[0] == name and kk[2] == k + 1), None)
            if a is None:
                sys.exit("get_data.py: soil field %s, layer %d, is missing in the IFS open data" % (name, k + 1))
            msgs.append(soil(code, k)); fields.append(a)
    return msgs, fields


def main():
    if len(sys.argv) != 10 or sys.argv[1] not in ("era5", "ifs"):
        sys.exit(__doc__)
    source, ini, hours, step = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    w, e, s, n = [float(x) for x in sys.argv[5:9]]
    out = sys.argv[9]
    datetime.datetime.strptime(ini, "%Y%m%d%H")
    if step < 1 or (source == "ifs" and step % 3):
        sys.exit("get_data.py: the step must be a multiple of 3 hours for ifs, at least 1 hour for era5")
    tools = os.environ.get("M360_BIN") or os.path.join(os.environ.get("BUILD_DIR", ""), "bin")
    for t in ("raw2grib2",) + (("grib2raw",) if source == "ifs" else ()):
        if not os.path.isfile(os.path.join(tools, t)):
            sys.exit("get_data.py: %s not found in %s: run  make tools" % (t, tools))
    os.makedirs(out, exist_ok=True)
    lons, lats = np.arange(w, e + 1e-6, 0.25), np.arange(s, n + 1e-6, 0.25)      # the ERA5 archive: 0..359.75 E, 90..-90 N
    ix, iy = np.round(lons / 0.25).astype(int) % 1440, np.round((90.0 - lats) / 0.25).astype(int)
    prefix = source.upper()
    for h in range(0, hours + 1, step):
        name = os.path.join(out, "%s_%s+%03d.grib2" % (prefix, ini, h))
        if os.path.exists(name) and os.path.getsize(name) > 100000:
            continue
        msgs, fields = era5(ini, h, ix, iy) if source == "era5" else ifs(ini, h, w, e, s, n, out, tools, ix, iy)
        write_grib(name, msgs, fields, len(ix), len(iy), w, e, s, n, ini, h, tools)
        print("%s %s +%03d: %d fields, %d x %d points" % (prefix, ini, h, len(msgs), len(ix), len(iy)), flush=True)
    print("%s %s: %d files in %s" % (prefix, ini, hours // step + 1, out))


if __name__ == "__main__":
    main()
