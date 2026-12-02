#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Prepara i livelli statici del visualizzatore (coste, confini, province, fiumi, laghi, strade, citta').

uso:  venv/bin/python make_layers.py [CARTELLA_WWW]

Legge i file Natural Earth 1:10m in formato GeoJSON dalla cartella geo/ e scrive
CARTELLA_WWW/layers.json con i soli elementi che cadono nell'area coperta dagli archivi
Zarr elencati in stores.json (piu' un margine di 4,5 gradi).

I file di geo/ vengono da https://github.com/nvkelso/natural-earth-vector (cartella geojson):
  ne_10m_coastline, ne_10m_admin_0_boundary_lines_land, ne_10m_admin_1_states_provinces_lines,
  ne_10m_rivers_lake_centerlines, ne_10m_lakes, ne_10m_roads, ne_10m_populated_places_simple
"""
import json
import os
import sys

import zarr

HERE = os.path.dirname(os.path.abspath(__file__))
GEO = os.path.join(HERE, "geo")
M = 4.5            # margine in gradi attorno agli archivi (serve allo zoom indietro del visualizzatore)
LINES = (("coast", "ne_10m_coastline"), ("border", "ne_10m_admin_0_boundary_lines_land"),
         ("admin1", "ne_10m_admin_1_states_provinces_lines"), ("river", "ne_10m_rivers_lake_centerlines"),
         ("road", "ne_10m_roads"))


def load(name):
    path = os.path.join(GEO, name + ".geojson")
    if not os.path.exists(path):
        print("manca", path)
        return []
    return json.load(open(path, encoding="utf-8"))["features"]


def clip(part, box):
    """Spezza una linea nei tratti che stanno dentro il riquadro (con un punto di margine)."""
    w, e, s, n = box
    inside = [w <= c[0] <= e and s <= c[1] <= n for c in part]
    out, cur = [], []
    for k, c in enumerate(part):
        near = inside[k] or (k > 0 and inside[k - 1]) or (k + 1 < len(part) and inside[k + 1])
        if near:
            cur.append([round(c[0], 3), round(c[1], 3)])
        elif cur:
            out.append(cur); cur = []
    if cur:
        out.append(cur)
    return [ln for ln in out if len(ln) > 1]


def build(www):
    stores = json.load(open(os.path.join(www, "stores.json")))
    w = e = s = n = None
    for st in stores:
        z = zarr.open(os.path.join(www, st["path"]), mode="r")
        lon, lat = z["lon"][:], z["lat"][:]
        w = lon.min() if w is None else min(w, lon.min()); e = lon.max() if e is None else max(e, lon.max())
        s = lat.min() if s is None else min(s, lat.min()); n = lat.max() if n is None else max(n, lat.max())
    if w is None:
        sys.exit("nessun archivio in stores.json")
    box = (float(w) - M, float(e) + M, float(s) - M, float(n) + M)
    out = {"bbox": box}

    for key, name in LINES:
        lines = []
        for f in load(name):
            g = f["geometry"]
            if g is None:
                continue
            p = f["properties"]
            if key == "road" and (p.get("scalerank") or 99) > 8:      # solo le strade principali
                continue
            parts = g["coordinates"] if g["type"] == "MultiLineString" else [g["coordinates"]]
            for part in parts:
                lines += clip(part, box)
        out[key] = lines

    lakes = []
    for f in load("ne_10m_lakes"):
        g = f["geometry"]
        if g is None:
            continue
        polys = g["coordinates"] if g["type"] == "MultiPolygon" else [g["coordinates"]]
        for poly in polys:
            ring = poly[0]
            if any(box[0] <= c[0] <= box[1] and box[2] <= c[1] <= box[3] for c in ring):
                lakes.append([[round(c[0], 3), round(c[1], 3)] for c in ring])
    out["lake"] = lakes

    cities = []
    for f in load("ne_10m_populated_places_simple"):
        p = f["properties"]
        x, y = f["geometry"]["coordinates"][:2]
        if box[0] <= x <= box[1] and box[2] <= y <= box[3]:
            cities.append([p["name"], round(y, 3), round(x, 3), int(p.get("pop_max") or 0), 1 if p.get("adm0cap") else 0])
    cities.sort(key=lambda c: (-c[4], -c[3]))                           # capitali, poi per popolazione
    out["city"] = cities

    path = os.path.join(www, "layers.json")
    json.dump(out, open(path, "w", encoding="utf-8"), separators=(",", ":"), ensure_ascii=False)
    print("scritto", path, "-", ", ".join("%s %d" % (k, len(v)) for k, v in out.items() if k != "bbox"),
          "- %.0f kB" % (os.path.getsize(path) / 1024.0))


if __name__ == "__main__":
    build(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "www"))
