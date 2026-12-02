#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Prepara www/world.json, la carta del mondo usata dal wizard (coste, confini, laghi, fiumi, citta').

uso:  python3 make_world.py

Legge da geo/ i file Natural Earth 1:50m (github.com/nvkelso/natural-earth-vector, cartella geojson):
  ne_50m_coastline, ne_50m_admin_0_boundary_lines_land, ne_50m_lakes, ne_50m_rivers_lake_centerlines
e, per le citta', ne_10m_populated_places_simple (capitali e citta' sopra 300 000 abitanti).
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
CITIES = [os.path.join(HERE, "geo", "ne_10m_populated_places_simple.geojson"),
          os.path.join(HERE, "..", "zarr_viewer", "geo", "ne_10m_populated_places_simple.geojson")]


def feats(name):
    return json.load(open(os.path.join(HERE, "geo", name + ".geojson"), encoding="utf-8"))["features"]


def lines(name):
    out = []
    for f in feats(name):
        g = f["geometry"]
        if g is None:
            continue
        for part in (g["coordinates"] if g["type"] == "MultiLineString" else [g["coordinates"]]):
            ln = []
            for c in part:
                p = [round(c[0], 2), round(c[1], 2)]
                if not ln or p != ln[-1]:
                    ln.append(p)
            if len(ln) > 1:
                out.append(ln)
    return out


def main():
    w = {"coast": lines("ne_50m_coastline"), "border": lines("ne_50m_admin_0_boundary_lines_land"),
         "river": lines("ne_50m_rivers_lake_centerlines"), "lake": [], "city": []}
    for f in feats("ne_50m_lakes"):
        g = f["geometry"]
        for poly in (g["coordinates"] if g["type"] == "MultiPolygon" else [g["coordinates"]]):
            w["lake"].append([[round(c[0], 2), round(c[1], 2)] for c in poly[0]])
    src = [p for p in CITIES if os.path.exists(p)]
    if src:
        for f in json.load(open(src[0], encoding="utf-8"))["features"]:
            p = f["properties"]; x, y = f["geometry"]["coordinates"][:2]
            cap, pop = 1 if p.get("adm0cap") else 0, int(p.get("pop_max") or 0)
            if cap or pop >= 300000:
                w["city"].append([p["name"], round(y, 2), round(x, 2), pop, cap])
        w["city"].sort(key=lambda c: (-c[4], -c[3]))
    path = os.path.join(HERE, "www", "world.json")
    json.dump(w, open(path, "w", encoding="utf-8"), separators=(",", ":"), ensure_ascii=False)
    print("scritto", path, "-", ", ".join("%s %d" % (k, len(v)) for k, v in w.items()), "- %.0f kB" % (os.path.getsize(path) / 1024.0))


if __name__ == "__main__":
    main()
