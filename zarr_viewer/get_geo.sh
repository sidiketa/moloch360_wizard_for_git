#!/bin/bash
# Download the Natural Earth 1:10m layers (public domain) used by make_layers.py into geo/ (about 100 MB).
# usage: ./get_geo.sh
HERE=$(cd "$(dirname "$0")" && pwd)
BASE=https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson
mkdir -p "$HERE/geo" && cd "$HERE/geo" || exit 1
for N in ne_10m_coastline ne_10m_admin_0_boundary_lines_land ne_10m_admin_1_states_provinces_lines \
         ne_10m_rivers_lake_centerlines ne_10m_lakes ne_10m_roads ne_10m_populated_places_simple; do
  [ -s $N.geojson ] && { echo "present: $N"; continue; }
  echo "download: $N"
  curl -fsSL -o $N.geojson.part $BASE/$N.geojson && mv $N.geojson.part $N.geojson || echo "FAILED: $N"
done
