#!/bin/bash
# moloch360 - wizard: installation, domains, runs and viewer in one web page with four tabs.
#
# usage:  ./wizard.sh [PORT]          (default port: 8770)
#
# It starts a small web server on this machine only (127.0.0.1) and prints the address to open in the
# browser. The address ends with a key created at every start: without it the page cannot change or launch
# anything, so that other users of the same machine cannot use your wizard.
# From another computer open an ssh tunnel first, as the script shows.
# It needs only Python 3 (standard library). The "Zarr" tab shows the forecasts; to convert GRIB2 files and
# to draw the geographic layers it also needs the Python environment of zarr_viewer (see zarr_viewer/README.md).
# Stop it with Ctrl-C.
PORT=${1:-8770}
HERE=$(cd "$(dirname "$0")" && pwd)
PY=$HERE/zarr_viewer/venv/bin/python; [ -x "$PY" ] || PY=$(command -v python3) || { echo "python3 not found"; exit 1; }
# directory served: ZARR_WWW of the configuration when there is one, else zarr_viewer/www
WWW=""
[ -f "$HERE/config/moloch360.conf" ] && WWW=$(sed -n 's/^ZARR_WWW=//p' "$HERE/config/moloch360.conf" | tail -n 1 | sed 's/^"//; s/"$//')
WWW=${WWW:-$HERE/zarr_viewer/www}
mkdir -p "$WWW" && cd "$WWW" || { echo "cannot use $WWW"; exit 1; }
[ -e index.html ] || cp "$HERE/zarr_viewer/www/"*.html . 2>/dev/null
export M360_TOKEN=${M360_TOKEN:-$("$PY" -c "import binascii, os; print(binascii.hexlify(os.urandom(12)).decode())")}
echo "moloch360 wizard:  http://localhost:$PORT/wizard/?key=$M360_TOKEN"
echo "from another computer, first:  ssh -N -L $PORT:127.0.0.1:$PORT $(whoami)@$(hostname -s)"
exec "$PY" -B -u "$HERE/zarr_viewer/serve.py" "$PORT" "${BIND:-127.0.0.1}"
