#!/bin/bash
# Avvia il visualizzatore Zarr delle previsioni MOLOCH.
#
# uso:  ./serve.sh [PORTA]          (porta predefinita: 8765)
#
# Il server risponde solo sul front-end (127.0.0.1). Dal proprio portatile si apre un tunnel:
#     ssh -L 8765:localhost:8765 UTENTE@MACCHINA
# e poi nel browser:  http://localhost:8765
#
# Per rispondere a tutta la rete interna, senza tunnel:  BIND=0.0.0.0 ./serve.sh
# (chiunque raggiunga il front-end su quella porta vede la cartella www).
# Si ferma con Ctrl-C.
PORT=${1:-8765}
BIND=${BIND:-127.0.0.1}
HERE=$(cd "$(dirname "$0")" && pwd)
cd "$HERE/www" || exit 1
echo "visualizzatore su http://$BIND:$PORT  (cartella $HERE/www)"
exec "$HERE/venv/bin/python" -u "$HERE/serve.py" "$PORT" "$BIND"
