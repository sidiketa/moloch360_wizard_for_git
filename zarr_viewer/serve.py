#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Server HTTP del visualizzatore: come "python -m http.server", ma con un thread per connessione.

uso:  venv/bin/python -u serve.py PORTA INDIRIZZO      (dalla cartella www; lo avvia serve.sh)

Il server di serie di Python 3.6 serve una connessione alla volta: basta una connessione che il
browser apre e lascia in attesa per bloccare tutte le altre (pagina vuota o che non finisce di
caricare). Qui ogni connessione ha il suo thread.
"""
import os
import sys
from http.server import HTTPServer, SimpleHTTPRequestHandler
from socketserver import ThreadingMixIn

# Wizard di moloch360 (facoltativo): le pagine sotto /wizard/ vengono dalla cartella domain_wizard/www del
# pacchetto, anche quando la cartella servita (ZARR_WWW) e' fuori dal pacchetto e non ha il collegamento
# "wizard"; le richieste sotto /wizard/api/ vanno a domain_wizard/wizard_api.py.
API = None
sys.dont_write_bytecode = True
_wiz = os.path.dirname(os.path.realpath("wizard"))
if not os.path.isfile(os.path.join(_wiz, "wizard_api.py")):
    _wiz = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "domain_wizard")
WIZ_WWW = os.path.join(_wiz, "www")
if os.path.isfile(os.path.join(_wiz, "wizard_api.py")):
    sys.path.insert(0, _wiz)
    import wizard_api as API


class Server(ThreadingMixIn, HTTPServer):
    daemon_threads = True
    request_queue_size = 64


class Handler(SimpleHTTPRequestHandler):
    timeout = 30                              # chiude le connessioni rimaste mute

    def end_headers(self):
        if self.path.split("?")[0].endswith((".html", ".json", ".js", "/")) or self.path.startswith("/wizard"):
            self.send_header("Cache-Control", "no-cache")      # pagina ed elenchi sempre aggiornati
        SimpleHTTPRequestHandler.end_headers(self)

    def translate_path(self, path):
        p = path.split("?", 1)[0].split("#", 1)[0]
        if p == "/wizard" or p.startswith("/wizard/"):
            rel = os.path.normpath("/" + p[len("/wizard"):]).lstrip("/")       # normpath: niente ".." fuori dalla cartella
            return os.path.join(WIZ_WWW, rel) if rel else WIZ_WWW
        return SimpleHTTPRequestHandler.translate_path(self, path)

    def do_GET(self):
        if API and self.path.startswith("/wizard/api/"):
            return API.handle(self, "GET")
        return SimpleHTTPRequestHandler.do_GET(self)

    def do_POST(self):
        if API and self.path.startswith("/wizard/api/"):
            return API.handle(self, "POST")
        self.send_error(405)


if __name__ == "__main__":
    port = int(sys.argv[1]) if len(sys.argv) > 1 else 8765
    bind = sys.argv[2] if len(sys.argv) > 2 else "127.0.0.1"
    print("Serving HTTP on %s port %d ..." % (bind, port))
    try:
        Server((bind, port), Handler).serve_forever()
    except KeyboardInterrupt:
        pass
