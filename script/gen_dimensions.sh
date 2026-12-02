#!/bin/bash
# Genera dimensions.inc (costanti di compilazione del modello MOLOCH) da moloch360.inp.
#
# uso:  gen_dimensions.sh FILE_INP          scrive dimensions.inc sull'uscita standard
#       gen_dimensions.sh --tag FILE_INP    scrive solo la sigla NLONxNLATxNLEV_pNPXxNPY
#
# Valori letti:
#   &PARAM_PREMOLOCH   NLON, NLAT, NLEV      -> gnlon, gnlat, nlev
#                      SOIL_LEV0             -> nlevg = numero di valori prima del primo -9999.
#                                               (stessa regola di premoloch)
#   &PARAM_DIMENSIONS  NPROCSX, NPROCSY      -> nprocsx, nprocsy
# I commenti (da ! a fine riga) sono ignorati; maiuscole e minuscole sono equivalenti.
MODE=inc
if [ "$1" = "--tag" ]; then MODE=tag; shift; fi
INP=$1
if [ -z "$INP" ] || [ ! -f "$INP" ]; then
  echo "uso: gen_dimensions.sh [--tag] FILE_INP   (file non trovato: ${INP:-nessuno})" >&2; exit 1
fi

awk -v mode=$MODE -v inp="$INP" '
function err(msg) { print "gen_dimensions.sh: " msg " (" inp ")" > "/dev/stderr"; bad = 1; exit 1 }
# valore intero di NAME=... nel testo s del gruppo; "" se assente
function geti(name, s,    t) {
  if (!match(s, "(^|[ ,\t])" name "[ \t]*=[ \t]*[-+0-9]+")) return ""
  t = substr(s, RSTART, RLENGTH); sub(/^.*=[ \t]*/, "", t); return t + 0
}
{
  line = $0; sub(/!.*/, "", line); u = toupper(line)
  if (match(u, /^[ \t]*&[A-Z_0-9]+/)) {                    # inizio o fine di un gruppo
    name = substr(u, RSTART, RLENGTH); gsub(/[ \t&]/, "", name)
    u = substr(u, RSTART + RLENGTH)
    if (name == "END") { grp = ""; next }
    grp = name; seen[grp] = 1
  }
  if (grp == "") next
  stop = 0
  if ((i = index(u, "&END")) > 0) { u = substr(u, 1, i - 1); stop = 1 }
  else if ((i = index(u, "/")) > 0) { u = substr(u, 1, i - 1); stop = 1 }
  text[grp] = text[grp] " " u
  if (stop) grp = ""
}
END {
  if (bad) exit 1
  if (!seen["PARAM_PREMOLOCH"]) err("gruppo &PARAM_PREMOLOCH non trovato")
  if (!seen["PARAM_DIMENSIONS"]) err("gruppo &PARAM_DIMENSIONS non trovato")
  pre = text["PARAM_PREMOLOCH"]; dim = text["PARAM_DIMENSIONS"]
  nlon = geti("NLON", pre); nlat = geti("NLAT", pre); nlev = geti("NLEV", pre)
  npx = geti("NPROCSX", dim); npy = geti("NPROCSY", dim)
  if (nlon == "" || nlat == "" || nlev == "") err("NLON, NLAT o NLEV mancanti in &PARAM_PREMOLOCH")
  if (npx == "" || npy == "") err("NPROCSX o NPROCSY mancanti in &PARAM_DIMENSIONS")
  if (!match(pre, /(^|[ ,\t])SOIL_LEV0[ \t]*=[-+0-9., \t]*/)) err("SOIL_LEV0 mancante in &PARAM_PREMOLOCH")
  list = substr(pre, RSTART, RLENGTH); sub(/^.*=/, "", list)
  n = split(list, v, /[ ,\t]+/); nlevg = 0
  for (k = 1; k <= n; k++) {
    if (v[k] == "") continue
    if (int(v[k] + 0) == -9999) break
    nlevg++
  }
  if (nlevg < 1) err("SOIL_LEV0 senza livelli validi")
  if (nlon < 3 || nlat < 3 || nlev < 1 || npx < 1 || npy < 1) err("valori non validi")
  if ((nlon - 2) % npx != 0) err("(NLON-2)=" (nlon - 2) " non e multiplo di NPROCSX=" npx)
  if ((nlat - 2) % npy != 0) err("(NLAT-2)=" (nlat - 2) " non e multiplo di NPROCSY=" npy)
  if (mode == "tag") { printf "%dx%dx%d_p%dx%d\n", nlon, nlat, nlev, npx, npy; exit 0 }
  print "! Generato da script/gen_dimensions.sh: non modificare, cambiare moloch360.inp e ricompilare"
  printf "integer, parameter :: gnlon=%d, gnlat=%d, nlev=%d, nlevg=%d\n", nlon, nlat, nlev, nlevg
  printf "integer, parameter :: nprocsx=%d, nprocsy=%d\n", npx, npy
}' "$INP"
