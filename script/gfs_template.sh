#!/bin/bash
# Dati GFS 0.25 gradi per una previsione sul dominio @NAME@, ritagliati sull'area del dominio piu' un margine
# (@W@..@E@ E, @S@..@N@ N). Scritto dal domain wizard (make_domain.sh).
#
# uso:  get_gfs.sh YYYYMMDDHH ORE [CARTELLA_BASE]
#   YYYYMMDDHH     data e ora dell'analisi GFS
#   ORE            ultima scadenza (un file ogni STEP ore, da +000; STEP e' una variabile, predefinita 3)
#   CARTELLA_BASE  predefinita: $GFS_BASE oppure @GFS@
# I file vanno in  CARTELLA_BASE/YYYYMMDDHH/GFS_YYYYMMDDHH+FFF.grib2
#
# Un file gia' presente non viene riscaricato se la sua area copre quella del dominio (controllo con wgrib2):
# la cartella e' comune a tutti i domini, e un ritaglio fatto per un altro dominio puo' essere troppo piccolo.
# In quel caso il file viene riscaricato sull'area che contiene tutte e due, cosi' resta buono per entrambi.
# Sorgente: per le corse degli ultimi 8 giorni il filtro NOMADS (scarica solo l'area, pochi MB per file);
# per le piu' vecchie l'archivio pubblico NOAA su AWS (file globale di circa 540 MB, ritagliato con wgrib2
# e cancellato subito). GFS_SOURCE=aws oppure nomads forza la sorgente. NPAR=4: scaricamenti contemporanei da AWS.
source @M360@/script/m360_env.sh || exit 1      # cartelle e ambiente da moloch360.conf
W=@W@; E=@E@; S=@S@; N=@N@
INI=$1; HRUN=$2; BASE=${3:-${GFS_BASE:-@GFS@}}
NPAR=${NPAR:-4}
if ! [[ $INI =~ ^[0-9]{10}$ ]] || ! [[ $HRUN =~ ^[0-9]+$ ]] || ! date -u -d "${INI:0:8}" > /dev/null 2>&1; then sed -n 2,9p "$0"; exit 2; fi
D=${INI:0:8}; H=${INI:8:2}; OUT=$BASE/$INI
mkdir -p $OUT 2>/dev/null && [ -w $OUT ] || { echo "ERRORE: non si puo' scrivere in $OUT: usare GFS_BASE=cartella"; exit 1; }
AGE=$(( ($(date -u +%s) - $(date -u -d "$D" +%s)) / 86400 ))
SRC=${GFS_SOURCE:-$([ $AGE -le 8 ] && echo nomads || echo aws)}
HAVE_W=1; command -v wgrib2 > /dev/null || HAVE_W=0
[ $SRC = aws ] && [ $HAVE_W = 0 ] && { echo "ERRORE: wgrib2 non trovato (serve per ritagliare i file dell'archivio)"; exit 1; }

area() {             # area FILE: stampa "ovest est sud nord" del file (longitudini tra -180 e 180), niente se non si legge
  wgrib2 -d 1 -grid $1 2>/dev/null | awk '
    /lat .* to .* by/ { s = $2; n = $4; if (s > n) { t = s; s = n; n = t } }
    /lon .* to .* by/ { w = $2; e = $4; if (e - w >= 359) { w = -180; e = 180 } else { if (w >= 180) w -= 360; if (e > 180) e -= 360; if (w > e) w -= 360 } }
    END { if (n != "" && e != "") printf "%g %g %g %g\n", w, e, s, n }'
}
need() {             # need FILE: stampa l'area da scaricare ("W E S N"), oppure niente se il file c'e' gia' e basta
  local f=$1 a
  [ -s $f ] || { echo "$W $E $S $N"; return; }
  [ $HAVE_W = 1 ] || return
  a=$(area $f)
  [ -n "$a" ] || { echo "$W $E $S $N"; return; }
  echo "$a $W $E $S $N" | awk '{ if ($1 <= $5 && $2 >= $6 && $3 <= $7 && $4 >= $8) exit;
    w = int($1 < $5 ? $1 : $5); if (w > ($1 < $5 ? $1 : $5)) w--; e = int($2 > $6 ? $2 : $6); if (e < ($2 > $6 ? $2 : $6)) e++;
    s = int($3 < $7 ? $3 : $7); if (s > ($3 < $7 ? $3 : $7)) s--; n = int($4 > $8 ? $4 : $8); if (n < ($4 > $8 ? $4 : $8)) n++;
    print w, e, s, n }'
}
one() {              # one FFF W E S N: scarica (e ritaglia) un file; scrive prima un file provvisorio
  local f=$1 w=$2 e=$3 s=$4 n=$5 out=$OUT/GFS_${INI}+$1.grib2 tmp=$OUT/.tmp_$1 raw=$OUT/.raw_$1 rc
  if [ $SRC = nomads ]; then
    curl -sS -f --retry 3 --retry-delay 5 -m 600 -o $tmp "https://nomads.ncep.noaa.gov/cgi-bin/filter_gfs_0p25.pl?dir=%2Fgfs.${D}%2F${H}%2Fatmos&file=gfs.t${H}z.pgrb2.0p25.f${f}&all_var=on&all_lev=on&subregion=&toplat=${n}&leftlon=${w}&rightlon=${e}&bottomlat=${s}" \
      || { rm -f $tmp; echo "download fallito (NOMADS): $INI f$f"; return 1; }
  else
    curl -sS -f --retry 3 --retry-delay 10 -m 1800 -o $raw "https://noaa-gfs-bdp-pds.s3.amazonaws.com/gfs.$D/$H/atmos/gfs.t${H}z.pgrb2.0p25.f$f" \
      || { rm -f $raw; echo "download fallito (AWS): $INI f$f"; return 1; }
    wgrib2 $raw -small_grib $w:$e $s:$n $tmp > /dev/null 2>&1; rc=$?
    rm -f $raw
    [ $rc -eq 0 ] || { rm -f $tmp; echo "ritaglio fallito: $INI f$f"; return 1; }
  fi
  # un file buono ha circa 700 campi (696 l'analisi, 743 le previsioni)
  if [ $HAVE_W = 1 ] && [ $(wgrib2 $tmp 2>/dev/null | wc -l) -lt 600 ]; then rm -f $tmp; echo "file incompleto: $INI f$f"; return 1; fi
  [ -s $tmp ] || { rm -f $tmp; echo "file vuoto: $INI f$f"; return 1; }
  mv $tmp $out
}
export -f one; export OUT INI D H SRC HAVE_W
LIST=""; NGET=0
for h in $(seq 0 ${STEP:-3} $HRUN); do
  F=$(printf '%03d' $h); A=$(need $OUT/GFS_${INI}+$F.grib2)
  [ -n "$A" ] && { LIST="$LIST$F $A"$'\n'; NGET=$((NGET + 1)); }
done
if [ $NGET -eq 0 ]; then echo "GFS $INI: file gia' presenti in $OUT"; exit 0; fi
echo "GFS $INI: $NGET file da scaricare in $OUT (sorgente: $SRC)"
if [ $SRC = nomads ]; then        # NOMADS: uno alla volta, con una pausa (il servizio limita le richieste)
  RC=0
  while read F A; do [ -n "$F" ] || continue; one $F $A || { RC=1; break; }; sleep 2; done <<< "$LIST"
else
  printf '%s' "$LIST" | xargs -P $NPAR -L 1 bash -c 'one "$@"' _; RC=$?
fi
rm -f $OUT/.tmp_* $OUT/.raw_* 2>/dev/null
[ $RC -eq 0 ] || { echo "ERRORE: scarico GFS non completo per $INI"; exit 1; }
echo "GFS $INI: fatto, $(ls $OUT/GFS_${INI}+*.grib2 | wc -l) file, $(du -sh $OUT | cut -f1)"
