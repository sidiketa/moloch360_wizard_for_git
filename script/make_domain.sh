#!/bin/bash
# Crea la cartella di un dominio MOLOCH: file di input ed eseguibili, compilando il modello per quel dominio.
# Fa da riga di comando lo stesso lavoro del pulsante "Compilare il modello" del wizard.
#
# uso:  make_domain.sh NOME [chiave=valore ...]
#   es. make_domain.sh slapis_4km clon=2.11 clat=13.528 dlat=0.036 nlon=342 nlat=338 nlev=60 nodes=3 cpn=32 tasks=80
#
# chiavi (le stesse dei campi del wizard; quelle non date valgono come nel dominio di Niamey):
#   rotated (0/1)  clon clat  dlat dlon (dlon vuoto = automatico)  nlon nlat nlev nlevg
#   nodes cpn tasks  px py (0 = decomposizione automatica)  mode (nearest/up/down)  hrun  partition
# I punti chiesti vengono aggiustati con la regola MOLOCH: (N - 2) / processi intero e pari.
#
# Le cartelle vengono da config/moloch360.conf del pacchetto (script/m360_env.sh).
# Risultato in  DOMAIN_DIR/NOME  (la cartella viene creata):
#   config/   solo i file di input: moloch360.inp (griglia, processi MPI, parametri di premoloch e del modello)
#             e postmoloch.inp. Di un moloch360.inp gia' presente si tiene il gruppo &model; il resto viene
#             riscritto. Alla prima corsa main.sh ci copia land_par.bin e model_param_constant.bin (campi che
#             dipendono solo dalla griglia), che le corse successive collegano invece di ricalcolare
#   bin/      moloch_<griglia>_p<decomposizione>  premoloch  postmoloch  convert_shf_to_grib2
#             (compilati in BUILD_DIR e copiati qui)
#   scripts/  tutto quello che serve per lanciare:
#             main.sh      catena completa di una previsione: GFS, preprocessing, modello, postprocessing, Zarr
#             campaign.sh  una corsa al giorno per un periodo, per una o piu' configurazioni della convezione
#             moloch_job.sh  postmoloch_job.sh (postprocessing in parallelo, stessi nodi e processi del modello)
#             zarr_job.sh (GRIB2 -> Zarr per il visualizzatore, in parallelo su tutti i core di un nodo)
#             get_gfs.sh (scarico e ritaglio dei GFS sull'area del dominio)
#             run_premoloch.sh run_moloch.sh post_instant.sh (copiati da script/ del pacchetto)
#   log/      build.log (compilazione)  wizard.log  build.status (running / ok / failed)
#             e i registri delle corse: una cartella per corsa (main.log, premoloch.log, slurm_*.out), campaign_*.log
#   domain.txt (parametri usati)
# Gli script del dominio leggono le cartelle da moloch360.conf ogni volta che partono: se la configurazione
# cambia non vanno rigenerati. Solo una cartella scelta qui diversa da quella della configurazione
# (variabili sotto, usate dal wizard) viene scritta fissa negli script.
# Variabili facoltative:
#   MOLOCH_DOMAIN_DIR  cartella dei domini al posto di DOMAIN_DIR
#   MOLOCH_GEO_DIR     dati statici per premoloch al posto di STATIC_DATA
#   MOLOCH_RUNS_DIR    cartella delle corse al posto di RUN_DIR
#   VIEWER_WWW         cartella del visualizzatore al posto di ZARR_WWW
#   MOLOCH_GFS_DIR     cartella dei dati GFS al posto di INIT_DATA/GFS (una sottocartella YYYYMMDDHH per corsa)
#   FORCE=1            ricompila il modello anche se l'eseguibile c'e' gia'.
#   NOBUILD=1          scrive i file del dominio senza compilare il modello.
set -o pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
NAME=$1; shift
if ! [[ $NAME =~ ^[A-Za-z0-9][A-Za-z0-9_.-]{0,39}$ ]]; then
  sed -n 2,7p "$0"; echo "ERRORE: NOME deve essere fatto di lettere, cifre, _ . - (al massimo 40 caratteri)"; exit 2
fi
source "$HERE/m360_env.sh" || exit 1
M360=$M360_HOME
# pick VALORE_PASSATO NOME_CHIAVE VALORE_CONFIGURAZIONE: se la cartella non e' stata passata, o e' quella della
# configurazione, negli script va il nome della chiave (letta da moloch360.conf a ogni lancio)
pick() { if [ -z "$1" ] || [ "$1" = "$3" ]; then echo "\$$2"; else echo "$1"; fi; }
BASE=${MOLOCH_DOMAIN_DIR:-$DOMAIN_DIR}
GEO=$(pick "$MOLOCH_GEO_DIR" STATIC_DATA "$STATIC_DATA")
RUNS=$(pick "$MOLOCH_RUNS_DIR" RUN_DIR "$RUN_DIR")
WWW=$(pick "$VIEWER_WWW" ZARR_WWW "$ZARR_WWW")
GFSD=$(pick "$MOLOCH_GFS_DIR" INIT_DATA/GFS "$INIT_DATA/GFS")
GEOREAL=${MOLOCH_GEO_DIR:-$STATIC_DATA}
[ -d "$GEOREAL" ] || { echo "ERRORE: cartella dei dati statici non trovata: $GEOREAL (STATIC_DATA in moloch360.conf)"; exit 2; }
DOM=$BASE/$NAME
JS=${JS_SHELL:-js}
gen() { $JS "$HERE/gen_files.js" "$M360/domain_wizard/www/core.js" "$1" bindir=$DOM/bin "${ARGS[@]}"; }
ARGS=("$@")
INFO=$(gen info) || { echo "$INFO"; exit 2; }
case $INFO in ERRORE*) echo "$INFO"; exit 2;; esac
read NLON NLAT NLEV NLEVG NPX NPY EXE DTSTEP NODES TASKS CPN PART GW GE GS GN <<< "$INFO"

mkdir -p $DOM/config $DOM/bin $DOM/scripts $DOM/log || exit 1
if ! mkdir $DOM/.lock 2>/dev/null; then echo "ERRORE: un'altra compilazione e' in corso per $DOM (cartella .lock)"; exit 3; fi
finish() { rc=$?; rmdir $DOM/.lock 2>/dev/null; [ $rc -eq 0 ] && echo ok > $DOM/log/build.status || echo failed > $DOM/log/build.status; }
trap finish EXIT
trap 'exit 130' INT TERM
echo running > $DOM/log/build.status
echo "dominio $NAME: $NLON x $NLAT x $NLEV, $NLEVG livelli di suolo, decomposizione $NPX x $NPY"
echo "cartella: $DOM"
echo "pacchetto: $M360   dati statici: $GEO   corse: $RUNS   visualizzatore: $WWW   GFS: $GFSD"

# 1. file di input (config/)
TS=$(date +%Y%m%d_%H%M%S)
INP=$DOM/config/moloch360.inp
model_block() { awk 'tolower($0) ~ /^[ \t]*&model/ { p = 1 } p' "$1"; }      # dal gruppo &model alla fine del file
grid_part()   { awk 'tolower($0) ~ /^[ \t]*&model/ { exit } { print }' "$1"; }  # tutto quello che viene prima
if [ -e $INP ]; then
  MODEL=$(model_block $INP); MSRC="quello gia' presente"
else
  MODEL=$(model_block $M360/config/moloch360.inp | sed "s/^dtstep *= *[0-9.]*,/dtstep = $DTSTEP.,/")
  MSRC="copiato dall'esempio del pacchetto, con dtstep = $DTSTEP (da controllare)"
fi
[ -n "$MODEL" ] || { echo "ERRORE: gruppo &model non trovato"; exit 1; }
PRE=$(gen pre | grep -v '^! NLON, NLAT, NLEV and the number\|^! gnlon, gnlat') || { echo "ERRORE nella scrittura di moloch360.inp"; exit 1; }
{ echo "! moloch360.inp del dominio $NAME, scritto da make_domain.sh"
  echo "!   &PARAM_DIMENSIONS  processi MPI: con la griglia di &PARAM_PREMOLOCH da' il dimensions.inc del modello"
  echo "!   &PARAM_PREMOLOCH   griglia e dati in ingresso (letto da premoloch)"
  echo "!   &MODEL             parametri della corsa (letto da moloch)"
  echo "! Griglia e processi MPI non si cambiano a mano: si rifa' il dominio con make_domain.sh o con il wizard."
  echo; echo "&PARAM_DIMENSIONS"; echo " NPROCSX=$NPX, NPROCSY=$NPY"; echo "&END"; echo
  echo "$PRE"; echo; echo "$MODEL"; } > $INP.new
TAG=$(bash $M360/script/gen_dimensions.sh --tag $INP.new) || exit 1
[ "moloch_$TAG" = "$EXE" ] || { echo "ERRORE: moloch360.inp da' moloch_$TAG, il wizard $EXE"; exit 1; }
if [ -e $INP ] && ! cmp -s <(grid_part $INP) <(grid_part $INP.new); then
  cp -p $INP $DOM/log/moloch360.inp.before_$TS; echo "config/moloch360.inp: griglia o processi cambiati, il precedente e' in log/moloch360.inp.before_$TS"
  # griglia cambiata: i campi costanti calcolati per quella vecchia non valgono piu' (land_par.bin non ha controlli)
  for b in land_par.bin model_param_constant.bin; do [ -e $DOM/config/$b ] && rm -f $DOM/config/$b && echo "config/$b: cancellato, sara' ricalcolato alla prossima corsa"; done
fi
mv $INP.new $INP
echo "config/moloch360.inp: scritto; gruppo &model: $MSRC"
if [ ! -e $DOM/config/postmoloch.inp ]; then
  cp $M360/config/postmoloch.inp $DOM/config/postmoloch.inp || exit 1
  echo "config/postmoloch.inp: copiato dall'esempio del pacchetto (da controllare)"
else
  echo "config/postmoloch.inp: gia' presente, non toccato"
fi

# 2. script (scripts/)
SC=$DOM/scripts
for f in run_premoloch.sh run_moloch.sh post_instant.sh; do cp $M360/script/$f $SC/ && chmod +x $SC/$f || exit 1; done
echo "scripts/run_premoloch.sh run_moloch.sh post_instant.sh: copiati dal pacchetto"
# job del modello: lo scrive il wizard (stessi calcoli della pagina); qui ambiente e file di input di moloch360
gen job | sed -e "s|^source .*moloch_env.sh\$|source $M360/script/m360_env.sh \|\| exit 1|" -e "s|config/moloch\.inp|config/moloch360.inp|g" > $SC/moloch_job.sh
grep -q "^source $M360/script/m360_env.sh" $SC/moloch_job.sh && grep -q "\$RUN/config/moloch360.inp \$RUN/model" $SC/moloch_job.sh || { echo "ERRORE nella scrittura di moloch_job.sh"; exit 1; }
# job del postprocessing e della conversione in Zarr: stessa partizione e stessi core del modello
sed -e "s|@PART@|$PART|g" -e "s|@NODES@|$NODES|g" -e "s|@TASKS@|$TASKS|g" -e "s|@NAME@|$NAME|g" -e "s|@DOM@|$DOM|g" -e "s|@M360@|$M360|g" \
    $M360/script/postmoloch_job_template.sh > $SC/postmoloch_job.sh || exit 1
echo "scripts/moloch_job.sh, scripts/postmoloch_job.sh: $TASKS processi su $NODES nodi (il postprocessing come il modello)"
sed -e "s/^#SBATCH --partition=.*/#SBATCH --partition=$PART/" -e "s/^#SBATCH --cpus-per-task=.*/#SBATCH --cpus-per-task=$CPN/" \
    -e "s|^#   sbatch @M360@/zarr_viewer/zarr_job.sh |#   sbatch $SC/zarr_job.sh |" -e "s|@M360@|$M360|g" $M360/zarr_viewer/zarr_job.sh > $SC/zarr_job.sh || exit 1
echo "scripts/zarr_job.sh: conversione in Zarr in parallelo, $CPN core su un nodo"
for t in main campaign gfs; do
  o=$t; [ $t = gfs ] && o=get_gfs
  sed -e "s|@NAME@|$NAME|g" -e "s|@DOM@|$DOM|g" -e "s|@W@|$GW|g" -e "s|@E@|$GE|g" -e "s|@S@|$GS|g" -e "s|@N@|$GN|g" -e "s|@PART@|$PART|g" \
      -e "s|@GEO@|$GEO|g" -e "s|@RUNS@|$RUNS|g" -e "s|@WWW@|$WWW|g" -e "s|@GFS@|$GFSD|g" -e "s|@M360@|$M360|g" $HERE/${t}_template.sh > $SC/$o.sh && chmod +x $SC/$o.sh || exit 1
done
if grep -l "@[A-Z0-9]*@" $SC/*.sh; then echo "ERRORE: segnaposto non sostituiti negli script qui sopra"; exit 1; fi
echo "scripts/main.sh: catena completa (GFS su $GW..$GE E, $GS..$GN N); scripts/campaign.sh: campagna di corse; scripts/get_gfs.sh: dati GFS in $GFSD/YYYYMMDDHH"
{ echo "domain: $NAME"; echo "created: $(date '+%Y-%m-%d %H:%M:%S') by $(whoami) on $(hostname -s)"
  echo "arguments: ${ARGS[*]}"; echo "grid: $NLON x $NLAT x $NLEV, soil levels $NLEVG"; echo "decomposition: $NPX x $NPY"
  echo "executable: bin/$EXE"; echo "package: $M360"; echo "static data: $GEO"; echo "runs: $RUNS"; echo "viewer: $WWW"; echo "gfs: $GFSD"; } > $DOM/domain.txt

# NOBUILD=1: solo i file del dominio, senza compilare (lo usa il wizard, che compila in un secondo momento)
if [ "$NOBUILD" = 1 ]; then
  echo "file del dominio scritti; modello non compilato: rilanciare senza NOBUILD=1, o usare \"Compilare\" nel wizard"
  echo "fatto: $DOM"; exit 0
fi

# 3. eseguibili: compilati in BUILD_DIR dal Makefile del pacchetto, poi copiati in bin/ del dominio
# premoloch, postmoloch e convert_shf_to_grib2 non dipendono dalla griglia: make li compila solo la prima volta
make -C $M360 tools > $DOM/log/build_tools.log 2>&1 || { echo "ERRORE: compilazione di premoloch e postmoloch fallita, vedere $DOM/log/build_tools.log"; exit 1; }
cp -p $BUILD_DIR/bin/premoloch $BUILD_DIR/bin/postmoloch $BUILD_DIR/bin/convert_shf_to_grib2 $DOM/bin/ || exit 1
echo "bin/premoloch, bin/postmoloch, bin/convert_shf_to_grib2: copiati da $BUILD_DIR/bin"
if [ -x $DOM/bin/$EXE ] && [ "$FORCE" != 1 ]; then
  echo "bin/$EXE: gia' presente, non ricompilato (FORCE=1 per ricompilare)"
else
  echo "compilazione del modello (alcuni minuti), registro in $DOM/log/build.log ..."
  START=$(date +%s)
  make -C $M360 model INP=$INP > $DOM/log/build.log 2>&1; rc=$?
  if [ $rc -ne 0 ] || [ ! -x $BUILD_DIR/bin/$EXE ]; then tail -n 3 $DOM/log/build.log; echo "ERRORE: compilazione fallita, vedere $DOM/log/build.log"; exit 1; fi
  cp -p $BUILD_DIR/bin/$EXE $DOM/bin/ || exit 1
  echo "bin/$EXE: compilato in $(( $(date +%s) - START )) s in $BUILD_DIR e copiato"
fi
echo "fatto: $DOM"
