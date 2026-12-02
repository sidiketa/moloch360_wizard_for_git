#!/bin/bash
# Catena completa di una previsione MOLOCH sul dominio @NAME@:
#   dati di ingresso (GFS, IFS open data, ERA5) -> preprocessing (premoloch) -> modello -> postprocessing (GRIB2) -> archivio Zarr per il visualizzatore
# Scritto dal domain wizard (make_domain.sh); cartella del dominio: @DOM@
#
# uso:  main.sh YYYYMMDDHH [ORE] [CARTELLA_CORSA] [ETICHETTA]
#   YYYYMMDDHH      data e ora di inizio della previsione (analisi o corsa dei dati di ingresso), es. 2026112500
#   ORE             durata in ore (predefinito 48; multiplo di STEP)
#   CARTELLA_CORSA  dove lavorare (predefinito: @RUNS@/@NAME@_YYYYMMDDHH), viene creata
#   ETICHETTA       nome della corsa nel visualizzatore (predefinito: @NAME@)
# es.  @DOM@/scripts/main.sh 2026112500 48
#
# I dati GFS e il preprocessing girano qui, sul front-end; modello, postprocessing e Zarr sono tre job Slurm
# in catena: ognuno parte solo se il precedente e' finito bene. Lo script esce dopo averli messi in coda.
#
# Dati di ingresso in  @GFS@/YYYYMMDDHH  per i GFS, in INIT_DATA/IFS e INIT_DATA/ERA5 per le altre sorgenti
# (cartelle comuni: i file gia' presenti non vengono riscaricati).
# I campi che dipendono solo dalla griglia (land_par.bin, model_param_constant.bin) vengono calcolati da premoloch
# alla prima corsa e copiati in config/ del dominio; le corse successive li collegano da li'.
#
# Cartella del dominio:  bin/ (eseguibili)  config/ (file di input)  scripts/ (questo script e i job)  log/ (registri)
# Nella cartella della corsa: config/ (copia dei file di input, modificabile), premodel/, model/, post/
# Registri della corsa (questo script, premoloch, i tre job Slurm) in  <dominio>/log/<nome della cartella della corsa>/ ;
# chi non puo' scrivere nella cartella del dominio li trova in  CARTELLA_CORSA/log/
#
# Le cartelle predefinite (dati statici, GFS, corse, visualizzatore) vengono da moloch360.conf.
# Variabili facoltative:
#   SOURCE     sorgente dei dati da scaricare: gfs (predefinita), ifs (ECMWF IFS open data), era5 (rianalisi ERA5).
#              ifs ed era5 passano da script/get_data.py: servono l'ambiente Python del visualizzatore e,
#              per ifs, un ecCodes compilato con libaec
#   STEP       ore tra due file di ingresso, e quindi tra due condizioni al contorno (predefinito 3; ifs: multiplo di 3)
#   STEPS      passi da fare, predefinito "gfs pre model post zarr" (es. STEPS="post zarr" per rifare solo quelli);
#              "gfs" e' il passo dei dati di ingresso, qualunque sia la sorgente
#   GFS_BASE   cartella dei dati GFS al posto di quella predefinita (i file vanno in GFS_BASE/YYYYMMDDHH)
#   INPUT_DIR  cartella che contiene gia' i file di questa corsa (allora niente download): GFS_YYYYMMDDHH+HHH.grib2,
#              oppure IFS_... o ERA5_... scritti da get_data.py; GFS_DIR e' il vecchio nome della stessa variabile
#   CONST_DIR  cartella di land_par.bin e model_param_constant.bin (predefinito: config/ del dominio)
#   GEO_DIR    cartella dei dati statici per premoloch (predefinito: @GEO@)
#   LOG_DIR    cartella dei registri di questa corsa
#   ZARR_OUT   cartella servita dal visualizzatore in cui scrivere (predefinito: quella scelta alla creazione
#              del dominio; bisogna poterci scrivere)
set -o pipefail
source @M360@/script/m360_env.sh || exit 1      # cartelle e ambiente da moloch360.conf
DOM=@DOM@
SC=$DOM/scripts
INI=$1; HRUN=${2:-48}; LABEL=${4:-@NAME@}
SOURCE=${SOURCE:-gfs}; STEP=${STEP:-3}; INPUT_DIR=${INPUT_DIR:-$GFS_DIR}
if ! [[ $INI =~ ^[0-9]{10}$ ]] || ! [[ $HRUN =~ ^[0-9]+$ ]] || ! [[ $STEP =~ ^[1-9][0-9]*$ ]] || [ $((HRUN % STEP)) -ne 0 ] || [ $HRUN -lt $STEP ]; then sed -n 2,11p "$0"; exit 2; fi
case $SOURCE in gfs) PREFIX=GFS;; ifs) PREFIX=IFS;; era5) PREFIX=ERA5;; *) echo "ERRORE: SOURCE deve essere gfs, ifs o era5"; exit 2;; esac
if [ $SOURCE = ifs ] && [ $((STEP % 3)) -ne 0 ]; then echo "ERRORE: con SOURCE=ifs STEP deve essere un multiplo di 3"; exit 2; fi
RUN=${3:-@RUNS@/@NAME@_$INI}
STEPS=${STEPS:-gfs pre model post zarr}
has() { [[ " $STEPS " == *" $1 "* ]]; }
mkdir -p $RUN/config || exit 1
RUN=$(cd $RUN && pwd); cd $RUN
# registri: nella cartella del dominio se ci si puo' scrivere, altrimenti nella corsa
LOG=${LOG_DIR:-$DOM/log/$(basename $RUN)}
mkdir -p $LOG 2>/dev/null && [ -w $LOG ] || { LOG=$RUN/log; mkdir -p $LOG || exit 1; }
exec > >(tee -a $LOG/main.log) 2>&1
if [ $SOURCE = gfs ]; then DATA_BASE=${GFS_BASE:-@GFS@}; else DATA_BASE=${DATA_BASE:-$INIT_DATA/$PREFIX}; fi
GFS=${INPUT_DIR:-$DATA_BASE/$INI}
# dati gia' in una cartella: il tipo si riconosce dal nome dei file
if [ -n "$INPUT_DIR" ]; then for p in GFS IFS ERA5; do [ -s $INPUT_DIR/${p}_${INI}+000.grib2 ] && PREFIX=$p; done; fi
echo "$(date '+%Y-%m-%d %H:%M:%S') dominio: @NAME@   inizio: $INI   durata: $HRUN h   corsa: $RUN   passi: $STEPS   dati: ${INPUT_DIR:+cartella }${INPUT_DIR:-$SOURCE} ogni $STEP h"
echo "registri: $LOG"

# file di input: copiati dalla cartella del dominio solo se mancano, cosi' le modifiche fatte nella corsa restano
for f in $DOM/config/*.inp; do [ -e config/$(basename $f) ] || cp $f config/; done
# durata della previsione nella namelist del modello
sed -i "s/^\(.*\)hrun *= *[0-9.]*,/\1hrun = $HRUN.,/" config/moloch360.inp
grep -q "hrun = $HRUN\.," config/moloch360.inp || { echo "ERRORE: hrun non trovato in config/moloch360.inp"; exit 1; }
# le condizioni al contorno arrivano ogni STEP ore
sed -i "s/^\(.*\)hbound *= *[0-9.]*,/\1hbound = $STEP.,/" config/moloch360.inp
grep -q "hbound = $STEP\.," config/moloch360.inp || { echo "ERRORE: hbound non trovato in config/moloch360.inp"; exit 1; }

# 1. dati di ingresso (0.25 gradi, ogni STEP ore) sull'area del dominio piu' un margine
if has gfs; then
  if [ -n "$INPUT_DIR" ]; then
    MISSING=0
    for h in $(seq 0 $STEP $HRUN); do [ -s $GFS/${PREFIX}_${INI}+$(printf '%03d' $h).grib2 ] || MISSING=$((MISSING + 1)); done
    [ $MISSING -eq 0 ] || { echo "ERRORE: in $INPUT_DIR mancano $MISSING file ${PREFIX}_${INI}+HHH.grib2 (uno ogni $STEP ore)"; exit 1; }
    echo "[dati] file $PREFIX in $GFS"
  elif [ $SOURCE = gfs ]; then
    STEP=$STEP $SC/get_gfs.sh $INI $HRUN $DATA_BASE | sed 's/^/[gfs] /'; [ ${PIPESTATUS[0]} -eq 0 ] || { echo "ERRORE: dati GFS non disponibili"; exit 1; }
  else
    # IFS open data ed ERA5: scarico e adattamento con script/get_data.py (Python del visualizzatore, se c'e')
    PY=$M360_HOME/zarr_viewer/venv/bin/python; [ -x $PY ] || PY=python3
    if [ ! -x $BUILD_DIR/bin/raw2grib2 ] || [ ! -x $BUILD_DIR/bin/grib2raw ]; then
      make -C $M360_HOME tools > $LOG/build_tools.log 2>&1 || { echo "ERRORE: raw2grib2 e grib2raw non compilati, vedere $LOG/build_tools.log"; exit 1; }
    fi
    $PY $M360_HOME/script/get_data.py $SOURCE $INI $HRUN $STEP @W@ @E@ @S@ @N@ $GFS 2>&1 | sed "s/^/[$SOURCE] /"; [ ${PIPESTATUS[0]} -eq 0 ] || { echo "ERRORE: dati $PREFIX non disponibili"; exit 1; }
  fi
fi

# 2. preprocessing; i campi costanti della griglia stanno in config/ del dominio (creati alla prima corsa, poi collegati)
if has pre; then
  CONST=${CONST_DIR:-$DOM/config}
  if [ -s $CONST/land_par.bin ] && [ -s $CONST/model_param_constant.bin ]; then
    echo "[pre] premoloch (land_par.bin e model_param_constant.bin collegati da $CONST) ..."
  else
    echo "[pre] premoloch (prima corsa: calcola land_par.bin e model_param_constant.bin, poi copiati in $CONST) ..."
  fi
  START=$(date +%s)
  MOLOCH_CONST_DIR=$CONST INPUT_PREFIX=$PREFIX PREMOLOCH_EXE=$DOM/bin/premoloch $SC/run_premoloch.sh $INI $HRUN $STEP $GFS ${GEO_DIR:-@GEO@} $RUN/config/moloch360.inp $RUN/premodel
  [ -e premodel/premoloch.log ] && cp premodel/premoloch.log $LOG/
  NIN=$(ls premodel/input_atm_*.mhf 2>/dev/null | wc -l)
  if [ $NIN -ne $((HRUN / STEP + 1)) ]; then echo "ERRORE: premoloch ha scritto $NIN file invece di $((HRUN / STEP + 1)), vedere $LOG/premoloch.log"; exit 1; fi
  echo "[pre] fatto in $(( $(date +%s) - START )) s: $NIN istanti"
fi

# 3-5. job Slurm in catena, lanciati dalla cartella della corsa con gli script del dominio
DEP=""
submit() {          # submit NOME sbatch-args...: mette in coda dopo il job precedente; registro in $LOG/slurm_NOME_<job>.out
  local name=$1; shift
  local id
  id=$(sbatch --parsable $DEP --output=$LOG/slurm_${name}_%j.out "$@") || { echo "ERRORE: sbatch fallito per $name"; exit 1; }
  id=${id%%;*}
  echo "[$name] job $id in coda${DEP:+ (dopo ${DEP#--dependency=afterok:})}"
  DEP="--dependency=afterok:$id"
}
if has model; then
  ls premodel/input_atm_*.mhf > /dev/null 2>&1 || { echo "ERRORE: manca il preprocessing in $RUN/premodel"; exit 1; }
  submit model $SC/moloch_job.sh
fi
if has post; then submit post $SC/postmoloch_job.sh; fi
if has zarr; then
  WWW=${ZARR_OUT:-@WWW@}
  mkdir -p $WWW/data 2>/dev/null; [ -w $WWW/data ] || { echo "ERRORE: non si puo' scrivere in $WWW/data: usare ZARR_OUT=cartella"; exit 1; }
  submit zarr $SC/zarr_job.sh $RUN/post/grib2 $LABEL $WWW
fi
echo "registri: $LOG/slurm_*.out   coda: squeue -u $USER"
