#!/bin/bash
# Campagna di previsioni MOLOCH sul dominio @NAME@: una corsa al giorno per un periodo,
# ripetuta per una o piu' configurazioni della convezione (nconvtype).
# Scritto dal domain wizard (make_domain.sh); cartella del dominio: @DOM@
#
# uso:  campaign.sh [INIZIO] [FINE] [ESPERIMENTI]
#   INIZIO, FINE   primo e ultimo giorno, YYYYMMDD     (predefinito: 20260601 20260930)
#   ESPERIMENTI    elenco "nome:nconvtype", fatti uno dopo l'altro
#                  (predefinito: "td:2 td-kf:3" = prima Tiedtke, poi Kain-Fritsch e Tiedtke alternati)
#
# da lanciare sul front-end e lasciare girare (dura giorni):
#   nohup @DOM@/scripts/campaign.sh > /dev/null 2>&1 &
# si puo' fermare (kill) e rilanciare: i giorni gia' finiti vengono saltati.
# Il registro della campagna e' in  <dominio>/log/campaign_<data>_<ora>.log  (lo scrive lo script stesso);
# i registri di ogni corsa in  <dominio>/log/<dominio>_<nome>_YYYYMMDDHH/  (main.log, premoloch.log, slurm_*.out).
#
# Per ogni giorno e ogni esperimento:
#   1. GFS 0.25 gradi, ogni 3 ore, ritagliati sull'area del dominio (scripts/get_gfs.sh: archivio pubblico
#      NOAA su AWS per le date vecchie; i file globali vengono cancellati subito). I ritagli restano in
#      GFS_BASE/YYYYMMDDHH e servono a tutti gli esperimenti;
#   2. scripts/main.sh del dominio: preprocessing sul front-end, poi i job Slurm di modello,
#      postprocessing e Zarr per il visualizzatore, con i file di input di config/ e nconvtype dell'esperimento;
#   3. un ultimo job controlla che ci siano tutti i GRIB2 e che lo Zarr sia stato scritto, poi cancella
#      model/ (mhf, shf), premodel/ e post/ (grib2): si archivia solo lo Zarr.
# Corsa in  RUNS/<dominio>_<nome>_YYYYMMDDHH ; nel visualizzatore l'etichetta e' <dominio>_<nome>.
# Resta per ogni corsa: config/ e il file DONE (i registri sono nella cartella log/ del dominio); se qualcosa va storto resta tutto, con il file FAILED.
# Gli Zarr sono in ZARR_WWW/data/ (ZARR_WWW di moloch360.conf, oppure ZARR_OUT)
# con nome moloch_YYYYMMDDHH_<dominio>_<nome>.zarr
#
# Variabili facoltative:
#   HH=00  HRUN=36          ora di inizio e durata delle corse
#   RUNS=cartella           cartella delle corse (predefinita: @RUNS@)
#   GFS_BASE=cartella       cartella dei dati GFS (predefinita: @GFS@), una sottocartella per corsa
#   NPAR=4                  scaricamenti GFS contemporanei
#   MAXQ=2                  giorni preparati in anticipo e in attesa nella coda Slurm
#   NIGHT=18-08             mette in coda solo tra queste ore locali (per lasciare libero il cluster di giorno)
#   KEEP_MODEL=1            non cancella model/, premodel/ e post/
#   ZARR_OUT=cartella       cartella del visualizzatore in cui scrivere gli Zarr, al posto di ZARR_WWW di moloch360.conf
#   STEPS="gfs run"         "gfs" = solo scaricare e ritagliare i GFS di tutto il periodo
set -o pipefail
source @M360@/script/m360_env.sh || exit 1      # cartelle e ambiente da moloch360.conf
DOM=@DOM@
NAME=@NAME@
START=${1:-20260601}; END=${2:-20260930}; EXPS=${3:-td:2 td-kf:3}
HH=${HH:-00}; HRUN=${HRUN:-36}
RUNS=${RUNS:-@RUNS@}; GFS_BASE=${GFS_BASE:-@GFS@}
NPAR=${NPAR:-4}; MAXQ=${MAXQ:-2}; STEPS=${STEPS:-gfs run}
if ! [[ $START =~ ^[0-9]{8}$ && $END =~ ^[0-9]{8}$ ]] || ! date -d $START > /dev/null 2>&1 || ! date -d $END > /dev/null 2>&1; then sed -n 2,12p "$0"; exit 2; fi
for e in $EXPS; do [[ $e =~ ^[A-Za-z0-9_-]+:[0-3]$ ]] || { echo "ERRORE: esperimento non valido: $e (nome:nconvtype)"; exit 2; }; done
[ -x $DOM/scripts/main.sh ] || { echo "ERRORE: manca $DOM/scripts/main.sh"; exit 1; }
# area dei GFS: la stessa che main.sh usa per questo dominio (ovest est sud nord), e partizione dei job
W=@W@; E=@E@; S=@S@; N=@N@
PART=@PART@
mkdir -p $RUNS $GFS_BASE || exit 1
# registri: nella cartella log/ del dominio se ci si puo' scrivere, altrimenti nella cartella delle corse
LOGS=$DOM/log; mkdir -p $LOGS 2>/dev/null && [ -w $LOGS ] || { LOGS=$RUNS/log; mkdir -p $LOGS || exit 1; }
exec > >(tee -a $LOGS/campaign_$(date +%Y%m%d_%H%M%S).log) 2>&1
log() { echo "$(date '+%Y-%m-%d %H:%M:%S') $*"; }
has() { [[ " $STEPS " == *" $1 "* ]]; }

# ---------------------------------------------------------------- GFS: scripts/get_gfs.sh (scarica, ritaglia, salta i file gia' buoni)
get_gfs() { NPAR=$NPAR $DOM/scripts/get_gfs.sh $1$HH $HRUN $GFS_BASE 2>&1; }

# ---------------------------------------------------------------- attese
night_ok() {         # vero se l'ora locale e' dentro NIGHT=HH-HH (o se NIGHT non e' data)
  [ -z "$NIGHT" ] && return 0
  local a=$((10#${NIGHT%-*})) b=$((10#${NIGHT#*-})) h=$((10#$(date +%H)))
  if [ $a -le $b ]; then [ $h -ge $a ] && [ $h -lt $b ]; else [ $h -ge $a ] || [ $h -lt $b ]; fi
}
wait_slot() {        # aspetta che in coda ci siano meno di MAXQ modelli in attesa, e l'orario giusto
  local said=0
  while ! night_ok || [ $(squeue -u $USER -h -t PD -n moloch 2>/dev/null | wc -l) -ge $MAXQ ]; do
    [ $said -eq 0 ] && log "attesa (coda piena o fuori orario) ..." && said=1
    sleep 60
  done
}

# ---------------------------------------------------------------- una corsa
one_run() {          # one_run YYYYMMDD NOME NCONVTYPE
  local d=$1 exp=$2 nconv=$3 ini=$1$HH run=$RUNS/${NAME}_$2_$1$HH label=${NAME}_$2 lg=$LOGS/${NAME}_$2_$1$HH out zid
  [ -e $run/DONE ] && return 0
  if [ -e $run/QUEUED ] && squeue -h -j $(cat $run/QUEUED) > /dev/null 2>&1 && [ -n "$(squeue -h -j $(cat $run/QUEUED) 2>/dev/null)" ]; then
    log "$exp $ini: gia' in coda, salto"; return 0
  fi
  rm -f $run/FAILED $run/QUEUED
  mkdir -p $run/config $lg && cp $DOM/config/*.inp $run/config/ || return 1
  sed -i "s/nconvtype *= *[0-9]/nconvtype=$nconv/" $run/config/moloch360.inp
  grep -q "nconvtype=$nconv" $run/config/moloch360.inp || { log "$exp $ini: ERRORE, nconvtype non trovato in moloch360.inp"; return 1; }
  wait_slot
  log "$exp $ini: preprocessing e messa in coda (nconvtype=$nconv)"
  out=$(GFS_BASE=$GFS_BASE LOG_DIR=$lg STEPS="gfs pre model post zarr" $DOM/scripts/main.sh $ini $HRUN $run $label 2>&1); local rc=$?
  zid=$(echo "$out" | sed -n 's/^\[zarr\] job \([0-9]*\) .*/\1/p')
  if [ $rc -ne 0 ] || [ -z "$zid" ]; then log "$exp $ini: ERRORE in main.sh, vedere $lg/main.log"; echo "main.sh" > $run/FAILED; return 1; fi
  # ultimo job: controllo e pulizia. Parte comunque (afterany), cosi' un errore lascia il file FAILED
  local clean="cd $run; n=\$(ls post/grib2 2>/dev/null | wc -l); z=\$(tail -n 3 $lg/slurm_zarr_$zid.out 2>/dev/null | grep -c 'grib2zarr exit code: 0');
if [ \$n -eq $((HRUN + 1)) ] && [ \$z -ge 1 ]; then ${KEEP_MODEL:+: }rm -rf model premodel post; date > DONE; else echo \"grib2: \$n su $((HRUN + 1)), zarr ok: \$z\" > FAILED; fi; rm -f QUEUED"
  local cid
  cid=$(sbatch --parsable --dependency=afterany:$zid --partition=$PART --nodes=1 --ntasks=1 --time=00:10:00 --job-name=moloch_end \
        --output=$lg/slurm_end_%j.out --wrap "$clean") || { log "$exp $ini: ERRORE, job di pulizia non accodato"; return 1; }
  echo ${cid%%;*} > $run/QUEUED
  log "$exp $ini: in coda ($(echo "$out" | sed -n 's/^\[\([a-z]*\)\] job \([0-9]*\).*/\1 \2/p' | tr '\n' ' ')fine ${cid%%;*})"
}

# ---------------------------------------------------------------- ciclo
NDAYS=$(( ($(date -u -d $END +%s) - $(date -u -d $START +%s)) / 86400 + 1 ))
[ $NDAYS -ge 1 ] || { echo "ERRORE: FINE prima di INIZIO"; exit 2; }
log "campagna $NAME: $START - $END ($NDAYS giorni), ora $HH, $HRUN h, esperimenti: $EXPS, passi: $STEPS"
log "GFS: $GFS_BASE/YYYYMMDD$HH (area $W..$E E, $S..$N N)   corse: $RUNS   registri: $LOGS"
for e in $EXPS; do
  exp=${e%:*}; nconv=${e#*:}; nerr=0
  for i in $(seq 0 $((NDAYS - 1))); do
    d=$(date -u -d "$START + $i day" +%Y%m%d)
    [ -e $RUNS/${NAME}_${exp}_$d$HH/DONE ] && continue
    if has gfs; then
      msg=$(get_gfs $d) || { log "$exp $d$HH: ERRORE GFS: $(echo $msg | tail -c 300), giorno saltato"; nerr=$((nerr + 1)); continue; }
    fi
    if has run; then one_run $d $exp $nconv || nerr=$((nerr + 1)); fi
  done
  has run || { log "GFS pronti in $GFS_BASE"; break; }
  # prima di passare all'esperimento successivo aspetta che la coda di questo sia vuota
  log "esperimento $exp: tutti i giorni accodati ($nerr errori), attesa della fine dei job ..."
  while [ -n "$(squeue -u $USER -h -n moloch,moloch_post,moloch_zarr,moloch_end 2>/dev/null)" ]; do sleep 120; done
  ndone=$(ls -d $RUNS/${NAME}_${exp}_*$HH/DONE 2>/dev/null | wc -l); nfail=$(ls -d $RUNS/${NAME}_${exp}_*$HH/FAILED 2>/dev/null | wc -l)
  log "esperimento $exp finito: $ndone corse con DONE, $nfail con FAILED (in tutta la cartella $RUNS)"
done
log "campagna finita"
