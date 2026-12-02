#!/bin/bash
#SBATCH --job-name=moloch_post
#SBATCH --partition=@PART@
#SBATCH --nodes=@NODES@
#SBATCH --ntasks=@TASKS@
#SBATCH --exclusive
#SBATCH --time=00:30:00
#SBATCH --output=slurm_post_%j.out
# Moloch postprocessing in parallel: mhf -> grib2 (postmoloch). Written by make_domain.sh for the domain @NAME@.
# postmoloch is a serial program, but the output instants are independent of each other:
# here every instant is one task, and up to @TASKS@ tasks run at the same time on @NODES@ node(s)
# (the same cores as the model run, moloch_job.sh). The shf files are not converted here.
# Submit from the run directory, which must contain model/ and config/postmoloch.inp:
#   cd <run directory>; sbatch @DOM@/scripts/postmoloch_job.sh
# Result: post/grib2/ (one file per instant), logs in post/logs/.
# MODEL_DIR, POST_DIR (optional): other input and output directories, e.g.
#   sbatch --export=ALL,MODEL_DIR=$PWD/model_48h,POST_DIR=$PWD/post_48h @DOM@/scripts/postmoloch_job.sh
# POSTMOLOCH_EXE (optional): postmoloch executable to use instead of the one of the domain.
source @M360@/script/m360_env.sh || exit 1
RUN=$SLURM_SUBMIT_DIR
MOD=${MODEL_DIR:-$RUN/model}; WORK=${POST_DIR:-$RUN/post}; NML=$RUN/config/postmoloch.inp
ONE=@DOM@/scripts/post_instant.sh
export POSTMOLOCH_EXE=${POSTMOLOCH_EXE:-@DOM@/bin/postmoloch}
ls $MOD/moloch_atm_[0-9]*.mhf > /dev/null 2>&1 || { echo "no moloch_atm_NNN.mhf files in $MOD"; exit 1; }
mkdir -p $WORK/grib2 $WORK/logs $WORK/tmp
echo "nodes: $SLURM_JOB_NODELIST  tasks: $SLURM_NTASKS  model output: $MOD  result: $WORK"
START=$(date +%s)
NJOB=0
# --mem-per-cpu: without it the first task of each node takes all the memory of the node
# and the other tasks wait for it (only one task per node at a time).
launch() {            # one task on one core; waits when all the $SLURM_NTASKS cores are busy
  while [ $(jobs -rp | wc -l) -ge $SLURM_NTASKS ]; do sleep 0.5; done
  srun --nodes=1 --ntasks=1 --exclusive --mem-per-cpu=5000 bash $ONE "$@" &
  NJOB=$((NJOB + 1))
}
for A in $MOD/moloch_atm_[0-9]*.mhf; do N=$(basename $A .mhf); launch atm ${N#moloch_atm_} $MOD $NML $WORK; done
wait
rmdir $WORK/tmp 2>/dev/null
echo "tasks launched: $NJOB   grib2: $(ls $WORK/grib2 | wc -l) files"
echo "elapsed: $(( $(date +%s) - START )) s"
