#!/bin/bash
#SBATCH --job-name=moloch_zarr
#SBATCH --partition=slapis
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=00:30:00
#SBATCH --output=slurm_zarr_%j.out
# Output of a Moloch run -> Zarr store for the viewer, on one node of the cluster.
# If postmoloch wrote the parts of the store (OUTPUT_FORMAT_ZARR = .T. in postmoloch.inp; directory zarr_parts
# next to GRIB2_DIR) they are assembled by parts2zarr.py: a few seconds, plain python3, no ecCodes.
# Otherwise the GRIB2 files are converted by grib2zarr.py (needs the viewer venv and the ecCodes commands):
# The GRIB2 files are read in parallel, one file (one forecast time) per core; the Zarr store is
# then written by a single process. One node only: the converter is a Python program, not an MPI one.
#
# usage:  sbatch zarr_job.sh GRIB2_DIR [LABEL] [WWW_DIR]
#   GRIB2_DIR  directory with the moloch_YYYYMMDDHH_*.grib2 files (post/grib2 or post/grib2_shf)
#   LABEL      short name of the experiment shown in the viewer (letters, digits, - and _)
#   WWW_DIR    directory served by the viewer (default: ZARR_WWW of moloch360.conf); you must be able to write in it
# example:
#   sbatch @M360@/zarr_viewer/zarr_job.sh $PWD/post/grib2 tiedtke
# Result: WWW_DIR/data/moloch_YYYYMMDDHH[_LABEL].zarr, listed in WWW_DIR/stores.json.
#
# The moloch360 environment (script/m360_env.sh) gives the directories of moloch360.conf and puts the ecCodes
# commands (grib_ls, grib_set) in the PATH. Slurm runs a copy of this script, which cannot find the package
# by itself: make_domain.sh writes the path in the copy of each domain (@M360@ below); to submit this file
# directly use  sbatch --export=ALL,M360_ENV=/path/to/moloch360/script/m360_env.sh zarr_job.sh ...
# VIEWER_HOME (optional): installation of the viewer (grib2zarr.py and its venv).
source ${M360_ENV:-@M360@/script/m360_env.sh} || exit 1
VIEWER_HOME=${VIEWER_HOME:-$M360_HOME/zarr_viewer}
GRIB=$1; LABEL=$2; WWW=${3:-$ZARR_WWW}
[ -d "$GRIB" ] || { echo "usage: sbatch zarr_job.sh GRIB2_DIR [LABEL] [WWW_DIR]"; exit 1; }
mkdir -p $WWW/data && [ -w $WWW/data ] || { echo "cannot write in $WWW/data"; exit 1; }
NCPU=${SLURM_CPUS_PER_TASK:-1}
echo "node: $SLURM_JOB_NODELIST  cores: $NCPU  grib2: $GRIB  label: ${LABEL:--}  www: $WWW"
START=$(date +%s)
PARTS=${ZARR_PARTS:-$(dirname $GRIB)/zarr_parts}
PY=$VIEWER_HOME/venv/bin/python; [ -x $PY ] || PY=python3
if ls $PARTS/*/index.txt > /dev/null 2>&1; then
  echo "assembling the Zarr parts written by postmoloch in $PARTS"
  $PY -u $VIEWER_HOME/parts2zarr.py $PARTS $WWW $LABEL; RC=$?
else
  command -v grib_ls > /dev/null || { echo "ecCodes commands not found: check ECCODES in moloch360.conf"; exit 1; }
  $PY -u $VIEWER_HOME/grib2zarr.py -j $NCPU $GRIB $WWW $LABEL; RC=$?
fi
echo "grib2zarr exit code: $RC"
echo "elapsed: $(( $(date +%s) - START )) s"
exit $RC
