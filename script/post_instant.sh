#!/bin/bash
# Postprocess ONE output instant of Moloch in its own directory (called by postmoloch_job.sh).
# usage: post_instant.sh atm|shf N MODEL_DIR NAMELIST WORKDIR
#   atm: moloch_atm_N.mhf + moloch_soil_N.mhf -> WORKDIR/grib2/      (postmoloch, OUTPUT_FORMAT_GRIB2)
#                                             -> WORKDIR/zarr_parts/ (postmoloch, OUTPUT_FORMAT_ZARR: one
#                                                directory per instant, assembled later by parts2zarr.py)
#   shf: moloch_N.shf                         -> WORKDIR/grib2_shf/  (convert_shf_to_grib2)
#   NAMELIST: postmoloch.inp
# postmoloch reads and writes fixed file names in the current directory: each instant
# therefore runs in WORKDIR/tmp/<atm|shf>_N, so that many instants can run at the same time.
# POSTMOLOCH_EXE, CONVERT_SHF_EXE (optional): executables to use instead of those in $BUILD_DIR/bin.
KIND=$1; N=$2; MOD=$3; NML=$4; WORK=$5
: ${M360_HOME:?load the moloch360 environment first: source script/m360_env.sh}
D=$WORK/tmp/${KIND}_$N
rm -rf $D; mkdir -p $D && cd $D || exit 1
cp $NML postmoloch.inp
ln -s $MOD/model_param_constant.bin .
mkdir -p $WORK/zarr_parts && ln -s $WORK/zarr_parts zarr_parts
if [ $KIND = atm ]; then
  ln -s $MOD/moloch_atm_$N.mhf moloch_atm.mhf; ln -s $MOD/moloch_soil_$N.mhf moloch_soil.mhf
  ${POSTMOLOCH_EXE:-$BUILD_DIR/bin/postmoloch} > $WORK/logs/postmoloch_$N.log 2>&1; RC=$?
  OUT=$WORK/grib2
else
  ln -s $MOD/moloch_$N.shf input.shf
  ${CONVERT_SHF_EXE:-$BUILD_DIR/bin/convert_shf_to_grib2} > $WORK/logs/convert_shf_$N.log 2>&1; RC=$?
  OUT=$WORK/grib2_shf
fi
# the forecast must have been written: as a grib2 file, as a part of the Zarr store, or both
DONE=0
if ls moloch_[0-9]*_[0-9]*.grib2 > /dev/null 2>&1; then mv -f moloch_[0-9]*_[0-9]*.grib2 $OUT/ && DONE=1; fi
[ $KIND = atm ] && grep -q "written for the Zarr store" $WORK/logs/postmoloch_$N.log && DONE=1
if [ $RC -ne 0 ] || [ $DONE -eq 0 ]; then echo "FAILED: $KIND instant $N (see $WORK/logs)"; exit 1; fi
cd $WORK && rm -rf $D
