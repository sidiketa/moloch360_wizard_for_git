#!/bin/bash
# Moloch preprocessing from GFS grib2 files.
# usage: run_premoloch.sh INIDATE(YYYYMMDDHH) HRUN DHINPUT GFS_DIR GEO_DIR NAMELIST WORKDIR
#   NAMELIST: the moloch360.inp of the run (premoloch reads &PARAM_PREMOLOCH from it)
# PREMOLOCH_EXE (optional): premoloch executable to use instead of $BUILD_DIR/bin/premoloch.
# MOLOCH_CONST_DIR (optional): directory that keeps the fields that depend only on the grid, land_par.bin and
#   model_param_constant.bin. If both files are there they are linked and premoloch reads them instead of
#   computing them again from the global datasets; if not, premoloch computes them and they are copied there
#   (first run on a domain). They must be deleted when the grid of the domain changes.
set -e
INIDATE=$1; HRUN=$2; DH=$3; GFS=$4; GEO=$5; NML=$6; WORK=$7
: ${M360_HOME:?load the moloch360 environment first: source script/m360_env.sh}
mkdir -p $WORK; cd $WORK
rm -f grib_* input_*.mhf input_*.txt model_param_constant.bin* land_par.bin
CONST=$MOLOCH_CONST_DIR; REUSE=0
if [ -n "$CONST" ] && [ -s $CONST/land_par.bin ] && [ -s $CONST/model_param_constant.bin ]; then
  ln -s $CONST/land_par.bin $CONST/model_param_constant.bin .; REUSE=1
  echo "constant fields: linked from $CONST"
fi
for f in orogr_global_latlon_1km.bin soil_fao_global_latlon_8km.bin worldexp.dat veget_global_latlon_1km.bin \
         vegtype_GLC2000_global_latlon_1km.bin ecmwf_glob_0_25_lsm.bin ecmwf_ifs_1979_2014_t2_clim.bin; do ln -sf $GEO/$f .; done
ln -sf $GEO/lai_global_latlon_1km_day*.bin $GEO/fveg_global_latlon_1km_day*.bin .
N=$((HRUN/DH+1))
for i in $(seq 1 $N); do
  H=$(printf '%03d' $(((i-1)*DH)))
  ln -sf $GFS/${INPUT_PREFIX:-GFS}_${INIDATE}+${H}.grib2 grib_$(printf '%03d' $i)
done
sed -e "s/INST_STOP *= *[0-9]* *,/INST_STOP=${N},/" $NML > moloch360.inp
rc=0
${PREMOLOCH_EXE:-$BUILD_DIR/bin/premoloch} > premoloch.log 2>&1 || rc=$?
echo "premoloch exit code: $rc"
if [ $REUSE = 1 ] && grep -q "is erroneous and not will be used" premoloch.log; then
  echo "WARNING: $CONST/model_param_constant.bin is for another grid and was not used: delete the two .bin files in $CONST"
fi
# first run on this domain: keep the constant fields for the next ones
if [ $REUSE = 0 ] && [ -n "$CONST" ] && [ $rc -eq 0 ] && [ -s land_par.bin ] && [ -s model_param_constant.bin ] && ls input_atm_*.mhf > /dev/null 2>&1; then
  if [ -d $CONST ] && [ -w $CONST ]; then
    for f in land_par.bin model_param_constant.bin; do cp $f $CONST/.$f.$$ && mv $CONST/.$f.$$ $CONST/$f; done
    echo "constant fields: computed and copied to $CONST"
  else
    echo "constant fields: computed (cannot write in $CONST, not copied)"
  fi
fi
