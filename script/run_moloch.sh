#!/bin/bash
# Moloch model run.
# usage: run_moloch.sh MOLOCH_EXE NPROC PREMODEL_DIR NAMELIST WORKDIR [extra mpirun options]
#   NAMELIST: the moloch360.inp of the run (the model reads &MODEL from it)
# ecRad parameter files come from $ECRAD_PARAM (in the package), the two climatologies from $ECRAD_CLIM.
set -e
EXE=$1; NP=$2; PRE=$3; NML=$4; WORK=$5; shift 5
: ${M360_HOME:?load the moloch360 environment first: source script/m360_env.sh}
mkdir -p $WORK; cd $WORK
rm -f input_*.mhf moloch_*.mhf* moloch_*.shf* model_param_constant.bin
ln -sf $PRE/input_atm_*.mhf $PRE/input_soil_*.mhf $PRE/model_param_constant.bin .
D=$ECRAD_PARAM
ln -sf $D/RADRRTM $D/RADSRTM $D/aerosol_ifs_rrtm_46R1_with_NI_AM.txt $D/baum-general-habit-mixture_ice_scattering.txt $D/mie_droplet_scattering.txt .
for f in ecrad_aerosol_cams_3d_climatology_47r1.txt ecrad_greenhouse_gas_climatology_46r1.txt; do
  [ -s $ECRAD_CLIM/$f ] || { echo "ERROR: $f not found in $ECRAD_CLIM (ECRAD_CLIM in moloch360.conf)"; exit 1; }
done
ln -sf $ECRAD_CLIM/ecrad_aerosol_cams_3d_climatology_47r1.txt aerosol_cams.txt
ln -sf $ECRAD_CLIM/ecrad_greenhouse_gas_climatology_46r1.txt greenh_gases.txt
cp $NML moloch360.inp
ulimit -s unlimited
rc=0
mpirun -np $NP "$@" $EXE > moloch.log 2>&1 || rc=$?
echo "mpirun exit code: $rc"
# The model can abort at start-up and still return 0: check what it actually did.
if grep -q "check values of nprocsx and nprocsy" moloch.log; then
  echo "ERROR: the executable was built for a different number of MPI tasks than the $NP requested."
  grep -m1 "check values of nprocsx and nprocsy" moloch.log | awk '{print "       tasks requested: "$(NF-2)"; executable built for "$(NF-1)" x "$NF" = "$(NF-1)*$NF}'
  echo "       Fix --nodes and --ntasks in the job script, or change NPROCSX, NPROCSY in moloch360.inp and rebuild."
  exit 1
fi
if ! ls moloch_atm_*.mhf > /dev/null 2>&1; then
  echo "ERROR: the model wrote no output (moloch_atm_*.mhf); see $WORK/moloch.log"
  exit 1
fi
