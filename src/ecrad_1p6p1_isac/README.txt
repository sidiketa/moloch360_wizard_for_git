# Implementation of ECRAD - ECMWF atmospheric radiation scheme in CNR-ISAC NWP models: Globo, Bolam, Moloch

26.11.2025

Oxana Drofa <o.drofa@isac.cnr.it>

1) Installation: go to in directory with an available fortram compiler:
ecrad_gfortran, or ecrad_ifort, or ecrad_ifx;

read README.txt and exacute the instraction;

2) Application: model simulation requests the following input data files:

radiation scheme physical parameters:

RADRRTM
RADSRTM
aerosol_ifs_rrtm_46R1_with_NI_AM.txt
baum-general-habit-mixture_ice_scattering.txt
mie_droplet_scattering.txt

this files present in ./ecrad_parameters_data

Climatological datates of aerosol and greenhouse gas content:

ecrad_aerosol_cams_3d_climatology_47r1.txt
ecrad_greenhouse_gas_climatology_46r1.txt

this files you can found in

https://www.isac.cnr.it/dinamica/geo_dataset/

for simulation link this files with the following names:

ln -sf ecrad_aerosol_cams_3d_climatology_47r1.txt aerosol_cams.txt
ln -sf ecrad_greenhouse_gas_climatology_46r1.txt greenh_gases.txt
